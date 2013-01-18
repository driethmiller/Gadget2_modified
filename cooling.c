#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void read_CoolingTable(char *fname){
    FILE *fp, *fp1;
    int i;
    double a, b;

    if (ThisTask == 0) printf("Reading cooling table.\n");

    fp = fopen(fname,"r");
    fscanf(fp,"%d",&All.num_cooling_elems);
    SD_cooltable = malloc(All.num_cooling_elems*sizeof(struct cooltable));

    /* REMEBER THIS TABLE IS ENTIRELY IN CGS!!! */

    for (i=0; i<All.num_cooling_elems; i++){
	fscanf(fp,"%f %f %f %f %f %f %f %f %f %f %f %f",
	       &SD_cooltable[i].logT,
	       &SD_cooltable[i].ne,
	       &SD_cooltable[i].nH,
	       &SD_cooltable[i].nt,
	       &SD_cooltable[i].log_lambda_net,
	       &SD_cooltable[i].log_lambda_norm,
	       &SD_cooltable[i].logU,         /*remember this is U per unit VOLUME! */
	       &SD_cooltable[i].log_taucool,
	       &SD_cooltable[i].P12,
	       &SD_cooltable[i].rho24,
	       &SD_cooltable[i].Ci,
	       &SD_cooltable[i].mubar);
	SD_cooltable[i].T = pow(10,SD_cooltable[i].logT);
	SD_cooltable[i].U = pow(10,SD_cooltable[i].logU);
	SD_cooltable[i].lambda = pow(10,SD_cooltable[i].log_lambda_norm);
    }
    fclose(fp);

    double Tref = SD_cooltable[All.num_cooling_elems-1].T;
    double lambda_Tref =  SD_cooltable[All.num_cooling_elems-1].lambda;

    /* Construct the Temporal Evolution Function Y(T) using Simpson's Rule*/
    double integral[All.num_cooling_elems];
    int counter=0;
    double EPS = 1.0e-6 * All.num_cooling_elems;
    int finished = 0;
    
    while (finished != 1 && finished !=2){
	for (i=0; i<All.num_cooling_elems; i++){
	    if (i % 100 == 0) 
		singlPrintf("Y(T): Finished %d of %d\n",i,All.num_cooling_elems);
	    b = Tref;
	    a = SD_cooltable[i].T;
	    integral[i] = qsimp(Y_integrand,a,b,EPS); /* from Numerical Recipes */
	    SD_cooltable[i].Y = lambda_Tref / Tref * integral[i];
	}
	/* the function is_mono() returns:
	   0 if monocheck fails
	   1 if monotonic increasing
	   2 if monotonic decreasing
	   3 if not monotonic
	   (We know Y(T) is supposed to be monotonic.) */
	finished = is_mono(integral,All.num_cooling_elems);

	if (finished != 1 && finished != 2){
	    if (counter > 5){
		/* If we have to go through this process more than five times, it
		   means we've made a non-optimal choice for EPS, or else something
		   is wrong.*/
		singlPrintf("Tried 5 times to compute Y(T), giving up.\n");
		killwithsegfault();
	    }else{
		singlPrintf("Failed to construct Y(T) monotonically:\n");
		singlPrintf("  increasing accuracy requirement and retrying.\n");
		EPS *= 1.e-1;
		counter++;
	    }
	}
    }
    singlPrintf("Successfully constructed Y(T).\n\n");


    /* Save some table data to a file, for inspection if desired. */
    if (ThisTask == 0){
	fp1 = fopen("Y_of_T.dat","w");
	fprintf(fp1,"%e\n",Tref);
	fprintf(fp1,"%e\n",lambda_Tref);
	for (i=0; i<All.num_cooling_elems; i++)
	    fprintf(fp1,"%le  %le  %le  %le %le\n",
		    SD_cooltable[i].T,
		    SD_cooltable[i].dT,
		    SD_cooltable[i].lambda,
		    SD_cooltable[i].Y,
		    lambda_Tref / Tref * integral[i]);
	fclose(fp1);
	
	if ((fp = fopen("coolcheck.dat","r")))
	    system("rm coolcheck.dat");
    }
}

void apply_CoolingTable(int i, double dt_entr){
    double Temperature, Lambda, Umass, e_per_ion;
    double  UmassDot, EntDot, n2, Clambda, kB, rho;
    int nTable;
    double mp, mu;
    FILE *fp;

    kB = BOLTZMANN;
    mp = PROTONMASS;

    Umass = SphP[i].Entropy / GAMMA_MINUS1 * pow(SphP[i].Density, GAMMA_MINUS1);

    /* The T^(1/2) Cooling Method */
    if (All.do_cooling == 1){

	kB /= All.UnitEnergy_in_cgs;
	mp /= All.UnitMass_in_g;

	Clambda = 6.9e-28; //erg cm^3 s^-1 from Cowie & Binney ApJ 1977 215:723
	Clambda = 6.9e-26; //erg cm^3 s^-1 from Cowie & Binney ApJ 1977 215:723
	e_per_ion = 1.0;  //Assume completely ionzied hydrogen for now.
	mu = 4.0 / (8. - 5*(1.-HYDROGEN_MASSFRAC)); //dimensionless, scale-free.      

	Temperature = Umass * mu * mp * GAMMA_MINUS1 / kB;

	/*now let's work in cgs*/
	Umass *= All.UnitEnergy_in_cgs / All.UnitMass_in_g;
	rho = SphP[i].Density * All.UnitDensity_in_cgs;
	n2 = pow(rho/(mu * PROTONMASS * (1.+e_per_ion)),2.) * e_per_ion;
	Lambda = Clambda * sqrt(Temperature);
	UmassDot = Lambda * n2 / rho;

	/*convert back to code units*/
	UmassDot /= (All.UnitEnergy_in_cgs / All.UnitMass_in_g / All.UnitTime_in_s);

	EntDot = GAMMA_MINUS1 * UmassDot / pow(SphP[i].Density,GAMMA_MINUS1);
	SphP[i].DtEntropy -= EntDot;
	if (ThisTask == 0 && i == 0)
	    printf("Cooling Params: %e %e %e %e %e\n",Umass,Lambda,Temperature,UmassDot,EntDot);
    }


    /* The Townsend 2009 Exact Integration Scheme, using an input cooling table */
    if (All.do_cooling == 2){

	/* The table is entirely in cgs, we will need to work with all Gadget
	   quantities in cgs.  Converting the table to Gadget units is problematic
	   as it introduces data type precision problems due to the extreme
	   range of values involved. */

	int j;

	nTable = All.num_cooling_elems;
	double Log_tableT[nTable];
	double Log_tableL[nTable];
	double tableY[nTable];
	for (j=0;j<nTable;j++){
	    Log_tableT[j] = SD_cooltable[j].logT;
	    Log_tableL[j] = SD_cooltable[j].log_lambda_norm;
	    tableY[j] = SD_cooltable[j].Y;
	    //tableY[j] = -SD_cooltable[j].Y;
	}
	double Tref = pow(10,Log_tableT[nTable-1]);
	double Lref = pow(10,Log_tableL[nTable-1]);

	double rho = SphP[i].Density * All.UnitDensity_in_cgs;

	double X = HYDROGEN_MASSFRAC;
        double Z = METAL_MASSFRAC;
	double amu = 1.661e-24;  /*atomic mass unit, in grams*/
        mu = amu / (2.*X + 3./4.*(1.-X-Z) + Z/2.);  /* dimension of mass, unlike above!!!*/
	double mu_e = 2.*amu / (1.+X);
	double mu_H = amu / X;

	/* Umass is in Gadget units, need in cgs. */
	double thisT = Umass * (All.UnitEnergy_in_cgs / All.UnitMass_in_g) *
	    mu * (GAMMA_MINUS1) / kB;

	double nextT;
	double thisLambda;
	double thisY;
	double tcool;
	double dt_entr_cgs;
	double arg;
	if (thisT <= pow(10.,Log_tableT[0])){
	    nextT = thisT;
	}else{

	    thisLambda = invertfunction_single(Log_tableL,Log_tableT,log10(thisT),
						      nTable,0);
	    thisLambda = pow(10,thisLambda);
	    
	    /* Test: inverse cooling */
	    //thisLambda *= -1.0;
	    
	    thisY = invertfunction_single(tableY,Log_tableT,log10(thisT),nTable,0);
	    
	    /* Now we have thisT, thisLambda, and thisY */
	    
	    tcool = kB * mu_e * mu_H * thisT / (GAMMA_MINUS1 * rho * mu * thisLambda);
	    
	    dt_entr_cgs = dt_entr * All.UnitTime_in_s;
	    
	    arg = thisY + (thisT / Tref) * (Lref / thisLambda) * (dt_entr_cgs / tcool);
	    nextT = invertfunction_single(Log_tableT,tableY,arg,nTable,0);
	    nextT = pow(10,nextT);
	}

	/* for Tdot, we really do want dt_entr in Gadget units. */
	double Tdot = (nextT - thisT)/dt_entr;
	
	if (i == 0){
            fp = fopen("coolcheck.dat","a");
            fprintf(fp,"%le %le %le %le %le\n",thisT,nextT,tcool,dt_entr,SphP[i].Density);
	    fclose(fp);
	}

	/* If this is working correctly, nextT should be less than thisT,
	   making Tdot intrinsically negative. */

	/* Now we report UmassDot in Gadget units */

	UmassDot = (kB/All.UnitEnergy_in_cgs) / ((mu/All.UnitMass_in_g) * GAMMA_MINUS1) * Tdot;
	EntDot = GAMMA_MINUS1 * UmassDot / pow(SphP[i].Density,GAMMA_MINUS1);
	SphP[i].DtEntropy += EntDot;
    }
    
    

}


