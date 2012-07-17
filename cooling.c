#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void read_CoolingTable(char *fname){
    FILE *fp;
    int i;

    printf("Reading cooling table.\n");

    fp = fopen(fname,"r");
    fscanf(fp,"%d",&All.num_cooling_elems);
    SD_cooltable = malloc(All.num_cooling_elems*sizeof(struct cooltable));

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
    }
    fclose(fp);
}


void apply_CoolingTable(int i){
    double Temperature, logTemp, logLambda, Lambda, Umass, ne, ni, e_per_ion;
    double minlogT, maxlogT, nu, UmassDot, EntDot, n2, Clambda, kB, rho;
    int j, nTable, fixind;
    double mp, mu;

    int cool_method = 1;    /* 1 = T^(1/2) Cooling Curve
			       2 = Sutherland & Dopita Cooling Curve
			    */

    kB = BOLTZMANN / All.UnitEnergy_in_cgs;
    mp = PROTONMASS / All.UnitMass_in_g;

    Umass = SphP[i].Entropy / GAMMA_MINUS1 * pow(SphP[i].Density, GAMMA_MINUS1);

    /* The T^(1/2) Cooling Method */
    if (cool_method == 1){

	Clambda = 6.9e-28; //erg cm^3 s^-1 from Cowie & Binney ApJ 1977 215:723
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


    /* The Sutherland and Dopita Cooling Table method */
    if (cool_method == 2){
	nTable = All.num_cooling_elems;
	
	minlogT = SD_cooltable[0].logT;
	maxlogT = SD_cooltable[nTable-1].logT;
	
	Umass = SphP[i].Entropy / GAMMA_MINUS1 * pow(SphP[i].Density, GAMMA_MINUS1);
	Temperature = Umass * mu * 0.66666 / kB;
	logTemp = log10(Temperature);
	
	/* if logTemp falls inside the interpolation range */
	if(minlogT < logTemp && logTemp < maxlogT){ 
	    
	    /* need to find the interpolation index of logT closest to but 
	       less than logTemp */
	    for (j=0; j<nTable; j++)
		if(SD_cooltable[j].logT < logTemp) fixind = j;
	    
	    /* now compute the interpolation fraction nu between fixind and fixind+1 */
	    nu = (logTemp - SD_cooltable[fixind].logT) / 
		(SD_cooltable[fixind+1].logT - SD_cooltable[fixind].logT);
	    
	    ne = SD_cooltable[fixind].ne*(1.-nu) + SD_cooltable[fixind+1].ne*nu;
	    ni = SD_cooltable[fixind].nH*(1.-nu) + SD_cooltable[fixind+1].nH*nu;
	    logLambda = SD_cooltable[fixind].log_lambda_norm*(1.-nu) +
		SD_cooltable[fixind+1].log_lambda_norm*nu;
	    Lambda = pow(10,logLambda);
	    
	    e_per_ion = ne / ni;  /* number of electrons per ion */
	    
	    /* the REAL ne and ni must be calculated; we can't use these raw from
	       the interpolation table because the real quantities depend on density.
	       We redefine them now. */
	    
	    ni = SphP[i].Density / (P[i].Mass * (1. + e_per_ion));
	    ne = ni * e_per_ion;
	    
	    UmassDot = Lambda * ne * ni / SphP[i].Density;
	    EntDot = GAMMA_MINUS1 * UmassDot / pow(SphP[i].Density,GAMMA_MINUS1);
	    SphP[i].DtEntropy -= EntDot;
	}
    }
    

}


