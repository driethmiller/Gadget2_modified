#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void read_statpot_table(char *fname){
    FILE *fp;
    int i, num;
    double err;

    if ((fp = fopen(fname,"r"))){
	singlPrintf("Reading static potential table.\n");
    }else{
	singlPrintf("Error, can't find file %s!\n",fname);
	killwithsegfault();
    }
    fscanf(fp,"%d",&All.num_statpot_elems);
    fscanf(fp,"%f",&All.DMrhonorm);
    num = All.num_statpot_elems;

    statpot_r = malloc(num*sizeof(double));
    statpot_mass = malloc(num*sizeof(double));
    statpot_pot = malloc(num*sizeof(double));
    statpot_a = malloc(num*sizeof(double));
    
    for (i=0; i<All.num_statpot_elems; i++)
	fscanf(fp,"%lf %lf %lf",&statpot_r[i], &statpot_mass[i], &statpot_pot[i]);
    fclose(fp);

    /* dfridr() is from Numerical Recipes, returns the derivative of
           a function (in this case, pot_of_r) at the location of r.  We
           differentiate the potential(r) to give the acceleration needed
           to add to each particle. Both dfridr and pot_of_r are defined in
           dydx.c.  */

    if ((fp = fopen("statpot_acc.dat","r"))){
	singlPrintf("Reading statpot acceleration from file.\n");
	for (i=0; i<All.num_statpot_elems; i++)
	    fscanf(fp,"%le %le",&statpot_r[i], &statpot_a[i]);
	fclose(fp);
    }else{
	double stepsize = 1.e-3 * (statpot_r[num-1] - statpot_r[0]);
	singlPrintf("Differentiating static potential to populate acceleration array.\n");
	singlPrintf("   This may take a few minutes...\n");
	for (i=0; i<All.num_statpot_elems; i++){
	    if (i % 1000 == 0)
		singlPrintf("Finished %d of %d in statpot_a\n",i,All.num_statpot_elems);
	    statpot_a[i] = -1.0 * dfridr(pot_of_r, statpot_r[i], stepsize, &err);
	}
	
	if (ThisTask == 0){
	    fp = fopen("statpot_acc.dat","w");
	    for (i=0; i<All.num_statpot_elems; i++)
		fprintf(fp,"%le %le\n",statpot_r[i],statpot_a[i]);
	    fclose(fp);
	}
    }
}



void static_potential(){
    int i;
    double r, Ftot, Fx, Fy, Fz, err, rs=1.0;
    if (ThisTask ==0) printf("Applying static potential to gas particles.\n");

    for(i = 0; i < N_gas; i++){ 
	r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
		 P[i].Pos[1] * P[i].Pos[1] +
		 P[i].Pos[2] * P[i].Pos[2]);
    
	/* complain if we're outside the interpolation table. */
	if (r > 20. * statpot_r[All.num_statpot_elems-1]){
	    singlPrintf("Particle outside expected volume, removing.\n");
	    P[i].Type = -1;
	}

	if (r == 0.){
	    Fx = Fy = Fz = 0.0;
	}else{
	    /* mode=2, return acceleration */
	    //Ftot = interpolate_statpot(r, 2);
	    Ftot = 4. * 3.14159 * rs*rs*rs * All.DMrhonorm * All.G / (r*r) * 
		(r/(rs+r) - log((r+rs)/rs));
	    Fx = Ftot * P[i].Pos[0] / r;
	    Fy = Ftot * P[i].Pos[1] / r;
	    Fz = Ftot * P[i].Pos[2] / r;
	}

	if(P[i].Ti_endstep == All.Ti_Current){ 
	    P[i].GravAccel[0] += Fx; 
	    P[i].GravAccel[1] += Fy; 
	    P[i].GravAccel[2] += Fz; 
	} 
    }
    int acc_counter=0;
    int glob_acc_counter=0;
    for (i=0; i<NumPart; i++)
        if (P[i].Type < 0)
            acc_counter++;
    int *temp_int = malloc(NTask * sizeof(int));
    MPI_Allgather(&acc_counter, 1, MPI_INT, temp_int, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
        glob_acc_counter += temp_int[i];
    free(temp_int);

    if (glob_acc_counter > 0){
        singlPrintf("Expect to remove %d particles beyond statpot limits.\n",glob_acc_counter);
        int nacc = accrete_tagged_particles();
        singlPrintf("Removed %d particles beyond statpot limits.\n",nacc);
    }else
        singlPrintf("All particles within statpot limits.\n");

    
}


    
double interpolate_statpot(double r, int mode){
    int j, fixind;
    double nu;
    double thismass, thispot, thisacc;
    double returnme;

    /* This routine has been tested, works perfectly as long as the point to
       be interpolated lies within the table.  */

    /* get interpolation index of dm_r closest to be less than r */
    for (j=0; j<All.num_statpot_elems; j++)
	if (statpot_r[j] < r) fixind = j;

    /* now get the interpolation fraction nu */
    nu = (r - statpot_r[fixind]) / (statpot_r[fixind+1] - statpot_r[fixind]);
    
    thismass = statpot_mass[fixind] * (1.-nu) +
	statpot_mass[fixind+1] * nu;

    thispot = statpot_pot[fixind] * (1.-nu) +
        statpot_pot[fixind+1] * nu;

    thisacc = statpot_a[fixind] * (1.-nu) +
        statpot_a[fixind+1] * nu;

    if (mode == 0) returnme = thismass;
    if (mode == 1) returnme = thispot;
    if (mode == 2) returnme = thisacc;
    
    return returnme;
}
