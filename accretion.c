#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include <unistd.h>

#include "allvars.h"
#include "proto.h"

void BH_accrete(){
    int i, j, numacc=0, Pcounter=0, SphPcounter=0, *temp, delete_particles;
    double r;
    struct particle_data *holdP;
    struct sph_particle_data *holdSphP;

    delete_particles = All.do_accretion; /* 0: this routine isn't even called
					    1: let's delete particles entirely
					    2: convert to Type 5 and keep.
					    (read from parameter file) */

    /* Simulate gas accretion by a central black hole.  Gas particles found
       interior to some radius r_accretion (defined in parameter file) will be
       accreted.  For now, particles which are accreted will either be added 
       to the list of boundary particles (type 5), or deleted entirely.  Eventually,
       I should probably worry about mass and angular momentum conservation,
       will add this functionality later.

       This routine should be called immediately before domain_Decomposition()
       in run.c  */
    
    for (i=0; i<NumPart; i++){
	r = sqrt(P[i].Pos[0]*P[i].Pos[0] 
		 + P[i].Pos[1]*P[i].Pos[1] 
		 + P[i].Pos[2]*P[i].Pos[2]);

	/* If gas particle is found inside r_accretion, switch P.Type to 5 or
	   -1, and set SphP.Hsml to -1. (This allows a check later.) */

	if (r < All.r_accretion && P[i].Type == 0){
	    P[i].Type = 5;
	    if (delete_particles == 1) P[i].Type=-1;
	    SphP[i].Hsml = -1.;
	    numacc++;
	}
    }

    if (numacc > 0){
	printf("Task %d: accreted %d particles.\n",ThisTask,numacc);

	/* Allocate some temporary holding lists */
	holdP = malloc( All.MaxPart * sizeof(struct particle_data));
	holdSphP = malloc( All.MaxPartSph * sizeof(struct sph_particle_data));

	/* Copy the gas particles first. */
	for (i=0; i<NumPart; i++){
	    if (P[i].Type == 0){
		holdP[Pcounter++] = P[i];
		holdSphP[SphPcounter++] = SphP[i];
	    }
	}
	
	/* Copy the remaining particle types in order. (Particles of type -1
	   will never be copied.) */
	for (j=1; j<6; j++)
	    for (i=0; i<NumPart; i++)
		if (P[i].Type == j)
		    holdP[Pcounter++] = P[i];
	
	free(P);
	/* Allocate P to size All.MaxPart, not NumPart! Don't know why this works,
	   but it does. */
	P = malloc( All.MaxPart * sizeof(struct particle_data));
	for (i=0; i<NumPart; i++) P[i] = holdP[i];

	free(SphP);
	/* Allocate SphP to size All.MaxPartSph, not N_gas! */
	SphP = malloc( All.MaxPartSph * sizeof(struct sph_particle_data));
	for (i=0; i<N_gas; i++) SphP[i] = holdSphP[i];

	/* is SphPcounter correct? */
	if (SphPcounter != N_gas-numacc){
	    printf("Wrong number of elements in SphP!!\n");
	    killwithsegfault();
	}

	/* is Pcounter correct? */
	int Pnum = NumPart;
	if (delete_particles == 1) Pnum -= numacc;
	if (Pcounter != Pnum){
	    printf("Wrong number of elements in P!!\n");
	    killwithsegfault();
	}

	/* make sure nobody has negative Hsml */
	for (i=0; i<N_gas-numacc; i++)
	    if (SphP[i].Hsml < 0){
		printf("Found negative Hsml!!\n");
		killwithsegfault();
	    }
	
	/* we don't need the temp holding lists anymore, free up the memory. */
	free(holdSphP);
	free(holdP);
    }

    N_gas -= numacc;   /* Update number of gas particles on local proc */

    if (delete_particles == 1)
	NumPart -= numacc;  /* Update number of particles on local proc */


    /* Synchronize total particle number across all processors. */
    temp = malloc(NTask * sizeof(int)); 
    All.TotNumPart = 0; 
    All.TotN_gas = 0; 

    MPI_Allgather(&NumPart, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD); 
    for(i = 0; i< NTask; i++) { 
	All.TotNumPart += temp[i]; 
    } 

    for(i=0; i<NTask; i++) temp[i] = 0; 
    MPI_Allgather(&N_gas, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD); 

    for(i = 0; i< NTask; i++) { 
	All.TotN_gas += temp[i]; 
    } 
    free(temp);

    /* Set the velocities and accelerations of Type 5 accreted particles to zero.
      If we're deleting particles, this will have no effect. */
    for (i=0; i<NumPart; i++)
	if (P[i].Type == 5){
	    P[i].Vel[0] = 0;
	    P[i].Vel[1] = 0;
	    P[i].Vel[2] = 0;
	    P[i].GravAccel[0] = 0;
	    P[i].GravAccel[1] = 0;
	    P[i].GravAccel[2] = 0;
	    P[i].GravPM[0] = 0.;
	    P[i].GravPM[1] = 0.;
	    P[i].GravPM[2] = 0.;
	    P[i].Potential = 0;
	    P[i].OldAcc = 0;
	}

    /* Force an update of the tree */
    All.NumForcesSinceLastDomainDecomp = 1 +
        All.TreeDomainUpdateFrequency * All.TotNumPart;

    if (All.do_feedback == 1){

	/* Collect the total number of accreted particles. */
	int total_numacc = 0;
	temp = malloc(NTask * sizeof(int));
	MPI_Allgather(&numacc, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD);
	for(i=0; i<NTask; i++){
	    total_numacc += temp[i];
	}
	if (total_numacc > 0)
	    BH_feedback(total_numacc);
	free(temp);
    }

}




