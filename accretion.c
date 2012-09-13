#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include <unistd.h>

#include "allvars.h"
#include "proto.h"

void BH_accrete(){
    int i, j, numacc=0, Pcounter=0, SphPcounter=0;
    double r;
    struct particle_data *holdP;
    struct sph_particle_data *holdSphP;

    /* For now, particles which are accreted will be added to the list of 
       particle type 5, that is boundary particles. */
    
    for (i=0; i<NumPart; i++){
	r = sqrt(P[i].Pos[0]*P[i].Pos[0] 
		 + P[i].Pos[1]*P[i].Pos[1] 
		 + P[i].Pos[2]*P[i].Pos[2]);

	/* if gas particle is found inside r_accretion, switch P.Type to 5,
	   and set SphP.Hsml to -1. */

	if (r < All.r_accretion && P[i].Type == 0){
	    P[i].Type = 5;
	    SphP[i].Hsml = -1.;
	    numacc++;
	}
    }

    if (numacc > 0){
	printf("Task %d: accreted %d particles.\n",ThisTask,numacc);

	/* Allocate and populate some temporary holding lists */
	holdP = malloc( NumPart * sizeof(struct particle_data));
	holdSphP = malloc( N_gas * sizeof(struct sph_particle_data));

	for (i=0; i<NumPart; i++)
	    holdP[i] = P[i];
	
	for (i=0; i<N_gas; i++)
	    holdSphP[i] = SphP[i];

	/* Free the gas list and reallocate it to the new size. */
	free(SphP);
	SphP = malloc( (N_gas - numacc) * sizeof(struct sph_particle_data));

	/* Copy the gas particles first. */
	for (i=0; i<NumPart; i++){
	    if (holdP[i].Type == 0){
		P[Pcounter++] = holdP[i];
		SphP[SphPcounter++] = holdSphP[i];
	    }
	}
	
	/* Copy the remaining particle types in order. */
	for (j=1; j<6; j++)
	    for (i=0; i<NumPart; i++)
		if (holdP[i].Type == j)
		    P[Pcounter++] = holdP[i];
	

	/* does SphPcounter equal N_gas - numacc? */
	if (SphPcounter != N_gas-numacc){
	    printf("Wrong number of elements in SphP!!\n");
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

    N_gas -= numacc;
    All.TotN_gas -= numacc;

    /* Force an update of the tree */
    All.NumForcesSinceLastDomainDecomp = 1 + 
	All.TreeDomainUpdateFrequency * All.TotNumPart;
    
    for (i=0; i<N_gas; i++)
	if (SphP[i].Entropy == 0)
	    printf("Blank SphP[%d]\n",i);
    
    /* Set the velocities and accelerations of accreted particles to zero */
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

    printf("");
}




