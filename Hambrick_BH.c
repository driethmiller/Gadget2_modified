#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include <sys/time.h>
#include "allvars.h"
#include "proto.h"

/* These algorithms come from Hambrick et al. 2011 (ApJ 2011 738:16). */

void create_BH(){
    FILE *fp1;

    if (ThisTask == 0){
	printf("Creating seed black hole & acc disk at [0,0,0].\n");

	/* Set the BH particle's properties.  We've already allocated P and SphP
	   beyond what we need. Numbering starts at zero, so P[Numpart] is the
	   next blank slot. */

	All.BH_index = All.TotNumPart;

	P[NumPart].Pos[0] = 0.0;
	P[NumPart].Pos[1] = 0.0;
	P[NumPart].Pos[2] = 0.0;
	P[NumPart].Vel[0] = 0.0;
	P[NumPart].Vel[1] = 0.0;
	P[NumPart].Vel[2] = 0.0;
	P[NumPart].Mass = All.MBH0 * 2.e33 / All.UnitMass_in_g;
        P[NumPart].Type = 4;
	P[NumPart].ID = All.TotNumPart;

	NumPart++;
	All.TotNumPart++;

	if ((fp1 = fopen("BH_evolve.dat","r"))){
            printf("  Erasing BH_evolve.dat.\n");
            system("rm BH_evolve.dat");
            fclose(fp1);
        }
    }
    /* Force an update of the tree */
    All.NumForcesSinceLastDomainDecomp = 1 +
        All.TreeDomainUpdateFrequency * All.TotNumPart;

    MPI_Bcast(&All, sizeof(struct global_data_all_processes), MPI_BYTE, 0, MPI_COMM_WORLD);
}

void evolve_BH(){
    int i, j, BHi=0, BHproc, BHfound=0;
    double currentMBH, maxr=0;
    double vBH=0.0, alphaB, MBHdot, Mdot_Edd;
    double kB, mp, sigT, eps_r, eps_f;
    double PI=3.14159;
    FILE *fp;
    double dt_entr, aphys;
    int tend, tstart, ti_step, nacc;
    int *temp_int;
    double *temp_double, AA;
    struct timeval tv;

    kB = BOLTZMANN / All.UnitEnergy_in_cgs;
    mp = PROTONMASS / All.UnitMass_in_g;
    alphaB = 30; //Resolution dependent!!
    sigT = 0.66524e-24 / (All.UnitLength_in_cm * All.UnitLength_in_cm);
    eps_r = 0.01;
    eps_f = 0.05;
    double Clight = C / All.UnitVelocity_in_cm_per_s;

    /* Find which particle is the black hole */
    for (i=0; i<NumPart; i++){
	if (P[i].ID == All.BH_index){
	    BHi = i;
	    BHfound = 1;
	    currentMBH = P[BHi].Mass;

	    if(P[BHi].Ti_endstep == All.Ti_Current)
		ti_step = get_timestep(BHi, &aphys, 0);
	    tstart = (P[BHi].Ti_begstep + P[BHi].Ti_endstep) / 2;     /* midpoint of old step */
	    tend = P[BHi].Ti_endstep + ti_step / 2; /* midpoint of new step */
	    dt_entr = (tend - tstart) * All.Timebase_interval;

	}
    }

    /* On which proc is the BH located? */
    temp_int = malloc(NTask * sizeof(int));
    MPI_Allgather(&BHfound, 1, MPI_INT, temp_int, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	if (temp_int[i] == 1)
	    BHproc = i;
    free(temp_int);

    /* Let everyone know the current BH mass and timestep. */
    MPI_Bcast(&currentMBH, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&dt_entr, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);

    singlPrintf("Gas particles remaining: %d\n",All.TotN_gas);
    singlPrintf("Found black hole on Task %d, evolving mass.\n",BHproc);


    /* Now we need to compute the weighted gas density at the BH location.
       Find the nearest ngb gas neighbors to BH, and evaluate weighted kernel
       density. */

    double sum_wj = 0.;
    double sum_wj_total = 0.;
    double wj;
    double r;
    double h;
    double rhoBH=0.0;
    double rhoBH_total=0.0;
    double cs=0.0;
    double cs_total=0.0;
    int N;
    int N_total;
    for (i=0; i<N_gas; i++){

	r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
		 P[i].Pos[1] * P[i].Pos[1] +
		 P[i].Pos[2] * P[i].Pos[2]);
	
	h = SphP[i].Hsml;
	
	if ( (0 <= r/h) && (r/h <= 0.5) ){
	    wj = 1. - 6.*pow(r/h,2) + 6.*pow(r/h,3);
	}else if ( (0.5 < r/h) && (r/h <= 1.) ){
	    wj = 2.*pow( (1.-r/h),3);
	}else
	    wj = 0.;
	wj *= 8./(PI*h*h*h);

	if (wj > 0) N++;
	sum_wj += wj;
	//rhoBH += P[i].Mass * wj;  //I don't think this is correct.
	if (r > maxr) maxr = r;
    }

    double max_r_total=0;
    /* Report the particle at maximum radius. */
    temp_double = malloc(NTask * sizeof(double));
    MPI_Allgather(&maxr,1,MPI_DOUBLE,temp_double,1,MPI_DOUBLE,MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	if (temp_double[i] > max_r_total)
	    max_r_total = temp_double[i];
    free(temp_double);
    maxr = max_r_total;
    singlPrintf("Maximum r = %le\n",maxr);
    if (maxr > 1500.) killwithsegfault();

    /* Get the sum of the kernels, for normalization later. */
    temp_double = malloc(NTask * sizeof(double));
    MPI_Allgather(&sum_wj,1,MPI_DOUBLE,temp_double,1,MPI_DOUBLE,MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	sum_wj_total += temp_double[i];
    free(temp_double);

    /* Get the number of nonzero kernels, also for normalization later. */
    temp_int = malloc(NTask * sizeof(int));
    MPI_Allgather(&N,1,MPI_INT,temp_int,1,MPI_INT,MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
        N_total += temp_int[i];
    free(temp_int);

    if (sum_wj_total > 0){
	
	AA = N_total / sum_wj_total;
	
	/* Now that we can normalize, we need to do this again to get the sound speed. */
	for (i=0; i<N_gas; i++){
	    
	    r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
		     P[i].Pos[1] * P[i].Pos[1] +
		     P[i].Pos[2] * P[i].Pos[2]);
	    h = SphP[i].Hsml;
	    
	    if ( (0 <= r/h) && (r/h <= 0.5) ){
		wj = 1. - 6.*pow(r/h,2) + 6.*pow(r/h,3);
	    }else if ( (0.5 < r/h) && (r/h <= 1.) ){
		wj = 2.*pow( (1.-r/h),3);
	    }else
		wj = 0.;
	    wj *= 8./(PI*h*h*h);
	    cs += sqrt(GAMMA*SphP[i].Pressure/SphP[i].Density) * wj/sum_wj_total;
	    rhoBH += P[i].Mass * wj;
	}
	
	/* Get sound speed. */
	temp_double = malloc(NTask * sizeof(double));
	MPI_Allgather(&cs,1,MPI_DOUBLE,temp_double,1,MPI_DOUBLE,MPI_COMM_WORLD);
	for (i=0; i<NTask; i++)
	    cs_total += temp_double[i];
	free(temp_double);
	
	/* Get the kernel-weighted density at BH location. */
	temp_double = malloc(NTask * sizeof(double));
	MPI_Allgather(&rhoBH,1,MPI_DOUBLE,temp_double,1,MPI_DOUBLE,MPI_COMM_WORLD);
	for (i=0; i<NTask; i++)
	    rhoBH_total += temp_double[i];
	free(temp_double);
	
	/* Redefine the density and sound speed as their totaled counterparts. */
	cs = cs_total;
	rhoBH = rhoBH_total;
	sum_wj = sum_wj_total;
	N = N_total;
	
	singlPrintf(" rhoBH = %le,  cs = %le\n",rhoBH,cs);
	MPI_Barrier(MPI_COMM_WORLD);
	
	
	/* Calculate the black hole growth rate and the Eddington limit. */
	MBHdot = 4. * PI * alphaB * All.G*All.G * currentMBH*currentMBH * rhoBH /
	    pow(vBH*vBH + cs*cs,3./2.);
	
	Mdot_Edd = 4. * PI * All.G * mp * currentMBH / (eps_r * Clight * sigT);
	
    }else{
	MBHdot = 0.0;
	singlPrintf("All black hole neighbors have been evacuated!\n");
    }
    
    if (MBHdot > Mdot_Edd)
	MBHdot = Mdot_Edd;
    
    /* Update black hole mass. */
    if (ThisTask == BHproc)
	P[BHi].Mass += MBHdot * All.TimeStep;
    //P[BHi].Mass += MBHdot * dt_entr;


    /* Do this same type of loop again to calcuated accretion probability. */
    gettimeofday(&tv, NULL);
    time_t curtime = tv.tv_sec + tv.tv_sec * tv.tv_usec;
    srand(curtime + ThisTask);
    double prob;
    double random1;
    for (i=0; i<N_gas; i++){

	r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
                 P[i].Pos[1] * P[i].Pos[1] +
                 P[i].Pos[2] * P[i].Pos[2]);
        h = SphP[i].Hsml;

        if ( (0 <= r/h) && (r/h <= 0.5) ){
            wj = 1. - 6.*pow(r/h,2) + 6.*pow(r/h,3);
        }else if ( (0.5 < r/h) && (r/h <= 1.) ){
            wj = 2.*pow( (1.-r/h),3);
        }else
            wj = 0.;
	wj *= 8./(PI*h*h*h);
	prob = wj * MBHdot * All.TimeStep / rhoBH;
	random1 = (double)rand()/RAND_MAX * 1.0;
	if (prob > random1 || r < 1.e-7)
	    P[i].Type = -1;
    }
    

    if (ThisTask == 0){
	fp = fopen("BH_evolve.dat","a");
	fprintf(fp,"%.15le %.15le %.15le %.15le %.15le %.15le %.15le %d\n",
		All.Time,
		currentMBH,
		rhoBH,
		cs,
		MBHdot,
		Mdot_Edd,
		All.TimeStep,
		N_total);

	fclose(fp);
    }

    int thermcounter=0;
    int tot_thermcounter=0;
    if (All.do_thermal_feed == 1 && sum_wj_total > 0.){
	double Sdot;
	double Edot;
	double Udot;
	double Edot_tot = eps_f * eps_r * MBHdot * Clight*Clight;

	for (i=0; i<N_gas; i++)
	    SphP[i].BH_ngb_status = 0;

	for (i=0; i<N_gas; i++){
	    r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
                 P[i].Pos[1] * P[i].Pos[1] +
		     P[i].Pos[2] * P[i].Pos[2]);
	    h = SphP[i].Hsml;

	    if ( (0 <= r/h) && (r/h <= 0.5) ){
		wj = 1. - 6.*pow(r/h,2) + 6.*pow(r/h,3);
	    }else if ( (0.5 < r/h) && (r/h <= 1.) ){
		wj = 2.*pow( (1.-r/h),3);
	    }else
		wj = 0.;
	    wj *= 8./(PI*h*h*h);
	    if (wj > 0){
		SphP[i].BH_ngb_status = 1;
		
		Edot = Edot_tot/N * AA * wj;
		Udot = Edot / P[i].Mass;
		Sdot = GAMMA_MINUS1 * Udot * pow(SphP[i].Density,-GAMMA_MINUS1);
		if ( (Edot != Edot) || (Udot != Udot) || (Sdot != Sdot) ||
		     (Edot < 0 ) || (Udot < 0) || (Sdot < 0 ) ){
		    printf("Error: SphP[%d].ID = %u\n",j,P[j].ID);
		    printf("  Edot = %le, Udot = %le, Sdot = %le\n",
			   Edot,Udot,Sdot);
		    dump_on_error(j,0,0); // dump the SPH particle
		    killwithsegfault();
		}
		SphP[i].Entropy += Sdot*All.TimeStep;
		SphP[i].BH_ngb_status = 1;
		thermcounter++;
	    }
	    
	}
	temp_int = malloc(NTask * sizeof(int));
	MPI_Allgather(&thermcounter,1,MPI_INT,temp_int,1,MPI_INT,MPI_COMM_WORLD);
	for (i=0; i<NTask; i++)
	    tot_thermcounter += temp_int[i];
	free(temp_int);
	singlPrintf("Applied thermal feedback to %d particles.\n",tot_thermcounter);
    }

    /* Count the number of particles we expect to accrete onto BH. */
    int acc_counter=0;
    int glob_acc_counter=0;
    for (i=0; i<NumPart; i++)
	if (P[i].Type < 0)
	    acc_counter++;
    temp_int = malloc(NTask * sizeof(int));
    MPI_Allgather(&acc_counter, 1, MPI_INT, temp_int, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	glob_acc_counter += temp_int[i];
    free(temp_int);

    if (glob_acc_counter > 0){
	singlPrintf("Expect to accrete %d particles to BH.\n",glob_acc_counter);
	nacc = accrete_tagged_particles();
	singlPrintf("Accreted %d gas particles to BH.\n",nacc);
    }else
	singlPrintf("No particles to accrete to BH in this timestep.\n");
}


void find_restarted_BH(){
    /* If we're restarting from a snapshot, we'll need to identify the BH particle,
       since All.BH_index won't be available. */

    int i, BHproc=0, *temp;
    
    for (i=0; i<NumPart; i++)
	if (P[i].Type == 4){
	    All.BH_index = P[i].ID;
	    BHproc = ThisTask;
            printf("\nFound BH at [%le,%le,%le].\n",
                   P[i].Pos[0],P[i].Pos[1],P[i].Pos[2]);
            printf("BH has ID %u, mass %le.\n",P[i].ID,P[i].Mass);
            printf("Using this as black hole.\n");
        }

    temp = malloc(NTask * sizeof(int));
    MPI_Allgather(&BHproc, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	if (temp[i] > 0)
	    BHproc = temp[i];
    free(temp);
    
    MPI_Bcast(&All.BH_index, 1, MPI_INT, BHproc, MPI_COMM_WORLD);
}

void center_BH(){
    int i, BHi=0;
    double rBH;

    /* Find which particle is the black hole and recenter it if necessary.*/
    for (i=0; i<NumPart; i++)
        if (P[i].ID == All.BH_index){
            BHi = i;
	    rBH = sqrt(P[BHi].Pos[0]*P[BHi].Pos[0]
		       + P[BHi].Pos[1]*P[BHi].Pos[1]
		       + P[BHi].Pos[2]*P[BHi].Pos[2]);
	    
	    if (rBH > 0.00001){
		printf("Recentering BH on Task %d:\n P[%d].ID == %ld, Mass = %le.\n",
		       ThisTask,i,All.BH_index,P[i].Mass);
		/* Center and freeze BH. */
		P[BHi].Pos[0] = 0.0;
		P[BHi].Pos[1] = 0.0;
		P[BHi].Pos[2] = 0.0;
	    }else
		printf("BH on Task %d:\n P[%d].ID == %ld, Mass = %le.\n",
                       ThisTask,i,All.BH_index,P[i].Mass);
		printf(" BH recentering unnecessary.\n");
	}
}


int accrete_tagged_particles(){
    int i, j, n_accreted=0;
    struct particle_data *holdP;
    struct sph_particle_data *holdSphP;
    int Pcounter=0, SphPcounter=0;

    /* Now let's delete particles whose Type is not 0-5.*/
    
    /* Allocate some temporary holding lists */
    holdP = malloc( All.MaxPart * sizeof(struct particle_data));
    holdSphP = malloc( All.MaxPartSph * sizeof(struct sph_particle_data));
    
    /* Copy the gas particles first. */
    for (i=0; i<NumPart; i++){
	if (P[i].Type == 0){
	    holdP[Pcounter++] = P[i];
	    holdSphP[SphPcounter++] = SphP[i];
	}
	if (P[i].Type < 0)
	    n_accreted++;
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
    
    free(holdSphP);
    free(holdP);
    
    N_gas -= n_accreted;
    NumPart -= n_accreted;
    
    int *temp2 = malloc(NTask * sizeof(int));
    All.TotNumPart = 0;
    All.TotN_gas = 0;
    
    MPI_Allgather(&NumPart, 1, MPI_INT, temp2, 1, MPI_INT, MPI_COMM_WORLD);
    for(i = 0; i< NTask; i++) {
	All.TotNumPart += temp2[i];
    }
    
    for(i=0; i<NTask; i++) temp2[i] = 0;
    MPI_Allgather(&N_gas, 1, MPI_INT, temp2, 1, MPI_INT, MPI_COMM_WORLD);
    for(i = 0; i< NTask; i++) {
	All.TotN_gas += temp2[i];
    }
    
    int n_accreted_glob=0;
    for(i=0; i<NTask; i++) temp2[i] = 0;
    MPI_Allgather(&n_accreted, 1, MPI_INT, temp2, 1, MPI_INT, MPI_COMM_WORLD);
    for(i = 0; i< NTask; i++) {
        n_accreted_glob += temp2[i];
    }
    free(temp2);

    /* Force an update of the tree */
    All.NumForcesSinceLastDomainDecomp = 1 +
	All.TreeDomainUpdateFrequency * All.TotNumPart;
    
    return n_accreted_glob;

}


