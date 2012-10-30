#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

/* These algorithms come from Hambrick et al. 2011 (ApJ 2011 738:16). */

void create_BH(){
    FILE *fp1;

    if (ThisTask == 0){
	printf("Creating seed black hole at [0,0,0].\n");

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
	P[NumPart].Mass = 1.5e6 * 1.e33 / All.UnitMass_in_g;
        P[NumPart].Type = 0;
	P[NumPart].ID = All.TotNumPart;

	/*P[NumPart].GravAccel[0] = 0.0;
	P[NumPart].GravAccel[1] = 0.0;
	P[NumPart].GravAccel[2] = 0.0;
	P[NumPart].GravPM[0] = 0.0;
        P[NumPart].GravPM[1] = 0.0;
        P[NumPart].GravPM[2] = 0.0;
	P[NumPart].Potential = 0.0;
	P[NumPart].OldAcc = 0.0;
	*/
	double Clight = C / All.UnitVelocity_in_cm_per_s;
	//double R_Schwartzchild = 2.0 * All.G * P[NumPart].Mass / (Clight*Clight);
	double hbar = PLANCK / (All.UnitEnergy_in_cgs/All.UnitTime_in_s) / (2. * 3.14159);
	double kB = BOLTZMANN / All.UnitEnergy_in_cgs;

	/* Hawking radiation temperature */
	double T_BH = hbar * pow(Clight,3.) / 
	    (8 * 3.14159 * All.G * kB * P[NumPart].Mass);

	T_BH = 1.e7;

	//SphP[N_gas].Density = P[NumPart].Mass / (4. * 3.14159 * pow(R_Schwartzchild,3.0));
	//SphP[N_gas].Hsml = pow(SphP[N_gas].Density,-0.33333);

	double X = HYDROGEN_MASSFRAC;
        double Z = METAL_MASSFRAC;
        double amu = 1.661e-24;  /*atomic mass unit, in grams*/
        double mu = amu / (2.*X + 3./4.*(1.-X-Z) + Z/2.);  /* dimension of mass */
	mu /= All.UnitMass_in_g;

	/* Entropy still carries internal energy/mass at this stage. */
	SphP[N_gas].Entropy = kB * T_BH / (mu * GAMMA_MINUS1);

	NumPart++;
	N_gas++;
	All.TotNumPart++;
	All.TotN_gas++;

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
    int i, BHi=0, BHproc, BHfound=0;
    double currentMBH, incrementMBH, targetMBH, rhoBH, trans_mass;
    double vBH=0.0, cs,alphaB, MBHdot, Mdot_Edd;
    double kB, mp, sigT, eps_r, eps_T;
    double Umass,T,PI=3.14159;
    FILE *fp;
    double dt_entr, aphys;
    int tend, tstart, ti_step;
    int *temp;

    kB = BOLTZMANN / All.UnitEnergy_in_cgs;
    mp = PROTONMASS / All.UnitMass_in_g;
    alphaB = 100;
    sigT = 0.66524e-24 / (All.UnitLength_in_cm * All.UnitLength_in_cm);
    eps_r = 0.1;
    eps_T = 0.005;
    double Clight = C / All.UnitVelocity_in_cm_per_s;

    /* Find which SPH particle is the black hole */
    for (i=0; i<NumPart; i++)
	if (P[i].ID == All.BH_index){
	    BHi = i;
	    BHfound = 1;
	}
    
    /* On which proc is the BH located? */
    temp = malloc(NTask * sizeof(int));
    MPI_Allgather(&BHfound, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	if (temp[i] == 1)
	    BHproc = i;
    free(temp);

    singlPrintf("Found black hole on Task %d, evolving mass.\n",BHproc);

    /* If we're on the proc which contains BH, compute BH local properties. */
    if (ThisTask == BHproc){
	rhoBH = SphP[BHi].Density;
	currentMBH = P[BHi].Mass;
	Umass = SphP[BHi].Entropy / GAMMA_MINUS1 * pow(rhoBH, GAMMA_MINUS1);
	T = Umass * mp * GAMMA_MINUS1 / kB;
	cs = sqrt( GAMMA * kB / mp * T );

        if(P[BHi].Ti_endstep == All.Ti_Current)
            ti_step = get_timestep(BHi, &aphys, 0);
        tstart = (P[i].Ti_begstep + P[i].Ti_endstep) / 2;     /* midpoint of old step */
        tend = P[i].Ti_endstep + ti_step / 2; /* midpoint of new step */
        dt_entr = (tend - tstart) * All.Timebase_interval;
    }

    /* Broadcast BH local properties to all tasks. */
    MPI_Bcast(&rhoBH, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&currentMBH, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&cs, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&dt_entr, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&Umass, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Bcast(&T, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);

    /*printf("ThisTask: %d, rhoBH: %le, currentMBH: %le, cs: %le, dt_entr: %le\n",
      ThisTask,rhoBH,currentMBH,cs,dt_entr); */

    MBHdot = 4. * PI * alphaB * All.G*All.G * currentMBH*currentMBH * rhoBH /
	pow(vBH*vBH + cs*cs,3./2.);
    
    Mdot_Edd = 4. * PI * All.G * mp * currentMBH / (eps_r * Clight * sigT);
    
    if (MBHdot > Mdot_Edd)
	MBHdot = Mdot_Edd;
    
    targetMBH = MBHdot * dt_entr + currentMBH;
    incrementMBH = currentMBH;

    while (incrementMBH < targetMBH){
        trans_mass = accrete_nearest_particle(BHproc, MBHdot*dt_entr);
	for (i=0; i<NumPart; i++)
	    if (P[i].ID == All.BH_index){
		printf("MBH target: %le   MBH current: %le\n",targetMBH,P[i].Mass);
		incrementMBH = P[i].Mass;
	    }
	MPI_Bcast(&incrementMBH, 1, MPI_DOUBLE, BHproc, MPI_COMM_WORLD);
    }

    if (ThisTask == 0){
	fp = fopen("BH_evolve.dat","a");
	fprintf(fp,"%.15le %.15le %.15le %.15le %.15le %.15le %.15le %.15le %.15le\n",
		All.Time,
		currentMBH,
		rhoBH,
		Umass,
		T,
		cs,
		MBHdot,
		Mdot_Edd,
		dt_entr);
	fclose(fp);
    }

    int Ham_BH=1;
    if (Ham_BH == 1){
	for (i=0; i<NumPart; i++)
	    if (P[i].ID == All.BH_index){
		double Edot = eps_T * eps_r * MBHdot * Clight*Clight;
		double Udot = Edot / P[i].Mass;
		double Sdot = Udot * GAMMA_MINUS1 / pow(rhoBH,GAMMA_MINUS1);
		SphP[i].Entropy += Sdot*dt_entr;
	    }
    }

}


void find_restarted_BH(){
    /* If we're restarting from a snapshot, we'll need to identify the BH SPH particle,
       since All.BH_index won't be available. */

    int i, BHproc;
    double local_totmass=0, glob_totmass=0, r, innermost_r;
    double *dtemp;
    int *itemp;
    int innermost_ID;
    
    /* Get the average particle mass, to compare with BH mass. */
    for (i=0; i<NumPart; i++)
	local_totmass += P[i].Mass;
    dtemp = malloc(NTask * sizeof(double));
    MPI_Allgather(&local_totmass, 1, MPI_DOUBLE, dtemp, 1, MPI_DOUBLE, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	glob_totmass += dtemp[i];
    double ave_mass = glob_totmass / All.TotNumPart;
    free(dtemp);

    /* On all tasks, find the SPH particle closest to center (SHOULD BE BH PARTICLE). */
    double local_innermost_r = 100. * All.UnitLength_in_cm;
    int local_innermost_ID;
    for (i=0; i<NumPart; i++){
        r = sqrt(P[i].Pos[0]*P[i].Pos[0]
                 + P[i].Pos[1]*P[i].Pos[1]
                 + P[i].Pos[2]*P[i].Pos[2]);

        if ( (r < local_innermost_r)){
            local_innermost_r = r;
            local_innermost_ID = P[i].ID;
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);

    /* Now each processor has found the innermost gas particle, compare across procs. */

    dtemp = malloc(NTask * sizeof(double));
    itemp = malloc(NTask * sizeof(int));

    MPI_Allgather(&local_innermost_r, 1, MPI_DOUBLE, dtemp, 1, MPI_DOUBLE, MPI_COMM_WORLD);
    MPI_Allgather(&local_innermost_ID, 1, MPI_INT, itemp, 1, MPI_INT, MPI_COMM_WORLD);

    innermost_r = dtemp[0];
    for (i=0; i<NTask; i++){
        if (dtemp[i] <= innermost_r){
            innermost_r = dtemp[i];
            BHproc = i;
            innermost_ID = itemp[i];
        }
    }
    free(dtemp);
    free(itemp);

    int BHi;
    if (ThisTask == BHproc){
	for (i=0; i<NumPart; i++)
	    if (P[i].ID == innermost_ID){
		printf("\nFound black hole at [%le,%le,%le].\n",
		       P[i].Pos[0],P[i].Pos[1],P[i].Pos[2]);
		printf("BH has mass %le (%le times average Pmass).\n",
		       P[i].Mass,P[i].Mass/ave_mass);
		if (P[i].Mass/ave_mass > 5.0){
		    printf("Using this as black hole.\n");
		    All.BH_index = P[i].ID;
		    BHi = i;
		}else{
		    printf("BH Mass parameters inconclusive, using hard-coded ID.\n");
		    All.BH_index = 100000;
		}
		printf("Black hole PID: %ld\n",All.BH_index);
	    }
    }
    MPI_Bcast(&All.BH_index, 1, MPI_INT, BHproc, MPI_COMM_WORLD);

}

void center_BH(){
    int i, BHi=0;
    double rBH;

    /* Find which SPH particle is the black hole */
    for (i=0; i<NumPart; i++)
        if (P[i].ID == All.BH_index){
	    printf("Recentering BH on Task %d:\n P[%d].ID == %ld, Mass = %le.\n",
		   ThisTask,i,All.BH_index,P[i].Mass);
            BHi = i;
	}
    
    /* If we're on the proc which contains BH, then continue. */
    if (BHi != 0){
	rBH = sqrt(P[BHi].Pos[0]*P[BHi].Pos[0]
		   + P[BHi].Pos[1]*P[BHi].Pos[1]
		   + P[BHi].Pos[2]*P[BHi].Pos[2]);

	if (rBH > 0.00001){
	    /* Center and freeze BH. */
	    P[BHi].Pos[0] = 0.0;
	    P[BHi].Pos[1] = 0.0;
	    P[BHi].Pos[2] = 0.0;
	    
	    /*
	      P[BHi].Vel[0] = 0.0;
	      P[BHi].Vel[1] = 0.0;
	      P[BHi].Vel[2] = 0.0;
	      P[BHi].GravAccel[0] = 0.0;
	      P[BHi].GravAccel[1] = 0.0;
	      P[BHi].GravAccel[2] = 0.0;
	      P[BHi].GravPM[0] = 0.0;
	      P[BHi].GravPM[1] = 0.0;
	      P[BHi].GravPM[2] = 0.0;
	      P[BHi].Potential = 0.0;
	      P[BHi].OldAcc = 0.0;
	      SphP[BHi].HydroAccel[0] = 0.0;
	      SphP[BHi].HydroAccel[1] = 0.0;
	      SphP[BHi].HydroAccel[2] = 0.0;
	      SphP[BHi].VelPred[0] = 0.0;
	      SphP[BHi].VelPred[1] = 0.0;
	      SphP[BHi].VelPred[2] = 0.0;
	    */
	}else
	    printf("BH recentering unnecessary.\n");
    }
}


double accrete_nearest_particle(int BHproc, double growth_limit){
    int i, j, local_closest_ID, closest_ID, closest_Task;
    double local_closest_r, closest_r, r;
    double *temp1;
    int *temp2;
    double trans_mass;
    struct particle_data *holdP;
    struct sph_particle_data *holdSphP;
    int Pcounter=0, SphPcounter=0;

    /* Delete the nearest SPH gas particle from the simulation and add its
       mass to the black hole particle. */

    /* On all tasks, find the SPH particle closest to center (excluding the BH particle). */
    local_closest_r = 100. * All.UnitLength_in_cm;
    for (i=0; i<NumPart; i++){
        r = sqrt(P[i].Pos[0]*P[i].Pos[0]
                 + P[i].Pos[1]*P[i].Pos[1]
                 + P[i].Pos[2]*P[i].Pos[2]);
	
	if ( (r < local_closest_r) &&  (P[i].ID != All.BH_index) ){
	    local_closest_r = r;
	    local_closest_ID = P[i].ID;
	}
    }

    //printf("ThisTask = %d, closest_r = %le\n",ThisTask,local_closest_r);
    MPI_Barrier(MPI_COMM_WORLD);

    /* Now each processor has found the nearest gas particle, compare across procs. */

    temp1 = malloc(NTask * sizeof(double));
    temp2 = malloc(NTask * sizeof(int));

    MPI_Allgather(&local_closest_r, 1, MPI_DOUBLE, temp1, 1, MPI_DOUBLE, MPI_COMM_WORLD);
    MPI_Allgather(&local_closest_ID, 1, MPI_INT, temp2, 1, MPI_INT, MPI_COMM_WORLD);

    closest_r = temp1[0];
    for (i=0; i<NTask; i++){
	if (temp1[i] <= closest_r){
	    closest_r = temp1[i];
	    closest_Task = i;
	    closest_ID = temp2[i];
	}
    }
    free(temp1);
    free(temp2);

    /* Now we have THE closest partice distance (closest_r), its ID (closest_ID), and
       the proc that it lives on (closest_Task). */
    
    int accrete=0;
    singlPrintf("Gas particles remaining: %d\n",All.TotN_gas);
    for (i=0; i<NumPart; i++)
	if (P[i].ID == closest_ID){
	    trans_mass = P[i].Mass;

	    /* If the particle mass is greater than our BH growth limit, subtract the growth
	       limit from the particle.  Otherwise, accrete the entire particle. */

	    if (trans_mass > growth_limit){
	    	P[i].Mass -= growth_limit;
	    trans_mass = growth_limit;
	    printf("Particle mass is greater than BH growth_limit; reducing particle mass.\n");
	    }else{
		printf("Accreting gas particle into black hole.\n");
		accrete=1;
		P[i].Type = -1;
	    }
	    //printf("Check: Does ThisTask equal closest_Task? %d %d\n",ThisTask,closest_Task);
	}

    MPI_Bcast(&trans_mass, 1, MPI_DOUBLE, closest_Task, MPI_COMM_WORLD);
    MPI_Bcast(&accrete, 1, MPI_DOUBLE, closest_Task, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    
    /* Now everybody knows the value of trans_mass and accrete; add to BH particle. */
    for (i=0; i<NumPart; i++)
	if (P[i].ID == All.BH_index){
	    P[i].Mass += trans_mass;
	    //printf("Sanity check: added BH mass on ThisTask = %d, BHproc = %d\n",
	    //ThisTask,BHproc);
	}
    
    if (accrete == 1){
	/* Now let's delete particle which has been accreted.*/
	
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
	
	free(holdSphP);
	free(holdP);
	
	if (ThisTask == closest_Task){
	    N_gas--;
	    NumPart--;
	}
	
	temp2 = malloc(NTask * sizeof(int));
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
	free(temp2);
	
	/* Force an update of the tree */
	All.NumForcesSinceLastDomainDecomp = 1 +
	    All.TreeDomainUpdateFrequency * All.TotNumPart;
	
    }
    return trans_mass;
}
