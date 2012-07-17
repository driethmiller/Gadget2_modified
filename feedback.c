#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void apply_feedback(int i){
    double c_light, r, rj, percent_massloss, dmass, energy, energy_per_part, t_energy, k_energy;
    double affected_radius, dUmass, dvel, affect_factor;
    float frac_thermal, frac_kinetic, m0;
    int j, k, count_local, *countlist, count_total, pcount;
    //int method = 1;
    
    
    c_light = C / All.UnitVelocity_in_cm_per_s;
    r = sqrt(P[i].Pos[0]*P[i].Pos[0] + P[i].Pos[1]*P[i].Pos[1] + P[i].Pos[2]*P[i].Pos[2]);
    
    percent_massloss = 5.e-16;
    frac_thermal = 0.3;
    frac_kinetic = 1.0 - frac_thermal;
    affected_radius = 25.0;
    m0 = 1.638e-5;
    
    if (r <= 15.0 && P[i].Mass >= (0.001 * m0)){
	printf("Beginning feedback on task %d, particle %d.\n",
	       ThisTask,i);
	dmass = percent_massloss * P[i].Mass;
	P[i].Mass -= dmass;
	
	energy = dmass * c_light * c_light;
	
	/* On this processor, determine how many particles lie within affected_radius. */
	for(j=0, j!=i, count_local=0; j<N_gas; j++){
	    rj = sqrt(P[j].Pos[0]*P[j].Pos[0] + P[j].Pos[1]*P[j].Pos[1] + P[j].Pos[2]*P[j].Pos[2]);
	    if (rj <= affected_radius) 
		count_local++;
	}
	
	/* add all tasks' count_local into count_total */
	//countlist = malloc(NTask * sizeof(int) * NTask);
	//MPI_Allgather(&count_local, 1, MPI_INT, countlist, 1, MPI_INT, MPI_COMM_WORLD);
	//for (k=0, count_total=0; k<NTask; k++)
	//	count_total += countlist[k];
	//free(countlist);
	//printf("Task %d, particle %d, count_total = %d.\n",ThisTask,i,count_total);
	
	count_total = count_local * NTask;
	
	/* divide available energy by number of affected particles. */
	energy_per_part = energy / (float)count_total;
	
	/* apply desired faction of thermal vs kinetic energy transferred. */
	t_energy = frac_thermal * energy_per_part;
	k_energy = frac_kinetic * energy_per_part;
	
	for (j=0, pcount=0; j<N_gas; j++){
	    rj = sqrt( pow(P[j].Pos[0] - P[i].Pos[0],2.) + 
		       pow(P[j].Pos[1] - P[i].Pos[1],2.) + 
		       pow(P[j].Pos[2] - P[i].Pos[2],2.) );
	    
	    if (rj <= affected_radius && j != i){
		pcount++;
		affect_factor = 1.0;// - (rj / affected_radius);
		t_energy *= affect_factor;
		k_energy *= affect_factor;
		
		/* bump the temperature of affected particles. */
		dUmass = t_energy / P[j].Mass;
		SphP[j].Entropy += GAMMA_MINUS1 * dUmass / pow(SphP[j].Density, GAMMA_MINUS1);
		
		/* kick the velocity of affected particles radially away from center. */
		dvel = sqrt(2 * k_energy / P[j].Mass);
		P[j].Vel[0] += dvel * P[j].Pos[0] / rj;
		P[j].Vel[1] += dvel * P[j].Pos[1] / rj;
		P[j].Vel[2] += dvel * P[j].Pos[2] / rj;
	    }
	}
	printf("Task %d, particle %d bumped %d other particles.\n",ThisTask,i,pcount);
    }
}
