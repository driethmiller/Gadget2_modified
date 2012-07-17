#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void read_statpot_table(char *fname){
    FILE *fp;
    int i;

    fp = fopen(fname,"r");
    printf("Reading static potential table.\n");
    fscanf(fp,"%d",&All.num_statpot_elems);
    statpot = malloc(All.num_statpot_elems*sizeof(struct statpot_table));
    
    for (i=0; i<All.num_statpot_elems; i++)
	fscanf(fp,"%f %f %f",&statpot[i].dm_r, &statpot[i].dm_mass, &statpot[i].dm_pot);

    fclose(fp);
}



void static_potential(){
    int i;
    float r, dm_mass, dm_pot, Ftot, Fx, Fy, Fz;
    if (ThisTask ==0) printf("Applying static potential to gas particles.\n");

    for(i = 0; i < N_gas; i++){ 
	r = sqrt(P[i].Pos[0] * P[i].Pos[0] +
		 P[i].Pos[1] * P[i].Pos[1] +
		 P[i].Pos[2] * P[i].Pos[2]);
    
	dm_mass = interpolate_statpot(r,0);
	dm_pot = interpolate_statpot(r,1);

	/* these are really accelerations, because F would require another mass term */
	Ftot = - All.G * dm_mass / (r*r);
	Fx = Ftot * P[i].Pos[0] / r;
	Fy = Ftot * P[i].Pos[1] / r;
	Fz = Ftot * P[i].Pos[2] / r;

	if(P[i].Ti_endstep == All.Ti_Current){ 
	    P[i].GravAccel[0] += Fx; 
	    P[i].GravAccel[1] += Fy; 
	    P[i].GravAccel[2] += Fz; 
	} 
    }
}


    
float interpolate_statpot(float r, int mode){
    int j, fixind;
    float nu;
    float thismass, thispot;

    /* get interpolation index of dm_r closest to be less than r */
    for (j=0; j<All.num_statpot_elems; j++)
	if (statpot[j].dm_r < r) fixind = j;

    /* now get the interpolation fraction nu */
    nu = (r - statpot[fixind].dm_r) / (statpot[fixind+1].dm_r - statpot[fixind].dm_r);
    
    thismass = statpot[fixind].dm_mass * (1.-nu) +
	statpot[fixind+1].dm_mass * nu;

    thispot = statpot[fixind].dm_pot * (1.-nu) +
        statpot[fixind+1].dm_pot * nu;

    if (mode == 0) return thismass;
    if (mode == 1) return thispot;
}
