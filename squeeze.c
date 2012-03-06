#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>
#include "allvars.h"
#include "proto.h"

/* Implement an adiabatic squeeze on the nbody particles in order to deform
   a spherical system into a triaxial configuration, according to Widrow 2008
   (ApJ 2008 679:1232), which in turn draws from Holley-Bockelmann 2001
   (ApJ 2001 549:862). */

void squeeze(){
    float beta1, beta1_max, beta2, beta2_max;
    float tG, tC, tD;
    float v, vx, vy, vz;
    int i, nobj;
    float fac;
    
    nobj = NumPart - N_gas;  /* Number of nbody particles on LOCAL processor. */
    
    /* Widrow's choice of parameters for NFW profile
       beta1_max = .24;  //Gyr^-1
       beta2_max = .08;  //Gyr^-1
       tG = 1.;          //Gyr
    */
    
    beta1_max = .0012;   /* dimensionless code units */
    beta2_max = 0.0004;  /* dimensionless code units */
    tG = 300.;           /* Drag ramps up for this length of time. */
    tC = 400.;           /* Drag held constant for this length of time. */
    tD = 300.;           /* Drag ramps back down for this length of time, 
			    after which drag is zero.  */
    
    if (All.Time < tG){
	if (ThisTask == 0)
	    printf("Executing adiabatic squeeze: Ramping up drag.\n");
	fac = All.Time/tG;
	beta1 = beta1_max * (3.*(fac)*(fac) - 2.*(fac)*(fac)*(fac));
	beta2 = beta2_max * (3.*(fac)*(fac) - 2.*(fac)*(fac)*(fac));
    } else if (All.Time >= tG && All.Time < tG+tC){
	if (ThisTask == 0)
	    printf("Executing adiabatic squeeze: Holding drag constant.\n");
	beta1 = beta1_max;
	beta2 = beta2_max;
    } else if (All.Time >= tG+tC && All.Time < tG+tC+tD){
	if (ThisTask == 0)
	    printf("Executing adiabatic squeeze: Ramping down drag.\n");
	fac = (tD+tC+tG - All.Time)/tD;
	beta1 = beta1_max * (3.*(fac)*(fac) - 2.*(fac)*(fac)*(fac));
	beta2 = beta2_max * (3.*(fac)*(fac) - 2.*(fac)*(fac)*(fac));
    } else if (All.Time >= tG+tC+tD){
	return;
    }
    
    for (i=0; i<nobj-1; i++){

	vx = P[i].Vel[0];
	vy = P[i].Vel[1];
	vz = P[i].Vel[2];
	v = sqrt(vx*vx + vy*vy + vz*vz);
	
	P[i].GravAccel[0] += ((beta1-beta2)*vy*vy + beta1*vz*vz) / (v*v) * vx;
	P[i].GravAccel[1] += ((beta2-beta1)*vx*vx + beta2*vz*vz) / (v*v) * vy;
	P[i].GravAccel[2] -= (beta1*vx*vx + beta2*vy*vy) / (v*v) * vz;
	
    }
    
}
