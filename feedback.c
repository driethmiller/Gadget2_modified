#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void BH_feedback(int Nacc){
    singlPrintf("Applying feedback to particles.\n");
    
    double epsilon = All.feedback_efficiency;
    double rfeed = All.r_feedback;  /* particles inside this radius will be affected by feedback */
    int Nfeed = 0;                  /* number of particles interior to rfeed on LOCAL processor */
    int Nfeed_total = 0;            /* sum of Nfeed across ALL processors */
    double r, mpart=0.;
    int i;
    
    double c_light = C / (All.UnitLength_in_cm / All.UnitTime_in_s);

    for (i=0; i<NumPart; i++){
        r = sqrt(P[i].Pos[0]*P[i].Pos[0]
                 + P[i].Pos[1]*P[i].Pos[1]
                 + P[i].Pos[2]*P[i].Pos[2]);

	if (r < rfeed && P[i].Type == 0){ 
	    Nfeed++;
	    mpart += P[i].Mass;
	}
    }

    mpart /= (double)Nfeed;  /* Mass should be identical for all gas particles, but take
			average anyway. */

    int *temp = malloc(NTask * sizeof(int));
    MPI_Allgather(&Nfeed, 1, MPI_INT, temp, 1, MPI_INT, MPI_COMM_WORLD);
    for (i=0; i<NTask; i++)
	Nfeed_total += temp[i];
    free(temp);

    double Etot = Nacc * mpart * c_light*c_light * epsilon;

    double f_kinetic = 0.0;
    double f_thermal = 1.0 - f_kinetic;

    double A = 105. * Nfeed / (64. * 3.14159) * pow(rfeed,-7./2.);

    double E_part;
    double vr;
    for (i=0; i<NumPart; i++){
        r = sqrt(P[i].Pos[0]*P[i].Pos[0]
                 + P[i].Pos[1]*P[i].Pos[1]
                 + P[i].Pos[2]*P[i].Pos[2]);

        if (r < rfeed && P[i].Type == 0){
	    /* Nfeed divides out!!! */
	    E_part = Etot / Nfeed * A * sqrt(rfeed-r);
	    double E_kin = E_part * f_kinetic;
	    double E_therm = E_part * f_thermal;
	    if (All.Time <= 5.0){
		FILE *fp = fopen("E_of_r.dat","a");
		fprintf(fp,"%le %le %d %le\n",r,E_kin,Nacc,Etot);
		fclose(fp);
	    }
	    /* Kinetic feedback */
	    vr = sqrt(2.0*E_kin/mpart);
	    P[i].Vel[0] += vr * P[i].Pos[0] / r;
	    P[i].Vel[1] += vr * P[i].Pos[1] / r;
	    P[i].Vel[2] += vr * P[i].Pos[2] / r;

	    /* Thermal feedback */
	    double UmassDot = E_therm / P[i].Mass;
	    double EntDot = GAMMA_MINUS1 * UmassDot / pow(SphP[i].Density,GAMMA_MINUS1);
	    SphP[i].DtEntropy += EntDot;
	}
    }
}


double weight_feedback(double x){
    double rfeed = All.r_feedback;
    return exp( -( x/(x-rfeed) * x/(x-rfeed)) );
}
