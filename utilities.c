#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <mpi.h>
#include "allvars.h"
#include "proto.h"
#include <stdarg.h>
#include <signal.h>
#include <unistd.h>
#include <math.h>
#include <time.h>

static int singl_auto_flush;

int singlAutoflush(int new){
    int ret = singl_auto_flush;
    singl_auto_flush = new;
    return ret;
}

int singlPrintf(const char *fmt, ...){
    va_list ap;
    int ret;

    if(ThisTask != 0 )
        return 0;
    va_start(ap, fmt);
    ret = vfprintf(stdout, fmt, ap);
    va_end(ap);
    if( singl_auto_flush )
        fflush(stdout);
    return ret;
}

void dump_on_error(int i, int title, int mode){
    FILE *fp;

    fp = fopen("error_dump.dat","a");

    if (title == 1)
	fprintf(fp,"Crashed at system time %lf, iteration %d.\n\n",
		All.Time,All.NumCurrentTiStep);

    fprintf(fp,"P[%d]:\n",i);
    fprintf(fp,"   Pos: { %le %le %le }\n",P[i].Pos[0],P[i].Pos[1],P[i].Pos[2]);
    fprintf(fp,"   Vel: { %le %le %le }\n",P[i].Vel[0],P[i].Vel[1],P[i].Vel[2]);
    fprintf(fp,"   GravAccel: { %le %le %le }\n",
	    P[i].GravAccel[0],P[i].GravAccel[1],P[i].GravAccel[2]);
#ifdef PMGRID
    fprintf(fp,"   GravPM: { %le %le %le }\n",P[i].GravPM[0],P[i].GravPM[1],P[i].GravPM[2]);
#endif
#ifdef FORCETEST
    fprintf(fp,"   GravAccelDirect: { %le %le %le }\n",
	    P[i].GravAccelDirect[0],P[i].GravAccelDirect[1],P[i].GravAccelDirect[2]);
#endif
    fprintf(fp,"   Potential: %le\n",P[i].Potential);
    fprintf(fp,"   ID: %u\n",P[i].ID);
    fprintf(fp,"   Type: %d\n",P[i].Type);
    fprintf(fp,"   Ti_endstep: %d\n",P[i].Ti_endstep);
    fprintf(fp,"   Ti_begstep: %d\n",P[i].Ti_begstep);
#ifdef FLEXSTEPS
    fprintf(fp,"   FlexStepGrp: %d\n",P[i].FlexStepGrp);
#endif
    fprintf(fp,"   GravCost: %f\n",P[i].GravCost);
#ifdef PSEUDOSYMMETRIC
    fprintf(fp,"   AphysOld: %f\n",P[i].AphysOld);
#endif
    
    fprintf(fp,"\n");
    
    if (P[i].Type == 0) {
	fprintf(fp,"SphP[%d]:\n",i);
	fprintf(fp,"   Entropy: %le\n",SphP[i].Entropy);
	fprintf(fp,"   Density: %le\n",SphP[i].Density);
	fprintf(fp,"   Hsml: %le\n",SphP[i].Hsml);
	fprintf(fp,"   Left: %le\n",SphP[i].Left);
	fprintf(fp,"   Right: %le\n",SphP[i].Right);
	fprintf(fp,"   NumNgb: %le\n",SphP[i].NumNgb);
	fprintf(fp,"   Pressure: %le\n",SphP[i].Pressure);
	fprintf(fp,"   DtEntropy: %le\n",SphP[i].DtEntropy);
	fprintf(fp,"   HydroAccel: { %le %le %le }\n",
		SphP[i].HydroAccel[0],SphP[i].HydroAccel[1],SphP[i].HydroAccel[2]);
	fprintf(fp,"   VelPred: { %le %le %le }\n",
		SphP[i].VelPred[0],SphP[i].VelPred[1],SphP[i].VelPred[2]);
	fprintf(fp,"   DivVel: %le\n",SphP[i].DivVel);
	fprintf(fp,"   CurlVel: %le\n",SphP[i].CurlVel);
	fprintf(fp,"   Rot: { %le %le %le }\n",
		SphP[i].Rot[0],SphP[i].Rot[1],SphP[i].Rot[2]);
	fprintf(fp,"   MaxSignalVel: %le\n",SphP[i].MaxSignalVel);
	fprintf(fp,"   BH_ngb_status: %d\n",SphP[i].BH_ngb_status);
    }
    
    fprintf(fp,"\n\n\n");
    fclose(fp);
    
}
