#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

/*! \file accel.c
 *  \brief driver routine to carry out force computation
 */


/*! This routine computes the accelerations for all active particles.
 *  First, the long-range PM force is computed if the TreePM algorithm is
 *  used and a "big" PM step is done.  Next, the gravitational tree forces
 *  are computed. This also constructs the tree, if needed.
 *
 *  If gas particles are present, the density-loop for active SPH particles
 *  is carried out. This includes an iteration on the correct number of
 *  neighbours.  Finally, the hydrodynamical forces are added.
 */
void compute_accelerations(int mode)
{
  double tstart, tend;

  if(ThisTask == 0)
    {
      printf("Start force computation...\n");
      fflush(stdout);
    }

#ifdef PMGRID
  if(All.PM_Ti_endstep == All.Ti_Current)
    {
      tstart = second();
      long_range_force();
      tend = second();
      All.CPU_PM += timediff(tstart, tend);
    }
#endif

  tstart = second();		/* measure the time for the full force computation */

  gravity_tree();		/* computes gravity accel. */

  if(All.TypeOfOpeningCriterion == 1 && All.Ti_Current == 0)
    gravity_tree();		/* For the first timestep, we redo it
				 * to allow usage of relative opening
				 * criterion for consistent accuracy.
				 */
  tend = second();
  All.CPU_Gravity += timediff(tstart, tend);

#ifdef FORCETEST
  gravity_forcetest();
#endif

  if (All.AdiabaticSqueeze > 0) {  
      /* If we've requested it in the parameter file, execute an adiabatic squeeze on the nbody 
	 particles via the method from Widrow 2008 (ApJ 2008, 679:1232).  Riethmiller 12/2/11 */
      squeeze();
  }

  if (All.do_static_potential == 1) static_potential();

  if(All.TotN_gas > 0)
    {
      if(ThisTask == 0)
	{
	  printf("Start density computation...\n");
	  fflush(stdout);
	}

      tstart = second();

      if (All.hold_particles_fixed){
	  alt_density();
      } else 
	  density();		/* computes density, and pressure */

      tend = second();
      All.CPU_Hydro += timediff(tstart, tend);

      tstart = second();
      force_update_hmax();      /* tell the tree nodes the new SPH smoothing length such that they are guaranteed to hold the correct max(Hsml) */
      tend = second();
      All.CPU_Predict += timediff(tstart, tend);


      if(ThisTask == 0)
	{
	  printf("Start hydro-force computation...\n");
	  fflush(stdout);
	}

      tstart = second();
      hydro_force();		/* adds hydrodynamical accelerations and computes viscous entropy injection  */
      tend = second();
      All.CPU_Hydro += timediff(tstart, tend);
    }


  /* Set the velocities and accelerations of accreted particles to zero */
  int i;
  if (All.do_accretion == 1){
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
  }
  double ax, ay, az, a, amax=0, a_ave=0;
  for (i=0; i<N_gas; i++){
      ax = SphP[i].HydroAccel[0] + P[i].GravAccel[0] + P[i].GravPM[0];
      ay = SphP[i].HydroAccel[1] + P[i].GravAccel[1] + P[i].GravPM[1];
      az = SphP[i].HydroAccel[2] + P[i].GravAccel[2] + P[i].GravPM[2];
      a = sqrt(ax*ax + ay*ay + az*az);
      if (a > amax) amax=a;
      a_ave += a / N_gas;
  }
  double *temp = malloc(NTask * sizeof(double));
  MPI_Allgather(&a_ave, 1, MPI_DOUBLE, temp, 1, MPI_DOUBLE, MPI_COMM_WORLD);
  double a_ave_tot = 0;
  for (i=0; i<NTask; i++)
      a_ave_tot += temp[i]/NTask;

  for (i=0; i<NTask; i++) temp[i]=0.0;

  MPI_Allgather(&amax, 1, MPI_DOUBLE, temp, 1, MPI_DOUBLE, MPI_COMM_WORLD);
  double amaxtot = temp[0];
  for (i=0; i<NTask; i++)
      if (temp[i] > amaxtot)
	  amaxtot = temp[i];

  free(temp);
	      

  if(ThisTask == 0)
    {
      printf("force computation done.\n");
      printf("Max acc: %le   Ave acc: %le\n",amaxtot,a_ave_tot);
      fflush(stdout);
    }
}



