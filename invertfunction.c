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


/* Take y(x) tabulated on a grid of x values and return x(y) tabulated on a
   grid of y values. Uses a simple linear interpolation. This can also be used
   as a utility for interpolation alone.
*/
double *invertfunction(double *x_in, double *y_in, double *y_out, int num_in, int num_out, 
		       int verbose){
    int i, j, fixind, x_is_mono, y_is_mono;
    double nu, ymin=y_in[0];
    double percent, m, b;
    double *x_out = malloc(num_out * sizeof(double));


    /* ***** Check for monotonicity, sort into mono increasing. **************/

    x_is_mono = is_mono(x_in, num_in);
    y_is_mono = is_mono(y_in, num_in);

    if (y_is_mono == 3){
	singlPrintf("!!! y is non-monotonic. !!!\n");
	killwithsegfault();
    }else{   
	/* our interpolation algorithm depends on y_in being monotonic increasing.  By
	   reversing both x and y, we're still guaranteed a correct result.*/
	if (y_is_mono == 2){
	    reverse(y_in, num_in);
	    reverse(x_in, num_in);
	}
    }

    /* ***********************************************************************/

    /* j are the elements in x_out and y_out */
    for (j=0; j<num_out; j++){
	
	/* i are the elements in x_in and y_in */
	for (i=0; i<num_in; i++)
	    if (y_in[i] < ymin) ymin = y_in[i];
	
	fixind = -1;
	/* determine the index of y_in that is closest to but less than or equal to y_out[j] */
	for (i=0; i<num_in; i++)
	    if (y_in[i] <= y_out[j]) fixind = i;

	if (fixind == -1){
	    percent = (y_in[0] - y_out[j]) / (y_in[num_in-1] - y_in[0]) * 100;
	    if (verbose != 0)
		singlPrintf("Exceeded low end of table by %e percent. Extrapolating linearly.\n",percent);
	    m = (y_in[1] - y_in[0])/(x_in[1]-x_in[0]);
	    b = y_in[0] - m*x_in[0];
	    x_out[j] = (y_out[j]-b)/m;
	}else if (fixind == num_in-1){
	    percent = (y_out[j] - y_in[num_in-1]) / (y_in[num_in-1] - y_in[0]) * 100;
	    if (verbose != 0)
		singlPrintf("Exceeded high end of table by %e percent.  Extrapolating linearly.\n",percent);
	    m = (y_in[num_in-1] - y_in[num_in-2]) / (x_in[num_in-1] - x_in[num_in-2]);
	    b = y_in[num_in-1] - m* x_in[num_in-1];
	    x_out[j] = (y_out[j]-b)/m;
	}else{
	    nu = (y_out[j] - y_in[fixind]) / (y_in[fixind+1] - y_in[fixind]);
	    x_out[j] = x_in[fixind] * (1.-nu) + x_in[fixind+1]*nu;
	}
	//singlPrintf("x_out = %f\n",x_out[j]);
    }

    /* put the order back the way we found it. */
    if (y_is_mono == 2){
	reverse(y_in, num_in);
	reverse(x_in, num_in);
    }

    return x_out;
}




/* same algorithm as invertfunction, but returns a double instead of a double array. */
double invertfunction_single(double *xin, double *yin, double yout, int numin, int verbose){
    int x_is_mono, y_is_mono;
    int i, fixind;
    double nu, percent, b, m, xout;

    /* ***** Check for monotonicity, sort into mono increasing. **************/
    x_is_mono = is_mono(xin, numin);
    y_is_mono = is_mono(yin, numin);

    if (y_is_mono == 3){
        singlPrintf("!!! y is non-monotonic. !!!\n");
        killwithsegfault();
    }else{
        /* our interpolation algorithm depends on y_in being monotonic increasing.  By
           reversing both x and y, we're still guaranteed a correct result.*/
        if (y_is_mono == 2){
            reverse(yin, numin);
            reverse(xin, numin);
        }
    }
    /* ***********************************************************************/

    fixind = -1;
    for (i=0; i<numin; i++)
	if (yin[i] <= yout) fixind = i;

    if (fixind == -1){
	percent = (yin[0] - yout) / (yin[numin-1] - yin[0]) * 100;
	if (verbose != 0)
	    singlPrintf("Exceeded low end of table by %e percent. Extrapolating linearly.\n",percent);
	m = (yin[1] - yin[0])/(xin[1]-xin[0]);
	b = yin[0] - m*xin[0];
	xout = (yout-b)/m;
    }else if (fixind == numin-1){
	percent = (yout - yin[numin-1]) / (yin[numin-1] - yin[0]) * 100;
	if (verbose != 0)
	    singlPrintf("Exceeded high end of table by %e percent.  Extrapolating linearly.\n",percent);
	m = (yin[numin-1] - yin[numin-2]) / (xin[numin-1] - xin[numin-2]);
	b = yin[numin-1] - m* xin[numin-1];
	xout = (yout-b)/m;
    }else{
	nu = (yout - yin[fixind]) / (yin[fixind+1] - yin[fixind]);
	xout = xin[fixind] * (1.-nu) + xin[fixind+1]*nu;
    }

    /* put the order back the way we found it. */
    if (y_is_mono == 2){
        reverse(yin, numin);
        reverse(xin, numin);
    }

    return xout;
}


/* Check an array for monotonicity. */
int is_mono(double *array, int n){
    int i, result;
    char *output;
    int monoinc=1;
    int monodec=1;
    int verbose=0;

    for (i=0; i<n-2; i++){
	if (array[i+1] >= array[i]) monoinc=1;
	if (array[i+1] < array[i]){
	    monoinc=0;
	    break;
	}
    }

    for (i=0; i<n-2; i++){
	if (array[i+1] <= array[i]) monodec=1;
	if (array[i+1] > array[i]){
	    monodec=0;
	    break;
	}
    }

    if (monoinc == 1 && monodec == 1) result=0;  /* this shouldn't be possible. */
    if (monoinc == 1 && monodec == 0) result=1;  /* monotonic increasing. */
    if (monoinc == 0 && monodec == 1) result=2;  /* monotonic decreasing. */
    if (monoinc == 0 && monodec == 0) result=3;  /* function is not monotonic. */

    switch(result){
    case 0:
	output = "Mono check failed.\n";
	break;
    case 1:
	output = "Monotonic increasing.\n";
	break;
    case 2:
	output = "Monotonic decreasing.\n";
	break;
    case 3:
	output = "Function is not monotonic.\n";
	break;
    }
    if (verbose == 1) singlPrintf(output);


    return result;
}

double *reverse(double *arr, int n){
    double temparr[n];
    int i, j;

    for (i=0; i<n; i++) temparr[i] = arr[i];
    for (j=n-1, i=0; i<n; i++, j--) arr[i] = temparr[j];

    return arr;
 }

int compare_doubles(const void *X, const void *Y){
    double x = *((double *)X);
    double y = *((double *)Y);

    if (x > y){
        return 1;
    }else{
        if (x < y){
            return -1;
        }else{
            return 0;
        }
    }
}
