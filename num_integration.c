#include <math.h>
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include "proto.h"
#include "allvars.h"
#define JMAX 30
#define FUNC(x) ((*func)(x))

double Y_integrand(double T){
    int i, num = All.num_cooling_elems;
    double *inv_table_L = malloc(num * sizeof(double));
    double *Log_table_T = malloc(num * sizeof(double));
    double logT = log10(T);

    for (i=0; i<num; i++){
	inv_table_L[i] = 1. / SD_cooltable[i].lambda;
	Log_table_T[i] = SD_cooltable[i].logT;
    }

    double invL = invertfunction_single(inv_table_L,Log_table_T,logT,num,0);

    free(inv_table_L);
    free(Log_table_T);

    return invL;
}
    

double trapzd(double (*func)(double), double a, double b, int n){
/* This routine computes the nth stage of refinement of an extended
trapezoidal rule.  func is input as a pointer to the function to be integrated
between limits a and b, also input.  When called with n=1, the routine returns
the crudest estimate of integral of f(x) dx between [a,b].  Subsequent calls
with n=2,3... (in that sequential order will improve the accuracy by adding
2^(n-2) additional interior points. */

	double x,tnm,sum,del;
	static double s;
	int it,j;

	if (n == 1) {
		return (s=0.5*(b-a)*(FUNC(a)+FUNC(b)));
	} else {
		for (it=1,j=1;j<n-1;j++) it <<= 1;
		tnm=it;
		del=(b-a)/tnm;
		x=a+0.5*del;
		for (sum=0.0,j=1;j<=it;j++,x+=del) sum += FUNC(x);
		s=0.5*(s+(b-a)*sum/tnm);
		return s;
	}
}



double qsimp(double (*func)(double), double a, double b, double EPS){
/* Returns the integral of the function func from a to b.  The parameters EPS
can be set to the desired fractional accuracy and JMAX so that 2 to the power 
JMAX-1 is the maximum allowed number of steps.  Integration is performed by
Simpson's rule. */

	void nrerror(char error_text[]);
	int j;
	double s,st,ost=0.0,os=0.0;

	//printf("a = %e, b = %e\n",a,b);

	for (j=1;j<=JMAX;j++) {
		st=trapzd(func,a,b,j);
		s=(4.0*st-ost)/3.0;
		if (j > 5)
			if (fabs(s-os) < EPS*fabs(os) ||
				(s == 0.0 && os == 0.0)) return s;
		os=s;
		ost=st;
	}
	nrerror("Too many steps in routine qsimp");
	return 0.0;
}



