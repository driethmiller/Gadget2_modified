#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "allvars.h"
#include "proto.h"

void read_CoolingTable(char *fname){
    FILE *fp;
    int i;

    printf("Reading cooling table.\n");

    fp = fopen(fname,"r");
    fscanf(fp,"%d",&All.num_cooling_elems);
    SD_cooltable = malloc(All.num_cooling_elems*sizeof(struct cooltable));

    for (i=0; i<All.num_cooling_elems; i++){
	fscanf(fp,"%f %f %f %f %f %f %f %f %f %f %f %f",
	       &SD_cooltable[i].logT,
	       &SD_cooltable[i].ne,
	       &SD_cooltable[i].nH,
	       &SD_cooltable[i].nt,
	       &SD_cooltable[i].log_lambda_net,
	       &SD_cooltable[i].log_lambda_norm,
	       &SD_cooltable[i].logU,
	       &SD_cooltable[i].log_taucool,
	       &SD_cooltable[i].P12,
	       &SD_cooltable[i].rho24,
	       &SD_cooltable[i].Ci,
	       &SD_cooltable[i].mubar);
    }
    fclose(fp);
}
