#include "myheader.h"

void parameters(int i, params_ip *params){
    switch(i){
        case 0:
            params->Nx = 100;
            params->L = 0.50;
            params->L1 = 0.02;
            params->L2 = 0.30;
            params->x1 = 0.08;
            params->x2 = 0.27;
            params->x3 = 0.45;
            params->dx = params->L/(double)params->Nx;
            params->rhoc1 = 2.2e6;
            params->rhoc2 = 2.8e6;
            params->rhoc3 = 1.6e6;
            params->k1 = 0.8;
            params->k2 = 2.3;
            params->k3 = 1.75;
            params->T0 = 15.0;
            params->q = 100.;
            params->Nfts = 3;
            params->vt = calloc(params->Ndays, sizeof(double));
            params->vT0 = calloc(params->Ndays, sizeof(double));
            params->vT = calloc(params->Nx, sizeof(double));
            params->vTdum = calloc(params->Nx, sizeof(double));
            params->vy = NULL;
            x2i(params);
            break;
        case 1:
            free(params->vt);
            free(params->vT0);
            free(params->vT);
            free(params->vTdum);
            if(params->vy != NULL) gsl_vector_free(params->vy);
            break;
        default:
            printf("Invalid parameter index.\n");
            break;
    }    
    return;
}
