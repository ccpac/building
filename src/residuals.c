#include "myheader.h"

int residuals(const gsl_vector *vp, void *data, gsl_vector *vf){
    params_ip *params = (params_ip *)data;
    forward_problem(1, params->Nfts, params->vt, vf, params->vT, params->vT0, params);
    for(int i = 0; i < vf->size; i++){
        gsl_vector_set(vf, i, gsl_vector_get(params->vy, i) - gsl_vector_get(vf, i));
    }
    return GSL_SUCCESS;
}