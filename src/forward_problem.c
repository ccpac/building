#include "myheader.h"

void forward_problem(int it, gsl_vector *vf, params_ip *params){
    (void)vf;
    params_ip *p = (params_ip *)params;

    const gsl_odeiv2_step_type *T = gsl_odeiv2_step_rk8pd;
    gsl_odeiv2_system sys = {func, NULL, params->Nx, params};
    gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&sys, T, 1e-6, 1e-6, 0.0);
    
    double t = p->vt[it] * 3600.;
    p->T0 = p->vT0[it + 1];
    double ti = p->vt[it + 1] * 3600.;
    gsl_odeiv2_driver_apply(driver, &t, ti, p->vT);
    gsl_odeiv2_driver_free(driver);
    return;
}
