#include "myheader.h"

int residuals (const gsl_vector * x, void *params, gsl_vector * vr){
    params_ip *p = (params_ip *)params;

    //const gsl_odeiv2_step_type *T = gsl_odeiv2_step_rk8pd;
    const gsl_odeiv2_step_type *T = gsl_odeiv2_step_rk8pd;
    gsl_odeiv2_system sys = {func, NULL, p->Nx, params};
    gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&sys, T, 1e-6, 1e-6, 0.0);

    // Get the single parameter being estimated (heat flux)
    p->q = gsl_vector_get(x, 0);
    for(int i = 0; i < p->Nx; i++) p->vTdum[i] = p->vT[i];
    double t = p->vt[p->it] * 3600.;
    for (int i = 0; i < p->Nfts; i++) {
        p->T0 = p->vT0[p->it + i + 1];
        double ti = p->vt[p->it + i + 1] * 3600.;
        gsl_odeiv2_driver_apply(driver, &t, ti, p->vTdum);
        gsl_vector_set(vr, 3 * i + 0, gsl_vector_get(p->vy, 3 * i + 0) - p->vTdum[p->i1]);
        gsl_vector_set(vr, 3 * i + 1, gsl_vector_get(p->vy, 3 * i + 1) - p->vTdum[p->i2]);
        gsl_vector_set(vr, 3 * i + 2, gsl_vector_get(p->vy, 3 * i + 2) - p->vTdum[p->i3]);
    }
    gsl_odeiv2_driver_free(driver);
    return GSL_SUCCESS;
}
