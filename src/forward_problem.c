#include "myheader.h"

void forward_problem(int it, int Nfts, double vt[], gsl_vector vf[], double vT[], double vT0[], params_ip *params){

    const gsl_odeiv2_step_type *T = gsl_odeiv2_step_rk8pd;
    gsl_odeiv2_system sys = {func, NULL, params->Nx, params};
    gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&sys, T, 1e-6, 1e-6, 0.0);
    double t = vt[it] * 3600.;
    for (int i = 1; i <= Nfts; i++) {
        double ti = vt[it + i] * 3600.;
        params->T0 = vT0[it + i];
        printf("%d %d %e %e\n", it, i, t, ti);
        int status = gsl_odeiv2_driver_apply(driver, &t, ti, vT);
        if (status != GSL_SUCCESS) {
            printf("Error in GSL integration: returned %d\n", status);
            break;
        }
        gsl_vector_set(vf, 3 * (i - 1) + 0, vT[params->i1]);
        gsl_vector_set(vf, 3 * (i - 1) + 1, vT[params->i2]);
        gsl_vector_set(vf, 3 * (i - 1) + 2, vT[params->i3]);
    }
    gsl_odeiv2_driver_free(driver);
    return;
}