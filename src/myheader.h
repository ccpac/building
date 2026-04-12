#ifndef MYHEADER_H
#define MYHEADER_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_multifit_nlinear.h>

typedef struct{
    int Nx, Nfts, i1, i2, i3, Ndays, Ndat, it;
    double k1, k2, k3, rhoc1, rhoc2, rhoc3;
    double L, L1, L2, x1, x2, x3, dx;
    double T0, q;
    gsl_vector *vy;
    double *vT, *vTdum, *vT0, *vt;
}params_ip;

int read_data(double **data, int *Ndat);
int func(double t, const double u[], double dudt[], void *params);
void x2i(params_ip *params);
void parameters(int i, params_ip *params);
int residuals (const gsl_vector * x, void *params, gsl_vector * vr);
void forward_problem(int it, gsl_vector *vf, params_ip *params);
double heat_flux(double t);
double T0(double t);

#endif