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
    int Nx;
    double k1, k2, k3;
    double rhoc1, rhoc2, rhoc3;
    double L, L1, L2;
    double x1, x2, x3;
    int i1, i2, i3;
    double dx;
    double T0;
    int Nfts;
    double q;
    gsl_vector *vy;
    double *vT, *vT0;
    double *vt;
    int it;
}params_ip;

int read_data(double **data, int *Ndat);
int func(double t, const double u[], double dudt[], void *params);
void x2i(params_ip *params);
void forward_problem(int it, int Nfts, double vt[], gsl_vector vf[], double vT[], double vT0[], params_ip *params);
double heat_flux(double t);
double T0(double t);
int residuals(const gsl_vector *vp, void *data, gsl_vector *vf);

#endif