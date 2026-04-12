#include "myheader.h"

double heat_flux(double t){
    double q, q0, omega;
    q0 = 250.;
    omega = 2. * M_PI / 24.;
    q = q0 * cos(omega * t);
    return q;
}

double T0(double t){
    double T, T0;
    T0 = 15.;
    T = T0;
    return T;
}