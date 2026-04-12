#include "myheader.h"

void thermal_properties(params_ip *p, double x, double dx, double *rhoc, double *ke, double *kw){
    // Heat Capacity
    // variable = (condition) ? expressionIfTrue : expressionIfFalse;
    *rhoc = (x < p->L1) ? p->rhoc1 : ((x < p->L2) ? p->rhoc2 : p->rhoc3);
    // Thermal Conductivity at w
    *kw = (x - dx < p->L1) ? p->k1 : ((x - dx < p->L2) ? p->k2 : p->k3);
    // Thermal Conductivity at e
    *ke = (x + dx < p->L1) ? p->k1 : ((x + dx < p->L2) ? p->k2 : p->k3);
    return;
}

int func(double t, const double u[], double dudt[], void *params){
    (void)t;
    double x;
    // Unpacking parameters
    params_ip *p = (params_ip *)params;
    int Nx = p->Nx;
    int i;
    double dx = p->dx;
    double ae, aw, rhocp, ke, kw;
    // Interior points
    for(i = 1; i < Nx - 1; i++){
        x = ((double)i + 0.5) * dx;
        thermal_properties(p, x, dx, &rhocp, &ke, &kw);
        ae = ke/(rhocp * dx * dx);
        aw = kw/(rhocp * dx * dx);
        dudt[i] = ae * u[i + 1] + aw * u[i - 1] - (ae + aw) * u[i];
    }
    // x = 0 boundary - Prescribed Temperature T0(t)
    i = 0;
    x = ((double)i + 0.5) * dx;
    thermal_properties(p, x, dx, &rhocp, &ke, &kw);
    ae = ke/(rhocp * dx * dx);
    aw = kw/(rhocp * dx * dx);
    dudt[i] = ae * u[i + 1] - (ae + 2.*aw) * u[i] + 2.*aw * p->T0;
    // x = L boundary - Prescribed Heat Flux q(t)
    i = Nx - 1;
    x = ((double)i + 0.5) * dx;
    thermal_properties(p, x, dx, &rhocp, &ke, &kw);
    aw = kw/(rhocp * dx * dx);
    dudt[i] = - aw * u[i] + aw * u[i - 1] + p->q/(rhocp * dx);
    return GSL_SUCCESS;
}
