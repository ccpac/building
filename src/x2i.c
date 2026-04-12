#include "myheader.h"

void x2i(params_ip *params){
    params->i1 = (int)lround(params->x1 / params->dx - 0.5);
    params->i2 = (int)lround(params->x2 / params->dx - 0.5);
    params->i3 = (int)lround(params->x3 / params->dx - 0.5);

    if(params->i1 < 0) params->i1 = 0;
    if(params->i2 < 0) params->i2 = 0;
    if(params->i3 < 0) params->i3 = 0;
    if(params->i1 >= params->Nx) params->i1 = params->Nx - 1;
    if(params->i2 >= params->Nx) params->i2 = params->Nx - 1;
    if(params->i3 >= params->Nx) params->i3 = params->Nx - 1;
    return;
}
