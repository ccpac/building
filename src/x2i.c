#include "myheader.h"

void x2i(params_ip *params){
    params->i1 = (int)round(params->x1/params->dx + 0.5);
    params->i2 = (int)round(params->x2/params->dx + 0.5);
    params->i3 = (int)round(params->x3/params->dx + 0.5);
    return;
}