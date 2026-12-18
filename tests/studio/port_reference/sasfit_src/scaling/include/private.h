/* shim: replaces the SASfit private.h of plugin scaling (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SCALING_PRIVATE_H
#define SHIM_SCALING_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_scaling(scalar q, sasfit_param * param);
scalar sasfit_sq_scaling_f(scalar q, sasfit_param * param);
scalar sasfit_sq_scaling_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
