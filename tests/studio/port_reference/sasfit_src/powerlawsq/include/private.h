/* shim: replaces the SASfit private.h of plugin powerlawsq (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_POWERLAWSQ_PRIVATE_H
#define SHIM_POWERLAWSQ_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_simple_sq_power_law(scalar q, sasfit_param * param);
scalar sasfit_sq_simple_sq_power_law_f(scalar q, sasfit_param * param);
scalar sasfit_sq_simple_sq_power_law_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
