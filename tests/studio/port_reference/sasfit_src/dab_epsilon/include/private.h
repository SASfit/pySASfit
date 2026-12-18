/* shim: replaces the SASfit private.h of plugin dab_epsilon (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_DAB_EPSILON_PRIVATE_H
#define SHIM_DAB_EPSILON_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_dab_epsilon(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_epsilon_f(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_epsilon_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
