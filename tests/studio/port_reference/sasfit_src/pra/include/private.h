/* shim: replaces the SASfit private.h of plugin pra (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_PRA_PRIVATE_H
#define SHIM_PRA_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_p_ra(scalar q, sasfit_param * param);
scalar sasfit_sq_p_ra_f(scalar q, sasfit_param * param);
scalar sasfit_sq_p_ra_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
