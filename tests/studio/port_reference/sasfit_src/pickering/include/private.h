/* shim: replaces the SASfit private.h of plugin pickering (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_PICKERING_PRIVATE_H
#define SHIM_PICKERING_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_s_pp_mc_pickering(scalar q, sasfit_param * param);
scalar sasfit_sq_s_pp_mc_pickering_f(scalar q, sasfit_param * param);
scalar sasfit_sq_s_pp_mc_pickering_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_s_pp_pickering(scalar q, sasfit_param * param);
scalar sasfit_sq_s_pp_pickering_f(scalar q, sasfit_param * param);
scalar sasfit_sq_s_pp_pickering_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
