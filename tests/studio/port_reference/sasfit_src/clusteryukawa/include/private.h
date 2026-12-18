/* shim: replaces the SASfit private.h of plugin clusteryukawa (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_CLUSTERYUKAWA_PRIVATE_H
#define SHIM_CLUSTERYUKAWA_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_clusteryukawa(scalar q, sasfit_param * param);
scalar sasfit_sq_clusteryukawa_f(scalar q, sasfit_param * param);
scalar sasfit_sq_clusteryukawa_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_one_yukawa(scalar, sasfit_param *);
scalar sasfit_sq_paracrystal_1d_random(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
