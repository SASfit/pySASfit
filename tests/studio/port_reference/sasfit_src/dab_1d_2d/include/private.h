/* shim: replaces the SASfit private.h of plugin dab_1d_2d (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_DAB_1D_2D_PRIVATE_H
#define SHIM_DAB_1D_2D_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_dab_1d(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_1d_f(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_1d_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_dab_2d(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_2d_f(scalar q, sasfit_param * param);
scalar sasfit_ff_dab_2d_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
