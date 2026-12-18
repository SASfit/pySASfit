/* shim: replaces the SASfit private.h of plugin oneyukawafractalwith_nn (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_ONEYUKAWAFRACTALWITH_NN_PRIVATE_H
#define SHIM_ONEYUKAWAFRACTALWITH_NN_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_oneyukawa_on_fractal_incl_nn(scalar q, sasfit_param * param);
scalar sasfit_sq_oneyukawa_on_fractal_incl_nn_f(scalar q, sasfit_param * param);
scalar sasfit_sq_oneyukawa_on_fractal_incl_nn_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_mass_fractal_incl__nn_pertubation(scalar, sasfit_param *);
scalar sasfit_sq_one_yukawa(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
