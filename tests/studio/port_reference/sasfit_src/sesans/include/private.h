/* shim: replaces the SASfit private.h of plugin sesans (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SESANS_PRIVATE_H
#define SHIM_SESANS_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_gz_dab(scalar z, sasfit_param * param);
scalar sasfit_ff_gz_dab_f(scalar q, sasfit_param * param);
scalar sasfit_ff_gz_dab_v(scalar q, sasfit_param * param, int dist);
double dgamma(double x);
scalar taylor0(scalar u, scalar HH, sasfit_param *param);
scalar sasfit_ff_gz_generalized_dab(scalar z, sasfit_param * param);
scalar sasfit_ff_gz_generalized_dab_f(scalar q, sasfit_param * param);
scalar sasfit_ff_gz_generalized_dab_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_gz_ggc(scalar z, sasfit_param * param);
scalar sasfit_ff_gz_ggc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_gz_ggc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_gz_sphere(scalar z, sasfit_param * param);
scalar sasfit_ff_gz_sphere_f(scalar q, sasfit_param * param);
scalar sasfit_ff_gz_sphere_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
