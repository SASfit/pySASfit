/* shim: replaces the SASfit private.h of plugin capped_cylinder (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_CAPPED_CYLINDER_PRIVATE_H
#define SHIM_CAPPED_CYLINDER_PRIVATE_H
#include <sasfit_shim.h>

scalar AcaptQ0(scalar t, sasfit_param *param);
scalar Acapt(scalar t, sasfit_param *param);
scalar Acapped(const double *x, sasfit_param *param);
scalar Acap_cubature(const double *x, size_t ndim, void *pam);
scalar sasfit_ff_capped_cylinder(scalar q, sasfit_param * param);
scalar sasfit_ff_capped_cylinder_f(scalar q, sasfit_param * param);
scalar sasfit_ff_capped_cylinder_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_LogNorm(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
