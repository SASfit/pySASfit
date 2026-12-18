/* shim: replaces the SASfit private.h of plugin spheroid_sz (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SPHEROID_SZ_PRIVATE_H
#define SHIM_SPHEROID_SZ_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_spheroid_w_sz_distr_f_core(scalar y, void * pam);
scalar sasfit_ff_spheroid_w_sz_distr_core(scalar y, void * pam);
scalar sasfit_ff_spheroid_w_sz_distr_f_sasfitint(scalar y, sasfit_param *pam);
scalar sasfit_ff_spheroid_w_sz_distr_sasfitint(scalar y, sasfit_param *pam);
scalar sasfit_ff_spheroid_w__sz_distr(scalar q, sasfit_param * param);
scalar sasfit_ff_spheroid_w__sz_distr_f(scalar q, sasfit_param * param);
scalar sasfit_ff_spheroid_w__sz_distr_v(scalar r, sasfit_param * param, int dist);
double inverse_incomplete_gamma(double a, double p, sasfit_param *param);
scalar find_gammaSD_int_range(scalar dim, scalar mode, scalar k, scalar *Xstart, scalar *Xend, sasfit_param *param);
scalar sasfit_ff_spheroid_w_dbl_sz_distr(scalar q, sasfit_param * param);
scalar sasfit_ff_spheroid_w_dbl_sz_distr_f(scalar q, sasfit_param * param);
scalar sasfit_ff_spheroid_w_dbl_sz_distr_v(scalar r, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
