/* shim: replaces the SASfit private.h of plugin lognorm_fp (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_LOGNORM_FP_PRIVATE_H
#define SHIM_LOGNORM_FP_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sd_bilognorm(scalar x, sasfit_param * param);
scalar sasfit_sd_bilognorm_f(scalar q, sasfit_param * param);
scalar sasfit_sd_bilognorm_v(scalar q, sasfit_param * param, int dist);
static scalar Xn(int n, sasfit_param *param);
scalar sasfit_sd_lognorm_fp(scalar X, sasfit_param * param);
scalar sasfit_sd_lognorm_fp_f(scalar X, sasfit_param * param);
scalar sasfit_sd_lognorm_fp_v(scalar X, sasfit_param * param, int dist);
scalar sasfit_sd_shifted_lognorm(scalar x, sasfit_param * param);
scalar sasfit_sd_shifted_lognorm_f(scalar x, sasfit_param * param);
scalar sasfit_sd_shifted_lognorm_v(scalar y, sasfit_param * param, int dist);
scalar sasfit_sd_std_lognorm(scalar x, sasfit_param * param);
scalar sasfit_sd_std_lognorm_f(scalar x, sasfit_param * param);
scalar sasfit_sd_std_lognorm_v(scalar y, sasfit_param * param, int dist);
scalar sasfit_sd_LogNorm(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
