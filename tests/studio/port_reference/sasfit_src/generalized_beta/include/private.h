/* shim: replaces the SASfit private.h of plugin generalized_beta (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_GENERALIZED_BETA_PRIVATE_H
#define SHIM_GENERALIZED_BETA_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sd_gb(scalar x, sasfit_param * param);
scalar sasfit_sd_gb_f(scalar q, sasfit_param * param);
scalar sasfit_sd_gb_v(scalar u, sasfit_param * param, int dist);
scalar sasfit_sd_std_beta(scalar x, sasfit_param * param);
scalar sasfit_sd_std_beta_f(scalar x, sasfit_param * param);
scalar sasfit_sd_std_beta_v(scalar u, sasfit_param * param, int dist);
scalar sasfit_sd_wgb1(scalar x, sasfit_param * param);
scalar sasfit_sd_wgb1_f(scalar q, sasfit_param * param);
scalar sasfit_sd_wgb1_v(scalar u, sasfit_param * param, int dist);
scalar sasfit_sd_wgb2_mode(sasfit_param * param);
scalar sasfit_sd_wgb2_mean(sasfit_param * param);
scalar sasfit_sd_wgb2_variance(sasfit_param * param);
scalar sasfit_sd_wgb2(scalar x, sasfit_param * param);
scalar sasfit_sd_wgb2_f(scalar x, sasfit_param * param);
scalar sasfit_sd_wgb2_v(scalar u, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
