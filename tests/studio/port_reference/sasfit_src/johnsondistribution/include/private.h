/* shim: replaces the SASfit private.h of plugin johnsondistribution (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_JOHNSONDISTRIBUTION_PRIVATE_H
#define SHIM_JOHNSONDISTRIBUTION_PRIVATE_H
#include <sasfit_shim.h>

scalar median_sd_johnson_sb(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sb(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sb_f(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sb_v(scalar p, sasfit_param * param, int dist);
scalar mean_sd_johnson_sl(scalar x, sasfit_param * param);
scalar median_sd_johnson_sl(scalar x, sasfit_param * param);
scalar variance_sd_johnson_sl(scalar x, sasfit_param * param);
scalar kurtosis_sd_johnson_sl(scalar x, sasfit_param * param);
scalar skewness_sd_johnson_sl(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sl(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sl_f(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sl_v(scalar p, sasfit_param * param, int dist);
scalar mean_sd_johnson_sn(scalar x, sasfit_param * param);
scalar median_sd_johnson_sn(scalar x, sasfit_param * param);
scalar variance_sd_johnson_sn(scalar x, sasfit_param * param);
scalar kurtosis_sd_johnson_sn(scalar x, sasfit_param * param);
scalar skewness_sd_johnson_sn(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sn(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sn_f(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_sn_v(scalar p, sasfit_param * param, int dist);
scalar mean_sd_johnson_su(scalar x, sasfit_param * param);
scalar median_sd_johnson_su(scalar x, sasfit_param * param);
scalar variance_sd_johnson_su(scalar x, sasfit_param * param);
scalar kurtosis_sd_johnson_su(scalar x, sasfit_param * param);
scalar skewness_sd_johnson_su(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_su(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_su_f(scalar x, sasfit_param * param);
scalar sasfit_sd_johnson_su_v(scalar p, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
