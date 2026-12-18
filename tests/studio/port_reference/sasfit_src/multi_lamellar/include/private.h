/* shim: replaces the SASfit private.h of plugin multi_lamellar (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_MULTI_LAMELLAR_PRIVATE_H
#define SHIM_MULTI_LAMELLAR_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_modifiedcaille(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_f(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_v(scalar q, sasfit_param * param, int dist);
scalar modifiedcaille_core(scalar x, void * pam);
scalar sasfit_sq_modifiedcaille_sd(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_sd_f(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_sd_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_modifiedcaille_sum(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_sum_f(scalar q, sasfit_param * param);
scalar sasfit_sq_modifiedcaille_sum_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_paracrystalline(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_v(scalar q, sasfit_param * param, int dist);
scalar paracrystalline_core(scalar x, void * pam);
scalar sasfit_sq_paracrystalline_sd(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_sd_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_sd_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_paracrystalline_sum(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_sum_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystalline_sum_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_perfect_ordered(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_f(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_v(scalar q, sasfit_param * param, int dist);
scalar perfect_ordered_core(scalar x, void * pam);
scalar sasfit_sq_perfect_ordered_sd(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_sd_f(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_sd_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_perfect_ordered_sum(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_sum_f(scalar q, sasfit_param * param);
scalar sasfit_sq_perfect_ordered_sum_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_thermaldisorder(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_f(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_v(scalar q, sasfit_param * param, int dist);
scalar thermaldisorder_core(scalar x, void * pam);
scalar sasfit_sq_thermaldisorder_sd(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_sd_f(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_sd_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_thermaldisorder_sum(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_sum_f(scalar q, sasfit_param * param);
scalar sasfit_sq_thermaldisorder_sum_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
