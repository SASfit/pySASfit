/* shim: replaces the SASfit private.h of plugin sq_1d (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SQ_1D_PRIVATE_H
#define SHIM_SQ_1D_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_paracrystal_1d_aligned(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_1d_aligned_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_1d_aligned_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_paracrystal_1d_random_tinySigma(scalar theta, void *pam);
scalar sasfit_sq_paracrystal_1d_random_tinySigma_sasfit(scalar theta, sasfit_param *param);
scalar sasfit_sq_paracrystal_1d_random(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_1d_random_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_1d_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_paracrystal_orig_1d_aligned(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_orig_1d_aligned_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_orig_1d_aligned_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_paracrystal_orig_1d_aligned_core(scalar x,sasfit_param *param);
scalar sasfit_sq_paracrystal_orig_1d_random(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_orig_1d_random_f(scalar q, sasfit_param * param);
scalar sasfit_sq_paracrystal_orig_1d_random_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
