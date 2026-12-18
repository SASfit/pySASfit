/* shim: replaces the SASfit private.h of plugin local_cyl_micelle (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_LOCAL_CYL_MICELLE_PRIVATE_H
#define SHIM_LOCAL_CYL_MICELLE_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_cyl_chains_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cyl_chains_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cyl_chains_rw__rc(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cyl_chains_rw__rc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod__r__a(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod__r__a_nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod__r__a_rc(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod__r__a_rc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_chains_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_chains_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_chains_rw__rc(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_chains_rw__rc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_exp(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_exp_nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_exp_rc(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_exp_rc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_gauss(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_gauss_nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rod_gauss_rc(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rod_gauss_rc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_worm_chains_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_worm_chains_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_worm_chains_rw__rc(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__rc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_worm_chains_rw__rc_v(scalar q, sasfit_param * param, int dist);
scalar lcm_rod_pp(scalar q, scalar H);
scalar lcm_worm_chains(scalar q, sasfit_param * param, int variant);
scalar lcm_cyl_chains(scalar q, sasfit_param * param, int variant);
scalar lcm_rod_profile(scalar q, sasfit_param * param, int profile, int variant);
scalar lcm_volume(scalar xv, sasfit_param * param, int dist, int shape, int variant);

//
// add local defines here:
// #define P0 param->p[0]
//
#define PARAM0 param->p[0]
#define PARAM1 param->p[1]
#define V_BRUSH param->p[2]
#define ETA_CORE param->p[3]
#define ETA_BRUSH param->p[4]
#define ETA_SOLV param->p[5]
#define XSOLV_CORE param->p[6]
#define RG param->p[7]
#define D param->p[8]
#define H  param->p[9]
#define NAGG param->p[MAXPAR-5]
#define N_AGG param->p[MAXPAR-4]
#define V_CORE param->p[MAXPAR-3]
#define R param->p[MAXPAR-2]
#define Q param->p[MAXPAR-1]

//
// local defines and helpers (implemented 2026-12-11 from the libsasfit functions CYL/WORM/ROD+Chains(RW),
// ROD+R^-a, ROD+Gauss and ROD+Exp, see lcm_utils in utils_loc_cyl.c)
//
#define LCM_PLAIN 0
#define LCM_RC    1
#define LCM_NAGG  2

#define LCM_CHAINS 0
#define LCM_RMA    1
#define LCM_GAUSS  2
#define LCM_EXP    3

scalar lcm_rod_pp(scalar q, scalar len);
scalar lcm_kholodenko(scalar q, scalar l, scalar L, sasfit_param * param);
scalar lcm_cyl_chains(scalar q, sasfit_param * param, int variant);
scalar lcm_worm_chains(scalar q, sasfit_param * param, int variant);
scalar lcm_rod_profile(scalar q, sasfit_param * param, int profile, int variant);
scalar lcm_volume(scalar x, sasfit_param * param, int dist, int shape, int variant);
#endif
