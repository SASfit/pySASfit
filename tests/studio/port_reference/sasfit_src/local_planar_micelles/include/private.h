/* shim: replaces the SASfit private.h of plugin local_planar_micelles (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_LOCAL_PLANAR_MICELLES_PRIVATE_H
#define SHIM_LOCAL_PLANAR_MICELLES_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_cylulv_chain_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cylulv_chain_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cylulv_chain_rw__tc(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__tc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylulv_chain_rw__tc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_disc_chain_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_disc_chain_rw__lc(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__lc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__lc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_disc_chain_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_chain_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellulv_chain_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellulv_chain_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellulv_chain_rw__tc(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__tc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ellulv_chain_rw__tc_v(scalar q, sasfit_param * param, int dist);
scalar lpm_planar_gauss_chains(scalar q, scalar Lc, scalar Rg, scalar d, scalar Nagg, scalar rc, scalar rs, scalar Pprime);
scalar lpm_surface(int shape, scalar a, scalar b);
scalar lpm_pprime(scalar q, int shape, scalar a, scalar b, sasfit_param * param);
scalar lpm_local_planar(scalar q, sasfit_param * param, int shape, int variant);
scalar lpm_local_planar_v(scalar x, sasfit_param * param, int dist, int shape, int variant);
scalar sasfit_ff_sphulv_chain_rw_(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__f(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_sphulv_chain_rw__nagg(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__nagg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__nagg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_sphulv_chain_rw__tc(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__tc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_sphulv_chain_rw__tc_v(scalar q, sasfit_param * param, int dist);

//
// local defines and helpers of the local planar micelles (2026-12-10)
//
// common parameters: p[0], p[1] variant dependent (see below), then
#define LPM_V_BRUSH    param->p[2]
#define LPM_ETA_CORE   param->p[3]
#define LPM_ETA_BRUSH  param->p[4]
#define LPM_ETA_SOLV   param->p[5]
#define LPM_XSOLV_CORE param->p[6]
#define LPM_RG         param->p[7]
#define LPM_D          param->p[8]
#define LPM_SHAPE1     param->p[9]
#define LPM_SHAPE2     param->p[10]

// shape of the (thin) object the planar bilayer is folded into
#define LPM_DISC 0
#define LPM_SPH  1
#define LPM_ELL  2
#define LPM_CYL  3
// parametrisation of the core: plain (L_core, nagg), _lc / _tc (L_core, V_core), _nagg (nagg, V_core)
#define LPM_PLAIN 0
#define LPM_LC    1
#define LPM_NAGG  2

scalar lpm_planar_gauss_chains(scalar q, scalar Lc, scalar Rg, scalar d, scalar Nagg, scalar rc, scalar rs, scalar Pprime);
scalar lpm_surface(int shape, scalar a, scalar b);
scalar lpm_pprime(scalar q, int shape, scalar a, scalar b, sasfit_param * param);
scalar lpm_local_planar(scalar q, sasfit_param * param, int shape, int variant);
scalar lpm_local_planar_v(scalar q, sasfit_param * param, int dist, int shape, int variant);
#endif
