/* shim: replaces the SASfit private.h of plugin hs_plus_shoulder_or_well (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_HS_PLUS_SHOULDER_OR_WELL_PRIVATE_H
#define SHIM_HS_PLUS_SHOULDER_OR_WELL_PRIVATE_H
#include <sasfit_shim.h>
/* batch 10 (port_reference only): plugin-local global names prefixed to avoid clashes in the combined library */
#define B0 hs_plus_shoulder_or_well_B0
#define B12A12_f hs_plus_shoulder_or_well_B12A12_f
#define B12_f hs_plus_shoulder_or_well_B12_f
#define C1 hs_plus_shoulder_or_well_C1
#define C2 hs_plus_shoulder_or_well_C2
#define C3 hs_plus_shoulder_or_well_C3
#define C4 hs_plus_shoulder_or_well_C4
#define S1 hs_plus_shoulder_or_well_S1
#define S2 hs_plus_shoulder_or_well_S2
#define S3 hs_plus_shoulder_or_well_S3
#define cS hs_plus_shoulder_or_well_cS
#define rs1 hs_plus_shoulder_or_well_rs1
#define rs2 hs_plus_shoulder_or_well_rs2
#define rs3 hs_plus_shoulder_or_well_rs3
#define f1_TSW hs_plus_shoulder_or_well_f1_TSW
#define f2_TSW hs_plus_shoulder_or_well_f2_TSW
#define f3_TSW hs_plus_shoulder_or_well_f3_TSW
#define f5_TSW hs_plus_shoulder_or_well_f5_TSW
#define findB1B2 hs_plus_shoulder_or_well_findB1B2
#define findB1B2A1A2 hs_plus_shoulder_or_well_findB1B2A1A2
#define sph_jinc hs_plus_shoulder_or_well_sph_jinc

scalar sasfit_sq_square_well_potential(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_potential_f(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_potential_v(scalar q, sasfit_param * param, int dist);
scalar sph_jinc(scalar x);
scalar sasfit_sq_square_well_potential_2(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_potential_2_f(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_potential_2_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_square_well_nonlin_orpa(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_nonlin_orpa_f(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_nonlin_orpa_v(scalar q, sasfit_param * param, int dist);
double sw_zepeda_lopez_S(double Q, double sigma, double eta, double eps_kT, double lam);
scalar sasfit_sq_square_well_zepeda_lopez(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_zepeda_lopez_f(scalar q, sasfit_param * param);
scalar sasfit_sq_square_well_zepeda_lopez_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_sticky_hard_sphere(scalar q, sasfit_param * param);
scalar sasfit_sq_sticky_hard_sphere_f(scalar q, sasfit_param * param);
scalar sasfit_sq_sticky_hard_sphere_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_sticky_hard_sphere_2(scalar q, sasfit_param * param);
scalar sasfit_sq_sticky_hard_sphere_2_f(scalar q, sasfit_param * param);
scalar sasfit_sq_sticky_hard_sphere_2_v(scalar q, sasfit_param * param, int dist);
scalar f1_TSW(scalar x);
scalar f2_TSW(scalar x);
scalar f3_TSW(scalar x);
scalar f5_TSW(scalar x);
scalar sasfit_sq_thin_square_well_potential(scalar q, sasfit_param * param);
scalar sasfit_sq_thin_square_well_potential_f(scalar q, sasfit_param * param);
scalar sasfit_sq_thin_square_well_potential_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_two_piecewise_constant(scalar q, sasfit_param * param);
scalar sasfit_sq_two_piecewise_constant_f(scalar q, sasfit_param * param);
scalar sasfit_sq_two_piecewise_constant_v(scalar q, sasfit_param * param, int dist);
double sw_c0_hat(double kstar, double phi);
double sw_fhat_mayer(double k, double x, double lam);
double sw_Phat(int j, double k);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
