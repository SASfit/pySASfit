/* shim: replaces the SASfit private.h of plugin ferrofluid (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_FERROFLUID_PRIVATE_H
#define SHIM_FERROFLUID_PRIVATE_H
#include <sasfit_shim.h>
/* port_reference: plugin-global helper names prefixed (they clash with other plugins in the shared library) */
#define sinc fer_sinc
#define V fer_V
#define phi fer_phi
#define Sg fer_Sg
#define Arg fer_Arg
#define nu fer_nu
#define sigma fer_sigma

scalar sasfit_ff_chain_parabolic_profile(scalar q, sasfit_param * param);
scalar sasfit_ff_chain_parabolic_profile_f(scalar q, sasfit_param * param);
scalar sasfit_ff_chain_parabolic_profile_v(scalar q, sasfit_param * param, int dist);
scalar sinc(scalar x);
double Arg(double x, double y);
double IntPhi(double x, sasfit_param * param);
void myhandler(const char * reason, const char * file, int line, int gsl_errno);
scalar find_LAMBDA(sasfit_param * param);
scalar phi(scalar r, sasfit_param * param);
scalar phi_kernel(scalar x, sasfit_param *param);
scalar FFDebye(scalar x);
scalar S1a(sasfit_param *param);
scalar S2a(sasfit_param *param);
scalar FFDaniels(scalar x, scalar n);
scalar ecorr(scalar n);
scalar nu(scalar X);
scalar sigma(scalar Rg, scalar Rc, scalar Nagg);
scalar FFRPA(scalar q, scalar Rg, scalar Rc, scalar n, scalar Nagg);
scalar V(scalar R, sasfit_param *param);
scalar Vg(scalar R, scalar s);
scalar Sg(scalar q, scalar r, scalar s);
scalar FFphi(scalar x, sasfit_param *param);
scalar FFAcor(scalar q, scalar s, scalar Rco, scalar Rch,sasfit_param *param);
scalar FFmicelle(scalar q, scalar bs1, scalar bs2, scalar bc, sasfit_param * param);
scalar FFmicelle_mm(scalar q, sasfit_param * param);
scalar FFmicelle_pp(scalar q, sasfit_param * param);
scalar FFmicelle_pm(scalar q, sasfit_param * param);
scalar FFmicelle_mp(scalar q, sasfit_param * param);
scalar Amicelle(scalar q, scalar bs1, scalar bs2, scalar bc, sasfit_param * param);
scalar Amicelle_mm(scalar q, sasfit_param * param);
scalar Amicelle_pp(scalar q, sasfit_param * param);
scalar Amicelle_pm(scalar q, sasfit_param * param);
scalar Amicelle_mp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_cross_term(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_cross_term_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_cross_term_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_cross_term_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_cross_term_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_cross_term_radial_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_magnetic(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_magnetic_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_magnetic_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi_POLARIS(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_POLARIS_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_POLARIS_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi_mm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_mm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_mm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi_mp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_mp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_mp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi_pm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_pm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_pm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_psi_pp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_pp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_psi_pp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_parabolic_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_parabolic_radial_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_cross_term(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_cross_term_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_cross_term_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_cross_term_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_cross_term_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_cross_term_radial_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_magnetic(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_magnetic_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_magnetic_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi_POLARIS(scalar x, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_POLARIS_f(scalar x, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_POLARIS_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi_mm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_mm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_mm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi_mp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_mp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_mp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi_pm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_pm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_pm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_psi_pp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_pp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_psi_pp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_rw_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_rw_radial_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_cross_term(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_cross_term_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_cross_term_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_cross_term_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_cross_term_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_cross_term_radial_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_magnetic(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_magnetic_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_magnetic_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi_POLARIS(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_POLARIS_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_POLARIS_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi_mm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_mm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_mm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi_mp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_mp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_mp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi_pm(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_pm_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_pm_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_psi_pp(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_pp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_psi_pp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ff_chain_saw_radial(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_radial_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ff_chain_saw_radial_v(scalar q, sasfit_param * param, int dist);

scalar FFmicelle_pp(scalar q, sasfit_param * param);
scalar FFmicelle_mm(scalar q, sasfit_param * param);
scalar FFmicelle_mp(scalar q, sasfit_param * param);
scalar FFmicelle_pm(scalar q, sasfit_param * param);
scalar FFmicelle(scalar q, scalar bs1, scalar bs2, scalar bc, sasfit_param * param);

scalar Amicelle_pp(scalar q, sasfit_param * param);
scalar Amicelle_mm(scalar q, sasfit_param * param);
scalar Amicelle_mp(scalar q, sasfit_param * param);
scalar Amicelle_pm(scalar q, sasfit_param * param);
scalar Amicelle(scalar q, scalar bs1, scalar bs2, scalar bc, sasfit_param * param);

scalar V(scalar x, sasfit_param * param);
scalar Vg(scalar x, scalar sigma);
scalar FFphi(scalar x, sasfit_param * param);
scalar phi(scalar x, sasfit_param * param);
scalar find_LAMBDA(sasfit_param * param);
scalar FFAcor(scalar q, scalar s, scalar Rco, scalar Rch,sasfit_param *param);
//
// add local defines here:
// #define P0 param->p[0]
//

#define R_C0					param->p[0]		// core radius without the solid shell
#define R_TOT					(R_CORE+T_SH)	// outer radius of the solid shell (grafting surface)
#define T_SHELL					param->p[1]
#define SNAGG					param->p[2]
#define SIGMA					1.0/SNAGG
#define VBRUSH					param->p[3]
#define ETA_CORE				param->p[4]
#define ETA_SHELL				param->p[5]
#define ETA_BRUSH				param->p[6]
#define ETA_SOLV				param->p[7]
#define ETA_MAG_CORE			param->p[8]
#define ETA_MAG_SHELL			param->p[9]
#define R_AV					param->p[10]
#define ALPHA					param->p[11]
#define RG						param->p[12]
#define PSIDEG					param->p[13]
#define POL						param->p[14]

#define PEP                     param->p[15]
#define YAWPEP                  param->p[16]
#define SIGYAW                  param->p[17]

#define P						param->p[15]
#define A						param->p[16]
#define TAU						param->p[17]

#define T_BRUSH_CONST			param->p[15]
#define SIGMA_BRUSH_GAUSSIAN	param->p[16]
#define L_B						param->p[17]

#define TPLUS					param->p[18]
#define TMINUS	    			param->p[19]

#define PSI						param->p[MAXPAR-1]
#define NAGG					param->p[MAXPAR-2]
#define RW_SAW					param->p[MAXPAR-3]
#define RADAVG					param->p[MAXPAR-4]
#define R_CORE					param->p[MAXPAR-5]
#define T_SH					param->p[MAXPAR-6]

#define I						param->p[MAXPAR-7]
#define C						param->p[MAXPAR-8]
#define LAMBDA					param->p[MAXPAR-9]
#define R02						param->p[MAXPAR-10]
#define ALPHA_SH				param->p[MAXPAR-11]
#define ZMAX					param->p[MAXPAR-12]
#define N						VBRUSH/gsl_pow_3(A)

#define Q						param->p[MAXPAR-13]
#define DTHETA                  param->p[MAXPAR-14]
#define PEP_FLAG                param->p[MAXPAR-15] /* 2026-11-28: internal sphere (0) / cube (1) flag; p[15] is t_brush_const / p of saw / parabolic */
#endif
