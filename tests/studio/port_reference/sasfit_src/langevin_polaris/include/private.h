/* shim: replaces the SASfit private.h of plugin langevin_polaris (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_LANGEVIN_POLARIS_PRIVATE_H
#define SHIM_LANGEVIN_POLARIS_PRIVATE_H
#include <sasfit_shim.h>
/* port_reference: plugin-global helper names prefixed (they clash with other plugins in the shared library) */
#define phi lan_phi
#define A lan_A
#define b lan_b
#define n lan_n
#define alpha lan_alpha
#define langevin lan_langevin
#define sq lan_sq
#define triangle lan_triangle

scalar n_plus(scalar p_pol, scalar epsilon);
scalar n_minus(scalar p_pol, scalar epsilon);
scalar n(scalar x, scalar p_pol, scalar epsilon);
scalar A(scalar x, sasfit_param *param);
scalar T_out(scalar x, scalar p_out, sasfit_param *param);
scalar A_PLUS(sasfit_param *param, scalar *rad, scalar *sad);
scalar A_MINUS(sasfit_param *param, scalar *rad, scalar *sad);
scalar A_plus(sasfit_param *param, scalar *rad, scalar *sad);
scalar A_minus(sasfit_param *param, scalar *rad, scalar *sad);
void r_adiabatic(scalar a_ad, scalar sign_adiab, scalar sign_nonadiab, scalar *rad, scalar *sad);
scalar phi(scalar t, sasfit_param *param);
scalar b(scalar t, sasfit_param *param);
scalar alpha(scalar t, scalar phase, sasfit_param *param);
scalar langevin(scalar x);
scalar lalpha_alpha(scalar x);
scalar l_tilde(scalar x);
scalar sq(scalar t, sasfit_param *param);
scalar avg_f_pp(sasfit_param *param);
scalar avg_f_mm(sasfit_param *param);
scalar avg_f_pm(sasfit_param *param);
scalar avg_f_mp(sasfit_param *param);
scalar avg_f2_pp(sasfit_param *param);
scalar avg_f2_mm(sasfit_param *param);
scalar avg_f2_pm(sasfit_param *param);
scalar avg_f2_mp(sasfit_param *param);
scalar i_pp(sasfit_param *param);
scalar i_mm(sasfit_param *param);
scalar i_pm(sasfit_param *param);
scalar i_mp(sasfit_param *param);
scalar triangle(scalar x, scalar center, scalar width);
scalar isosceles_trapezoid(scalar x, scalar Base_Bottom, scalar Base_Top, scalar Center);
scalar i_meas_kern(scalar x, sasfit_param *param);
scalar i_measured(scalar t, sasfit_param *param);
scalar i_measured_tisane(scalar t, sasfit_param *param);
scalar sasfit_ff_langevin(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_down_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_down_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_down_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_down_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_down_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_down_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_up_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_static_up_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_static_up_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_tau(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_tau_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_tau_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_up_down(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_down_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_down_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_langevin_up_up(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_up_f(scalar t, sasfit_param * param);
scalar sasfit_ff_langevin_up_up_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_tisane(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_f(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_tisane_static(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_static_f(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_static_v(scalar t, sasfit_param * param, int dist);
scalar sasfit_ff_tisane_tau(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_tau_f(scalar t, sasfit_param * param);
scalar sasfit_ff_tisane_tau_v(scalar t, sasfit_param * param, int dist);

//#include "sasfit_langevin_polaris2.h"

#define B0              param->p[0]		// INPUT VAR: amplitude of oscillating field
#define B1              param->p[1]		// INPUT VAR: offset of oscillating magnetic field
#define NU              param->p[2]		// INPUT_VAR: frequency of oscillating magn. field
#define RHO_0           param->p[3]		// INPUT VAR: instrumental phase shift
#define PHASE_PAR       param->p[4]		// INPUT VAR: phase shift parameter
#define PSI_DEG         param->p[5]		// INPUT VAR: angle between scattering vector q and magnetic field B in degree
#define SQ_AMPL         param->p[6]		// INPUT VAR: structure factor amplitude (1 for no structure factor)
#define SQ_PHASE        param->p[7]		// INPUT VAR: phase shift of structure factor
#define SQ_STATIC       param->p[8]		// INPUT VAR: value between [0,1] to describe if the structure factor changes with the magnetic field (SQ_STATIC=0) or not (SQ_STATIC=1)
#define FNUC_FMAG       param->p[9]		// INPUT VAR: ratio between nuclear and magnetic scattering length density contrast
#define MU_KT			param->p[10]	// INPUT VAR: ratio between magnetic moment of particle and kT
#define LAM_CENTER      param->p[11]	// INPUT VAR: neutron wave length in Angstrom
#define D_LAM_LAM       param->p[12]	// INPUT VAR: wavelength spread
#define SD              param->p[13]	// INPUT VAR: sample detector distance
#define P_POL           param->p[14]	// INPUT VAR:	polarization of the incident neutron beam
#define EPSILON_FLIPPER param->p[15]	// VAR: spin flipper efficiency
#define T_PLUS          param->p[16]	// VAR: Transmission of analyser for spin up neutrons 
#define T_MINUS         param->p[17]	// VAR: Transmission of analyser for spin down neutrons
#define B_STATIC        param->p[18]	// VAR: effective field describing the orientation distribution of the fozen moments
#define B_STAT_PHI_DEG	param->p[19]	// VAR: half angle between the two direction of the static field relative to the oscillating field

#define DELTA_T_BOTTOM	param->p[MAXPAR-20]	// VAR: 
#define DELTA_T_TOP		param->p[MAXPAR-19]	// VAR: 
#define ALPHA_PHASE     param->p[MAXPAR-18]	// VAR: phase shift of Langevin parameter
#define LAMBDA			param->p[MAXPAR-17]	// actual wave length used within integration over wave length distribution
#define MU              param->p[MAXPAR-16]	// VAR: magnetic moment of particle
#define DAMP_ALPHA      param->p[MAXPAR-15]	// VAR: damping factor for Langevin factor due to phase shift
#define SQ_TIME         param->p[MAXPAR-14]	// VAR: time dependent structure factor contribution
#define TEMPERATURE     param->p[MAXPAR-13]	// VAR: sample temperature in K
#define AD              param->p[MAXPAR-12]	// VAR: parameter if spin can adiabatically follow (=1) the oscillating field or not (=0)
#define AD_FUNC         param->p[MAXPAR-11]	// VAR: r_ad[0] = (1-ad)*sign(B(t))
#define NONAD_FUNC      param->p[MAXPAR-10]	// VAR: r_ad[1] = ad
#define FNUC            param->p[MAXPAR-9]	// VAR: FMAC = FNUC/FNUC_FMAG
#define FMAG            param->p[MAXPAR-8]	// VAR:
#define S1              param->p[MAXPAR-7]	// VAR:
#define S2              param->p[MAXPAR-6]	// VAR:
#define R				param->p[MAXPAR-5]	// VAR:
#define R_AV			param->p[MAXPAR-4]	// VAR:
#define TIME			param->p[MAXPAR-3]	// VAR:
#define STATIC			param->p[MAXPAR-2]	// VAR:
#define PSI             param->p[MAXPAR-1]	// VAR:

scalar i_measured(scalar t, sasfit_param *param);
scalar i_measured_tisane(scalar t, sasfit_param *param);
#endif
