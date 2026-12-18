/* shim: replaces the SASfit private.h of plugin paracryst_hex_cyl (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_PARACRYST_HEX_CYL_PRIVATE_H
#define SHIM_PARACRYST_HEX_CYL_PRIVATE_H
#include <sasfit_shim.h>
/* batch 10 (port_reference only): plugin-local global names prefixed */
#define GaussPDF phc_GaussPDF
#define find_Gauss_int_range phc_find_Gauss_int_range
#define calc_Zq phc_calc_Zq
#define ZZ phc_ZZ
#define calc_f phc_calc_f
#define Iperp phc_Iperp
scalar sasfit_erf_pure(scalar x);

scalar GaussPDF(scalar x, sasfit_param * param);
scalar find_Gauss_int_range(scalar dim, scalar x0, scalar sigma, scalar *Xstart, scalar *Xend, sasfit_param *param);
scalar calc_Zq(scalar q, scalar psi, sasfit_param * param);
scalar ZZ(scalar psi, sasfit_param * param);
scalar calc_f(scalar R, sasfit_param * param);
scalar Iperp(sasfit_param * param);
scalar sasfit_ff_paracryst_hex_cyl_perp(scalar q, sasfit_param * param);
scalar sasfit_ff_paracryst_hex_cyl_perp_f(scalar q, sasfit_param * param);
scalar sasfit_ff_paracryst_hex_cyl_perp_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_paracryst_hex_cyl_rnd(scalar q, sasfit_param * param);
scalar sasfit_ff_paracryst_hex_cyl_rnd_f(scalar q, sasfit_param * param);
scalar sasfit_ff_paracryst_hex_cyl_rnd_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_p__q___rod(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
