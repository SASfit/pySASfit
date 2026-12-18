/* shim: replaces the SASfit private.h of plugin spline (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SPLINE_PRIVATE_H
#define SHIM_SPLINE_PRIVATE_H
#include <sasfit_shim.h>
#include <gsl/gsl_spline.h>

scalar sasfit_ff_akima8(scalar x, sasfit_param * param);
scalar sasfit_ff_akima8_f(scalar q, sasfit_param * param);
scalar sasfit_ff_akima8_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cspline8(scalar x, sasfit_param * param);
scalar sasfit_ff_cspline8_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cspline8_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_steffen8(scalar x, sasfit_param * param);
scalar sasfit_ff_steffen8_f(scalar q, sasfit_param * param);
scalar sasfit_ff_steffen8_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_akima8(scalar x, sasfit_param * param);
scalar sasfit_sd_akima8_f(scalar x, sasfit_param * param);
scalar sasfit_sd_akima8_v(scalar x, sasfit_param * param, int dist);
scalar sasfit_sd_cspline8(scalar x, sasfit_param * param);
scalar sasfit_sd_cspline8_f(scalar q, sasfit_param * param);
scalar sasfit_sd_cspline8_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_steffen8(scalar x, sasfit_param * param);
scalar sasfit_sd_steffen8_f(scalar x, sasfit_param * param);
scalar sasfit_sd_steffen8_v(scalar x, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
