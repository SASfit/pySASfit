/* shim: replaces sasfit_ff/include/sasfit_ff_utils.h of libsasfit for the core sources in this directory
   (sasfit_ff_CoPolymerMicelleSphericalProfile.c of 2026-12-10, sasfit_ff_WormLikeChainEXV.c unchanged) */
#ifndef SHIM_LIBSASFIT_FF_UTILS_H
#define SHIM_LIBSASFIT_FF_UTILS_H
#include <sasfit_shim.h>
#include <gsl/gsl_sf.h>
scalar sasfit_ff_WormLikeChainEXV(scalar q, sasfit_param * param);
scalar sasfit_ff_CoPolymerMicelleSphericalProfile(scalar q, sasfit_param * param);
static inline scalar sasfit_si(scalar x) { return gsl_sf_Si(x); }
#endif
