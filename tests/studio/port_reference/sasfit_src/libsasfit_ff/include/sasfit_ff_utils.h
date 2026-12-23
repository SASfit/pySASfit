/* shim: replaces sasfit_ff/include/sasfit_ff_utils.h of libsasfit for the core sources in this directory
   (sasfit_ff_CoPolymerMicelleSphericalProfile.c of 2026-12-10, sasfit_ff_WormLikeChainEXV.c unchanged; DISC+Chains(RW)
   sasfit_ff_disc_rwbrush*.c of 2026-12-23 with sasfit_planar_gausschains.c unchanged; sasfit_ff_ThinEllShell_homogenousXS.c
   of 2026-12-23, its thinF1 renamed: the plugin thin_objects has one too) */
#ifndef SHIM_LIBSASFIT_FF_UTILS_H
#define SHIM_LIBSASFIT_FF_UTILS_H
#include <sasfit_shim.h>
#include <gsl/gsl_sf.h>
scalar sasfit_ff_WormLikeChainEXV(scalar q, sasfit_param * param);
scalar sasfit_ff_CoPolymerMicelleSphericalProfile(scalar q, sasfit_param * param);
scalar sasfit_planar_gauss_chains(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_rwbrush(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_rwbrush_lc(scalar q, sasfit_param * param);
scalar sasfit_ff_disc_rwbrush_nagg(scalar q, sasfit_param * param);
#define thinF1 libsasfit_thinF1
scalar sasfit_ff_ThinEllShell_homogenousXS(scalar q, sasfit_param * param);
scalar sasfit_ff_ThinEllShell_S_homogenousXS(scalar q, sasfit_param * param);
static inline scalar sasfit_si(scalar x) { return gsl_sf_Si(x); }
#endif
