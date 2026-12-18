/* shim: replaces the SASfit private.h of plugin msans (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_MSANS_PRIVATE_H
#define SHIM_MSANS_PRIVATE_H
#include <sasfit_shim.h>
/* port_reference: finite-range DE quadrature -> graded QAGS (shim_magnetic.c) */
#define sasfit_intdeini(a, b, c, d) ((void)0)
#define sasfit_intde mag_intde

scalar ihankel_gdab(scalar r, void * pam);
scalar sasfit_ff_msas_gdab(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_gdab_f(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_gdab_v(scalar q, sasfit_param * param, int dist);
scalar i1_ggc(scalar r, void * pam);
scalar sasfit_ff_msas_ggc(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_ggc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_ggc_v(scalar q, sasfit_param * param, int dist);
scalar grm0(scalar r, void * pam);
scalar g0(scalar r, void * pam);
scalar i1_polydisp_sphere(scalar r, void * pam);
scalar sasfit_ff_msas_polydisp_spheres(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_polydisp_spheres_f(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_polydisp_spheres_v(scalar q, sasfit_param * param, int dist);
scalar i1_sphere(scalar r, void * pam);
scalar sasfit_ff_msas_spheres(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_spheres_f(scalar q, sasfit_param * param);
scalar sasfit_ff_msas_spheres_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_gz_generalized_dab(scalar, sasfit_param *);
scalar sasfit_ff_gz_generalized_dab_f(scalar, sasfit_param *);
scalar sasfit_ff_gz_ggc(scalar, sasfit_param *);
scalar sasfit_ff_gz_ggc_f(scalar, sasfit_param *);
scalar sasfit_ff_gz_sphere(scalar, sasfit_param *);
scalar sasfit_ff_gz_sphere_f(scalar, sasfit_param *);
scalar sasfit_sd_LogNorm(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
