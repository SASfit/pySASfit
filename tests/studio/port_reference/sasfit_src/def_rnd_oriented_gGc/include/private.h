/* shim: replaces the SASfit private.h of plugin def_rnd_oriented_gGc (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_DEF_RND_ORIENTED_GGC_PRIVATE_H
#define SHIM_DEF_RND_ORIENTED_GGC_PRIVATE_H
#include <sasfit_shim.h>
/* reference library: plugin-local helper names made unique */
#define sroggc_core drog_sroggc_core

scalar sroggc_core(scalar mu,sasfit_param * param);
scalar sasfit_ff_def_rnd_oriented_gGc(scalar q, sasfit_param * param);
scalar sasfit_ff_def_rnd_oriented_gGc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_def_rnd_oriented_gGc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_generalized_gaussian_coil(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
