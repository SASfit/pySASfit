/* shim: replaces the SASfit private.h of plugin test_hankel_gdab (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_TEST_HANKEL_GDAB_PRIVATE_H
#define SHIM_TEST_HANKEL_GDAB_PRIVATE_H
#include <sasfit_shim.h>
/* reference library: plugin-local helper names made unique */
#define gdab_hankel0 thg_gdab_hankel0
#define gdab_t thg_gdab_t
#define hankel_gdab_t thg_hankel_gdab_t

scalar hankel_gdab_t(scalar r, void * param);
scalar sasfit_ff_hankel2_gdab(scalar q, sasfit_param * param);
scalar sasfit_ff_hankel2_gdab_f(scalar q, sasfit_param * param);
scalar sasfit_ff_hankel2_gdab_v(scalar q, sasfit_param * param, int dist);
scalar gdab_hankel0(scalar q, sasfit_param * param);
scalar gdab_t(scalar q, void * param);
scalar sasfit_ff_hankel_gdab_(scalar r, sasfit_param * param);
scalar sasfit_ff_hankel_gdab__f(scalar q, sasfit_param * param);
scalar sasfit_ff_hankel_gdab__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_g_dab(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
