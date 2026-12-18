/* shim: replaces the SASfit private.h of plugin tiltsans1 (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_TILTSANS1_PRIVATE_H
#define SHIM_TILTSANS1_PRIVATE_H
#include <sasfit_shim.h>
/* reference library: plugin-local helper names made unique */
#define lambda tilt1_lambda

scalar lambda(scalar rot, scalar tilt);
scalar sasfit_ff_tiltsans1(scalar rot, sasfit_param * param);
scalar sasfit_ff_tiltsans1_f(scalar q, sasfit_param * param);
scalar sasfit_ff_tiltsans1_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
