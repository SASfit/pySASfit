/* shim: replaces the SASfit private.h of plugin vifor (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_VIFOR_PRIVATE_H
#define SHIM_VIFOR_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_ff_akaganeite_ellsh(scalar q, sasfit_param * param);
scalar sasfit_ff_akaganeite_ellsh_f(scalar q, sasfit_param * param);
scalar sasfit_ff_akaganeite_ellsh_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellipsoidal_shell_2(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
