/* shim: replaces the SASfit private.h of plugin RMSA (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_RMSA_PRIVATE_H
#define SHIM_RMSA_PRIVATE_H
#include <sasfit_shim.h>

int rmsa_is_small_k_risky(double K);
scalar sasfit_sq_RMSA(scalar q, sasfit_param * param);
scalar sasfit_sq_RMSA_f(scalar q, sasfit_param * param);
scalar sasfit_sq_RMSA_v(scalar q, sasfit_param * param, int dist);

// the shared RMSA physics engine (portable C11+GSL, no SASfit-specific
// types) used by the model function in this plugin -- see
// include/rmsa.h and include/rmsa_physical.h.
#include "rmsa.h"
#include "rmsa_physical.h"

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
