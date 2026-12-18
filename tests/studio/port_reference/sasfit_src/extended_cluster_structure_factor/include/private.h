/* shim: replaces the SASfit private.h of plugin extended_cluster_structure_factor (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_EXTENDED_CLUSTER_STRUCTURE_FACTOR_PRIVATE_H
#define SHIM_EXTENDED_CLUSTER_STRUCTURE_FACTOR_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_extended_cluster_sq(scalar q, sasfit_param * param);
scalar sasfit_sq_extended_cluster_sq_f(scalar q, sasfit_param * param);
scalar sasfit_sq_extended_cluster_sq_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_dab_epsilon(scalar, sasfit_param *);
scalar sasfit_sq_hard_sphere__py_(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
