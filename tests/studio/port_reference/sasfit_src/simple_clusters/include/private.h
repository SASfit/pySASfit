/* shim: replaces the SASfit private.h of plugin simple_clusters (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SIMPLE_CLUSTERS_PRIVATE_H
#define SHIM_SIMPLE_CLUSTERS_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_cluster__linear_chain_(scalar q, sasfit_param * param);
scalar sasfit_sq_cluster__linear_chain__f(scalar q, sasfit_param * param);
scalar sasfit_sq_cluster__linear_chain__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_cluster__tetrahedron_(scalar q, sasfit_param * param);
scalar sasfit_sq_cluster__tetrahedron__f(scalar q, sasfit_param * param);
scalar sasfit_sq_cluster__tetrahedron__v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
