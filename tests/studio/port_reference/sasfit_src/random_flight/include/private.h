/* shim: replaces the SASfit private.h of plugin random_flight (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_RANDOM_FLIGHT_PRIVATE_H
#define SHIM_RANDOM_FLIGHT_PRIVATE_H
#include <sasfit_shim.h>

scalar SQ_N_pc_random_flight(long NN, sasfit_param * param);
scalar sasfit_sq_pc_random_flight(scalar q, sasfit_param * param);
scalar sasfit_sq_pc_random_flight_f(scalar q, sasfit_param * param);
scalar sasfit_sq_pc_random_flight_v(scalar q, sasfit_param * param, int dist);
scalar SQ_N_random_flight(long NN, sasfit_param * param);
scalar sasfit_sq_random_flight(scalar q, sasfit_param * param);
scalar sasfit_sq_random_flight_f(scalar q, sasfit_param * param);
scalar sasfit_sq_random_flight_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
