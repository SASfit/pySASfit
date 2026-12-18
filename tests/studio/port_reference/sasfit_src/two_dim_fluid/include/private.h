/* shim: replaces the SASfit private.h of plugin two_dim_fluid (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_TWO_DIM_FLUID_PRIVATE_H
#define SHIM_TWO_DIM_FLUID_PRIVATE_H
#include <sasfit_shim.h>

scalar crJ0align(scalar rp,sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_aligned(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_aligned_f(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_aligned_v(scalar q, sasfit_param * param, int dist);
scalar crJ0random(scalar rp,sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_random_x(scalar x, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_random(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_random_f(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__guo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq__d_hard_disks__rosenfeld_aligned(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__rosenfeld_aligned_f(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__rosenfeld_aligned_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq__d_hard_disks__rosenfeld_random_x(scalar x, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__rosenfeld_random(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__rosenfeld_random_f(scalar q, sasfit_param * param);
scalar sasfit_sq__d_hard_disks__rosenfeld_random_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
