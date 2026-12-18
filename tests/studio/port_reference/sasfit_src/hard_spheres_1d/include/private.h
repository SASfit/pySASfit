/* shim: replaces the SASfit private.h of plugin hard_spheres_1d (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_HARD_SPHERES_1D_PRIVATE_H
#define SHIM_HARD_SPHERES_1D_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_one_d_hard_spheres_aligned(scalar q, sasfit_param * param);
scalar sasfit_sq_one_d_hard_spheres_aligned_f(scalar q, sasfit_param * param);
scalar sasfit_sq_one_d_hard_spheres_aligned_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_one_d_hard_spheres_random_orient_theta(scalar x, sasfit_param * param);
scalar sasfit_sq_one_d_hard_spheres_random_orient(scalar q, sasfit_param * param);
scalar sasfit_sq_one_d_hard_spheres_random_orient_f(scalar q, sasfit_param * param);
scalar sasfit_sq_one_d_hard_spheres_random_orient_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
