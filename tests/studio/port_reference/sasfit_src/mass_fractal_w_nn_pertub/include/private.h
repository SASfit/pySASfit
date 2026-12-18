/* shim: replaces the SASfit private.h of plugin mass_fractal_w_nn_pertub (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_MASS_FRACTAL_W_NN_PERTUB_PRIVATE_H
#define SHIM_MASS_FRACTAL_W_NN_PERTUB_PRIVATE_H
#include <sasfit_shim.h>

scalar DLCA_F(scalar i, scalar d, scalar e, scalar f, int m);
scalar gDLCA(scalar r, void *pam);
scalar zDfunc(scalar r, void * pam);
scalar sasfit_sq_dlca_incl_nn_pertubation(scalar q, sasfit_param * param);
scalar sasfit_sq_dlca_incl_nn_pertubation_f(scalar q, sasfit_param * param);
scalar sasfit_sq_dlca_incl_nn_pertubation_v(scalar q, sasfit_param * param, int dist);
scalar zAfunc(scalar r, void * pam);
scalar sasfit_sq_mass_fractal_incl__nn_pertubation(scalar q, sasfit_param * param);
scalar sasfit_sq_mass_fractal_incl__nn_pertubation_f(scalar q, sasfit_param * param);
scalar sasfit_sq_mass_fractal_incl__nn_pertubation_v(scalar q, sasfit_param * param, int dist);
scalar RLCA_F(scalar i, scalar d, scalar e, scalar f, int m);
scalar gRLCA(scalar r, void *pam);
scalar zRfunc(scalar r, void * pam);
scalar sasfit_sq_rlca_incl_nn_pertubation(scalar q, sasfit_param * param);
scalar sasfit_sq_rlca_incl_nn_pertubation_f(scalar q, sasfit_param * param);
scalar sasfit_sq_rlca_incl_nn_pertubation_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
