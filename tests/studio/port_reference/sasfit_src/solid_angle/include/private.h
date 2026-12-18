/* shim: replaces the SASfit private.h of plugin solid_angle (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SOLID_ANGLE_PRIVATE_H
#define SHIM_SOLID_ANGLE_PRIVATE_H
#include <sasfit_shim.h>

scalar FlatMultiInc(scalar DTheta, scalar T, scalar t, sasfit_param * param);
scalar sasfit_sq_flat_panel_correction(scalar q, sasfit_param * param);
scalar sasfit_sq_flat_panel_correction_f(scalar q, sasfit_param * param);
scalar sasfit_sq_flat_panel_correction_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_solid_angle_correction(scalar q, sasfit_param * param);
scalar sasfit_sq_solid_angle_correction_f(scalar q, sasfit_param * param);
scalar sasfit_sq_solid_angle_correction_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
