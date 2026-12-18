/* shim: replaces the SASfit private.h of plugin magnetic_correlation (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_MAGNETIC_CORRELATION_PRIVATE_H
#define SHIM_MAGNETIC_CORRELATION_PRIVATE_H
#include <sasfit_shim.h>

scalar Cr_kernel(scalar q, sasfit_param * param);
scalar sasfit_ff_c_r__for_spin_misalignment(scalar r, sasfit_param * param);
scalar sasfit_ff_c_r__for_spin_misalignment_f(scalar q, sasfit_param * param);
scalar sasfit_ff_c_r__for_spin_misalignment_v(scalar q, sasfit_param * param, int dist);
scalar Iq_kernel(scalar r, sasfit_param * param);
scalar sasfit_ff_i_q__for_spin_misalignment(scalar q, sasfit_param * param);
scalar sasfit_ff_i_q__for_spin_misalignment_f(scalar q, sasfit_param * param);
scalar sasfit_ff_i_q__for_spin_misalignment_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
