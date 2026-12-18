/* shim: replaces the SASfit private.h of plugin baba_ahmed (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_BABA_AHMED_PRIVATE_H
#define SHIM_BABA_AHMED_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sq_baba_ahmed_1(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_1_f(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_1_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_baba_ahmed_2(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_2_f(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_2_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_baba_ahmed_syl(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_syl_f(scalar q, sasfit_param * param);
scalar sasfit_sq_baba_ahmed_syl_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
