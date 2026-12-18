/* shim: replaces the SASfit private.h of plugin ry_polydisperse_yukawa (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_RY_POLYDISPERSE_YUKAWA_PRIVATE_H
#define SHIM_RY_POLYDISPERSE_YUKAWA_PRIVATE_H
#include <sasfit_shim.h>
#include "ry_polydisperse_core.h"

void ryp_reset(ryp_system *sys);
void ryp_free(ryp_system *sys);
double ryp_Sij(const ryp_system *sys, int i, int j, int k);
double ryp_SM(const ryp_system *sys, double q);
scalar sasfit_ff_RYPolydisperseYukawa(scalar q, sasfit_param * param);
scalar sasfit_ff_RYPolydisperseYukawa_f(scalar q, sasfit_param * param);
scalar sasfit_ff_RYPolydisperseYukawa_v(scalar q, sasfit_param * param, int dist);

// the numerical multicomponent Ornstein-Zernike solver used by this plugin
// (plain C99 + GSL + SUNDIALS KINSOL, no SASfit types, unit-testable
// standalone -- same separation robertus_shs_core uses)
#include "ry_polydisperse_core.h"

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
