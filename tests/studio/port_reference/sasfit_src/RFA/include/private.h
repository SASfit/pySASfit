/* shim: replaces the SASfit private.h of plugin RFA (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_RFA_PRIVATE_H
#define SHIM_RFA_PRIVATE_H
#include <sasfit_shim.h>

void rfa_init(void);
scalar sasfit_sq_RFA1(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA1_f(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA1_v(scalar q, sasfit_param * param, int dist);
void sasfit_sq_RFA1_release_thread_cache(void);
scalar sasfit_sq_RFA1_3step(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA1_3step_f(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA1_3step_v(scalar q, sasfit_param * param, int dist);
void sasfit_sq_RFA1_3step_release_thread_cache(void);
scalar sasfit_sq_RFA2(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA2_f(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA2_v(scalar q, sasfit_param * param, int dist);
void sasfit_sq_RFA2_release_thread_cache(void);
scalar sasfit_sq_RFA2_3step(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA2_3step_f(scalar q, sasfit_param * param);
scalar sasfit_sq_RFA2_3step_v(scalar q, sasfit_param * param, int dist);
void sasfit_sq_RFA2_3step_release_thread_cache(void);

// the shared RFA physics engine (portable C99+GSL, no SASfit-specific
// types) used by every model function in this plugin -- see
// include/rfa_piecewise.h. Supports an arbitrary number of piece-wise
// constant potential steps; this plugin exposes the n=1 and n=3 cases
// as four separate models (RFA1, RFA2, RFA1_3step, RFA2_3step) since
// SASfit's parameter system is a fixed-size array per function, not
// suited to a variable step count -- see sasfit_RFA.h.
#include "rfa_piecewise.h"

// this plugin's own shared caching/warm-starting/physicality-check
// logic, common to all four models -- NOT a SASfit convention, just
// this plugin's own code organization (the four model files are
// otherwise identical except for which solver they warm-start with
// and how many steps they expose).
#include "sasfit_sq_RFA_common.h"

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
