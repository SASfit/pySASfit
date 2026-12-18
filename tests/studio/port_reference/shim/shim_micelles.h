/* batch 10 micelles: prototypes needed by plugin sources compiled with the shim */
#ifndef SHIM_MICELLES_H
#define SHIM_MICELLES_H
scalar sasfit_eps_get_iter_4_mc(void);
scalar sasfit_ff_rodlike_micelle_plusprism_v(scalar q, sasfit_param *param, int dist);
scalar sasfit_ff_bottlebrush_emp_f(scalar q, sasfit_param *param);
scalar sasfit_ff_bottlebrush_sim_f(scalar q, sasfit_param *param);
#endif
