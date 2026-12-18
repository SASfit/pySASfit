/* shim: replaces the SASfit private.h of plugin mie (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_MIE_PRIVATE_H
#define SHIM_MIE_PRIVATE_H
#include <sasfit_shim.h>
/* port_reference: f2c types and the Mie routines of sasfit_common (separate library, see ref_only/) */
#include "../ref_only/include/sasfit_utils_f2c.h"
#undef abs
#undef min
#undef max
int sasfit_miev0(real *xx, complex *crefin, logical *perfct, real *mimcut, logical *anyang,
		integer *numang, real *xmu, integer *nmom, integer *ipolzn, integer *momdim,
		logical *prnt, real *qext, real *qsca, real *gqsc, real *pmom, complex *sforw,
		complex *sback, complex *s1, complex *s2, complex *tforw, complex *tback, real *spike);
int sasfit_dmilay(real *rcore, real *rshell, real *wvno, complex *rindsh, complex *rindco, real *mu,
		integer *numang, real *qext, real *qsca, real *qbs, real *gqsc, real *m1, real *m2,
		real *s21, real *d21, integer *maxang);

scalar sasfit_ff_mieshell(scalar q, sasfit_param * param);
scalar sasfit_ff_mieshell_f(scalar q, sasfit_param * param);
scalar sasfit_ff_mieshell_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_miesphere(scalar q, sasfit_param * param);
scalar sasfit_ff_miesphere_f(scalar q, sasfit_param * param);
scalar sasfit_ff_miesphere_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
