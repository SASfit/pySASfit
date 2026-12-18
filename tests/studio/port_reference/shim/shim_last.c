/* batch 10 / last: f2c runtime pieces for sasfit_th36 and the th36 source itself (ref_only) */
#include <math.h>
#include <string.h>
#include "shim_last.h"
#include "../sasfit_src/sphericalshells/ref_only/include/sasfit_utils_f2c.h"
double pow_dd(doublereal *ap, doublereal *bp) { return pow(*ap, *bp); }
int s_copy(char *a, const char *b, ftnlen la, ftnlen lb) {
    ftnlen i;
    for (i = 0; i < la; i++) a[i] = i < lb ? b[i] : ' ';
    return 0;
}
integer s_wsfe(cilist *a) { (void)a; return 0; }
integer do_fio(integer *n, char *p, ftnlen l) { (void)n; (void)p; (void)l; return 0; }
integer e_wsfe(void) { return 0; }
int s_stop(char *s, ftnlen n) { (void)s; (void)n; return 0; }
double d_sign(doublereal *a, doublereal *b) { double x = fabs(*a); return *b >= 0 ? x : -x; }
#include "../sasfit_src/sphericalshells/ref_only/f2c_utils/sasfit_th36.c"
