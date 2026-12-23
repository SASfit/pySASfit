/* port_reference shim for sasfit_common/include/sasfit_utils_f2c.h (only what sasfit_th36.c needs) */
#ifndef SHIM_SASFIT_UTILS_F2C_H
#define SHIM_SASFIT_UTILS_F2C_H
#include <math.h>
#include <sasfit_shim.h>
typedef float real;
typedef double doublereal;
typedef long int integer;
typedef long int ftnlen;
typedef struct { long cierr, ciunit, ciend; char *cifmt; long cirec; } cilist;
#ifndef abs
#define abs(x) ((x) >= 0 ? (x) : -(x))
#endif
#ifndef min
#define min(a,b) ((a) <= (b) ? (a) : (b))
#endif
#ifndef max
#define max(a,b) ((a) >= (b) ? (a) : (b))
#endif
double pow_dd(doublereal *ap, doublereal *bp);
int s_copy(char *a, const char *b, ftnlen la, ftnlen lb);
integer s_wsfe(cilist *a);
integer do_fio(integer *n, char *p, ftnlen l);
integer e_wsfe(void);
int s_stop(char *s, ftnlen n);
double d_sign(doublereal *a, doublereal *b);
doublereal sasfit_th36(doublereal *x, sasfit_param *param, char *thnam, char *parnam, integer *npar, integer *ini,
                       ftnlen thnam_len, ftnlen parnam_len);
#endif
