/* port_reference (batch 10 / magnetic): minimal replacement of sasfit_common/include/sasfit_utils_f2c.h for the
 * f2c-translated Mie codes (MIEV0, DMiLay, ErrPack). Built only by tests/studio/test_batch10_magnetic_ports.py
 * (separate library, needs libf2c). */
#ifndef SASFIT_COMMON_UTILS_F2C_H
#define SASFIT_COMMON_UTILS_F2C_H
#include <f2c.h>
/* libf2c builtins (prototypes needed: they return double / are void) */
double c_abs(complex *); double r_imag(complex *); void r_cnjg(complex *, complex *);
void c_div(complex *, complex *, complex *); double pow_dd(doublereal *, doublereal *);
void pow_ci(complex *, complex *, integer *); void c_exp(complex *, complex *);
double d_imag(doublecomplex *); void z_div(doublecomplex *, doublecomplex *, doublecomplex *);
void pow_zi(doublecomplex *, doublecomplex *, integer *);
integer s_wsfe(cilist *), do_fio(integer *, char *, ftnlen), e_wsfe(void), s_wsfi(icilist *), e_wsfi(void);
int s_stop(char *, ftnlen);
int sasfit_f2c_errmsg_(char *messag, logical *fatal, ftnlen messag_len);
logical sasfit_f2c_tstbad_(char *varnam, real *relerr, ftnlen varnam_len);
logical sasfit_f2c_wrtbad_(char *varnam, ftnlen varnam_len);
logical sasfit_f2c_wrtdim_(char *dimnam, integer *minval, ftnlen dimnam_len);
#endif
