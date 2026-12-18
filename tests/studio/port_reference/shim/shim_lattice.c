/* batch 10 / lattice: w(z) = exp(-z^2) (1 + i erfi(z)) via the shim erfi (Gauss-Legendre); sasfit_erf_pure = erf */
#include <math.h>
#include "sasfit_shim.h"
double im_cerfi_z(double x, double y);
static void w_of_z(double x, double y, double *re, double *im)
{
    double er = re_cerfi_z(x, y), ei = im_cerfi_z(x, y);
    double mr = exp(-(x * x - y * y)), ph = -2.0 * x * y;      /* exp(-z^2) = mr (cos ph + i sin ph) */
    double ar = 1.0 - ei, ai = er;                             /* 1 + i erfi(z) */
    *re = mr * (cos(ph) * ar - sin(ph) * ai);
    *im = mr * (cos(ph) * ai + sin(ph) * ar);
}
double re_w_of_z(double x, double y) { double r, i; w_of_z(x, y, &r, &i); return r; }
double im_w_of_z(double x, double y) { double r, i; w_of_z(x, y, &r, &i); return i; }
double sasfit_erf_pure(double x) { return erf(x); }
