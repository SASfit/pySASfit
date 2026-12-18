/* batch 10 / magnetic: reference for the finite-range Ooura DE quadrature used by msans (sasfit_intde):
 * GSL QAGS (rel. 1e-13) on subintervals graded towards both end points. */
#include <math.h>
#include <gsl/gsl_integration.h>
#include "sasfit_shim.h"

typedef struct { double (*f)(double, void *); void *p; } mag_fp;
static double mag_kernel(double x, void *v) { mag_fp *m = (mag_fp *)v; return m->f(x, m->p); }

void mag_intde(double (*f)(double, void *), double a, double b, double *aw, double *i, double *err, void *p)
{
    gsl_integration_workspace *w = gsl_integration_workspace_alloc(4000);
    mag_fp m = { f, p };
    gsl_function F = { &mag_kernel, &m };
    double pts[40], sum = 0.0, res, e;
    int n = 0, k;
    (void)aw;
    pts[n++] = a;
    for (k = 12; k >= 1; k--) pts[n++] = a + (b - a) * pow(10.0, -k);
    pts[n++] = a + 0.5 * (b - a);
    for (k = 1; k <= 12; k++) pts[n++] = b - (b - a) * pow(10.0, -k);
    pts[n++] = b;
    for (k = 0; k + 1 < n; k++) {
        if (pts[k + 1] <= pts[k]) continue;
        gsl_integration_qags(&F, pts[k], pts[k + 1], 0.0, 1e-13, 4000, w, &res, &e);
        sum += res;
    }
    gsl_integration_workspace_free(w);
    *i = sum;
    *err = 0.0;
}
