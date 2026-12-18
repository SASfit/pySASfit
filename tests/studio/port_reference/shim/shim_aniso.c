/* batch 10 / aniso: reference sasfit_hankel(nu, f, x, param) = int_0^inf f(k) J_nu(k x) k dk.
 * Weak symbol (another sub-batch may provide the same reference). x = 0: QAGIU (with a graded start);
 * x > 0: QAGS between consecutive zeros of J_nu(k x) (first 400 half-waves), the alternating tail summed with
 * the Levin u-transform. Reference quality for smooth, monotonically decaying f (rel. ~1e-10). */
#include <math.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sum.h>
#include "sasfit_shim.h"

typedef struct { scalar (*f)(scalar, void *); void *param; double nu, x; } hk_t;

static double hk_kernel(double k, void *v)
{
    hk_t *h = (hk_t *)v;
    double j = (h->x == 0.0) ? (h->nu == 0.0 ? 1.0 : 0.0) : gsl_sf_bessel_Jnu(h->nu, k * h->x);
    return h->f(k, h->param) * j * k;
}

static double hk_piece(gsl_function *F, double a, double b, gsl_integration_workspace *w)
{
    double res = 0.0, err = 0.0, sum = 0.0, pts[40];
    int n = 0, k;
    pts[n++] = a;
    for (k = 12; k >= 1; k--) pts[n++] = a + (b - a) * pow(10.0, -k);
    pts[n++] = b;
    for (k = 0; k + 1 < n; k++) {
        if (pts[k + 1] <= pts[k]) continue;
        gsl_integration_qags(F, pts[k], pts[k + 1], 0.0, 1e-12, 2000, w, &res, &err);
        sum += res;
    }
    return sum;
}

__attribute__((weak)) scalar sasfit_hankel(scalar nu, scalar (*f)(scalar, void *), scalar x, void *param)
{
    hk_t h = { f, param, nu, fabs(x) };
    gsl_function F = { &hk_kernel, &h };
    gsl_integration_workspace *w = gsl_integration_workspace_alloc(2000);
    double sum = 0.0, res = 0.0, err = 0.0;
    gsl_set_error_handler_off();
    if (h.x == 0.0) {
        sum = hk_piece(&F, 0.0, 1.0, w);
        gsl_integration_qagiu(&F, 1.0, 0.0, 1e-12, 2000, w, &res, &err);
        gsl_integration_workspace_free(w);
        return sum + res;
    }
    {
        enum { NZ = 400 };
        static double terms[NZ];
        double a = 0.0, b;
        int i;
        for (i = 0; i < NZ; i++) {
            b = (nu == 0.0 ? gsl_sf_bessel_zero_J0(i + 1) : gsl_sf_bessel_zero_Jnu(nu, i + 1)) / h.x;
            terms[i] = (i == 0) ? hk_piece(&F, a, b, w) : 0.0;
            if (i > 0) {
                gsl_integration_qags(&F, a, b, 0.0, 1e-12, 2000, w, &res, &err);
                terms[i] = res;
            }
            a = b;
        }
        {
            gsl_sum_levin_u_workspace *lw = gsl_sum_levin_u_alloc(NZ);
            double s = 0.0, e = 0.0, head = 0.0;
            int n0 = 20;
            for (i = 0; i < n0; i++) head += terms[i];
            gsl_sum_levin_u_accel(terms + n0, 60, lw, &s, &e);
            gsl_sum_levin_u_free(lw);
            sum = head + s;
        }
    }
    gsl_integration_workspace_free(w);
    return sum;
}
