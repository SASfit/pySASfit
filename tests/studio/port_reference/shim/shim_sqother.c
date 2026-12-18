/* batch 10 sqother: shim code (2026-11-27) */
#include <math.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_integration.h>
#include "sasfit_shim.h"


/* Faddeeva w(z) = exp(-z^2) (1 + i erfi(z)) */
void w_of_z_e(double x, double y, double *re, double *im)
{
    double er, ei, a = y * y - x * x, b = -2.0 * x * y, ex = exp(a);
    er = re_cerfi_z(x, y); ei = im_cerfi_z(x, y);
    /* (1 + i (er + i ei)) = (1 - ei) + i er */
    *re = ex * (cos(b) * (1.0 - ei) - sin(b) * er);
    *im = ex * (sin(b) * (1.0 - ei) + cos(b) * er);
}

__attribute__((weak)) scalar sasfit_sq_one_yukawa(scalar q, sasfit_param *param) { (void)q; (void)param; return NAN; }

/* PS3_EXP_SD of thin_objects/sasfit_ao_utils.c: exponential distribution of L (mean p[1]), worm_ps3 above lb/3,
   rod below; sasfit_intdei replaced by GSL qagiu */
scalar sasfit_sq_p__q___worm_ps3_(scalar q, sasfit_param *param);
scalar sasfit_sq_p__q___rod(scalar q, sasfit_param *param);
typedef struct { sasfit_param *param; double q; } ps3sd_t;
static double ps3sd_core(double x, void *pam)
{
    ps3sd_t *s = (ps3sd_t *)pam;
    sasfit_param *param = s->param, sub;
    double NL;
    sasfit_init_param(&sub);
    NL = exp(-x / param->p[1]) / param->p[1];
    if (x > param->p[0] / 3) {
        sub.p[0] = param->p[0]; sub.p[1] = x; sub.p[2] = param->p[2];
        return NL * sasfit_sq_p__q___worm_ps3_(s->q, &sub);
    }
    sub.p[0] = x; sub.p[1] = x; sub.p[2] = 0;
    return NL * sasfit_sq_p__q___rod(s->q, &sub);
}
scalar PS3_EXP_SD(scalar q, sasfit_param *param)
{
    gsl_integration_workspace *w = gsl_integration_workspace_alloc(2000);
    gsl_function F;
    ps3sd_t s = {param, q};
    double r1, r2, e;
    F.function = &ps3sd_core; F.params = &s;
    gsl_integration_qags(&F, 0.0, param->p[0] / 3, 0, 1e-10, 2000, w, &r1, &e);
    gsl_integration_qagiu(&F, param->p[0] / 3, 0, 1e-10, 2000, w, &r2, &e);
    gsl_integration_workspace_free(w);
    return r1 + r2;
}
