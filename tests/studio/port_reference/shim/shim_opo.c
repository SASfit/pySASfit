/* batch 10 / opo: cubature with fdim = 2 (componentwise nested reference integrals of sasfit_cubature) */
#include <stdlib.h>
#include "sasfit_shim.h"

typedef struct { integrand f; void *fdata; unsigned fdim, comp; } opo_cw;
static double opo_cw_kernel(const double *x, size_t ndim, void *v)
{
    opo_cw *w = (opo_cw *)v;
    double val[4] = {0, 0, 0, 0};
    w->f((unsigned)ndim, x, w->fdata, w->fdim, val);
    return val[w->comp];
}
int opo_cubature(unsigned fdim, integrand f, void *fdata, unsigned dim, const double *xmin, const double *xmax,
                 size_t maxEval, double reqAbsError, double reqRelError, int norm, double *val, double *err)
{
    unsigned j;
    (void)maxEval; (void)reqAbsError; (void)reqRelError; (void)norm;
    for (j = 0; j < fdim && j < 4; j++) {
        opo_cw w = { f, fdata, fdim, j };
        sasfit_cubature(dim, xmin, xmax, &opo_cw_kernel, &w, 1e-12, &val[j], &err[j]);
    }
    return 0;
}

/* Ooura quadratures: only referenced in branches of int strategies the shim never selects */
void sasfit_intdeini(int lenaw, double tiny, double eps, double *aw) { (void)lenaw; (void)tiny; (void)eps; (void)aw; abort(); }
void sasfit_intde(double (*f)(double, void *), double a, double b, double *aw, double *i, double *err, void *p)
{ (void)f; (void)a; (void)b; (void)aw; (void)i; (void)err; (void)p; abort(); }
void sasfit_intccini(int lenaw, double *aw) { (void)lenaw; (void)aw; abort(); }
void sasfit_intcc(double (*f)(double, void *), double a, double b, double eps, int lenaw, double *aw, double *i,
                  double *err, void *p)
{ (void)f; (void)a; (void)b; (void)eps; (void)lenaw; (void)aw; (void)i; (void)err; (void)p; abort(); }

/* parallel_epiped: spherical-average strategy (no cubature branch) and sasfit_copy_param (p[0..MAXPAR-1]) */
int sasfit_get_sphavg_strategy(void) { return 0; }
void sasfit_copy_param(sasfit_param *dst, scalar *p)
{
    int i;
    for (i = 0; i < MAXPAR; i++) dst->p[i] = p[i];
}
int sasfit_eps_get_gausslegendre(void) { return 64; }
