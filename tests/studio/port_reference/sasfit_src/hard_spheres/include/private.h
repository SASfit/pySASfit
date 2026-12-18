/* shim: replaces the SASfit private.h of plugin hard_spheres (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_HARD_SPHERES_PRIVATE_H
#define SHIM_HARD_SPHERES_PRIVATE_H
#include <sasfit_shim.h>
/* batch 10 (port_reference only): plugin-local global names prefixed to avoid clashes in the combined library */
#define GPY hard_spheres_GPY
#define Z_4_3 hard_spheres_Z_4_3
#define Z_CS hard_spheres_Z_CS
#define Z_LHR hard_spheres_Z_LHR
#define Z_MV hard_spheres_Z_MV
#define g0 hard_spheres_g0

double Z_4_3(double volf, void * pam);
scalar sasfit_sq_hard_sphere__4_3_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__4_3__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__4_3__v(scalar q, sasfit_param * param, int dist);
double Z_CS(double volf, void * pam);
scalar sasfit_sq_hard_sphere__cs_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__cs__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__cs__v(scalar q, sasfit_param * param, int dist);
scalar g0(scalar s, scalar eta0);
scalar sasfit_sq_hard_sphere__gh_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__gh__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__gh__v(scalar q, sasfit_param * param, int dist);
double Z_LHR(double volf, void * pam);
scalar sasfit_sq_hard_sphere__lhr_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__lhr__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__lhr__v(scalar q, sasfit_param * param, int dist);
double Z_MV(double volf, void * pam);
scalar sasfit_sq_hard_sphere__mv_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__mv__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__mv__v(scalar q, sasfit_param * param, int dist);
scalar GPY(scalar fp, scalar A);
scalar sasfit_sq_hard_sphere__py_(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__py__f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere__py__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_hard_sphere_hard_shell_py(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere_hard_shell_py_f(scalar q, sasfit_param * param);
scalar sasfit_sq_hard_sphere_hard_shell_py_v(scalar q, sasfit_param * param, int dist);

#include <gsl/gsl_math.h>
#include <gsl/gsl_deriv.h>

//
// add local defines here:
// #define P0 param->p[0]
//

#define R	param->p[0]
#define ETA	param->p[1]

// Rational-function approximation (RFA) of Yuste & Santos: coefficients of Phi(t) = (1+S1 t+S2 t^2+S3 t^3+S4 t^4)/
// (1+L1 t+L2 t^2). 2026-12-13: kept in a local struct (before: param->p[MAXPAR-1..MAXPAR-10], not reentrant).
typedef struct {
    double eta, S1, S2, S3, S4, L1, L2;
} hs_rfa_coef;
void hs_rfa_set(hs_rfa_coef *c, double eta, double zhs, double chi);
scalar hs_rfa_regfunc(scalar q, scalar r_hs, const hs_rfa_coef *c);
scalar hs_rfa_sq(scalar q, scalar r_hs, scalar eta, double (*Z)(double, void *), void *pam);
#endif
