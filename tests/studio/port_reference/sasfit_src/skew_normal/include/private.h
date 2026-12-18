/* shim: replaces the SASfit private.h of plugin skew_normal (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_SKEW_NORMAL_PRIVATE_H
#define SHIM_SKEW_NORMAL_PRIVATE_H
#include <sasfit_shim.h>

static double alnorm(double x, int upper);
static void owen_values(int *n_data, double *h, double *a, double *t);
static double tfn(double x, double fx);
static double tha(double h1, double h2, double a1, double a2);
static scalar phi(scalar x);
static scalar PHI(scalar x);
static scalar skewness(sasfit_param *param);
static scalar m0(sasfit_param *param);
scalar sasfit_sd_skew_normal_mode(scalar x, sasfit_param * param);
scalar sasfit_sd_skew_normal_mean(scalar x, sasfit_param * param);
scalar sasfit_sd_skew_normal(scalar x, sasfit_param * param);
scalar sasfit_sd_skew_normal_f(scalar x, sasfit_param * param);
scalar sasfit_sd_skew_normal_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
