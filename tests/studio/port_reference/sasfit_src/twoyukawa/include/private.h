/* shim: replaces the SASfit private.h of plugin twoyukawa (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_TWOYUKAWA_PRIVATE_H
#define SHIM_TWOYUKAWA_PRIVATE_H
#include <sasfit_shim.h>

double Y_sigma(double s, double Z, double a, double b, double c, double d);
double Y_tau(double s, double Z, double a, double b, double c);
double Y_q(double s, double Z, double a, double b, double c, double d);
double Y_g(double s, double phi, double Z, double a, double b, double c, double d);
double Y_hq(double q, double Z, double K, double v);
double Y_pc(double q, double Z, double K, double phi, double a, double b, double c, double d);
double SqOneYukawa(double q, double Z, double K, double phi, double a, double b, double c, double d);
double Y_LinearEquation_1(double Z, double K, double phi, double a, double b, double c, double d);
double Y_LinearEquation_2(double Z, double K, double phi, double a, double b, double c, double d);
double Y_LinearEquation_3(double Z, double K, double phi, double a, double b, double c, double d);
double Y_NonlinearEquation(double Z, double K, double phi, double a, double b, double c, double d);
int Y_CheckSolution(double Z, double K, double phi, double a, double b, double c, double d);
int Y_SolveEquations(double Z, double K, double phi, double* a, double* b, double* c, double* d, int debug);
int PairCorrelation(double phi, double dq, double* Sq, double* dr, double* gr, int N);
void dfour1(double data[], unsigned long nn, int isign);
double TY_sigma(double s, double Z1, double Z2, double a, double b, double c1, double c2, double d1, double d2);
double TY_tau(double s, double Z1, double Z2, double a, double b, double c1, double c2);
double TY_q(double s, double Z1, double Z2, double a, double b, double c1, double c2, double d1, double d2);
double TY_g(double s, double phi, double Z1, double Z2, double a, double b, double c1, double c2, double d1, double d2);
double TY_hq(double q, double Z, double K, double v);
double TY_pc(double q, double Z1, double Z2,double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double SqTwoYukawa(double q, double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_LinearEquation_1(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_LinearEquation_2(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_LinearEquation_3(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_LinearEquation_4(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_NonlinearEquation_1(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
double TY_NonlinearEquation_2(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
int TY_CheckSolution(double Z1, double Z2, double K1, double K2, double phi, double a, double b, double c1, double c2, double d1, double d2);
void TY_ReduceNonlinearSystem(double Z1, double Z2, double K1, double K2, double phi, int debug);
double TY_Q(double d2);
double TY_V(double d2);
double TY_W(double d2);
double TY_X(double d2);
void TY_SolveLinearEquations(double d1, double d2, double* a, double* b, double* c1, double* c2);
int TY_SolveEquations(double Z1, double Z2, double K1, double K2, double phi, double* a, double* b, double* c1, double* c2, double* d1, double* d2, int debug);
int cpoly(const double *opr, const double *opi, int degree, double *zeror, double *zeroi);
double chop(double x);
scalar sasfit_sq_one_yukawa(scalar q, sasfit_param * param);
scalar sasfit_sq_one_yukawa_f(scalar q, sasfit_param * param);
scalar sasfit_sq_one_yukawa_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_two_yukawa(scalar q, sasfit_param * param);
scalar sasfit_sq_two_yukawa_f(scalar q, sasfit_param * param);
scalar sasfit_sq_two_yukawa_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_two_yukawa_gr(scalar r, sasfit_param * param);
scalar sasfit_sq_two_yukawa_gr_f(scalar q, sasfit_param * param);
scalar sasfit_sq_two_yukawa_gr_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sq_two_yukawa_potential(scalar r, sasfit_param * param);
scalar sasfit_sq_two_yukawa_potential_f(scalar q, sasfit_param * param);
scalar sasfit_sq_two_yukawa_potential_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
/* from the original private.h (needed by sasfit_sq_two_yukawa_gr.c) */
#include <gsl/gsl_spline.h>
#define NR 65536
#ifndef SASFIT_THREAD_LOCAL
#define SASFIT_THREAD_LOCAL __thread
#endif
static SASFIT_THREAD_LOCAL gsl_interp_accel * acc_spline=NULL;
static SASFIT_THREAD_LOCAL gsl_spline * grsteffen_T=NULL;
int twoyukawa_reduced_params(sasfit_param * param, scalar *phi, scalar *Z1, scalar *Z2, scalar *K1, scalar *K2);
#endif
