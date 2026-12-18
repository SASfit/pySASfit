/* batch 10 peaks: extra declarations for the peak plugin */
#ifndef SHIM_PEAKS_H
#define SHIM_PEAKS_H
#include <gsl/gsl_errno.h>
#include <gsl/gsl_min.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_cdf.h>
#ifndef TRUE
#define TRUE 1
#define FALSE 0
#endif
typedef int logical;
scalar sasfit_gammaln(scalar x);
void sasfit_wofz(scalar *xi, scalar *yi, scalar *u, scalar *v, logical *flag);
#endif
