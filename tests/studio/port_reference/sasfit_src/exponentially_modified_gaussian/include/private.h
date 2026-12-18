/* shim: replaces the SASfit private.h of plugin exponentially_modified_gaussian (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_EXPONENTIALLY_MODIFIED_GAUSSIAN_PRIVATE_H
#define SHIM_EXPONENTIALLY_MODIFIED_GAUSSIAN_PRIVATE_H
#include <sasfit_shim.h>

static scalar CDFnormal(scalar x, scalar mu, scalar sigma);
static scalar fpdf1(scalar x, sasfit_param *param);
static scalar fpdf2(scalar x, sasfit_param *param);
static scalar fpdf3(scalar x, sasfit_param *param);
scalar sasfit_sd_exponentially_modified_gaussian(scalar x, sasfit_param * param);
scalar sasfit_sd_exponentially_modified_gaussian_f(scalar x, sasfit_param * param);
scalar sasfit_sd_exponentially_modified_gaussian_v(scalar q, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
