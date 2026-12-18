/* shim: replaces the SASfit private.h of plugin parallel_epiped (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_PARALLEL_EPIPED_PRIVATE_H
#define SHIM_PARALLEL_EPIPED_PRIVATE_H
#include <sasfit_shim.h>
#define sinc pe_sinc /* port_reference only: global name clash in the combined library */
/* port_reference only: SASfit's spherical-average strategy selection (never the cubature branch here) */
#define SPHAVG_HCUBATURE 9201
#define SPHAVG_PCUBATURE 9202
#define SPHAVG_MC_MISER 9203
#define SPHAVG_MC_VEGAS 9204
#define SPHAVG_MC_PLAIN 9205
#define GSL_MC_MISER 9211
#define GSL_MC_VEGAS 9212
#define GSL_MC_PLAIN 9213
int sasfit_get_sphavg_strategy(void);
void sasfit_copy_param(sasfit_param *dst, scalar *p);

scalar sasfit_ff_parallelepiped_abc(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_parallelepiped_abc1_Pnu(scalar x, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc1(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc1_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc1_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_parallelepiped_abc2_Pnu(scalar x, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc2(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc2_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc2_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_parallelepiped_abc3_Pnu(scalar x, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc3(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc3_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_abc3_v(scalar q, sasfit_param * param, int dist);
scalar sinc(scalar x);
scalar KernelSphAvg_F(scalar theta, scalar phi , sasfit_param * param);
scalar KernelSphAvg_P(scalar theta, scalar phi , sasfit_param * param);
scalar Kernel_P(const double *gam , void * pam);
int K_cubature(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
scalar K_SphAvg_P(const double *x, size_t ndim, void *pam);
scalar sasfit_sd_LogNorm(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
#define A	param->p[0]
#define B	param->p[1]
#define C	param->p[2]
#define SIGMA param->p[3]
#define ETA	param->p[4]
#define Q	param->p[MAXPAR-1]
#define ALPHA	param->p[MAXPAR-2]
#define BETA	param->p[MAXPAR-3]
#define NUA 	param->p[MAXPAR-4]
#define NUB 	param->p[MAXPAR-5]
#define NUC 	param->p[MAXPAR-6]
#define NUDIM 	param->p[MAXPAR-7]

scalar sinc(scalar);
scalar Kernel_P(const double *, void *);
scalar KernelSphAvg_P(scalar, scalar, sasfit_param *);
scalar KernelSphAvg_F(scalar, scalar, sasfit_param *);
int K_cubature(unsigned , const double *, void *, unsigned , double *);
scalar K_SphAvg_P(const double *, size_t, void *);
#endif
