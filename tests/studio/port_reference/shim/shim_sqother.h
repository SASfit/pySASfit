/* batch 10 sqother: shim declarations */
#ifndef SHIM_SQOTHER_H
#define SHIM_SQOTHER_H
void w_of_z_e(double x, double y, double *re, double *im);   /* Faddeeva w(x + i y) */
scalar sasfit_sq_one_yukawa(scalar q, sasfit_param *param);   /* sqliquid (weak stub here) */
scalar PS3_EXP_SD(scalar q, sasfit_param *param);             /* thin_objects/sasfit_ao_utils.c */
#endif
