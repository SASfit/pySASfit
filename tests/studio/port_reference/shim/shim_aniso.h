/* batch 10 / aniso: shim declarations (sasfit_hankel of sasfit_common, used by test_hankel_gdab) */
#ifndef SHIM_ANISO_H
#define SHIM_ANISO_H
scalar sasfit_hankel(scalar nu, scalar (*f)(scalar, void *), scalar x, void *param);
#endif
