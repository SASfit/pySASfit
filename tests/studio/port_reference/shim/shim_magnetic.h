/* batch 10 / magnetic: shim declarations */
#ifndef SHIM_MAGNETIC_H
#define SHIM_MAGNETIC_H
void mag_intde(double (*f)(double, void *), double a, double b, double *aw, double *i, double *err, void *p);
#endif
