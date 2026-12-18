/* batch 10 sdists shim (2026-11-24): erfcx */
#include <math.h>
double erfcx(double x)
{
    double x2, s;
    if (x < 25.0) return exp(x * x) * erfc(x);
    /* asymptotic series 1/(x sqrt(pi)) (1 - 1/(2x^2) + 3/(4x^4) - 15/(8x^6) + 105/(16x^8)) */
    x2 = 1.0 / (x * x);
    s = 1.0 - 0.5 * x2 * (1.0 - 1.5 * x2 * (1.0 - 2.5 * x2 * (1.0 - 3.5 * x2)));
    return s / (x * sqrt(M_PI));
}
