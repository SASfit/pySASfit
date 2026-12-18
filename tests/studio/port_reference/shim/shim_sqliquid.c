/* sqliquid shim (batch 10): weak fall-backs for functions of plugins of other sub-batches */
#include <sasfit_shim.h>
/* sq_1d (sub-batch sqother) defines the real one; without it clusteryukawa returns NaN */
__attribute__((weak)) scalar sasfit_sq_paracrystal_1d_random(scalar q, sasfit_param *param) { (void)q; (void)param; return NAN; }
