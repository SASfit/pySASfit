```{raw} latex
\clearpage
```

(ff_cv)=
(ff_cv2)=
(ff_polynom)=
# Polynomial and cusp-like empirical functions

`ff_polynom` · form factor · plugin `polynom`

| | |
|---|---|
| **Function** | `sasfit_ff_polynom`, `sasfit_ff_cv`, `sasfit_ff_cv2` |
| **Type** | form factor |
| **Plugin** | `polynom` |
| **SASfit menu** | polynom (group `ff_sans`, header `sasfit_polynom.h`) |
| **C source** | `src/plugins/polynom/sasfit_ff_polynom.c` |
| **Python port** | `pysasfit.studio.ports.misc` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-13. |

## Description

Empirical helper functions: a polynomial of 4th order in q (background or correction terms) and two V-shaped functions (ff_cv, ff_cv2) for calibration or minimum fitting.

## Mathematics

* `ff_polynom`: $I = p_0 + p_1q + p_2q^2 + p_3q^3 + p_4q^4$;
* `ff_cv` (m, x₀): $I = |m(q - x_0)|$;
* `ff_cv2` (I_bckgr, x_min, I_scaling): $I = I_{\rm bckgr} + I_{\rm scaling}(q - x_{\min})^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `p0` | p₀ | – | 1 | ℝ |
| 1 | `p1` | p₁ | nm | 0 | ℝ |
| 2 | `p2` | p₂ | nm² | 0 | ℝ |
| 3 | `p3` | p₃ | nm³ | 0 | ℝ |
| 4 | `p4` | p₄ | nm⁴ | 0 | ℝ |

The plots and numbers below use the defaults with `p2` = -0.5, `p4` = 0.1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polynom_plot.svg
:alt: plot of ff_polynom
:width: 560px
:::

Computed with the Python port for the default parameters.

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_polynom")
p = f.defaults()[:5]  # [p0, p1, p2, p3, p4] = [1, 0, 0, 0, 0]
p[2] = -0.5  # p2, as in the plots
p[4] = 0.1  # p4, as in the plots
x = np.linspace(0, 2, 200)
y = f.intensity(x, p)  # f(x)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_akima8`
