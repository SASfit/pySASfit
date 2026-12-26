```{raw} latex
\clearpage
```

(ff_ornstein_zernike)=
# Ornstein–Zernike (Lorentzian)

`ff_ornstein_zernike` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_ornstein_zernike` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | Ornstein-Zernike (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_ornstein_zernike.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-13. |

## Description

Lorentzian scattering of concentration fluctuations with correlation length ξ: semidilute polymer solutions, gels and fluids near a critical point.

## Sketch

:::{image} fig/ff_ornstein_zernike_sketch.svg
:alt: sketch of Ornstein–Zernike (Lorentzian)
:width: 360px
:::

## Mathematics

$$
I(q) = \frac{I_0}{1 + q^2\xi^2},
$$

the Fourier transform of the correlation function $\gamma(r) \propto e^{-r/\xi}/r$; at high q, $I \propto q^{-2}$
(Gaussian chains).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | I₀: forward intensity | – | 1 | ℝ |
| 1 | `xi` | ξ: correlation length | nm | 5 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ornstein_zernike_plot.svg
:alt: plot of ff_ornstein_zernike
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `xi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 8.66 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.95 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ornstein_zernike")
p = f.defaults()[:2]  # [I0, xi] = [1, 5]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Ornstein, L. S. & Zernike, F. (1914). Accidental deviations of density and opalescence at the critical point of a single substance. Proc. Akad. Sci. Amsterdam 17, 793–806.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_g_dab`, {ref}`ff_broad_peak`, {ref}`ff_js_polymer_cor_length`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_polymer_cor_length` with m = 2 is {ref}`ff_ornstein_zernike`.

The same model in other packages:

- SasView `lorentz`: same model
- Jscatter ff.ornsteinZernike, sf.criticalSystem: same model
