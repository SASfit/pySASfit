```{raw} latex
\clearpage
```

(ff_fractal_series2)=
(ff_fractal_series3)=
(ff_fractal_series1)=
# Polydisperse Lorentzian (fractal series) form factor

`ff_fractal_series1` · form factor · plugin `fractal_series`

| | |
|---|---|
| **Function** | `sasfit_ff_fractal_series1`, `sasfit_ff_fractal_series2`, `sasfit_ff_fractal_series3` |
| **Type** | form factor |
| **Plugin** | `fractal_series` |
| **SASfit menu** | fractal series1 (group `ff_fractals`, header `sasfit_fractal_series.h`) |
| **C source** | `src/plugins/fractal_series/sasfit_ff_fractal_series1.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Scattering of a population of scatterers with Lorentzian-squared (exponential-correlation) form factors whose sizes follow one, two or three power-law size distributions, giving surface- or mass-fractal-like power laws between the cut-offs.

## Mathematics

$$
I(q) = \int_{x_{\min}}^{x_{\max}}SD(x)\,\frac{x^6}{(1+q^2x^2)^2}\,\mathrm dx,
$$

with the power-law size distribution $SD \propto x^{-1-fd}$ of {ref}`sd_fractal_series1` (one piece), or two
(`ff_fractal_series2`: x_min, fd₁, x₁₂, fd₂, x_max) or three (`ff_fractal_series3`) pieces that are continuous at the
break points, with total amplitude N. The integral is computed directly (the C code uses closed forms for
fd = 1…8, series and ₂F₁).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: amplitude | – | 1 | ℝ |
| 1 | `Rg_min` | R_g,min: lower size cut-off | nm | 1 | (0, ∞) |
| 2 | `fd1` | fd₁: exponent of the size distribution x^(−1−fd) | – | 2 | ℝ |
| 3 | `Rg_max` | R_g,max: upper size cut-off | nm | 100 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fractal_series1_plot.svg
:alt: plot of ff_fractal_series1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `fd1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.000e+07 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 200 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.948 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fractal_series1")
p = f.defaults()[:4]  # [N, Rg_min, fd1, Rg_max] = [1, 1, 2, 100]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sd_fractal_series1`, {ref}`ff_massfractexp`
