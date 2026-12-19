```{raw} latex
\clearpage
```

(ff_smoothed_symm_trapez_ampl)=
(ff_smoothed_symm_trapez_area)=
# Smoothed symmetric trapezoidal peak

`ff_smoothed_symm_trapez_area` · form factor · plugin `peak_trapezoidal`

| | |
|---|---|
| **Function** | `sasfit_ff_smoothed_symm_trapez_area`, `sasfit_ff_smoothed_symm_trapez_ampl`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `peak_trapezoidal` |
| **SASfit menu** | smoothed symm. trapez. (Area) (group `ff_peak_area`, header `sasfit_peak_trapezoidal.h`) |
| **C source** | `src/plugins/peak_trapezoidal/sasfit_ff_smoothed_symm_trapez_area.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Smoothed symmetric trapezoidal peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

## Mathematics

**Area and amplitude versions.** Every peak shape is a normalised density $p(x)$ ($\int p\,\mathrm dx = 1$). The
*area* version is

$$
f(x) = y_0 + A\,p(x),
$$

so that $A$ is the area above the background $y_0$ (`backgr`, `c0` or `y0`); the *amplitude* version is
$f(x) = y_0 + A\,p(x)/p(x_m)$ with the mode $x_m$, so that $A$ is the height of the maximum above the background.
The two versions are documented on this page; where the C plugin has only one of them, only that one exists.

**Statistics.** The statistics function `_v(u, p, dist)` of the ports returns, for the selectors of SASfit's
`sasfit_dist`, the type (1 quantile- or 3 density-defined), the quantile $Q(y)$, the quantile density, $p(x)$,
the cumulative $F(x)$, mode, mean, variance, median, Bowley skewness and Moors kurtosis of the normalised shape
(without $A$ and $y_0$; the C plugins return 0 for most of them). The values for the default parameters are listed
under *Characteristic values*.

**Shape.**

$$
p = \mathrm{box}(w_1) \ast \mathrm{box}(w_2) \ast N(0,\sigma^2):\quad p(x) = \frac{\Psi(u+a+b)-\Psi(u+a-b)-\Psi(u-a+b)+\Psi(u-a-b)}{w_1w_2},\ u = x-x_c,\ a = \tfrac{w_1}2,\ b = \tfrac{w_2}2
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: centre | [x] | 0.5 | (-∞, ∞) |
| 2 | `w1` | w₁: width of the first box | [x] | 0.4 | (0, ∞) |
| 3 | `w2` | w₂: width of the second box | [x] | 0.2 | (0, ∞) |
| 4 | `sigma` | σ: Gaussian smoothing | [x] | 0.05 | [0, ∞) |
| 5 | `c0` | c₀: background | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_smoothed_symm_trapez_area_plot.svg
:alt: plot of ff_smoothed_symm_trapez_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.5 | position of the maximum |
| mean | 0.5 | nan: does not exist |
| variance | 0.01917 | nan / inf: does not exist |
| median | 0.5 |  |
| Bowley skewness | 0 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.13 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 2.489 | at x = 0.5 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_smoothed_symm_trapez_area")
p = f.defaults()[:6]  # [A, center, w1, w2, sigma, c0] = [1, 0.5, 0.4, 0.2, 0.05, 0]
x = np.linspace(0.0745, 0.9255, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Ψ(t) = tΦ(t/σ) + σφ(t/σ), the second antiderivative of the Gaussian. The convolution of two boxes is a trapezoid with plateau |w₁ − w₂| and edges min(w₁, w₂); variance (w₁² + w₂²)/12 + σ².

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
