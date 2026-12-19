```{raw} latex
\clearpage
```

(peak_gaussian_lorentzian_sum_amplitude)=
(peak_gaussian_lorentzian_sum_area)=
# Gaussian–Lorentzian sum (pseudo-Voigt) peak

`peak_gaussian_lorentzian_sum_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_gaussian_lorentzian_sum_area`, `sasfit_peak_gaussian_lorentzian_sum_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Gaussian-Lorentzian Sum Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_gaussian_lorentzian_sum_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Gaussian–Lorentzian sum (pseudo-Voigt) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = s\,\frac{2\sqrt{\ln2}}{\sqrt\pi\,W}e^{-4\ln2\,z^2} + (1-s)\,\frac{2}{\pi W}\,\frac{1}{1+4z^2},\quad z = \frac{x-x_c}{W}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: centre | [x] | 0 | (-∞, ∞) |
| 2 | `width` | W: full width at half maximum of both parts | [x] | 0.775 | (0, ∞) |
| 3 | `shape` | s: Gaussian fraction (1 Gaussian, 0 Lorentzian) | – | 0.5 | [0, 1] |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `width == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_gaussian_lorentzian_sum_area_plot.svg
:alt: plot of peak_gaussian_lorentzian_sum_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `shape`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | inf | nan: does not exist |
| variance | nan | nan / inf: does not exist |
| median | 0 |  |
| Bowley skewness | 9.957e-17 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.475 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 1.017 | at x = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_gaussian_lorentzian_sum_area")
p = f.defaults()[:6]  # [A, center, width, shape, dummy, backgr] = [1, 0, 0.775, 0.5, 0, 0]
x = np.linspace(-4.349, 4.349, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Both parts have the same FWHM W, so the sum has FWHM W as well.

## References

1. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
