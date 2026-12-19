```{raw} latex
\clearpage
```

(peak_gaussian_lorentzian_cross_product_amplitude)=
(peak_gaussian_lorentzian_cross_product_area)=
# Gaussian–Lorentzian cross-product peak

`peak_gaussian_lorentzian_cross_product_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_gaussian_lorentzian_cross_product_area`, `sasfit_peak_gaussian_lorentzian_cross_product_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Gaussian-Lorentzian Cross-Product Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_gaussian_lorentzian_cross_product_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Gaussian–Lorentzian cross-product peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{1}{N}\,\frac{1}{(1+sz^2)\,\exp\!\big((1-s)z^2/2\big)},\quad z = \frac{x-x_c}{W},\quad N = \frac{\pi W}{\sqrt s}\,\mathrm{erfcx}\sqrt{\frac{1-s}{2s}}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: centre | [x] | 0 | (-∞, ∞) |
| 2 | `width` | W: width | [x] | 0.775 | (0, ∞) |
| 3 | `shape` | s: shape, 0 Gaussian … 1 Lorentzian | – | 0.45 | [0, 1] |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `width == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_gaussian_lorentzian_cross_product_area_plot.svg
:alt: plot of peak_gaussian_lorentzian_cross_product_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `shape`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | -5.551e-17 | nan: does not exist |
| variance | 0.6094 | nan / inf: does not exist |
| median | -6.661e-16 |  |
| Bowley skewness | 5.072e-16 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.29 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.5561 | at x = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_gaussian_lorentzian_cross_product_area")
p = f.defaults()[:6]  # [A, center, width, shape, dummy, backgr] = [1, 0, 0.775, 0.45, 0, 0]
x = np.linspace(-3.028, 3.028, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- s = 0: Gaussian with standard deviation W (N = √(2π) W); s = 1: Lorentzian with HWHM W.

## History

- 2026-11-24 (patch 15a_peaks): the background was missing.

## References

1. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
