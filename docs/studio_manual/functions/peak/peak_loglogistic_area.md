```{raw} latex
\clearpage
```

(peak_loglogistic_amplitude)=
(peak_loglogistic_area)=
# Log-logistic (Fisk) peak

`peak_loglogistic_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_loglogistic_area`, `sasfit_peak_loglogistic_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | LogLogistic Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_loglogistic_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Log-logistic (Fisk) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{e^{-|z|}}{\sigma\,(x-x_0)\,(1+e^{-|z|})^2},\quad z = \frac{\ln((x-x_0)/\mu)}{\sigma},\qquad x_m = x_0 + \mu\Big(\frac{1-\sigma}{1+\sigma}\Big)^\sigma
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `x0` | x₀: lower end of the support | [x] | -0.25 | (-∞, ∞) |
| 2 | `mu` | μ: scale (median above x₀) | [x] | 1.75 | (0, ∞) |
| 3 | `sigma` | σ: shape (< 1 for a maximum) | – | 0.45 | (0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_loglogistic_area_plot.svg
:alt: plot of peak_loglogistic_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.8813 | position of the maximum |
| mean | 2.255 | nan: does not exist |
| variance | 21.75 | nan / inf: does not exist |
| median | 1.5 |  |
| Bowley skewness | 0.2423 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.476 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.3916 | at x = 0.8814 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_loglogistic_area")
p = f.defaults()[:6]  # [A, x0, mu, sigma, dummy, backgr] = [1, -0.25, 1.75, 0.45, 0, 0]
x = np.linspace(-1.986, 14.17, 200)
y = f.intensity(x, p)  # f(x)
```

## History

- 2026-11-24 (patch 15a_peaks): the mode of the amplitude version ignored the location x₀.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
