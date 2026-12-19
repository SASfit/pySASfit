```{raw} latex
\clearpage
```

(peak_weibull_amplitude)=
(peak_weibull_area)=
# Weibull peak

`peak_weibull_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_weibull_area`, `sasfit_peak_weibull_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Weibull Area (group `ff_peak_area_n_z`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_weibull_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Weibull peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac sW\,z^{s-1}e^{-z^s},\quad z = \frac{x-x_c}{W} + \Big(\frac{s-1}{s}\Big)^{1/s} \ge 0,\qquad x_m = x_c
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: mode | [x] | 0 | (-∞, ∞) |
| 2 | `width` | W: width (scale) | [x] | 0.775 | (0, ∞) |
| 3 | `shape` | s: shape (> 1 for a maximum) | – | 3.1 | (0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_weibull_area_plot.svg
:alt: plot of peak_weibull_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `shape`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | 0.009585 | nan: does not exist |
| variance | 0.05983 | nan / inf: does not exist |
| median | 0.005079 |  |
| Bowley skewness | 0.007192 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.208 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 1.561 | at x = 5.994e-06 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_weibull_area")
p = f.defaults()[:6]  # [A, center, width, shape, dummy, backgr] = [1, 0, 0.775, 3.1, 0, 0]
x = np.linspace(-0.7517, 0.8708, 200)
y = f.intensity(x, p)  # f(x)
```

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
