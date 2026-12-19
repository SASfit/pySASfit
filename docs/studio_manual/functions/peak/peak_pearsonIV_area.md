```{raw} latex
\clearpage
```

(peak_pearsonIV_amplitude)=
(peak_pearsonIV_area)=
# Pearson IV peak

`peak_pearsonIV_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_pearsonIV_area`, `sasfit_peak_pearsonIV_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | PearsonIV Area (group `ff_peak_area_n_z`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_pearsonIV_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Pearson IV peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = k\,(1+z^2)^{-m}e^{-\nu\arctan z},\quad z = \frac{x-x_c}{W} - \frac{\nu}{2m},\quad k = \frac{|\Gamma(m+i\nu/2)/\Gamma(m)|^2}{W\,B(m-\frac12,\frac12)}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: mode | [x] | 0 | (-∞, ∞) |
| 2 | `width` | W: width (scale) | [x] | 0.775 | (0, ∞) |
| 3 | `shape1` | m: shape 1 (tail exponent, > 1/2) | – | 2.4 | (1/2, ∞) |
| 4 | `shape2` | ν: shape 2 (skewness) | – | 0 | (-∞, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_pearsonIV_area_plot.svg
:alt: plot of peak_pearsonIV_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `shape2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | 0 | nan: does not exist |
| variance | 0.3337 | nan / inf: does not exist |
| median | -4.441e-15 |  |
| Bowley skewness | 3.188e-15 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.362 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.9402 | at x = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_pearsonIV_area")
p = f.defaults()[:6]  # [A, center, width, shape1, shape2, backgr] = [1, 0, 0.775, 2.4, 0, 0]
x = np.linspace(-2.867, 2.867, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- ν = 0 is the Pearson VII / Student-t shape; moments of order < 2m − 1 exist.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
