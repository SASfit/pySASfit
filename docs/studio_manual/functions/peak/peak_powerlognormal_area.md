```{raw} latex
\clearpage
```

(peak_powerlognormal_area)=
# Power log-normal peak

`peak_powerlognormal_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_powerlognormal_area`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | power LogNormal Area (group `ff_peak_area_n_z`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_powerlognormal_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Power log-normal peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area).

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
p(x) = \frac{p}{z\,\sigma s}\,\varphi\!\Big(\frac{\ln z}{s}\Big)\,\Phi\!\Big(-\frac{\ln z}{s}\Big)^{p-1},\quad z = \frac{x-X_0}{\sigma} > 0
$$

Only the area version exists in the C plugin.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `location` | X₀: lower end of the support | [x] | 0 | (-∞, ∞) |
| 2 | `width` | σ: scale | [x] | 0.775 | (0, ∞) |
| 3 | `shape` | s: shape of the log-normal | – | 0.9 | (0, ∞) |
| 4 | `p` | p: power | – | 1.1 | (0, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma = 0`
- error if `shape = 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_powerlognormal_area_plot.svg
:alt: plot of peak_powerlognormal_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `p`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.3352 | position of the maximum |
| mean | 1.051 | nan: does not exist |
| variance | 1.246 | nan / inf: does not exist |
| median | 0.7201 |  |
| Bowley skewness | 0.2845 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.44 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.9248 | at x = 0.3353 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_powerlognormal_area")
p = f.defaults()[:6]  # [A, location, width, shape, p, backgr] = [1, 0, 0.775, 0.9, 1.1, 0]
x = np.linspace(-0.8435, 7.017, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- p = 1 is the log-normal. Only the area version exists.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
