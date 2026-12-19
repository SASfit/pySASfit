```{raw} latex
\clearpage
```

(peak_powernormal_area)=
# Power normal peak

`peak_powernormal_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_powernormal_area`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | power Normal Area (group `ff_peak_area_n_z`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_powernormal_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Power normal peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area).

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
p(x) = \frac{p}{\sigma}\,\varphi(z)\,\Phi(-z)^{p-1},\quad z = \frac{x-X_0}{\sigma}
$$

Only the area version exists in the C plugin.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `location` | X₀: location | [x] | 0 | (-∞, ∞) |
| 2 | `width` | σ: scale | [x] | 0.775 | (0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `shape` | p: power | – | 1.1 | (0, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma = 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_powernormal_area_plot.svg
:alt: plot of peak_powernormal_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `shape`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | -0.05818 | position of the maximum |
| mean | -0.06572 | nan: does not exist |
| variance | 0.5678 | nan / inf: does not exist |
| median | -0.06325 |  |
| Bowley skewness | -0.002266 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.234 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.5299 | at x = -0.05808 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_powernormal_area")
p = f.defaults()[:6]  # [A, location, width, dummy, shape, backgr] = [1, 0, 0.775, 0, 1.1, 0]
x = np.linspace(-2.775, 2.613, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- p = 1 is a Gaussian; Φ the normal cumulative. Only the area version exists.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
