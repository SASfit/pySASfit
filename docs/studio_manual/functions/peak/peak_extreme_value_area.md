```{raw} latex
\clearpage
```

(peak_extreme_value_amplitude)=
(peak_extreme_value_area)=
# Extreme value (Gumbel) peak

`peak_extreme_value_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_extreme_value_area`, `sasfit_peak_extreme_value_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Extreme Value Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_extreme_value_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Extreme value (Gumbel) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac1W\exp\!\big(-e^{-z} - z\big),\quad z = \frac{x-x_c}{W},\qquad x_m = x_c
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: mode | [x] | 0 | (-∞, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `width` | W: width (scale) | [x] | 0.775 | (0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_extreme_value_area_plot.svg
:alt: plot of peak_extreme_value_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `width`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | 0.4473 | nan: does not exist |
| variance | 0.988 | nan / inf: does not exist |
| median | 0.284 |  |
| Bowley skewness | 0.1184 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.278 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.4747 | at x = 7.817e-05 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_extreme_value_area")
p = f.defaults()[:6]  # [A, center, dummy, width, dummy, backgr] = [1, 0, 0, 0.775, 0, 0]
x = np.linspace(-2.243, 5.381, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Skewed to the right; mean x_c + γ_E W, variance π²W²/6.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
