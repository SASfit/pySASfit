```{raw} latex
\clearpage
```

(peak_gex_amplitude)=
(peak_gex_area)=
# GEX (generalized exponential) peak

`peak_gex_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_gex_area`, `sasfit_peak_gex_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | GEX Area (group `ff_peak_area_generalized`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_gex_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

GEX (generalized exponential) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{|\beta|}{\gamma\,\Gamma\big(\frac{\lambda+2}{\beta}\big)}\Big(\frac{x-X_0}{\gamma}\Big)^{\lambda+1}e^{-((x-X_0)/\gamma)^\beta},\quad \gamma = (x_m-X_0)\Big(\frac{\lambda+1}{\beta}\Big)^{-1/\beta}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `mode` | x_m: mode | [x] | 1 | (0, ∞) |
| 2 | `X0` | X₀: lower end of the support | [x] | -0.1 | (-∞, ∞) |
| 3 | `beta` | β: exponent | – | 1.8 | (0, ∞) |
| 4 | `lambda` | λ: power of the rising flank | – | 1 | (-∞, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `X0>=XMODE, X0-XMODE`
- error if `beta == 0`
- error if `(lambda+2)/beta < 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_gex_area_plot.svg
:alt: plot of peak_gex_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `beta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 1 | position of the maximum |
| mean | 1.182 | nan: does not exist |
| variance | 0.319 | nan / inf: does not exist |
| median | 1.125 |  |
| Bowley skewness | 0.06762 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.218 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.7113 | at x = 1 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_gex_area")
p = f.defaults()[:6]  # [A, mode, X0, beta, lambda, backgr] = [1, 1, -0.1, 1.8, 1, 0]
x = np.linspace(-0.3716, 3.48, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The chromatographic GEX function = generalized gamma distribution, parametrised by its mode.

## References

1. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
