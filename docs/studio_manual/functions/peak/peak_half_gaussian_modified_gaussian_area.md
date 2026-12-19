```{raw} latex
\clearpage
```

(peak_half_gaussian_modified_gaussian_area)=
# Half-Gaussian modified Gaussian (skew normal) peak

`peak_half_gaussian_modified_gaussian_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_half_gaussian_modified_gaussian_area`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | half Gaussian modified Gaussian Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_half_gaussian_modified_gaussian_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Half-Gaussian modified Gaussian (skew normal) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area).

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
p(x) = \frac{1}{\sqrt{2\pi}\,\omega}e^{-(x-x_c)^2/2\omega^2}\Big[1 + \mathrm{erf}\Big(\frac{D(x-x_c)}{\sqrt2W\omega}\Big)\Big],\quad \omega = \sqrt{W^2+D^2}
$$

Only the area version exists in the C plugin.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: location | [x] | 0 | (-∞, ∞) |
| 2 | `width` | W: width of the Gaussian | [x] | 0.775 | (0, ∞) |
| 3 | `distortion` | D: width of the half-Gaussian (distortion) | [x] | 1 | (-∞, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `distortion = 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_half_gaussian_modified_gaussian_area_plot.svg
:alt: plot of peak_half_gaussian_modified_gaussian_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `distortion`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.6785 | position of the maximum |
| mean | 0.7979 | nan: does not exist |
| variance | 0.964 | nan / inf: does not exist |
| median | 0.7587 |  |
| Bowley skewness | 0.02839 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.24 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.4127 | at x = 0.6784 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_half_gaussian_modified_gaussian_area")
p = f.defaults()[:6]  # [A, center, width, distortion, dummy, backgr] = [1, 0, 0.775, 1, 0, 0]
x = np.linspace(-2.51, 4.572, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Convolution of a Gaussian with a half-Gaussian = skew-normal distribution with shape D/W. Only the area version exists.

## References

1. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
