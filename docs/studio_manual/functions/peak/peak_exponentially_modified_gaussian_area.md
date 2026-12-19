```{raw} latex
\clearpage
```

(peak_exponentially_modified_gaussian_amplitude)=
(peak_exponentially_modified_gaussian_area)=
# Exponentially modified Gaussian peak

`peak_exponentially_modified_gaussian_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_exponentially_modified_gaussian_area`, `sasfit_peak_exponentially_modified_gaussian_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Exponentially Modified Gaussian Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_exponentially_modified_gaussian_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Exponentially modified Gaussian peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{1}{2|\tau|}\exp\!\Big(\frac{W^2}{2\tau^2} - \frac{x-x_c}{\tau}\Big)\,\mathrm{erfc}\!\Big(\frac{1}{\sqrt2}\Big(\frac{W}{|\tau|} - \frac{x-x_c}{W}\operatorname{sgn}\tau\Big)\Big)
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: centre of the Gaussian | [x] | 0 | (-∞, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `width` | W: standard deviation of the Gaussian | [x] | 0.775 | (0, ∞) |
| 4 | `distortion` | τ: distortion (decay length of the exponential; sign: tail to the right or left) | [x] | 1.1 | (0, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `distortion == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_exponentially_modified_gaussian_area_plot.svg
:alt: plot of peak_exponentially_modified_gaussian_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `distortion`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.6627 | position of the maximum |
| mean | 1.1 | nan: does not exist |
| variance | 1.811 | nan / inf: does not exist |
| median | 0.9147 |  |
| Bowley skewness | 0.09364 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.314 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.3571 | at x = 0.6626 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_exponentially_modified_gaussian_area")
p = f.defaults()[:6]  # [A, center, dummy, width, distortion, backgr] = [1, 0, 0, 0.775, 1.1, 0]
x = np.linspace(-2.938, 7.915, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Convolution of a Gaussian with an exponential decay (chromatography, detector response). The maximum is not at x_c; it is found numerically for the amplitude version.

## History

- 2026-11-27: the C code evaluated exp(…)·(erf(z) ± 1), which cancels on the flank (errors up to 0.4 %); now exp(argument + log erfc).

## References

1. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
