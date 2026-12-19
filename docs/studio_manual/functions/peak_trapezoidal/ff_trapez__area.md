```{raw} latex
\clearpage
```

(ff_trapez__ampl_)=
(ff_trapez__area)=
# Trapezoidal peak

`ff_trapez__area` · form factor · plugin `peak_trapezoidal`

| | |
|---|---|
| **Function** | `sasfit_ff_trapez__area`, `sasfit_ff_trapez__ampl_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `peak_trapezoidal` |
| **SASfit menu** | trapez. (Area) (group `ff_peak_area`, header `sasfit_peak_trapezoidal.h`) |
| **C source** | `src/plugins/peak_trapezoidal/sasfit_ff_trapez__area.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Trapezoidal peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = u\cdot\begin{cases}(x-\alpha)/(\beta-\alpha) & \alpha \le x < \beta\\ 1 & \beta \le x < \gamma\\ (\delta-x)/(\delta-\gamma) & \gamma \le x < \delta\end{cases},\quad u = \frac{2}{\delta+\gamma-\beta-\alpha}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `alpha` | α: start of the rising edge | [x] | 0.1 | (-∞, ∞) |
| 2 | `beta` | β: start of the plateau | [x] | 0.3 | (-∞, ∞) |
| 3 | `gamma` | γ: end of the plateau | [x] | 0.6 | (-∞, ∞) |
| 4 | `delta` | δ: end of the falling edge | [x] | 1 | (-∞, ∞) |
| 5 | `c0` | c₀: background | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `alpha>=beta`
- error if `beta>=gamma`
- error if `gammma>=delta`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_trapez__area_plot.svg
:alt: plot of ff_trapez__area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `beta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.45 | position of the maximum |
| mean | 0.5083 | nan: does not exist |
| variance | 0.03826 | nan / inf: does not exist |
| median | 0.5 |  |
| Bowley skewness | 0.01182 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.093 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 1.667 | at x = 0.3 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_trapez__area")
p = f.defaults()[:6]  # [A, alpha, beta, gamma, delta, c0] = [1, 0.1, 0.3, 0.6, 1, 0]
x = np.linspace(0.00155, 1.087, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- α < β < γ < δ.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
