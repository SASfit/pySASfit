```{raw} latex
\clearpage
```

(sd_akima8)=
# Size distribution from an Akima spline through 8 nodes

`sd_akima8` · size distribution · plugin `spline`

| | |
|---|---|
| **Function** | `sasfit_sd_akima8`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `spline` |
| **SASfit menu** | Akima8 (SD) (group `sd_plugins`, header `sasfit_spline.h`) |
| **C source** | `src/plugins/spline/sasfit_sd_akima8.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Free-form size distribution: Akima's local interpolation (little overshoot, continuous first derivative) through 8 equidistant nodes between x_min and x_max, zero at both ends.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

**Nodes.** The ten knots are $x_i = x_{\min} + i\,(x_{\max} - x_{\min})/9$, $i = 0 \dots 9$, with the values
$0, y_1, \dots, y_8, 0$; the GSL interpolation of type *akima* through them is $f(x)$ for
$x_{\min} \le x \le x_{\max}$ and 0 outside.

**Normalisation.** The spline is *not* normalised: the number density is its integral $N = \int f\,\mathrm dx$.
PROBABILITY of `_v` is the spline itself, CUMULATIVE its integral; the other statistics refer to the normalised
spline (meaningful for a non-negative spline).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xmin` | x_min: start of the spline (f = 0 there) | [x] | 0 | [0, ∞) |
| 1 | `xmax` | x_max: end of the spline (f = 0 there) | [x] | 100 | [0, ∞) |
| 2 | `y1` | y1: value at the node x_min + 1(x_max − x_min)/9 | [N]/[x] | 0.3 | (-∞, ∞) |
| 3 | `y2` | y2: value at the node x_min + 2(x_max − x_min)/9 | [N]/[x] | 0.8 | (-∞, ∞) |
| 4 | `y3` | y3: value at the node x_min + 3(x_max − x_min)/9 | [N]/[x] | 1 | (-∞, ∞) |
| 5 | `y4` | y4: value at the node x_min + 4(x_max − x_min)/9 | [N]/[x] | 0.8 | (-∞, ∞) |
| 6 | `y5` | y5: value at the node x_min + 5(x_max − x_min)/9 | [N]/[x] | 0.5 | (-∞, ∞) |
| 7 | `y6` | y6: value at the node x_min + 6(x_max − x_min)/9 | [N]/[x] | 0.3 | (-∞, ∞) |
| 8 | `y7` | y7: value at the node x_min + 7(x_max − x_min)/9 | [N]/[x] | 0.15 | (-∞, ∞) |
| 9 | `y8` | y8: value at the node x_min + 8(x_max − x_min)/9 | [N]/[x] | 0.05 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `xmin < xmax`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_akima8_plot.svg
:alt: plot of sd_akima8
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `y4`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 43.54 | numerically (includes the clipping and extra weights) |
| mode | 31.87 | position of the maximum (unclipped shape) |
| mean | 39.3 | nan: does not exist |
| variance | 323.9 | nan / inf: does not exist |
| median | 37.13 |  |
| Bowley skewness | 0.09848 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.251 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_akima8")
p = f.defaults()[:10]  # [xmin, xmax, y1, y2, y3, y4, y5, y6, y7, y8] = [0, 100, 0.3, 0.8, 1, 0.8, 0.5, 0.3, 0.15, 0.05]
x = np.linspace(0, 101.8, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- If x_min > x_max the C code returns 0 everywhere (the bounds are checked before they are sorted).
- Port notes: spline as size distribution (not normalised: N = its integral, PROBABILITY = the spline, CUMULATIVE = its integral); statistics of the normalised spline (meaningful for a non-negative spline)

## References

1. Akima, H. (1970). A new method of interpolation and smooth curve fitting based on local procedures. J. ACM 17, 589–602. [doi:10.1145/321607.321609](https://doi.org/10.1145/321607.321609)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
