```{raw} latex
\clearpage
```

(sd_fractal_series3)=
# Fractal size distribution (three power laws)

`sd_fractal_series3` · size distribution · plugin `fractal_series`

| | |
|---|---|
| **Function** | `sasfit_sd_fractal_series3`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `fractal_series` |
| **SASfit menu** | size distr.: fractal series3 (group `sd_fractals`, header `sasfit_fractal_series.h`) |
| **C source** | `src/plugins/fractal_series/sasfit_sd_fractal_series3.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Power-law (fractal) number distribution x^−(1+D) between x_min and x_max, three power laws, continuous at the breaks.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = a_i\,\frac{D_i\,x^{-(1+D_i)}}{x_{i-1}^{-D_i} - x_i^{-D_i}},\qquad x_{i-1} < x \le x_i,
$$

on the segments $[x_{\min}, x_{12}], [x_{12}, x_{23}], \dots, [\cdot, x_{\max}]$, 0 outside. Each term integrates
to $a_i$; the $a_i$ are fixed by continuity of $f$ at the breaks and $\sum a_i = N$. A number distribution
$\propto x^{-(1+D)}$ means that the number of objects larger than $x$ scales as $x^{-D}$ (fractal dimension $D$).
Mode $x_{\min}$; closed CDF, quantile and moments.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `xmin` | x_min: lower cut-off | [x] | 1 | (0, ∞) |
| 2 | `fd1` | D₁: exponent of segment 1 | – | 1.5 | (0, ∞) |
| 3 | `x12` | x₁₂: break 1–2 | [x] | 10 | (0, ∞) |
| 4 | `fd2` | D₂: exponent of segment 2 | – | 2.5 | (0, ∞) |
| 5 | `x23` | x₂₃: break 2–3 | [x] | 30 | (0, ∞) |
| 6 | `fd3` | D₃: exponent of segment 3 | – | 1 | (0, ∞) |
| 7 | `xmax` | x_max: upper cut-off | [x] | 100 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `xmin < x12 < x23 < xmax`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_fractal_series3_plot.svg
:alt: plot of sd_fractal_series3
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `fd2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 1 | position of the maximum (unclipped shape) |
| mean | 2.445 | nan: does not exist |
| variance | 11.11 | nan / inf: does not exist |
| median | 1.575 |  |
| Bowley skewness | 0.415 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.727 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_fractal_series3")
p = f.defaults()[:8]  # [N, xmin, fd1, x12, fd2, x23, fd3, xmax] = [1, 1, 1.5, 10, 2.5, 30, 1, 100]
x = np.linspace(0.7, 140, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: continuous piecewise power law N x^-(1+fd_i) on [xmin, xmax] (total N)

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
