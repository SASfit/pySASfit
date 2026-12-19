```{raw} latex
\clearpage
```

(sd_p_guwelop)=
# GUWELOP size distribution

`sd_p_guwelop` · size distribution · plugin `guwelop`

| | |
|---|---|
| **Function** | `sasfit_sd_p_guwelop`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `guwelop` |
| **SASfit menu** | GUWELOP (group `sd_plugins_try`, header `sasfit_guwelop.h`) |
| **C source** | `src/plugins/guwelop/sasfit_sd_p_guwelop.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Generalised Weibull–Lomax–Poisson type (GUWELOP) distribution as size distribution, clipped to [b_l, b_u].

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
F(x) = 1 - \frac{\exp\!\big(\theta\,(1 - e^{-b(x)})\big) - 1}{e^\theta - 1},\qquad
b(x) = \frac{\beta}{\big(e^{(x/\lambda)^\alpha} - 1\big)^{1/\gamma}},\qquad x > 0,
$$

$p = F'$; the quantile has a closed form. $f(x) = N p(x)$ inside $[b_l, b_u]$, 0 outside. The same $F$ defines the
GUWELOP radial profiles $\eta(x) = N(1 - F(x))$ of the guwelop form factors.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `bl` | b_l: lower clipping bound (f = 0 below) | [x] | 0 | [0, ∞) |
| 2 | `bu` | b_u: upper clipping bound (f = 0 above) | [x] | 200 | [0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `theta` | θ: Poisson parameter (≠ 0) | – | 1 | (-∞, ∞) |
| 5 | `alpha` | α: Weibull exponent | – | 2 | (0, ∞) |
| 6 | `beta` | β: scale of the inner term | – | 1 | (0, ∞) |
| 7 | `gamma` | γ: exponent of the inner term | – | 1 | (0, ∞) |
| 8 | `lambda` | λ: scale | [x] | 10 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `theta != 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_p_guwelop_plot.svg
:alt: plot of sd_p_guwelop
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 7.068 | position of the maximum (unclipped shape) |
| mean | 9.179 | nan: does not exist |
| variance | 11.75 | nan / inf: does not exist |
| median | 8.424 |  |
| Bowley skewness | 0.1758 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.296 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_p_guwelop")
p = f.defaults()[:9]  # [N, bl, bu, dummy, theta, alpha, beta, gamma, lambda] = [1, 0, 200, 0, 1, 2, 1, 1, 10]
x = np.linspace(1.554, 25.26, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: GUWELOP size distribution (quantile defined), clipped to [bl, bu]

## History

- 2026-11-24: nan (inf/inf) in the far tail of the density.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
