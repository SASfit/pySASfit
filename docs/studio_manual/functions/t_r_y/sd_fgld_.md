```{raw} latex
\clearpage
```

(sd_fgld_)=
# FGLD: flattened generalized logistic distribution

`sd_fgld_` · size distribution · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_sd_fgld_`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `t_r_y` |
| **SASfit menu** | FGLD (group `sd_plugins_try`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_sd_fgld_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Quantile-defined flattened generalized logistic distribution, clipped to [b_l, b_u].

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.


**T-R{Y} family.** These distributions are built with the T-X method: a random variable $T$ is transformed through
the quantile function of $Y$ and the distribution of $R$, $F(x) = F_T\big(Q_Y(F_R(x))\big)$ (written T-R{Y}). In
SASfit they serve as flexible size distributions; most of them are defined by their quantile function.

$$
Q(y) = \alpha + \beta\big[(1-\delta)\ln y - \delta\ln(1-y) + \kappa y\big],\qquad \delta = \frac{\arctan\delta' + \pi/2}{\pi},
$$

$\kappa = 0, \delta = \tfrac12$ is the logistic distribution. Closed mean $\alpha + \beta(2\delta - 1 + \kappa/2)$,
Bowley skewness $(2\delta-1)\ln(4/3)/(\ln 3 + \kappa/2)$ and Moors kurtosis
$(\ln(21/5) + \kappa/2)/(\ln 3 + \kappa/2)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `bl` | b_l: lower clipping bound (f = 0 below) | [x] | 0 | (-∞, ∞) |
| 2 | `bu` | b_u: upper clipping bound (f = 0 above) | [x] | 100 | (-∞, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `kappa` | κ: flattening (≥ 0) | – | 1 | [0, ∞) |
| 5 | `alpha` | α: location | [x] | 10 | (-∞, ∞) |
| 6 | `beta` | β: scale | [x] | 1 | (0, ∞) |
| 7 | `dummy` | not used | – |  | unused |
| 8 | `delta` | δ': skewness, δ = (atan δ' + π/2)/π ∈ (0, 1) | – | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_fgld__plot.svg
:alt: plot of sd_fgld_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `delta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 10.5 | position of the maximum (unclipped shape) |
| mean | 10.5 | nan: does not exist |
| variance | 1.406 | nan / inf: does not exist |
| median | 10.5 |  |
| Bowley skewness | 0 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.21 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_fgld_")
p = f.defaults()[:9]  # [N, bl, bu, dummy, kappa, alpha, beta, dummy, delta] = [1, 0, 100, 0, 1, 10, 1, 0, 0]
x = np.linspace(6.284, 14.72, 200)
y = f.intensity(x, p)  # f(x)
```

## References

1. Flattened generalized logistic distribution (as cited in the SASfit header). [doi:10.1007/s40745-021-00322-3](https://doi.org/10.1007/s40745-021-00322-3)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
