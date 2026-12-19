```{raw} latex
\clearpage
```

(sd_egu_w_l)=
# EGu-W{L}: exponentiated Gumbel–Weibull{logistic} distribution

`sd_egu_w_l` · size distribution · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_sd_egu_w_l`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `t_r_y` |
| **SASfit menu** | EGu-W{L} (group `sd_plugins_try`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_sd_egu_w_l.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

T-R{Y} distribution on x > 0 with Weibull-type core and Gumbel/logistic generator.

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
F(x) = 1 - (1-t)^\beta,\qquad t = \exp\!\Big(-e^{k/c}\,\big(e^{(x/\lambda)^\alpha} - 1\big)^{-1/c}\Big),\qquad x > 0,
$$

$p = F'$, closed quantile.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `bl` | b_l: not used (no clipping) | – | 0 | (-∞, ∞) |
| 2 | `bu` | b_u: not used (no clipping) | – | 100 | (-∞, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `k` | k: location of the generator | – | 1 | (0, ∞) |
| 5 | `alpha` | α: Weibull exponent | – | 2 | (0, ∞) |
| 6 | `beta` | β: exponentiation | – | 1 | (0, ∞) |
| 7 | `c` | c: shape | – | 1 | (0, ∞) |
| 8 | `lambda` | λ: scale | [x] | 5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_egu_w_l_plot.svg
:alt: plot of sd_egu_w_l
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 5.747 | position of the maximum (unclipped shape) |
| mean | 6.567 | nan: does not exist |
| variance | 3.407 | nan / inf: does not exist |
| median | 6.312 |  |
| Bowley skewness | 0.09979 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.232 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_egu_w_l")
p = f.defaults()[:9]  # [N, bl, bu, dummy, k, alpha, beta, c, lambda] = [1, 0, 100, 0, 1, 2, 1, 1, 5]
x = np.linspace(1.904, 14.24, 200)
y = f.intensity(x, p)  # f(x)
```

## References

1. Exponentiated Gumbel–Weibull{logistic} distribution (as cited in the SASfit header). [doi:10.1007/s40745-022-00373-0](https://doi.org/10.1007/s40745-022-00373-0)
2. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
