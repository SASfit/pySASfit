```{raw} latex
\clearpage
```

(sd_ll_l_gl__)=
# LL-L{GL}: log-logistic–logistic{generalized lambda} distribution

`sd_ll_l_gl__` · size distribution · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_sd_ll_l_gl__`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `t_r_y` |
| **SASfit menu** | LL-L{GL} (group `sd_plugins_try`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_sd_ll_l_gl__.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

T-R{Y} distribution on the real line, clipped to [b_l, b_u].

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
F(x) = \frac{g}{1+g},\qquad g = \frac{(1+e^z)^w - 1}{c},\qquad z = \frac{x-\mu}{\sigma},
$$

closed quantile $Q(y) = \mu + \sigma\ln\big((1 + cy/(1-y))^{1/w} - 1\big)$; $c = w = 1$ is the logistic
distribution.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `bl` | b_l: lower clipping bound (f = 0 below) | [x] | 0 | (-∞, ∞) |
| 2 | `bu` | b_u: upper clipping bound (f = 0 above) | [x] | 100 | (-∞, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `mu` | μ: location | [x] | 10 | (-∞, ∞) |
| 5 | `sigma` | σ: scale | [x] | 2 | (0, ∞) |
| 6 | `c` | c: shape | – | 1 | (0, ∞) |
| 7 | `w` | w: shape | – | 1 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_ll_l_gl___plot.svg
:alt: plot of sd_ll_l_gl__
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `w`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 0.9932 | numerically (includes the clipping and extra weights) |
| mode | 10 | position of the maximum (unclipped shape) |
| mean | 10 | nan: does not exist |
| variance | 13.16 | nan / inf: does not exist |
| median | 10 |  |
| Bowley skewness | 0 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.306 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_ll_l_gl__")
p = f.defaults()[:8]  # [N, bl, bu, dummy, mu, sigma, c, w] = [1, 0, 100, 0, 10, 2, 1, 1]
x = np.linspace(0, 24.21, 200)
y = f.intensity(x, p)  # f(x)
```

## History

- 2026-12-11: implemented (the C function was a stub); header table fixed.

## References

1. T-R{generalized lambda} distributions: N-U{GL}, U-E{GL}, LL-L{GL}, P-W{GL} (as cited in the SASfit header). [doi:10.1186/s40488-017-0081-4](https://doi.org/10.1186/s40488-017-0081-4)
2. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
