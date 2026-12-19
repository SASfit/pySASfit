```{raw} latex
\clearpage
```

(sd_p_w_gl__)=
# P-W{GL}: Pareto–Weibull{generalized lambda} distribution

`sd_p_w_gl__` · size distribution · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_sd_p_w_gl__`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `t_r_y` |
| **SASfit menu** | P-W{GL} (group `sd_plugins_try`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_sd_p_w_gl__.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

T-R{Y} distribution on x ≥ 0 with Weibull core and Pareto tail parameter.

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
F(x) = 1 - \Big(1 + \frac{e^{(x/\gamma)^c} - 1}{\beta}\Big)^{-s},\qquad x \ge 0,
$$

closed quantile $Q(y) = \gamma\ln\!\big(1 + \beta((1-y)^{-1/s} - 1)\big)^{1/c}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `s` | s: Pareto exponent | – | 1 | (0, ∞) |
| 2 | `beta` | β: Pareto scale | – | 1 | (0, ∞) |
| 3 | `c` | c: Weibull exponent | – | 2 | (0, ∞) |
| 4 | `gamma` | γ: Weibull scale | [x] | 10 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_p_w_gl___plot.svg
:alt: plot of sd_p_w_gl__
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `c`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 7.071 | position of the maximum (unclipped shape) |
| mean | 8.862 | nan: does not exist |
| variance | 21.46 | nan / inf: does not exist |
| median | 8.326 |  |
| Bowley skewness | 0.07591 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.204 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_p_w_gl__")
p = f.defaults()[:5]  # [N, s, beta, c, gamma] = [1, 1, 1, 2, 10]
x = np.linspace(0, 26.93, 200)
y = f.intensity(x, p)  # f(x)
```

## History

- 2026-12-11: implemented (the C function was a stub).

## References

1. T-R{generalized lambda} distributions: N-U{GL}, U-E{GL}, LL-L{GL}, P-W{GL} (as cited in the SASfit header). [doi:10.1186/s40488-017-0081-4](https://doi.org/10.1186/s40488-017-0081-4)
2. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
