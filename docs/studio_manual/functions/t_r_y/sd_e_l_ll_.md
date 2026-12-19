```{raw} latex
\clearpage
```

(sd_e_l_ll_)=
# E-L{LL}: exponential–Lindley{log-logistic} distribution

`sd_e_l_ll_` · size distribution · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_sd_e_l_ll_`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `t_r_y` |
| **SASfit menu** | E-L{LL} (group `sd_plugins_try`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_sd_e_l_ll_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

T-R{Y} distribution on x ≥ 0 built from the Lindley distribution.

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
F(x) = 1 - \exp\!\big(-\alpha\,r^{1/\beta}\big),\qquad r = \frac{F_L(x)}{1-F_L(x)},\qquad x \ge 0,
$$

$F_L$ the Lindley distribution with parameter $\theta$; quantile through the Lambert $W_{-1}$ function.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `theta` | θ: Lindley parameter | [x]⁻¹ | 0.5 | (0, ∞) |
| 5 | `alpha` | α: exponential rate | – | 1 | (0, ∞) |
| 6 | `beta` | β: log-logistic shape | – | 1 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_e_l_ll__plot.svg
:alt: plot of sd_e_l_ll_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `beta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 1.767 | position of the maximum (unclipped shape) |
| mean | 2.243 | nan: does not exist |
| variance | 1.82 | nan / inf: does not exist |
| median | 2.124 |  |
| Bowley skewness | 0.04873 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.138 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_e_l_ll_")
p = f.defaults()[:7]  # [N, dummy, dummy, dummy, theta, alpha, beta] = [1, 0, 0, 0, 0.5, 1, 1]
x = np.linspace(0, 6.766, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The paper prints the density with (1 + θ + θx) instead of (1 + θ + θx)²; that form is not the derivative of its own CDF. SASfit implements the derivative of F.

## History

- 2026-12-11: implemented (the C function was a stub).

## References

1. T-Lindley{Y} distributions: W-L{E}, N-L{C}, E-L{LL} (as cited in the SASfit header). [doi:10.1186/s40488-021-00127-y](https://doi.org/10.1186/s40488-021-00127-y)
2. Ghitany, M. E., Atieh, B. & Nadarajah, S. (2008). Lindley distribution and its application. Math. Comput. Simul. 78, 493–506. [doi:10.1016/j.matcom.2007.06.007](https://doi.org/10.1016/j.matcom.2007.06.007)
3. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
