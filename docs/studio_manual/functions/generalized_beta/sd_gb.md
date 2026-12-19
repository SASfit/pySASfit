```{raw} latex
\clearpage
```

(sd_gb)=
# Generalized beta distribution (McDonald–Xu)

`sd_gb` · size distribution · plugin `generalized_beta`

| | |
|---|---|
| **Function** | `sasfit_sd_gb`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `generalized_beta` |
| **SASfit menu** | generalized beta (group `sd_plugins_beta`, header `sasfit_generalized_beta.h`) |
| **C source** | `src/plugins/generalized_beta/sasfit_sd_gb.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Five-parameter generalized beta distribution GB(a, b, c, p, q) that contains GB1 (c = 0) and GB2 (c = 1).

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
p(x) = \frac{|a|\,x^{ap-1}\,\big(1-(1-c)(x/b)^a\big)^{q-1}}{b^{ap}\,B(p,q)\,\big(1+c\,(x/b)^a\big)^{p+q}},
\qquad c = \frac{1}{1+e^{-c'}},
$$

equivalently $Y = t/(1+ct)$ with $t = (x/b)^a$ is $\mathrm{Beta}(p, q)$ distributed. The support ends at
$(x/b)^a = 1/(1-c)$ (for $a > 0$; for $a < 0$ the support is $x > b(1-c)^{-1/a}$).

GB is complete with these five parameters (McDonald & Xu 1995): it contains GB1 ($c = 0$) and GB2 ($c = 1$) and
through them the beta, generalized gamma, Burr, Dagum, log-logistic and Weibull distributions as special or
limiting cases. A location shift is the only further parameter used in the literature; it is implicitly 0 here.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `a` | a: exponent (≠ 0) | – | 2 | (-∞, ∞) |
| 2 | `b` | b: scale | [x] | 20 | (0, ∞) |
| 3 | `c` | c': c = 1/(1 + e^(−c')) ∈ (0, 1) | – | 0 | (-∞, ∞) |
| 4 | `p` | p: shape 1 | – | 2 | (0, ∞) |
| 5 | `q` | q: shape 2 | – | 3 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `a == 0`
- error if `b == 0`
- error if `p == 0`
- error if `q == 0`
- error if `a != 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_gb_plot.svg
:alt: plot of sd_gb
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `c`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 13.42 | position of the maximum (unclipped shape) |
| mean | 13.95 | nan: does not exist |
| variance | 22.13 | nan / inf: does not exist |
| median | 13.83 |  |
| Bowley skewness | 0.02203 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.19 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_gb")
p = f.defaults()[:6]  # [N, a, b, c, p, q] = [1, 2, 20, 0, 2, 3]
x = np.linspace(0.3029, 28.49, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The parameter c is entered through the logistic function so that every value of p[3] is allowed; c = 0 (GB1) and c = 1 (GB2) are reached only as limits.
- Port notes: generalised beta (McDonald-Xu), c = 1/(1+exp(-p[3])): Y = t/(1+c t), t = (x/b)^a, Y ~ Beta(p, q) (2026-12-19: the unused bl, bu, alpha removed)

## History

- 2026-12-19 (patch 17): the parameters b_l, b_u and α (p[1] … p[3]), which the C code never used, were removed; the parameters are now N, a, b, c', p, q.

## References

1. McDonald, J. B. & Xu, Y. J. (1995). A generalization of the beta distribution with applications. J. Econometrics 66, 133–152. [doi:10.1016/0304-4076(94)01612-4](https://doi.org/10.1016/0304-4076(94)01612-4)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
