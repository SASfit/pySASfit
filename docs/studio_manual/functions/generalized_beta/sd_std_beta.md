```{raw} latex
\clearpage
```

(sd_std_beta)=
# Standard beta distribution (with power-law weight)

`sd_std_beta` · size distribution · plugin `generalized_beta`

| | |
|---|---|
| **Function** | `sasfit_sd_std_beta`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `generalized_beta` |
| **SASfit menu** | std. beta (group `sd_plugins_beta`, header `sasfit_generalized_beta.h`) |
| **C source** | `src/plugins/generalized_beta/sasfit_sd_std_beta.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Beta distribution on the interval (b_l, b_u), multiplied by a power-law weight x^α.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = N\,x^\alpha\,\frac{z^{p-1}(1-z)^{q-1}}{B(p,q)\,(b_u-b_l)},\qquad z = \frac{x-b_l}{b_u-b_l}\in(0,1).
$$

Mode $b_l + (b_u - b_l)(p-1)/(p+q-2)$ for $p, q > 1$, mean $b_l + (b_u-b_l)\,p/(p+q)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `bl` | b_l: lower end of the support | [x] | 0 | [0, ∞) |
| 2 | `bu` | b_u: upper end of the support | [x] | 100 | [0, ∞) |
| 3 | `alpha` | α: exponent of the weight x^α (0: plain beta) | – | 0 | (-∞, ∞) |
| 4 | `p` | p: shape 1 | – | 2 | (0, ∞) |
| 5 | `q` | q: shape 2 | – | 5 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `bl != bu`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_std_beta_plot.svg
:alt: plot of sd_std_beta
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `q`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 20 | position of the maximum (unclipped shape) |
| mean | 28.57 | nan: does not exist |
| variance | 255.1 | nan / inf: does not exist |
| median | 26.44 |  |
| Bowley skewness | 0.09523 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.181 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_std_beta")
p = f.defaults()[:6]  # [N, bl, bu, alpha, p, q] = [1, 0, 100, 0, 2, 5]
x = np.linspace(0, 86.28, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The weight x^α is not renormalised: ∫ f dx = N only for α = 0. The statistics are those of the beta distribution (α = 0).
- Port notes: N x^alpha Beta(p,q) on (bl, bu); statistics of the beta distribution

## History

- 2026-12-12 (patch 15r): PROBABILITY and CUMULATIVE of _v did not include N.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
