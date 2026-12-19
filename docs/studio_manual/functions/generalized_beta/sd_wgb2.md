```{raw} latex
\clearpage
```

(sd_wgb2)=
# Weighted generalized beta of the second kind (WGB2)

`sd_wgb2` · size distribution · plugin `generalized_beta`

| | |
|---|---|
| **Function** | `sasfit_sd_wgb2`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `generalized_beta` |
| **SASfit menu** | WGB2 (group `sd_plugins_beta`, header `sasfit_generalized_beta.h`) |
| **C source** | `src/plugins/generalized_beta/sasfit_sd_wgb2.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

x^k weighted GB2 distribution on (0, ∞): (x/b)^a is beta-prime distributed.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
p(x) = \frac{a\,x^{ap+k-1}}{b^{ap+k}\,B(p+k/a,\,q-k/a)\,\big(1+(x/b)^a\big)^{p+q}},\qquad x > 0,
$$

i.e. $(x/b)^a \sim \mathrm{BetaPrime}(p + k/a,\, q - k/a)$; moments of order $m < aq - k$ exist,
$\langle x^m\rangle = b^m B(p+(k+m)/a, q-(k+m)/a)/B(p+k/a, q-k/a)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `a` | a: exponent | – | 2 | (0, ∞) |
| 2 | `b` | b: scale | [x] | 20 | (0, ∞) |
| 3 | `k` | k: weight exponent (x^k) | – | 0 | (-∞, ∞) |
| 4 | `p` | p: shape 1 | – | 2 | (0, ∞) |
| 5 | `q` | q: shape 2 (tail x^(−aq−1+k)) | – | 3 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `a == 0`
- error if `b == 0`
- error if `k <= -ap`
- error if `k >= aq`
- error if `p == 0`
- error if `q == 0`
- error if `-a p < k < a q`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_wgb2_plot.svg
:alt: plot of sd_wgb2
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `k`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 13.09 | position of the maximum (unclipped shape) |
| mean | 17.67 | nan: does not exist |
| variance | 87.72 | nan / inf: does not exist |
| median | 15.85 |  |
| Bowley skewness | 0.1396 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.303 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_wgb2")
p = f.defaults()[:6]  # [N, a, b, k, p, q] = [1, 2, 20, 0, 2, 3]
x = np.linspace(0, 69.56, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: x^k weighted GB2: (x/b)^a ~ BetaPrime(p+k/a, q-k/a)

## References

1. McDonald, J. B. & Xu, Y. J. (1995). A generalization of the beta distribution with applications. J. Econometrics 66, 133–152. [doi:10.1016/0304-4076(94)01612-4](https://doi.org/10.1016/0304-4076(94)01612-4)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
