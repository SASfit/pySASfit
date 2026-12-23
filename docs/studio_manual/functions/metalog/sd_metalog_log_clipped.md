```{raw} latex
\clearpage
```

(sd_metalog_log_clipped)=
# Log-metalog distribution (semi-bounded)

`sd_metalog_log_clipped` · size distribution · plugin `metalog`

| | |
|---|---|
| **Function** | `sasfit_sd_metalog_log_clipped`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `metalog` |
| **SASfit menu** | metalog_log_clipped (group `sd_plugins_metalog`, header `sasfit_metalog.h`) |
| **C source** | `src/plugins/metalog/sasfit_sd_metalog_log_clipped.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Keelin's metalog distribution with up to 10 terms, defined by its quantile function; very flexible shape with coefficients that enter linearly.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

**Quantile function.** With $L = \ln\frac{y}{1-y}$ and $c = y - \tfrac12$,

$$
M(y) = a_1 + a_2 L + a_3 cL + a_4 c + a_5 c^2 + a_6 c^2 L + a_7 c^3 + a_8 c^3 L + a_9 c^4 + a_{10} c^4 L,
$$

and the quantile is $x = b_l + e^{M(y)}$. The density follows from the quantile density, $p(Q(y)) = 1/Q'(y)$.

**SASfit function.** $f(x) = N\,p(x)\,x^{-\alpha}$ for $b_l < x < b_u$, 0 outside. The weight $x^{-\alpha}$ and the
clipping are not renormalised.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | (-∞, ∞) |
| 1 | `bl` | b_l: lower clipping bound (f = 0 below) | [x] | 0 | (-∞, ∞) |
| 2 | `bu` | b_u: upper clipping bound (f = 0 above) | [x] | 5 | (-∞, ∞) |
| 3 | `alpha` | α: exponent of the weight x^(−α) | – | 0 | (-∞, ∞) |
| 4 | `a1` | a1: metalog coefficient 1 | – | 0 | (-∞, ∞) |
| 5 | `a2` | a2: metalog coefficient 2 | – | 0.3 | (-∞, ∞) |
| 6 | `a3` | a3: metalog coefficient 3 | – | 0 | (-∞, ∞) |
| 7 | `a4` | a4: metalog coefficient 4 | – | 0 | (-∞, ∞) |
| 8 | `a5` | a5: metalog coefficient 5 | – | 0 | (-∞, ∞) |
| 9 | `a6` | a6: metalog coefficient 6 | – | 0 | (-∞, ∞) |
| 10 | `a7` | a7: metalog coefficient 7 | – | 0 | (-∞, ∞) |
| 11 | `a8` | a8: metalog coefficient 8 | – | 0 | (-∞, ∞) |
| 12 | `a9` | a9: metalog coefficient 9 | – | 0 | (-∞, ∞) |
| 13 | `a10` | a10: metalog coefficient 10 | – | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `bl != bu`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_metalog_log_clipped_plot.svg
:alt: plot of sd_metalog_log_clipped
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `a3`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 0.9952 | numerically (includes the clipping and extra weights) |
| mode | 0.8305 | position of the maximum (unclipped shape) |
| mean | 1.165 | nan: does not exist |
| variance | 0.6248 | nan / inf: does not exist |
| median | 1 |  |
| Bowley skewness | 0.1633 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.382 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_metalog_log_clipped")
p = f.defaults()[:14]  # [N, bl, bu, alpha, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10] = [1, 0, 5, 0, 0, 0.3, 0, 0, 0, 0, 0, 0, 0, 0]
x = np.linspace(0, 5.579, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Not every coefficient set gives a valid distribution: Q must increase (Q'(y) > 0 for all y). Unused terms are set to 0.

## References

1. Keelin, T. W. (2016). The metalog distributions. Decision Analysis 13, 243–277. [doi:10.1287/deca.2016.0338](https://doi.org/10.1287/deca.2016.0338)
2. Keelin, T. W. & Powley, B. W. (2011). Quantile-Parameterized Distributions. Decision Analysis 8, 206–219. [doi:10.1287/deca.1110.0213](https://doi.org/10.1287/deca.1110.0213)
3. Keelin, T. W., Chrisman, L. & Savage, S. L. (2019). The Metalog Distributions and Extremely Accurate Sums of Lognormals in Closed Form. Proceedings of the Winter Simulation Conference, 3074–3085.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
