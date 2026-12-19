```{raw} latex
\clearpage
```

(sd_bilognorm)=
# Bi-log-normal distribution

`sd_bilognorm` · size distribution · plugin `lognorm_fp`

| | |
|---|---|
| **Function** | `sasfit_sd_bilognorm`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `lognorm_fp` |
| **SASfit menu** | shifted BiLogNorm (group `sd_plugins_lognormal`, header `sasfit_lognorm_fp.h`) |
| **C source** | `src/plugins/lognorm_fp/sasfit_sd_bilognorm.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Sum of two SASfit LogNorm distributions with a common shift.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = f_{\rm LN}(x-x_0;\,N_1, s_1, p_1, \mu_1) + f_{\rm LN}(x-x_0;\,N_2, s_2, p_2, \mu_2),\qquad x > x_0,
$$

with $f_{\rm LN}(x; N, s, p, \mu) = N c\,x^{-p}\exp(-\ln^2(x/\mu)/2s^2)$ the SASfit LogNorm (normalised to $N$,
see [sd_std_lognorm](sd_std_lognorm.md)). Total number density $N_1 + N_2$; the statistics are those of the
normalised mixture.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N_1` | N₁: number density of population 1 | [N] | 1 | [0, ∞) |
| 1 | `s_1` | s₁: width 1 | – | 0.2 | (0, ∞) |
| 2 | `p_1` | p₁: shape exponent 1 | – | 1 | (-∞, ∞) |
| 3 | `mu_1` | μ₁: location 1 | [x] | 10 | (0, ∞) |
| 4 | `N_2` | N₂: number density of population 2 | [N] | 0.5 | [0, ∞) |
| 5 | `s_2` | s₂: width 2 | – | 0.2 | (0, ∞) |
| 6 | `p_2` | p₂: shape exponent 2 | – | 1 | (-∞, ∞) |
| 7 | `mu_2` | μ₂: location 2 | [x] | 40 | (0, ∞) |
| 8 | `shift` | shift: common shift x₀ | [x] | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `s_1 == 0`
- error if `s_2 == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_bilognorm_plot.svg
:alt: plot of sd_bilognorm
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N_2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1.5 | numerically (includes the clipping and extra weights) |
| mode | 9.608 | position of the maximum (unclipped shape) |
| mean | 20.4 | nan: does not exist |
| variance | 233.6 | nan / inf: does not exist |
| median | 11.44 |  |
| Bowley skewness | 0.8387 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.212 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_bilognorm")
p = f.defaults()[:9]  # [N_1, s_1, p_1, mu_1, N_2, s_2, p_2, mu_2, shift] = [1, 0.2, 1, 10, 0.5, 0.2, 1, 40, 0]
x = np.linspace(0, 71.19, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: sum of two SASfit LogNorm distributions shifted by 'shift'; statistics of the normalised mixture, N = N_1 + N_2

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
