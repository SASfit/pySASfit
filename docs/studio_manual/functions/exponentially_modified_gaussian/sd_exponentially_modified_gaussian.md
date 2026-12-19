```{raw} latex
\clearpage
```

(sd_exponentially_modified_gaussian)=
# Exponentially modified Gaussian distribution

`sd_exponentially_modified_gaussian` · size distribution · plugin `exponentially_modified_gaussian`

| | |
|---|---|
| **Function** | `sasfit_sd_exponentially_modified_gaussian`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `exponentially_modified_gaussian` |
| **SASfit menu** | exponentially modified Gaussian (group `sd_plugins_normal`, header `sasfit_exponentially_modified_gaussian.h`) |
| **C source** | `src/plugins/exponentially_modified_gaussian/sasfit_sd_exponentially_modified_gaussian.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Gaussian convolved with an exponential decay, normalised on x ≥ 0.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = \frac{N}{1-F(0)}\;\frac{1}{2\tau}\exp\!\Big(\frac{\sigma^2}{2\tau^2} - \frac{x-\mu}{\tau}\Big)
\,\mathrm{erfc}\!\Big(\frac{1}{\sqrt2}\Big(\frac{\sigma}{\tau} - \frac{x-\mu}{\sigma}\Big)\Big),
$$

for $x \ge 0$ and $f = 0$ for $x < 0$; the division by $1 - F(0)$ normalises $f$ on $x \ge 0$. Mean of the untruncated distribution $\mu + \tau$,
variance $\sigma^2 + \tau^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `sigma` | σ: standard deviation of the Gaussian | [x] | 3 | (0, ∞) |
| 2 | `mu` | μ: mean of the Gaussian | [x] | 20 | (-∞, ∞) |
| 3 | `tau` | τ: decay length of the exponential | [x] | 5 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_exponentially_modified_gaussian_plot.svg
:alt: plot of sd_exponentially_modified_gaussian
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tau`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 22.79 | position of the maximum (unclipped shape) |
| mean | 25 | nan: does not exist |
| variance | 34 | nan / inf: does not exist |
| median | 24.05 |  |
| Bowley skewness | 0.1166 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.332 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_exponentially_modified_gaussian")
p = f.defaults()[:4]  # [N, sigma, mu, tau] = [1, 3, 20, 5]
x = np.linspace(9.259, 54.31, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- f = 0 for x < 0; the statistics are those of the distribution truncated to x ≥ 0.
- Port notes: EMG normalised on x >= 0 and 0 for x < 0 (C CDF fixed)

## History

- 2026-11-24: the C cumulative function was wrong.
- 2026-12-19 (patch 17): f is 0 for x < 0 (before, the density continued to negative x although it was normalised on x ≥ 0).

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
