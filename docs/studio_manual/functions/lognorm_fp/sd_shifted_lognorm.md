```{raw} latex
\clearpage
```

(sd_shifted_lognorm)=
# Shifted log-normal distribution

`sd_shifted_lognorm` · size distribution · plugin `lognorm_fp`

| | |
|---|---|
| **Function** | `sasfit_sd_shifted_lognorm`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `lognorm_fp` |
| **SASfit menu** | shifted LogNorm (group `sd_plugins_lognormal`, header `sasfit_lognorm_fp.h`) |
| **C source** | `src/plugins/lognorm_fp/sasfit_sd_shifted_lognorm.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Log-normal number distribution shifted by x₀ (support x > x₀).

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = \frac{N}{\sqrt{2\pi}\,s\,(x-x_0)}\exp\!\Big(-\frac{\ln^2\big((x-x_0)/\mu\big)}{2s^2}\Big),\qquad x > x_0.
$$

Mode $x_0 + \mu e^{-s^2}$, median $x_0 + \mu$, mean $x_0 + \mu e^{s^2/2}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `s` | s: width (standard deviation of ln(x − x₀)) | – | 0.3 | (0, ∞) |
| 2 | `x0` | x₀: shift (lower end) | [x] | 0 | [0, ∞) |
| 3 | `mu` | μ: median of x − x₀ | [x] | 10 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_shifted_lognorm_plot.svg
:alt: plot of sd_shifted_lognorm
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `x0`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 9.139 | position of the maximum (unclipped shape) |
| mean | 10.46 | nan: does not exist |
| variance | 10.3 | nan / inf: does not exist |
| median | 10 |  |
| Bowley skewness | 0.1008 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.258 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_shifted_lognorm")
p = f.defaults()[:4]  # [N, s, x0, mu] = [1, 0.3, 0, 10]
x = np.linspace(2.175, 25.01, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: lognormal shifted by x0 (C fixed: 0 for x <= x0)

## History

- 2026-11-24: f was not 0 for x ≤ x₀.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
