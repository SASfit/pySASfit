```{raw} latex
\clearpage
```

(sd_skew_normal)=
# Skew normal distribution

`sd_skew_normal` · size distribution · plugin `skew_normal`

| | |
|---|---|
| **Function** | `sasfit_sd_skew_normal`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `skew_normal` |
| **SASfit menu** | skew normal (group `sd_plugins_normal`, header `sasfit_skew_normal.h`) |
| **C source** | `src/plugins/skew_normal/sasfit_sd_skew_normal.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 2e-07. |

## Description

Azzalini's skew normal distribution, normalised on x ≥ 0.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

$$
f(x) = \frac{N}{1-F_{\rm SN}(0)}\;\frac{2}{\omega}\,\varphi(z)\,\Phi(\alpha z)\quad (x \ge 0),\qquad f(x) = 0\quad (x < 0),\qquad z = \frac{x-\xi}{\omega},
$$

$F_{\rm SN}(0) = \Phi(-\xi/\omega) - 2T(-\xi/\omega, \alpha)$ with Owen's $T$ function: the division makes
$\int_0^\infty f\,\mathrm dx = N$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: number density (integral of f) | [N] | 1 | [0, ∞) |
| 1 | `omega` | ω: scale | [x] | 5 | (0, ∞) |
| 2 | `xi` | ξ: location | [x] | 20 | (-∞, ∞) |
| 3 | `alpha` | α: shape (skewness; 0: normal) | – | 2 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `omega == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_skew_normal_plot.svg
:alt: plot of sd_skew_normal
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1 | numerically (includes the clipping and extra weights) |
| mode | 22.65 | position of the maximum (unclipped shape) |
| mean | 23.57 | nan: does not exist |
| variance | 12.27 | nan / inf: does not exist |
| median | 23.28 |  |
| Bowley skewness | 0.06334 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.246 | octile measure, 1.2331 for a Gaussian |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_skew_normal")
p = f.defaults()[:4]  # [N, omega, xi, alpha] = [1, 5, 20, 2]
x = np.linspace(13.12, 37.17, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- f = 0 for x < 0; the statistics are those of the distribution truncated to x ≥ 0.
- Port notes: skew normal normalised on x >= 0 and 0 for x < 0 (C divides by 1 - F(0); C CDF fixed for alpha < 0); the C Owen T function (AS 76 type) is accurate to ~1e-8 relative, the port uses scipy.special.owens_t

## History

- 2026-11-24: the C cumulative function was wrong for α < 0.
- 2026-12-19 (patch 17): f is 0 for x < 0 (before, the density continued to negative x although it was normalised on x ≥ 0).

## References

1. Azzalini, A. (1985). A class of distributions which includes the normal ones. Scand. J. Stat. 12, 171–178.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
