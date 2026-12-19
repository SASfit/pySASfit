```{raw} latex
\clearpage
```

(sd_lognorm_fp)=
# LogNorm_fp: log-normal with the volume fraction as amplitude

`sd_lognorm_fp` · size distribution · plugin `lognorm_fp`

| | |
|---|---|
| **Function** | `sasfit_sd_lognorm_fp`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `lognorm_fp` |
| **SASfit menu** | LogNorm_fp (group `sd_plugins_lognormal`, header `sasfit_lognorm_fp.h`) |
| **C source** | `src/plugins/lognorm_fp/sasfit_sd_lognorm_fp.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

SASfit LogNorm distribution whose number density N is computed from the volume fraction fp of the particles for one of 18 particle geometries.

## Mathematics

**Size distribution.** The function is $f(x) = N\,p(x)$ with a normalised density $p$ ($\int p\,\mathrm dx = 1$),
so that $N$ is the number density (the integral of $f$) — unless stated otherwise below (clipping to an interval,
extra power-law weights, splines).

**Statistics.** The statistics function `_v(u, p, dist)` (C and port, since patch 15r) returns for SASfit's
selectors the type, the quantile $Q(y)$, the quantile density, $N p(x)$, $N F(x)$, mode, mean, variance, median,
Bowley skewness and Moors kurtosis. They refer to the normalised shape **without** the clipping to $[b_l, b_u]$ and
without extra weights. The values for the default parameters are listed under *Characteristic values*.

**Shape.** The same function as [sd_std_lognorm](sd_std_lognorm.md):
$f(x) = N c\,x^{-p}\exp(-\ln^2(x/\mu)/2\sigma^2)$, normalised to $N$, i.e. a log-normal with width $\sigma$ and
median $\mu e^{(1-p)\sigma^2}$, moments $\langle x^n\rangle = \mu^n e^{\sigma^2 n(2-2p+n)/2}$.

**Amplitude.** $N$ follows from the volume fraction, $N = f_p / (10^{21}\,\langle V(x)\rangle)$, where $V(x)$ is the
particle volume of the selected geometry and the average is taken with the log-normal distribution (closed form
through the moments $\langle x^n\rangle$). The factor $10^{21}$ is SASfit's unit conversion (nm³ → cm³).

| shape | V(x) | geometry |
|---:|---|---|
| 1 | $\tfrac{4\pi}{3}x^3$ | sphere, radius x |
| 2 | $\pi x^2 l_2$ | cylinder, radius x, length l₂ |
| 3 | $\pi l_2^2 x$ | cylinder, radius l₂, length x |
| 4 | $\tfrac{4\pi}{3}(x+l_2)^3$ | spherical shell, core radius x, thickness l₂ (total volume) |
| 5 | $\tfrac{4\pi}{3}(l_2+x)^3$ | spherical shell, core radius l₂, thickness x (total volume) |
| 6 | $\tfrac{4\pi}{3}x^3$ | as 1 |
| 7 | $\tfrac{4\pi}{3}l_2^3$ | sphere of fixed radius l₂ |
| 8 | $\tfrac{4\pi}{3}\big((x+l_2)^3-x^3\big)$ | shell volume only, core radius x, thickness l₂ |
| 9 | $\tfrac{4\pi}{3}\big((l_2+x)^3-l_2^3\big)$ | shell volume only, core radius l₂, thickness x |
| 10 | $\pi (l_2+x)^2 l_3$ | cylindrical shell, core radius x, thickness l₂, length l₃ |
| 11 | $\pi (l_2+x)^2 l_3$ | as 10 |
| 12 | $\pi (l_2+l_3)^2 x$ | cylindrical shell, core radius l₂, thickness l₃, length x |
| 13 | $\pi x^2 l_3$ | cylinder, radius x, length l₃ |
| 14 | $\pi l_2^2 l_3$ | cylinder of fixed size |
| 15 | $\pi l_2^2 x$ | cylinder, radius l₂, length x |
| 16 | $\pi l_3\big((x+l_2)^2-x^2\big)$ | cylindrical shell volume, core radius x, thickness l₂, length l₃ |
| 17 | $\pi l_3\big((x+l_2)^2-l_2^2\big)$ | cylindrical shell volume, core radius l₂, thickness x, length l₃ |
| 18 | $\pi x\big((l_2+l_3)^2-l_2^2\big)$ | cylindrical shell volume, core l₂, thickness l₃, length x |

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `fp` | fp: volume fraction | – | 0.01 | [0, ∞) |
| 1 | `sigma` | σ: width (standard deviation of ln x) | – | 0.3 | (0, ∞) |
| 2 | `p` | p: shape exponent (1: standard log-normal) | – | 1 | [0, ∞) |
| 3 | `mu` | μ: location (median for p = 1) | [x] | 10 | (0, ∞) |
| 4 | `length2` | l₂: second length (see table) | [x] | 2 | [0, ∞) |
| 5 | `length3` | l₃: third length (see table) | [x] | 50 | [0, ∞) |
| 6 | `shape` | shape: particle geometry 1 … 18 (rounded) | – | 1 | [0.5, 18.5) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_lognorm_fp_plot.svg
:alt: plot of sd_lognorm_fp
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx | 1.592e-27 | numerically (includes the clipping and extra weights) |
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

f = ports.get("sd_lognorm_fp")
p = f.defaults()[:7]  # [fp, sigma, p, mu, length2, length3, shape] = [0.01, 0.3, 1, 10, 2, 50, 1]
x = np.linspace(2.175, 25.01, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Only the shapes 1–5 are named in the SASfit header; the volumes of 6–18 are read from the C code.
- Port notes: lognormal with N from the volume fraction fp for 18 particle shapes (shape = 1 ... 18)

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
