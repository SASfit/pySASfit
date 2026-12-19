```{raw} latex
\clearpage
```

(ff_q_gaussian__ampl_)=
(ff_q_gaussian__area_)=
# q-Gaussian peak

`ff_q_gaussian__area_` · form factor · plugin `q_distribution`

| | |
|---|---|
| **Function** | `sasfit_ff_q_gaussian__area_`, `sasfit_ff_q_gaussian__ampl_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `q_distribution` |
| **SASfit menu** | q-Gaussian (Area) (group `ff_peak_area_n_z`, header `sasfit_q_distribution.h`) |
| **C source** | `src/plugins/q_distribution/sasfit_ff_q_gaussian__area_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

q-Gaussian peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

## Mathematics

**Area and amplitude versions.** Every peak shape is a normalised density $p(x)$ ($\int p\,\mathrm dx = 1$). The
*area* version is

$$
f(x) = y_0 + A\,p(x),
$$

so that $A$ is the area above the background $y_0$ (`backgr`, `c0` or `y0`); the *amplitude* version is
$f(x) = y_0 + A\,p(x)/p(x_m)$ with the mode $x_m$, so that $A$ is the height of the maximum above the background.
The two versions are documented on this page; where the C plugin has only one of them, only that one exists.

**Statistics.** The statistics function `_v(u, p, dist)` of the ports returns, for the selectors of SASfit's
`sasfit_dist`, the type (1 quantile- or 3 density-defined), the quantile $Q(y)$, the quantile density, $p(x)$,
the cumulative $F(x)$, mode, mean, variance, median, Bowley skewness and Moors kurtosis of the normalised shape
(without $A$ and $y_0$; the C plugins return 0 for most of them). The values for the default parameters are listed
under *Characteristic values*.

**Shape.**

$$
p(x) = \frac{\sqrt\beta}{C_q}\,e_q\!\big(-\beta(x-x_s)^2\big)
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `q` | q: entropic index (1 Gaussian, < 3) | – | 1.5 | (-∞, 3) |
| 2 | `beta` | β: inverse width² | [x]⁻² | 2 | (0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `shift` | x_s: centre | [x] | 0 | (-∞, ∞) |
| 5 | `y0` | background y₀ | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `beta == 0`
- error if `q < 3 (normalisable)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_q_gaussian__area__plot.svg
:alt: plot of ff_q_gaussian__area_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `q`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | 0 | nan: does not exist |
| variance | 1 | nan / inf: does not exist |
| median | 0 |  |
| Bowley skewness | 0 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.403 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.6366 | at x = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_q_gaussian__area_")
p = f.defaults()[:6]  # [A, q, beta, dummy, shift, y0] = [1, 1.5, 2, 0, 0, 0]
x = np.linspace(-5.25, 5.25, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- C_q the normalisation (√π for q = 1); compact support for q < 1 (symmetric beta), a Student t for 1 < q < 3.

## References

1. Tsallis, C. (2009). Introduction to Nonextensive Statistical Mechanics. New York: Springer. (q-exponential, q-Gaussian, q-Weibull.)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
