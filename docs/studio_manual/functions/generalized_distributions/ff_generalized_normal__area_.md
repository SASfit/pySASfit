```{raw} latex
\clearpage
```

(ff_generalized_normal__ampl_)=
(ff_generalized_normal__area_)=
# Generalized normal (skewed) peak

`ff_generalized_normal__area_` · form factor · plugin `generalized_distributions`

| | |
|---|---|
| **Function** | `sasfit_ff_generalized_normal__area_`, `sasfit_ff_generalized_normal__ampl_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `generalized_distributions` |
| **SASfit menu** | generalized normal (Area) (group `ff_peak_area_generalized`, header `sasfit_generalized_distributions.h`) |
| **C source** | `src/plugins/generalized_distributions/sasfit_ff_generalized_normal__area_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Generalized normal (skewed) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{\varphi(y)}{\alpha - \kappa(x-\xi)},\quad y = -\frac1\kappa\ln\!\Big(1 - \frac{\kappa(x-\xi)}{\alpha}\Big)
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `alpha` | α: scale | [x] | 1 | (0, ∞) |
| 2 | `kappa` | κ: shape (skewness; 0 Gaussian) | – | 0.1 | (-∞, ∞) |
| 3 | `xi` | ξ: location (median) | [x] | 0.5 | (-∞, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `y0` | y₀: background | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `alpha == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_generalized_normal__area__plot.svg
:alt: plot of ff_generalized_normal__area_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `kappa`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.5995 | position of the maximum |
| mean | 0.4499 | nan: does not exist |
| variance | 1.015 | nan / inf: does not exist |
| median | 0.5 |  |
| Bowley skewness | -0.03371 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.236 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.4009 | at x = 0.5994 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_generalized_normal__area_")
p = f.defaults()[:6]  # [A, alpha, kappa, xi, dummy, y0] = [1, 1, 0.1, 0.5, 0, 0]
x = np.linspace(-3.497, 3.737, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The same shape as the generalized Gaussian 2 peak, with another parameter order.

## History

- 2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the height A at the mode, as the port (agreement 10⁻¹⁴).

## References

1. Hosking, J. R. M. & Wallis, J. R. (1997). Regional Frequency Analysis: an Approach Based on L-Moments. Cambridge University Press. (Generalized normal, generalized extreme value.)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
