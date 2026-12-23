```{raw} latex
\clearpage
```

(ff_exponentiated_generalized_pareto__ampl_)=
(ff_exponentiated_generalized_pareto__area_)=
# Exponentiated generalized Pareto peak

`ff_exponentiated_generalized_pareto__area_` · form factor · plugin `generalized_distributions`

| | |
|---|---|
| **Function** | `sasfit_ff_exponentiated_generalized_pareto__area_`, `sasfit_ff_exponentiated_generalized_pareto__ampl_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `generalized_distributions` |
| **SASfit menu** | exponentiated generalized Pareto (Area) (group `ff_peak_area_generalized`, header `sasfit_generalized_distributions.h`) |
| **C source** | `src/plugins/generalized_distributions/sasfit_ff_exponentiated_generalized_pareto__area_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Exponentiated generalized Pareto peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{e^x}{\sigma}\Big(1 + \frac\xi\sigma e^x\Big)^{-1/\xi-1}\quad(\text{the distribution of } \ln X,\ X\ \text{generalized Pareto})
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `sigma` | σ: scale | – | 1 | (0, ∞) |
| 2 | `xi` | ξ: shape | – | 0.2 | (-∞, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `y0` | y₀: background | [f] | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_exponentiated_generalized_pareto__area__plot.svg
:alt: plot of ff_exponentiated_generalized_pareto__area_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `xi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | -0.4739 | nan: does not exist |
| variance | 1.866 | nan / inf: does not exist |
| median | -0.2964 |  |
| Bowley skewness | -0.0924 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.281 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.3349 | at x = 7.112e-05 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_exponentiated_generalized_pareto__area_")
p = f.defaults()[:6]  # [A, sigma, xi, dummy, dummy, y0] = [1, 1, 0.2, 0, 0, 0]
x = np.linspace(-7.038, 3.626, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Mode ln σ (ξ > −1); ξ = 0: p = e^(x − e^(x/σ))/σ. The amplitude version refuses ξ < −1 (no finite maximum).

## History

- 2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the height A at the mode, as the port (agreement 10⁻¹⁴).

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
