```{raw} latex
\clearpage
```

(ff_kappa_generalized_gamma_distribution__ampl_)=
(ff_kappa_generalized_gamma_distribution__area_)=
# κ-generalized gamma peak

`ff_kappa_generalized_gamma_distribution__area_` · form factor · plugin `kappa_generalized_distribution`

| | |
|---|---|
| **Function** | `sasfit_ff_kappa_generalized_gamma_distribution__area_`, `sasfit_ff_kappa_generalized_gamma_distribution__ampl_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `kappa_generalized_distribution` |
| **SASfit menu** | kappa-generalized gamma distribution (area) (group `ff_peak_area_generalized`, header `sasfit_kappa_generalized_distribution.h`) |
| **C source** | `src/plugins/kappa_generalized_distribution/sasfit_ff_kappa_generalized_gamma_distribution__area_.c` |
| **Python port** | `pysasfit.studio.ports.distributions` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

κ-generalized gamma peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{N_\kappa}{\sigma}\,z^{\alpha\nu-1}\exp_\kappa(-\beta z^\alpha),\quad z = \frac{x-\xi}{\sigma} > 0,\qquad \exp_\kappa(t) = \big(\sqrt{1+\kappa^2t^2}+\kappa t\big)^{1/\kappa}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `sigma` | σ: scale | [x] | 1 | (0, ∞) |
| 2 | `xi` | ξ: lower end of the support | [x] | 0 | (-∞, ∞) |
| 3 | `kappa` | κ: deformation (0: generalized gamma) | – | 0.3 | [0, 1) |
| 4 | `alpha` | α: exponent | – | 1 | (0, ∞) |
| 5 | `beta` | β: rate | – | 1 | (0, ∞) |
| 6 | `nu` | ν: shape | – | 1 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `nu < 1/kappa`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_kappa_generalized_gamma_distribution__area__plot.svg
:alt: plot of ff_kappa_generalized_gamma_distribution__area_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `kappa`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | 1.422 | nan: does not exist |
| variance | 8.505 | nan / inf: does not exist |
| median | 0.7955 |  |
| Bowley skewness | 0.309 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.451 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.9095 | at x = 5.478e-04 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_kappa_generalized_gamma_distribution__area_")
p = f.defaults()[:7]  # [A, sigma, xi, kappa, alpha, beta, nu] = [1, 1, 0, 0.3, 1, 1, 1]
x = np.linspace(-1.351, 10.39, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Kaniadakis' κ-deformed generalized gamma; power-law tail z^(−α/κ) for κ > 0. N_κ contains Γ(1/2κ ± ν/2); this function has no background parameter.

## References

1. Kaniadakis, G. (2001). Non-linear kinetics underlying generalized statistics. Physica A 296, 405–425. [doi:10.1016/S0378-4371(01)00184-4](https://doi.org/10.1016/S0378-4371(01)00184-4)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
