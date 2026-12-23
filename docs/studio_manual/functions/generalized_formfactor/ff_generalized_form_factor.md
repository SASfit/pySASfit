```{raw} latex
\clearpage
```

(ff_lesser_generalized_form_factor)=
(ff_lesser_generalized_form_factor2)=
(ff_generalized_form_factor)=
# Generalised form factor (Bessel family)

`ff_generalized_form_factor` · form factor · plugin `generalized_formfactor`

| | |
|---|---|
| **Function** | `sasfit_ff_generalized_form_factor`, `sasfit_ff_lesser_generalized_form_factor`, `sasfit_ff_lesser_generalized_form_factor2` |
| **Type** | form factor |
| **Plugin** | `generalized_formfactor` |
| **SASfit menu** | generalized form factor (group `ff_devel`, header `sasfit_generalized_formfactor.h`) |
| **C source** | `src/plugins/generalized_formfactor/sasfit_ff_generalized_form_factor.c` |
| **Python port** | `pysasfit.studio.ports.misc` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Family of form factors whose amplitude is a Bessel-type function ₀F₁(; ν+1; −(qa)²/4) with power-law prefactors, which contains spheres (ν = 3/2), cylinders' cross sections (ν = 1), plates (ν = 1/2) and Boucher-type profiles; with optional log-normal size distribution.

## Mathematics

$$
I(q) = \eta^2a^{2\alpha}(qa)^{2\nu-\beta}\,4^{-\nu}\Big(\frac{{}_0F_1(;\nu+1;-(qa)^2/4)}{\Gamma(\nu+1)}\Big)^2,
$$

averaged over a log-normal a for σ_a ≠ 0 (Gauss–Hermite quadrature in ln a). **Lesser generalised form factors** (`ff_lesser_generalized_form_factor`:
a, σ_a, –, dim, s, p, η; `…2`: a, σ_a, α, –, s, p, η): amplitude
$q^{-\gamma/2}\eta a^\alpha2^{-\nu}{}_0F_1(;\nu+1;-(qa)^2/4)/\Gamma(\nu+1)$ with $\gamma = s$, $\beta = p - s - 1$,
$\nu = \beta/2$ and $\alpha = {\rm dim} - s$ (version 1) or α given (version 2): s is the dimensionality of the
power law at low q, p the Porod exponent.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | a: size | nm | 10 | [0, ∞) |
| 1 | `sigma_a` | σ_a: width of the log-normal of a | – | 0 | [0, ∞) |
| 2 | `alpha` | α: exponent of the volume-like prefactor a^α | – | 1 | (0, ∞) |
| 3 | `beta` | β: power-law exponent | – | 1 | [0, ∞) |
| 4 | `gamma` | γ: unused by the C code | – | 0 | (-∞, ∞) |
| 5 | `nu` | ν: Bessel order parameter | – | 0.5 | [0, ∞) |
| 6 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_generalized_form_factor_plot.svg
:alt: plot of ff_generalized_form_factor
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 63.66 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.977 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_generalized_form_factor")
p = f.defaults()[:7]  # [a, sigma_a, alpha, beta, gamma, nu, eta] = [10, 0, 1, 1, 0, 0.5, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The parameter γ of ff_generalized_form_factor is not used by the C code (open decision in sasfit_bugs.md).
- Port notes: C fixed 2026-12-23: log-normal average over a by the port's 48-point Gauss-Hermite rule (was cut)

## History

- 2026-11-18: generalized_form_factor left its result uninitialised for σ_a ≠ 0 (C fixed: log-normal average).
- 2026-12-23 (C): the log-normal averages of all three functions use 48-point Gauss–Hermite quadrature in ln a, as the port (were cut at find_LogNorm_int_range, ~3·10⁻⁴); agreement 10⁻¹³.

## References

1. Fedorova, I. S. & Schmidt, P. W. (1978). A general analytical method for calculating particle-dimension distributions from scattering data. Journal of Applied Crystallography 11, 405–411. [doi:10.1107/s0021889878013503](https://doi.org/10.1107/s0021889878013503)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher_sphere`, {ref}`ff_sphere`
