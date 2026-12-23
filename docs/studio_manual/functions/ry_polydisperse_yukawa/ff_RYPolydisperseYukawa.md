```{raw} latex
\clearpage
```

(ff_RYPolydisperseYukawa)=
# Polydisperse charged spheres (Rogers–Young), measurable S(q)

`ff_RYPolydisperseYukawa` · form factor · plugin `ry_polydisperse_yukawa`

| | |
|---|---|
| **Function** | `sasfit_ff_RYPolydisperseYukawa` |
| **Type** | form factor |
| **Plugin** | `ry_polydisperse_yukawa` |
| **SASfit menu** | RY polydisperse hard-core Yukawa (group `ff_user1`, header `sasfit_ry_polydisperse_yukawa.h`) |
| **C source** | `src/plugins/ry_polydisperse_yukawa/sasfit_ff_RYPolydisperseYukawa.c` |
| **Python port** | `pysasfit.studio.ports.leftovers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-05. |

## Description

Measurable structure factor of polydisperse charged colloids (screened Coulomb repulsion, DLVO) from the multicomponent Ornstein–Zernike equation with the Rogers–Young closure; the size distribution is discretised into classes.

## Sketch

:::{image} fig/ff_RYPolydisperseYukawa_sketch.svg
:alt: sketch of Polydisperse charged spheres (Rogers–Young), measurable S(q)
:width: 360px
:::

## Mathematics

The Schulz distribution is replaced by p classes (generalised Gauss–Laguerre nodes, moment matching). The pair
potential is the DLVO repulsion with the factorised amplitudes of D'Aguanno & Klein,
$\beta u_{ij} = A_iA_j\,e^{-\kappa r}/r$, $A_i = Z_i\sqrt{L_B}\,e^{\kappa\sigma_i/2}/(1 + \kappa\sigma_i/2)$,
$\kappa^2 = 4\pi L_B\sum_i\rho_iZ_i$ (counter-ions only), hard cores at $\sigma_{ij}$. The multicomponent OZ equation
with the Rogers–Young closure
$g_{ij} = e^{-\beta u_{ij}}\big[1 + \frac{e^{f(r)\gamma_{ij}} - 1}{f(r)}\big]$, $f = 1 - e^{-\alpha r}$, is solved on
4095 points, and the result is the measurable structure factor
$S^M(q) = \sum_{ij}\sqrt{x_ix_j}F_iF_jS_{ij}/\sum_ix_iF_i^2$ with sphere amplitudes $F_i$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `sigma` | σ: mean particle diameter | nm | 100 | (0, ∞) |
| 1 | `s_rel` | s_rel: relative width of the Schulz distribution | – | 0.1 | [0, 1) |
| 2 | `phi` | φ: volume fraction | – | 0.05 | (0, 1) |
| 3 | `Z` | Z: charge of a particle of mean size (elementary charges) | – | 30 | ℝ |
| 4 | `L_B` | L_B: Bjerrum length | nm | 0.71 | (0, ∞) |
| 5 | `alpha` | α: Rogers–Young mixing parameter | – | 1 | (0, ∞) |
| 6 | `nclass` | nclass: number of size classes | – | 3 | [1, ∞) |
| 7 | `chargeExp` | chargeExp: charge scaling Z_i = Z (σ_i/σ)^chargeExp | – | 1 | ℝ |

Conditions between parameters (checked before evaluation):

- error if `s_rel out of [0,1)`
- error if `phi out of (0,1)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_RYPolydisperseYukawa_plot.svg
:alt: plot of ff_RYPolydisperseYukawa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `phi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.06789 |  |
| main peak position q* | 0.03601 |  |
| main peak height S(q*) | 1.048 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_RYPolydisperseYukawa")
p = f.defaults()[:8]  # [sigma, s_rel, phi, Z, L_B, alpha, nclass, chargeExp] = [100, 0.1, 0.05, 30, 0.71, 1, 3, 1]
q = np.linspace(0, 0.15, 200)
S = f.intensity(q, p)
```

## Notes

- The port converges the OZ fixed point to 1e-11, the C code stops at 1e-8 and warm-starts from the previous solve (agreement ≈ 1e-5).
- Despite the ff_ prefix the function returns a structure factor.
- Port notes: returns the measurable structure factor S^M(q) of polydisperse charged spheres (multicomponent OZ, Rogers-Young closure with a given alpha); the port converges the OZ fixed point to 1e-11, C stops at 1e-8 (KINSOL Anderson / Newton-Krylov / Picard) and warm-starts from the previous solve, hence rtol 1e-5

## References

1. Rogers, F. J. & Young, D. A. (1984). New, thermodynamically consistent, integral equation for simple fluids. Phys. Rev. A 30, 999–1007. [doi:10.1103/PhysRevA.30.999](https://doi.org/10.1103/PhysRevA.30.999)
2. D'Aguanno, B. & Klein, R. (1991). Structural effects of polydispersity in charged colloidal dispersions. J. Chem. Soc. Faraday Trans. 87, 379–390. [doi:10.1039/FT9918700379](https://doi.org/10.1039/FT9918700379)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_RMSA`, {ref}`sq_baba_ahmed_1`
