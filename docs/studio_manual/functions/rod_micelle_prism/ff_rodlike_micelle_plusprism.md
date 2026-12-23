```{raw} latex
\clearpage
```

(ff_rodlike_micelle_plusprism)=
# Rod-like micelle with PRISM structure factor

`ff_rodlike_micelle_plusprism` · form factor · plugin `rod_micelle_prism`

| | |
|---|---|
| **Function** | `sasfit_ff_rodlike_micelle_plusprism`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `rod_micelle_prism` |
| **SASfit menu** | Rodlike_Micelle_PlusPrism (group `ff_user2`, header `sasfit_rod_micelle_prism.h`) |
| **C source** | `src/plugins/rod_micelle_prism/sasfit_ff_rodlike_micelle_plusprism.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Core-shell rod with elliptical core (rod-like micelle) multiplied by the PRISM structure factor of rods, for semidilute solutions of cylindrical micelles; several choices of the excluded-volume parameter.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_ellCylShell_shape.png
:alt: Cross section
:width: 360px

Cross section: elliptical core with semi-axes R and εR (contrast η_c), shell of thickness t (η_sh). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = P(q)\,S_{\rm PRISM}(q),\qquad S_{\rm PRISM} = \frac{1}{1 + \nu\,c(q)P(q)/P(0)},
$$

with $P(q)$ of the core-shell rod (elliptical core, orientation average, or for j = 1 the decoupled
$L^2P_{\rm rod}(qL)P_{cs}(q)$) and the PRISM coupling ν fixed by the low-q limit $S(0) = 1/(1 + 2B\varphi)$ with the
excluded-volume parameter B from Cotton's or Pedersen's expressions, the scaled-particle (SPT) or fundamental-measure
(FMT) third virial coefficient, or given directly (k = 5).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius | nm | 20 | [0, ∞) |
| 1 | `epsilon` | ε: axis ratio of the elliptical core | – | 1 | (0, ∞) |
| 2 | `L` | L: rod length | nm | 200 | [0, ∞) |
| 3 | `t` | t: shell thickness | nm | 10 | [0, ∞) |
| 4 | `eta_core` | η_core | nm⁻² | 0 | ℝ |
| 5 | `eta_sh` | η_sh | nm⁻² | 1.5 | ℝ |
| 6 | `eta_sol` | η_sol | nm⁻² | 6 | ℝ |
| 7 | `phi` | φ: volume fraction of the rods | – | 0.01 | [0, 1) |
| 8 | `d_eff/B3` | d_eff/B₃: effective diameter or B_eff (see 'how') | nm | 2 | [0, ∞) |
| 9 | `how` | how = 10 j + k: j = 1 decoupled P(q), else orientation average; k = 1 Cotton, 2 Pedersen, 3 B₃ (SPT), 4 B₃ (FMT), 5 B_eff given | – | 13 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `how modulo 10 must be 1..5`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rodlike_micelle_plusprism_plot.svg
:alt: plot of ff_rodlike_micelle_plusprism
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `phi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.363e+12 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 5.655e+05 |  |
| R_g (Guinier, from I(q) at small q) | 62.41 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.806 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rodlike_micelle_plusprism")
p = f.defaults()[:10]  # [R, epsilon, L, t, eta_core, eta_sh, eta_sol, phi, d_eff/B3, how] = [20, 1, 200, 10, 0, 1.5, 6, 0.01, 2, 13]
q = np.logspace(-3, 0.477, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_capped_cylinder`, {ref}`sq_p__q___worm_ps3_`
