```{raw} latex
\clearpage
```

(ff_tetrahedrondoubleshell)=
(ff_doubleshellchain)=
# Linear chain or tetrahedral cluster of double-shell spheres

`ff_doubleshellchain` · form factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_ff_doubleshellchain`, `sasfit_ff_tetrahedrondoubleshell` |
| **Type** | form factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | DoubleShellChain (group `ff_clusters`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_ff_doubleshellchain.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Clusters of n equal double-shell spheres (core plus two shells, the outer one possibly solvated): a linear chain (doubleshellchain) or up to five spheres in two face-sharing tetrahedra (tetrahedrondoubleshell).

## Sketch

:::{figure} fig/sasfit_cluster_l_doubleshell.png
:alt: Two double-shell spheres (core R_c, shells ΔR₁, ΔR₂) with the gap L; the chain or tetrahedral cluster consists of n of them
:width: 440px

Two double-shell spheres (core R_c, shells ΔR₁, ΔR₂) with the gap L; the chain or tetrahedral cluster consists of n of them. (Figure from the SASfit manual.)
:::

## Mathematics

With the double-shell amplitude A(q) and the centre distance $R_{12} = 2(R_c + \Delta R_1 + \Delta R_2) + L$:

$$
I(q) = A^2\sum_{i,j}\frac{\sin(qr_{ij})}{qr_{ij}},
$$

$r_{ij} = |i-j|R_{12}$ for the chain (non-integer n: $(1-w)S(\lfloor n\rfloor) + wS(\lfloor n\rfloor + 1)$), and the
distances of the cluster for the tetrahedral version (sphere 5 on the face opposite sphere 4, so that the pair 4–5
is $\sqrt{8/3}R_{12}$ apart).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_c` | R_c: core radius | nm | 5 | [0, ∞) |
| 1 | `DR1` | ΔR₁: thickness of shell 1 | nm | 1 | [0, ∞) |
| 2 | `DR2` | ΔR₂: thickness of shell 2 | nm | 1 | [0, ∞) |
| 3 | `L` | L: gap between neighbouring spheres | nm | 2 | ℝ |
| 4 | `eta_c` | η_c | nm⁻² | 1 | ℝ |
| 5 | `eta_1` | η₁ | nm⁻² | 2 | ℝ |
| 6 | `eta_2` | η₂ | nm⁻² | 1.5 | ℝ |
| 7 | `eta_sol` | η_sol | nm⁻² | 0 | ℝ |
| 8 | `x_sol_sh2` | x_sol,sh2: solvent fraction in shell 2 | – | 0 | [0, 1] |
| 9 | `n` | n: number of spheres (chain: non-integer n interpolates; tetrahedron: 1–5) | – | 3 | [1, ∞) |

Conditions between parameters (checked before evaluation):

- error if `|X_SOL_SH2 - 0.5| > 0.5`
- error if `(2*(Rc+DR1+DR2)+L) < 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_doubleshellchain_plot.svg
:alt: plot of ff_doubleshellchain
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.908e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 14.21 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.014 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_doubleshellchain")
p = f.defaults()[:10]  # [R_c, DR1, DR2, L, eta_c, eta_1, eta_2, eta_sol, x_sol_sh2, n] = [5, 1, 1, 2, 1, 2, 1.5, 0, 0, 3]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## History

- 2026-11-18: doubleshellchain summed only the last row of the pair matrix for non-integer n; the tetrahedron used √(6/3) R12 for the pair 4–5, which is not realisable in 3D (C fixed).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_two_attached_spheres`, {ref}`sq_cluster__linear_chain_`
