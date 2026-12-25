```{raw} latex
\clearpage
```

(ff_bilayered_vesicle)=
# Unilamellar vesicle with head/tail bilayer

`ff_bilayered_vesicle` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_bilayered_vesicle`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | bilayered vesicle (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_bilayered_vesicle.c` |
| **Python port** | `pysasfit.studio.ports.vesicles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Unilamellar vesicle whose membrane is a symmetric bilayer of head layers (t_h) and a hydrophobic interior (t_t) around a solvent core.

## Sketch

:::{figure} fig/sasfit_spheres_BiLayeredVesicle.png
:alt: Bilayered vesicle
:width: 360px

Bilayered vesicle: core radius R_c, head layers t_h and tail layer t_t with the scattering length density profile. (Figure from the SASfit manual.)
:::

## Mathematics

Radii $R_1 = R_c$, $R_2 = R_1 + t_h$, $R_3 = R_2 + t_t$, $R_4 = R_3 + t_h$:

$$
A = (\eta_h-\eta_{sol})\big[F(R_4) - F(R_3) + F(R_2) - F(R_1)\big] + (\eta_t-\eta_{sol})\big[F(R_3) - F(R_2)\big],
\quad F(R) = \tfrac{4\pi}{3}R^3\Phi(qR),
$$

$I = A^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_c` | R_c: core (inner) radius | nm | 50 | [0, ∞) |
| 1 | `t_h` | t_h: head layer thickness | nm | 1 | [0, ∞) |
| 2 | `t_t` | t_t: thickness of the hydrophobic interior | nm | 3 | [0, ∞) |
| 3 | `eta_sol` | η_sol | nm⁻² | 6 | ℝ |
| 4 | `eta_h` | η_h: SLD of the heads | nm⁻² | 2 | ℝ |
| 5 | `eta_t` | η_t: SLD of the tails | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_bilayered_vesicle_plot.svg
:alt: plot of ff_bilayered_vesicle
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `t_t`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.120e+11 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 6.969e+05 |  |
| R_g (Guinier, from I(q) at small q) | 52.58 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.631 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_bilayered_vesicle")
p = f.defaults()[:6]  # [R_c, t_h, t_t, eta_sol, eta_h, eta_t] = [50, 1, 3, 6, 2, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_c = p[0]
```

## History

- 2026-12-11: plugin version of the libsasfit function BiLayeredVesicle.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellsh_sd_bilayergauss`, {ref}`ff_vesicle_peg_piecew_const`, {ref}`ff_sphere_with_3_shells`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_bilayered_vesicle` is {ref}`ff_sphere_with_3_shells` with core and solvent η_sol and the shells head, tail, head ($t_h$, $t_t$, $t_h$).

The same model in other packages:

- SasView `core_multi_shell`: same with n = 3, core = solvent, shells head/tail/head
