```{raw} latex
\clearpage
```

(ff_multilamellar_vesicle)=
# Multilamellar vesicle (concentric shells)

`ff_multilamellar_vesicle` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_multilamellar_vesicle`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | multilamellar vesicle (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_multilamellar_vesicle.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Multilamellar vesicle made of n concentric shells of thickness t_sh separated by solvent layers t_sol around a solvent core; a fractional n mixes n and n + 1 shells.

## Sketch

:::{figure} fig/sasfit_spheres_multilamellar_vesicle.png
:alt: Multilamellar vesicle
:width: 360px

Multilamellar vesicle: core radius R_c, n shells of thickness t_sh separated by solvent layers t_sol. (Figure from the SASfit manual.)
:::

## Mathematics

The shell $j = 0, \dots, n-1$ spans $R_c + j(t_{sh} + t_{sol}) \le r \le R_c + j(t_{sh}+t_{sol}) + t_{sh}$;

$$
A_n = (\eta_{\rm shell} - \eta_{\rm sol})\sum_{j}\big[V(R_{j,o})\Phi(qR_{j,o}) - V(R_{j,i})\Phi(qR_{j,i})\big],
$$

and for $n = N + w$ ($0 \le w < 1$): $I = (1-w)A_N^2 + wA_{N+1}^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_c` | R_c: core radius | nm | 10 | [0, ∞) |
| 1 | `t_sh` | t_sh: shell thickness | nm | 2 | [0, ∞) |
| 2 | `t_sol` | t_sol: thickness of the solvent layers | nm | 1 | [0, ∞) |
| 3 | `eta_shell` | η_shell | nm⁻² | 1 | [0, ∞) |
| 4 | `eta_sol` | η_sol | nm⁻² | 1.2 | [0, ∞) |
| 5 | `n` | n: number of shells | – | 2 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_multilamellar_vesicle_plot.svg
:alt: plot of ff_multilamellar_vesicle
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.550e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 2.443e+04 |  |
| R_g (Guinier, from I(q) at small q) | 13 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.922 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_multilamellar_vesicle")
p = f.defaults()[:6]  # [R_c, t_sh, t_sol, eta_shell, eta_sol, n] = [10, 2, 1, 1, 1.2, 2]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_c = p[0]
```

## Notes

- Port notes: C _v returns the outer radius; the port returns the volume

## History

- 2026-11-18: the C volume function returned the outer radius (now the volume).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_rnd_multilamellar_vesicle`, {ref}`ff_mlv_frielinghaus`, {ref}`ff_bilayered_vesicle`, {ref}`ff_sphere_with_3_shells`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_multilamellar_vesicle` with n = 1 is {ref}`ff_sphere_with_3_shells` with a solvent core and one shell ($t_1 = t_{sh}$).

The same model in other packages:

- SasView `multilayer_vesicle`: same model
