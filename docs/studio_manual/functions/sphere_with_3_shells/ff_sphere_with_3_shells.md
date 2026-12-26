```{raw} latex
\clearpage
```

(ff_sphere_with_3_shells)=
# Sphere with three shells

`ff_sphere_with_3_shells` · form factor · plugin `sphere_with_3_shells`

| | |
|---|---|
| **Function** | `sasfit_ff_sphere_with_3_shells`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphere_with_3_shells` |
| **SASfit menu** | sphere with 3 shells (group `ff_plugins_spheres_shells`, header `sasfit_sphere_with_3_shells.h`) |
| **C source** | `src/plugins/sphere_with_3_shells/sasfit_ff_sphere_with_3_shells.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Concentric sphere with a core and three shells of individual thicknesses and scattering length densities, e.g. a stepwise approximation of a radial profile.

## Sketch

:::{image} fig/ff_sphere_with_3_shells_sketch.svg
:alt: sketch of Sphere with three shells
:width: 360px
:::

## Mathematics

With $R_0 = R_{\rm core}$, $R_k = R_{k-1} + t_{sh,k}$ and $\eta_0 = \eta_{\rm core}$:

$$
A = \sum_{k=0}^{3}(\eta_k - \eta_{k+1})\frac{4\pi}{3}R_k^3\Phi(qR_k),\qquad \eta_4 = \eta_{\rm sol},\qquad I = A^2 .
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius | nm | 5 | [0, ∞) |
| 1 | `t_sh1` | t_sh1: thickness of shell 1 | nm | 2 | [0, ∞) |
| 2 | `t_sh2` | t_sh2: thickness of shell 2 | nm | 2 | [0, ∞) |
| 3 | `t_sh3` | t_sh3: thickness of shell 3 | nm | 2 | [0, ∞) |
| 4 | `eta_core` | η_core | nm⁻² | 1 | ℝ |
| 5 | `eta_sh1` | η_sh1 | nm⁻² | 0.8 | ℝ |
| 6 | `eta_sh2` | η_sh2 | nm⁻² | 0.6 | ℝ |
| 7 | `eta_sh3` | η_sh3 | nm⁻² | 0.4 | ℝ |
| 8 | `eta_sol` | η_sol | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphere_with_3_shells_plot.svg
:alt: plot of ff_sphere_with_3_shells
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `t_sh2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.045e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 5575 |  |
| R_g (Guinier, from I(q) at small q) | 7.897 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.927 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphere_with_3_shells")
p = f.defaults()[:9]  # [R_core, t_sh1, t_sh2, t_sh3, eta_core, eta_sh1, eta_sh2, eta_sh3, eta_sol] = [5, 2, 2, 2, 1, 0.8, 0.6, 0.4, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spherical_shell_iii`, {ref}`ff_linshell`, {ref}`ff_coreshellmicrogel`, {ref}`ff_bilayered_vesicle`, {ref}`ff_multilamellar_vesicle`, {ref}`ff_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_linshell` with $x_{in} = x_{out} = x$ is {ref}`ff_sphere_with_3_shells` with one shell: $t_1 = \Delta R$, $t_2 = t_3 = 0$, $\eta_{sh1} = (1-x)\eta_{sh} + x\eta_{solv}$; the same holds for `ff_expshell` with any α.
- {ref}`ff_coreshellmicrogel` with $\sigma_{core} = \sigma_{sh,in} = \sigma_{out} = 0$ is {ref}`ff_sphere_with_3_shells` with $R_{core} = W_{core}$, $t_1 = D$ ($\eta_{sh1} = \eta_{sol}$), $t_2 = W_{sh}$ ($\eta_{sh2} = \eta_{shell}$), $t_3 = 0$.
- {ref}`ff_bilayered_vesicle` is {ref}`ff_sphere_with_3_shells` with core and solvent η_sol and the shells head, tail, head ($t_h$, $t_t$, $t_h$).
- {ref}`ff_multilamellar_vesicle` with n = 1 is {ref}`ff_sphere_with_3_shells` with a solvent core and one shell ($t_1 = t_{sh}$).
- {ref}`ff_spherical_shell_iii` is {ref}`ff_sphere_with_3_shells` with one shell: $R_{core} = R$, $t_1 = \Delta R$, η_core = η₁, η_sh1 = η₂, η_sol = 0.
- {ref}`ff_sphere_with_3_shells` with equal scattering length densities of core and shells is {ref}`ff_sphere` with $R = R_{core} + t_1 + t_2 + t_3$.

The same model in other packages:

- SasView `core_multi_shell`: same (n = 3)
- pySCAtter `CoreShellSphere`: same (4 layers)
- mixscatter ParticleBuilder with ConstantProfile layers: same model
- Jscatter `ff.multiShellSphere`: same model
