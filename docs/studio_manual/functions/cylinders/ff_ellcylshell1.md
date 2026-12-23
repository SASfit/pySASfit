```{raw} latex
\clearpage
```

(ff_ellcylshell2)=
(ff_cylshell1)=
(ff_cylshell2)=
(ff_ellcylshell1)=
# Core-shell cylinder with elliptical or circular cross section

`ff_ellcylshell1` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_ellcylshell1`, `sasfit_ff_ellcylshell2`, `sasfit_ff_cylshell1`, `sasfit_ff_cylshell2`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | ellCylShell1 (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_ellcylshell1.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Randomly oriented cylinder with an elliptical core (semi-axes R, εR) and a shell of thickness t on the mantle only (ellcylshell1) or also on both end caps (ellcylshell2); cylshell1/2 are the circular versions (ε = 1).

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_ellCylShell_shape.png
:alt: Cross section
:width: 360px

Cross section: elliptical core with semi-axes R and εR (contrast η_c), shell of thickness t (η_sh). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_cylindrical_obj_CylShell.png
:alt: Left
:width: 380px

Left: shell on the mantle only (cylshell1, ellcylshell1); right: shell also on the end caps (cylshell2, ellcylshell2). (Figure from the SASfit manual.)
:::

## Mathematics

With $\kappa = 0$ (type 1, mantle only) or $\kappa = 1$ (type 2, caps too), $\Lambda(u) = 2J_1(u)/u$ and
$r(\varphi) = \sqrt{a^2\sin^2\varphi + b^2\cos^2\varphi}$ for the semi-axes $(a, b)$:

$$
A = \pi\varepsilon R^2L(\eta_c-\eta_{sh})\,j_0\big(\tfrac{qL}{2}\cos\alpha\big)\Lambda(qr_{\rm in}\sin\alpha)
 + \pi(R+t)(\varepsilon R+t)(L+2\kappa t)(\eta_{sh}-\eta_{\rm sol})\,j_0\big(q(\tfrac L2+\kappa t)\cos\alpha\big)\Lambda(qr_{\rm out}\sin\alpha),
$$

$$
P(q) = \frac{2}{\pi}\int_0^{\pi/2}\mathrm d\varphi\int_0^{\pi/2}A^2\sin\alpha\,\mathrm d\alpha .
$$

`ff_cylshell1` and `ff_cylshell2` are the same with ε = 1 (the ε parameter is ignored).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core semi-axis | nm | 5 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 1 | [0, ∞) |
| 2 | `epsilon` | ε: axis ratio of the core ellipse | – | 1 | (0, ∞) |
| 3 | `L` | L: core length | nm | 40 | [0, ∞) |
| 4 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 5 | `eta_shell` | η_shell: scattering length density of the shell | nm⁻² | 0.5 | ℝ |
| 6 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ellcylshell1_plot.svg
:alt: plot of ff_ellcylshell1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.469e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 4524 |  |
| R_g (Guinier, from I(q) at small q) | 12.21 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.68 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ellcylshell1")
p = f.defaults()[:7]  # [R, t, epsilon, L, eta_core, eta_shell, eta_solv] = [5, 1, 1, 40, 1, 0.5, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## History

- 2026-11-24: ellcylshell with ε ≠ 1 was ~1/(4π) too small (double weighting); the type-2 volumes omitted the caps (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_longcylshell`, {ref}`ff_pcs_ellcylsh`, {ref}`ff_js_multishell_cylinder`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cylshell1` with t = 0 is {ref}`ff_cylinder`.
- {ref}`ff_js_multishell_cylinder` with n = 2 and flat ends is {ref}`ff_cylshell1` with ε = 1.

The same model in other packages:

- SasView `core_shell_cylinder` (for `ff_cylshell2`): same; sasmodels' quadrature is 10⁻⁴ off at high q
- SasView `elliptical_cylinder`: same with t = 0
