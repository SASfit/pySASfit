```{raw} latex
\clearpage
```

(ff_linshell2)=
(ff_radial_profile_of_linshell)=
(ff_radial_profile_of_linshell2)=
(ff_linshell)=
# Core with a linear shell profile

`ff_linshell` · form factor · plugin `fuzzysphere`

| | |
|---|---|
| **Function** | `sasfit_ff_linshell`, `sasfit_ff_linshell2`, `sasfit_ff_radial_profile_of_linshell`, `sasfit_ff_radial_profile_of_linshell2`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `fuzzysphere` |
| **SASfit menu** | LinShell (group `ff_plugins_fuzzy_sph`, header `sasfit_fuzzysphere.h`) |
| **C source** | `src/plugins/fuzzysphere/sasfit_ff_LinShell.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Homogeneous core with a shell whose solvent fraction changes linearly from x_in to x_out, e.g. swollen polymer shells. ff_linshell2 is parametrised by the total radius; the radial_profile functions return η(r).

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_linshell_sketch.svg
:alt: sketch of Core with a linear shell profile
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_linshell_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

:::{figure} fig/sasfit_spheres_linshell.png
:alt: Core with a shell in which the scattering length density changes linearly, and the profile
:width: 340px

Core with a shell in which the scattering length density changes linearly, and the profile. (Figure from the SASfit manual.)
:::

## Mathematics

In the shell, $\eta_{\rm in} = (1-x_{\rm in})\eta_{\rm sh} + x_{\rm in}\eta_{\rm solv}$ at $R_c$ and the same with
$x_{\rm out}$ at $R_o = R_c + \Delta R$, linear in between: $\eta(r) - \eta_{\rm solv} = mr + b$ with
$m = (\eta_{\rm out}-\eta_{\rm in})/\Delta R$, $b = \eta_{\rm in} - \eta_{\rm solv} - mR_c$. Then

$$
F(q) = (\eta_{\rm core}-\eta_{\rm solv})V(R_c)\Phi(qR_c) + b\big[V(R_o)\Phi(qR_o) - V(R_c)\Phi(qR_c)\big]
 + 4\pi m\big[R_o^4\chi(qR_o) - R_c^4\chi(qR_c)\big],
$$

$$
\chi(x) = \int_0^1 t^3\,\frac{\sin xt}{xt}\,\mathrm dt = \frac{2x\sin x - (x^2-2)\cos x - 2}{x^4},
$$

$I = F^2$. `ff_linshell2` has $R_{\rm tot}$ as first parameter ($R_c = R_{\rm tot} - \Delta R$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius (linshell2: total radius R_tot) | nm | 20 | [0, ∞) |
| 1 | `dR` | ΔR: shell thickness | nm | 10 | [0, ∞) |
| 2 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 3 | `eta_sh` | η_sh: scattering length density of the dry shell material | nm⁻² | 1 | ℝ |
| 4 | `x_in_solv` | x_in: solvent fraction in the shell at its inner surface | – | 0 | [0, 1] |
| 5 | `x_out_solv` | x_out: solvent fraction in the shell at its outer surface | – | 1 | [0, 1] |
| 6 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_linshell_plot.svg
:alt: plot of ff_linshell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `x_out_solv`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.633e+09 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1.131e+05 |  |
| R_g (Guinier, from I(q) at small q) | 20.23 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -6.936 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_linshell")
p = f.defaults()[:7]  # [R_core, dR, eta_core, eta_sh, x_in_solv, x_out_solv, eta_solv] = [20, 10, 1, 1, 0, 1, 0]
q = np.logspace(-2, 0.301, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- The volume function returns the sphere of radius R_core + ΔR (linshell2: R_tot).

## History

- 2026-11-23: LinShell2 had an unparenthesised macro (q·R_tot − ΔR); the closed forms lost digits at small q; the LinShell volumes were 0 (C fixed).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_expshell`, {ref}`ff_fuzzysphere`, {ref}`ff_sphere_with_3_shells`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_expshell` with α = 0 is {ref}`ff_linshell`.
- {ref}`ff_linshell` with $x_{in} = x_{out} = x$ is {ref}`ff_sphere_with_3_shells` with one shell: $t_1 = \Delta R$, $t_2 = t_3 = 0$, $\eta_{sh1} = (1-x)\eta_{sh} + x\eta_{solv}$; the same holds for `ff_expshell` with any α.

The same model in other packages:

- mixscatter ConstantProfile core and LinearProfile shell: same (contrasts relative to the solvent)
- SasView `onion`: same shape for a small exponent (A = 10⁻⁵: 7·10⁻⁵); onion's A = 0 is a constant shell (ρ_in), not the linear limit
