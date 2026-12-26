```{raw} latex
\clearpage
```

(ff_spherical_shell_ii)=
(ff_hollow_sphere)=
(ff_spherical_shell_iii)=
# Spherical shells II and III, hollow sphere

`ff_spherical_shell_iii` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_spherical_shell_iii`, `sasfit_ff_spherical_shell_ii`, `sasfit_ff_hollow_sphere`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | spherical shell iii (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_spherical_shell_iii.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Variants of the concentric core-shell sphere: shell III (core radius R, shell thickness ΔR, two contrasts), shell II (relative core radius ν and contrast ratio μ) and the hollow sphere (empty core).

## Sketch

:::{figure} fig/sasfit_manual_shell1_3.png
:alt: Spherical shells i, ii and iii
:width: 520px

Spherical shells i, ii and iii. (Figure from the SASfit manual.)
:::

## Mathematics

With $F(R, \eta) = \eta\frac{4\pi}{3}R^3\Phi(qR)$:

* **shell III** (`ff_spherical_shell_iii`): $A = F(R+\Delta R, \eta_2) - F(R, \eta_2 - \eta_1)$;
* **shell II** (`ff_spherical_shell_ii`: R, ν, μ, η, 0 ≤ ν < 1): $A = F(R, \eta) - F(\nu R, \eta(1-\mu))$, i.e. outer
  radius R, core radius νR with contrast μη;
* **hollow sphere** (`ff_hollow_sphere`: R, ΔR, –, η): shell III with η₁ = 0.

$I = A^2$.

with the normalised amplitude of a homogeneous sphere

$$
\Phi(x) = \frac{3\,(\sin x - x\cos x)}{x^3}, \qquad \Phi(0) = 1, \qquad V(R) = \frac{4\pi}{3}R^3 .
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius | nm | 10 | [0, ∞) |
| 1 | `dR` | ΔR: shell thickness | nm | 2 | [0, ∞) |
| 2 | `eta1` | η₁: contrast of the core | nm⁻² | 1.000e+10 | ℝ |
| 3 | `eta2` | η₂: contrast of the shell | nm⁻² | -5.000e+09 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_spherical_shell_iii_plot.svg
:alt: plot of ff_spherical_shell_iii
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.097e+26 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 7238 |  |
| R_g (Guinier, from I(q) at small q) | 4.913 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.036 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_spherical_shell_iii")
p = f.defaults()[:4]  # [R, dR, eta1, eta2] = [10, 2, 1.000e+10, -5.000e+09]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spherical_shell_i`, {ref}`ff_sphere_with_3_shells`, {ref}`sq_p__q___thin_spherical_shell`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_spherical_shell_ii` and {ref}`ff_spherical_shell_iii` are the same shell in two parametrisations.
- {ref}`sq_p__q___thin_spherical_shell` is the limit ΔR → 0 of {ref}`ff_hollow_sphere`/(η ΔR)² (inner radius R); the difference decreases ∝ ΔR.
- {ref}`ff_spherical_shell_iii` is {ref}`ff_sphere_with_3_shells` with one shell: $R_{core} = R$, $t_1 = \Delta R$, η_core = η₁, η_sh1 = η₂, η_sol = 0.
- {ref}`ff_hollow_sphere` is {ref}`ff_spherical_shell_iii` with η₁ = 0 and η₂ = η (inner radius R).

The same model in other packages:

- SasView `core_shell_sphere`: same model
- pySCAtter `CoreShellSphere`: same model
- SasView `vesicle` (for `ff_hollow_sphere`): same model
- mixscatter EmptyProfile core and ConstantProfile shell (for `ff_hollow_sphere`): same model
