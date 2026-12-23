```{raw} latex
\clearpage
```

(ff_triax_ellip_shell_sq_baba_ahmed_1)=
(ff_triax_ellip_shell_sq_baba_ahmed_2)=
(ff_triax_ellip_shell_syl)=
# Swollen triaxial core-shell ellipsoid (macroscopic cross section)

`ff_triax_ellip_shell_syl` · form factor · plugin `triax_ellip_shell`

| | |
|---|---|
| **Function** | `sasfit_ff_triax_ellip_shell_syl`, `sasfit_ff_triax_ellip_shell_sq_baba_ahmed_1`, `sasfit_ff_triax_ellip_shell_sq_baba_ahmed_2`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `triax_ellip_shell` |
| **SASfit menu** | triax ellip shell (sylvain) (group `ff_user1`, header `sasfit_triax_ellip_shell.h`) |
| **C source** | `src/plugins/triax_ellip_shell/sasfit_ff_triax_ellip_shell_syl.c` |
| **Python port** | `pysasfit.studio.ports.triax_ellip_shell` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Triaxial core-shell ellipsoid whose shell is a swollen polymer layer of known polymer volume, returned as a macroscopic cross section for a given volume fraction; the _sq_baba_ahmed versions multiply it with the charged-sphere structure factor of Baba-Ahmed.

## Sketch

:::{figure} fig/sasfit_Ellipsoid_A4ellipd.png
:alt: Triaxial ellipsoid with semi-axes a, b, c
:width: 320px

Triaxial ellipsoid with semi-axes a, b, c. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_Ellipsoid_triaxEll.png
:alt: Core-shell triaxial ellipsoid
:width: 360px

Core-shell triaxial ellipsoid: core (red) and shell (blue). (Figure from the SASfit manual.)
:::

## Mathematics

With $b = a + \Delta b$, $c = b + \Delta c$, the shell holds the polymer volume $vV_c$, so its solvent fraction is
$w = 1 - vV_c/(V_t - V_c)$ and $\eta_{sh} = (1-w)\eta_{sh,dry} + w\eta_{sol}$. The result is the macroscopic cross
section $I(q) = n\,P(q)$ with $n = \varphi/((1+v)V_c)$ and $P$ of {ref}`ff_triax_ellip_shell` (monodisperse).

**With structure factor** (`ff_triax_ellip_shell_sq_baba_ahmed_1/2`, extra parameters α, z_p, ε_r, m_B, z_B, T):
$I = n P(q)\,S(q)$ with {ref}`sq_baba_ahmed_1` (`syl` version) for
$r_{\rm ref} = c\alpha$, $\eta_{\rm ref} = \varphi r_{\rm ref}^3/(abc)$ (variant 1, as in C) or
$r_{\rm ref} = \alpha(abc)^{1/3}$, $\eta_{\rm ref} = \varphi\alpha^3$ (variant 2).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | a: smallest core semi-axis | nm | 5 | [0, ∞) |
| 1 | `delta_b` | Δb: b = a + Δb | nm | 1 | [0, ∞) |
| 2 | `delta_c` | Δc: c = b + Δc | nm | 2 | [0, ∞) |
| 3 | `t` | t: shell thickness | nm | 3 | [0, ∞) |
| 4 | `eta_c` | η_c: scattering length density of the core | nm⁻² | 1 | ℝ |
| 5 | `eta_sh_dry` | η_sh,dry: scattering length density of the dry shell polymer | nm⁻² | 0.5 | ℝ |
| 6 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |
| 7 | `phi` | φ: volume fraction of the particles (core + dry polymer) | – | 0.1 | [0, 1) |
| 8 | `v_pol_ap` | v_pol/ap: polymer volume per core volume | – | 0.2 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `w < 0: polymer volume v_pol_ap V_core larger than the shell`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_triax_ellip_shell_syl_plot.svg
:alt: plot of ff_triax_ellip_shell_syl
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `v_pol_ap`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 101.4 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 3318 |  |
| R_g (Guinier, from I(q) at small q) | 5.355 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.923 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_triax_ellip_shell_syl")
p = f.defaults()[:9]  # [a, delta_b, delta_c, t, eta_c, eta_sh_dry, eta_sol, phi, v_pol_ap] = [5, 1, 2, 3, 1, 0.5, 0, 0.1, 0.2]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for a = p[0]
```

## Notes

- Variant 1 scales by α twice: r_ref = cα is passed to sq_baba_ahmed_syl, which multiplies it by α again (r_eff = cα², η_eff = φ c³α⁶/(abc)); listed as an open decision in sasfit_bugs.md.

## References

1. Baba-Ahmed et al.: the plugin is named after this work; the SASfit header gives no reference. The direct correlation function is the Percus–Yevick hard-sphere term plus the Yukawa tail of the MSA.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_triax_ellip_shell`, {ref}`sq_baba_ahmed_1`
