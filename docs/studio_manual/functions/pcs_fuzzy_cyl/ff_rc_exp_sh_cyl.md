```{raw} latex
\clearpage
```

(ff_rc_exp_sh_cyl_profile)=
(ff_rc_exp_sh_cyl)=
# Cylinder cross section with an exponential shell

`ff_rc_exp_sh_cyl` · form factor · plugin `pcs_fuzzy_cyl`

| | |
|---|---|
| **Function** | `sasfit_ff_rc_exp_sh_cyl`, `sasfit_ff_rc_exp_sh_cyl_profile`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `pcs_fuzzy_cyl` |
| **SASfit menu** | Rc+Exp_Sh_Cyl (group `ff_plugins_fuzzy_cyl`, header `sasfit_pcs_fuzzy_cyl.h`) |
| **C source** | `src/plugins/pcs_fuzzy_cyl/sasfit_ff_rc_exp_sh_cyl.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy_cyl` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section term of a cylinder with a homogeneous core and an exponentially varying shell with a soft (Fermi) outer edge, e.g. a cylindrical polymer brush.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_rc_exp_sh_cyl_sketch.svg
:alt: sketch of Cylinder cross section with an exponential shell
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_rc_exp_sh_cyl_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Cross-section term.** For a long cylinder (or a large flat object) the form factor factorises into a term of the
long dimension(s) and the cross-section term $P_{cs}(q)$ (Pedersen 1997). For a cylinder with the radial
scattering length density profile $\Delta\eta(r)$,

$$
F_{cs}(q) = 2\pi\int_0^\infty\Delta\eta(r)\,r\,J_0(qr)\,\mathrm dr,\qquad P_{cs}(q) = F_{cs}^2(q),
$$

so that $I(q) \approx P_{\rm rod}(q)\,P_{cs}(q)$ (e.g. as $P_{cs}$ in the *local cylindrical* combinations of
pySASstudio, or multiplied by $\pi/(qL)$ for long rods). $F_{cs}(0) = 2\pi\int\Delta\eta\,r\,\mathrm dr$ is the excess
scattering length per unit length.

**Core with an exponential shell.** Core of radius $R_c$ ($\eta_c$) and a shell of thickness $t$ with, for
$x = (r-R_c)/t \in [0, 1]$,

$$
\eta(r) = \eta_{out} + (\eta_{in}-\eta_{out})(1-x)\,e^{-\alpha x}\quad(\alpha \ge 0),\qquad
\eta(r) = \eta_{in} + (\eta_{out}-\eta_{in})\,x\,e^{(1-x)\alpha}\quad(\alpha < 0),
$$

multiplied by the Fermi cut-off $1/(1+e^{(r-R_c-t)/\sigma_s})$ and truncated at $R_c + t$. $F_{cs}$ is the closed core
term plus the Hankel integral over the shell (panels of at most $\sigma_s$ over the cut-off). The volume function is
$\pi(R_c+t)^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rc` | R_c: core radius | nm | 5 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 5 | [0, ∞) |
| 2 | `alpha` | α: decay parameter of the shell profile (sign selects the form) | – | 1 | (-∞, ∞) |
| 3 | `sigma_s` | σ_s: width of the Fermi cut-off at R_c + t | nm | 0.5 | [0, ∞) |
| 4 | `eta_c` | η_c: scattering length density of the core | [η] | 1 | (-∞, ∞) |
| 5 | `eta_sh_in` | η_sh,in: scattering length density at the inner edge of the shell | [η] | 0.8 | (-∞, ∞) |
| 6 | `eta_sh_out` | η_sh,out: scattering length density at the outer edge | [η] | 0.2 | (-∞, ∞) |
| 7 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rc_exp_sh_cyl_plot.svg
:alt: plot of ff_rc_exp_sh_cyl
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.735e+04 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 314.2 |  |
| R_g (Guinier, from I(q) at small q) | 7.064 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.959 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rc_exp_sh_cyl")
p = f.defaults()[:8]  # [Rc, t, alpha, sigma_s, eta_c, eta_sh_in, eta_sh_out, eta_solv] = [5, 5, 1, 0.5, 1, 0.8, 0.2, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rc = p[0]
```

## History

- 2026-11-24: boucher_cyl_f used a stale q; the Boucher profiles truncated r to an integer (abs); profile_fuzzy_cyl read σ from p[2], dropped η_sol, multiplied by Δη twice and overwrote r; profile_linsh_cyl used the SLD indices p[3..6] instead of p[5..8]; linsh_cyl_v was 0; rc_exp_sh_cyl_v replaced the wrong parameter; rc_exp_sh_cyl_f integrated over the SLD step at R_c (10⁻⁵ error).

## References

1. Cylindrical brush with exponential shell profile, Macromolecules (2011); the reference given in the SASfit source. [doi:10.1021/ma102624b](https://doi.org/10.1021/ma102624b)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_linsh_cyl`, {ref}`ff_bottlebrush_emp`, {ref}`ff_rod_exp`
