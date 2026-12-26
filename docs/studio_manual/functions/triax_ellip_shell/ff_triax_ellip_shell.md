```{raw} latex
\clearpage
```

(ff_triax_ellip_shell_t)=
(ff_triax_ellip_shell_1)=
(ff_triax_ellip_shell_1t)=
(ff_triax_ellip_shell_2)=
(ff_triax_ellip_shell_2t)=
(ff_triax_ellip_shell_3)=
(ff_triax_ellip_shell_3t)=
(ff_triax_ellip_shell)=
# Core-shell triaxial ellipsoid

`ff_triax_ellip_shell` · form factor · plugin `triax_ellip_shell`

| | |
|---|---|
| **Function** | `sasfit_ff_triax_ellip_shell`, `sasfit_ff_triax_ellip_shell_t`, `sasfit_ff_triax_ellip_shell_1`, `sasfit_ff_triax_ellip_shell_1t`, `sasfit_ff_triax_ellip_shell_2`, `sasfit_ff_triax_ellip_shell_2t`, `sasfit_ff_triax_ellip_shell_3`, `sasfit_ff_triax_ellip_shell_3t`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `triax_ellip_shell` |
| **SASfit menu** | triax ellip shell (group `ff_plugins_triax_ellshells`, header `sasfit_triax_ellip_shell.h`) |
| **C source** | `src/plugins/triax_ellip_shell/sasfit_ff_triax_ellip_shell.c` |
| **Python port** | `pysasfit.studio.ports.triax_ellip_shell` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Randomly oriented triaxial ellipsoid (core semi-axes a, b, c) with a shell of constant thickness t, optionally with a log-normal distribution of a scale factor applied to the shell and/or some of the axes.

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

$$
F(q;\varphi,\mu) = (\eta_c-\eta_{sh})V_c\Phi(qr_c) + (\eta_{sh}-\eta_{sol})V_t\Phi(qr_t),\qquad \Phi(x) = \frac{3(\sin x - x\cos x)}{x^3},
$$

$r_c^2 = (a^2\cos^2\varphi + b^2\sin^2\varphi)(1-\mu^2) + c^2\mu^2$, $r_t$ the same with $a+t, b+t, c+t$,
$V_c = \frac{4\pi}{3}abc$, $V_t = \frac{4\pi}{3}(a+t)(b+t)(c+t)$ and
$P(q) = \frac{2}{\pi}\int_0^{\pi/2}\mathrm d\varphi\int_0^1\mathrm d\mu\,\langle F^2\rangle_\nu$.

| function | lengths scaled by ν |
|---|---|
| `ff_triax_ellip_shell`, `ff_triax_ellip_shell_t` | t |
| `_1` / `_1t` | a / a, t |
| `_2` / `_2t` | a, b / a, b, t |
| `_3` / `_3t` | a, b, c / a, b, c, t |

**Size distribution.** A scale factor ν with a log-normal distribution (median 1, width σ; σ = 0 monodisperse)
multiplies the lengths listed in the table; Gauss–Legendre in ln ν on $[-8\sigma, 6\sigma^2 + 8\sigma]$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | a: core semi-axis | nm | 10 | [0, ∞) |
| 1 | `b` | b: core semi-axis | nm | 5 | [0, ∞) |
| 2 | `c` | c: core semi-axis | nm | 3 | [0, ∞) |
| 3 | `t` | t: shell thickness | nm | 1 | [0, ∞) |
| 4 | `sigma` | σ: width of the log-normal of the scale factor ν | – | 0 | [0, ∞) |
| 5 | `eta_c` | η_c: scattering length density of the core | nm⁻² | 1 | ℝ |
| 6 | `eta_sh` | η_sh: scattering length density of the shell | nm⁻² | 0.5 | ℝ |
| 7 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_triax_ellip_shell_plot.svg
:alt: plot of ff_triax_ellip_shell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `t`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.518e+05 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1106 |  |
| R_g (Guinier, from I(q) at small q) | 5.637 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.539 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_triax_ellip_shell")
p = f.defaults()[:8]  # [a, b, c, t, sigma, eta_c, eta_sh, eta_sol] = [10, 5, 3, 1, 0, 1, 0.5, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for a = p[0]
```

## History

- 2026-11-24: triax_ellip_shell read a third cubature coordinate for σ = 0 and integrated ν without the log-normal weight; the volume functions used the ν of the last cubature point; _t_v had the formula of _1 (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron Scattering. New York: Plenum.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellipsoidal_shell_0`, {ref}`ff_triax_ellip_shell_syl`, {ref}`ff_carved_triax_ellip_shell`, {ref}`ff_spheroid_R`, {ref}`ff_ellipsoid_opo_random`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_triax_ellip_shell` with a = b and t = 0 is {ref}`ff_spheroid_R`.
- {ref}`ff_ellipsoidal_shell_0` is {ref}`ff_triax_ellip_shell` with a = b = $R_e$ (constant shell thickness).
- {ref}`ff_ellipsoid_opo_random` (random orientation) is {ref}`ff_triax_ellip_shell` with t = 0.

The same model in other packages:

- SasView `triaxial_ellipsoid`: same with t = 0
- pySCAtter `TriaxialEllipsoid`: same with t = 0 (a = R, b = bR, c = cR)
- Jscatter `ff.triaxialEllipsoid`: same with t = 0
