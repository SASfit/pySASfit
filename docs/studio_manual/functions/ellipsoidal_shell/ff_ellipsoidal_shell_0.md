```{raw} latex
\clearpage
```

(ff_ellipsoidal_shell_0t)=
(ff_ellipsoidal_shell_rp)=
(ff_ellipsoidal_shell_rp_t)=
(ff_ellipsoidal_shell_re)=
(ff_ellipsoidal_shell_re_t)=
(ff_ellipsoidal_shell_2)=
(ff_ellipsoidal_shell_2t)=
(ff_ellipsoidal_shell_0)=
# Core-shell spheroid with solvent in core and shell

`ff_ellipsoidal_shell_0` · form factor · plugin `ellipsoidal_shell`

| | |
|---|---|
| **Function** | `sasfit_ff_ellipsoidal_shell_0`, `sasfit_ff_ellipsoidal_shell_0t`, `sasfit_ff_ellipsoidal_shell_rp`, `sasfit_ff_ellipsoidal_shell_rp_t`, `sasfit_ff_ellipsoidal_shell_re`, `sasfit_ff_ellipsoidal_shell_re_t`, `sasfit_ff_ellipsoidal_shell_2`, `sasfit_ff_ellipsoidal_shell_2t`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `ellipsoidal_shell` |
| **SASfit menu** | ellipsoidal shell (group `ff_spheroid_obj`, header `sasfit_ellipsoidal_shell.h`) |
| **C source** | `src/plugins/ellipsoidal_shell/sasfit_ff_ellipsoidal_shell_0.c` |
| **Python port** | `pysasfit.studio.ports.ellipsoidal_shell` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Randomly oriented core-shell spheroid (polar radius R_p, equatorial radius R_e, shell thickness t) whose core and shell may contain solvent, with optional log-normal distributions of the radii and/or the shell.

## Sketch

:::{figure} fig/sasfit_Ellipsoid_ellipsoidalShell.png
:alt: Core-shell spheroid in section
:width: 360px

Core-shell spheroid in section: core semi-axes R_p (polar) and R_e (equatorial), shell thickness t; rotation about the polar axis. (Figure from the SASfit manual.)
:::

## Mathematics

With $\eta' = \eta(1-x) + \eta_{\rm solv}x$, $A = R_p$, $B = R_e$:

$$
F(q,\mu) = (\eta_c'-\eta_{sh}')V_c\Phi(qr_c) + (\eta_{sh}'-\eta_{\rm solv})V_t\Phi(qr_t),
$$

$r_c = \sqrt{A^2\mu^2 + B^2(1-\mu^2)}$, $r_t = \sqrt{(A+t)^2\mu^2 + (B+t)^2(1-\mu^2)}$,
$V_c = \frac{4\pi}{3}AB^2$, $V_t = \frac{4\pi}{3}(A+t)(B+t)^2$, $P = \int_0^1\langle F^2\rangle_\nu\,\mathrm d\mu$.

| function | scaled by ν |
|---|---|
| `_0` | – |
| `_0t` | t |
| `_rp` / `_rp_t` | R_p / R_p, t |
| `_re` / `_re_t` | R_e / R_e, t |
| `_2` / `_2t` | R_p, R_e / R_p, R_e, t |

**Size distribution.** A scale factor ν with a log-normal distribution (median 1, width σ; σ = 0 monodisperse)
multiplies the lengths listed in the table; Gauss–Legendre in ln ν on $[-8\sigma, 6\sigma^2 + 8\sigma]$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_polar` | R_polar: polar core radius | nm | 10 | [0, ∞) |
| 1 | `R_equatorial` | R_equatorial: equatorial core radius | nm | 5 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `t` | t: shell thickness | nm | 1 | [0, ∞) |
| 4 | `dummy` | σ: width of the log-normal of ν (unused for _0) | – |  | [0, ∞) |
| 5 | `eta_core` | η_core | nm⁻² | 1 | ℝ |
| 6 | `eta_shell` | η_shell | nm⁻² | 0.5 | ℝ |
| 7 | `eta_solv` | η_solv | nm⁻² | 0 | ℝ |
| 8 | `x_core` | x_core: solvent fraction in the core | – | 0 | [0, 1] |
| 9 | `x_shell` | x_shell: solvent fraction in the shell | – | 0 | [0, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ellipsoidal_shell_0_plot.svg
:alt: plot of ff_ellipsoidal_shell_0
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R_equatorial`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.831e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1659 |  |
| R_g (Guinier, from I(q) at small q) | 5.939 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.361 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ellipsoidal_shell_0")
p = f.defaults()[:10]  # [R_polar, R_equatorial, dummy, t, dummy, eta_core, eta_shell, eta_solv, x_core, x_shell] = [10, 5, 0, 1, 0, 1, 0.5, 0, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_polar = p[0]
```

## History

- 2026-11-24: _re and _re_t scaled the polar radius; several volume functions were wrong (re_v coefficients, 2t_v = 0, 0_v the core volume) (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron Scattering. New York: Plenum.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spheroid_R`, {ref}`ff_triax_ellip_shell`, {ref}`ff_akaganeite_ellsh`, {ref}`sq_p__q___thin_ellipsoidal_shell`, {ref}`ff_js_multishell_ellipsoid`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_ellipsoidal_shell_0` is {ref}`ff_triax_ellip_shell` with a = b = $R_e$ (constant shell thickness).
- {ref}`sq_p__q___thin_ellipsoidal_shell` is the limit t → 0 of {ref}`ff_ellipsoidal_shell_0`/t² with $R_e = R$, $R_p = \varepsilon R$, η_core = η_solv and η_shell − η_solv = 1; the difference decreases ∝ t ($8\cdot10^{-6}$ at $t = 2\cdot10^{-6}R$).
- {ref}`ff_js_multishell_ellipsoid` with n = 2, tp1 = $R_p$, te1 = $R_e$, tp2 = te2 = t is {ref}`ff_ellipsoidal_shell_0` (agreement $10^{-14}$).

The same model in other packages:

- SasView `core_shell_ellipsoid`: same (constant shell thickness)
