```{raw} latex
\clearpage
```

(ff_rod_sd_ellcylsh)=
(ff_worm_ps1_sd_ellcylsh)=
(ff_worm_ps2_sd_ellcylsh)=
(ff_worm_ps3_sd_ellcylsh)=
(ff_worm_kholodenko_sd_ellcylsh)=
(ff_pcs_ellcylsh)=
# Elliptical core-shell cross section; thin rods and worms with this cross section

`ff_pcs_ellcylsh` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_pcs_ellcylsh`, `sasfit_ff_rod_sd_ellcylsh`, `sasfit_ff_worm_ps1_sd_ellcylsh`, `sasfit_ff_worm_ps2_sd_ellcylsh`, `sasfit_ff_worm_ps3_sd_ellcylsh`, `sasfit_ff_worm_kholodenko_sd_ellcylsh` |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | Pcs:ellCylSh (group `ff_plugins_pcslocalcylindrical`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_pcs_ellcylsh.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section factor P_cs(q) of a long cylinder with an elliptical core-shell cross section, and the complete form factors of a thin rod and of worm-like chains (Pedersen–Schurtenberger, Kholodenko) with this cross section.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_ellCylShell_shape.png
:alt: Cross section
:width: 360px

Cross section: elliptical core with semi-axes R and εR (contrast η_c), shell of thickness t (η_sh). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_anisotropic_SketchdiffXSWorm.png
:alt: Locally cylindrical objects
:width: 420px

Locally cylindrical objects: the cross-section factor P_cs(q) combined with the form factor of a rod or a worm-like chain (here with an elliptical core-shell cross section). (Figure from the SASfit manual.)
:::

## Mathematics

$$
A(q,\alpha) = \pi\varepsilon R^2(\eta_c - \eta_{sh})\,\Lambda(qr_{\rm in}) + \pi(R+t)(\varepsilon R+t)(\eta_{sh} - \eta_{\rm solv})\,\Lambda(qr_{\rm out}),
\qquad \Lambda(u) = \frac{2J_1(u)}{u},
$$

with $r(\alpha) = \sqrt{a^2\sin^2\alpha + b^2\cos^2\alpha}$ for the semi-axes $(a, b)$ of the inner $(R, \varepsilon R)$
and outer $(R+t, \varepsilon R+t)$ ellipse; $P_{cs} = \frac{2}{\pi}\int_0^{\pi/2}\langle A^2\rangle\,\mathrm d\alpha$
averaged over the log-normal R and t.

**Rod** (`ff_rod_sd_ellcylsh`, p[5] = L₀, p[6] = σ_L0, contrasts at p[8..10]):
$I = P_{cs}(q)\,\big\langle L^2\big[\frac{2\,\mathrm{Si}(qL)}{qL} - \big(\frac{\sin(qL/2)}{qL/2}\big)^2\big]\big\rangle_L$.

**Worms** (`ff_worm_ps1_sd_ellcylsh`, `_ps2_`, `_ps3_`, `ff_worm_kholodenko_sd_ellcylsh`: Kuhn length $l_b$,
contour length L; ps1 has an excluded-volume switch): $I = P_{cs}(q)\,L^2S(q)$ with the worm-like chain $S(q)$ of
{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_worms_ps3_` or {ref}`ff_kholodenko_worm`. $I(0) = (\Delta\eta AL)^2$.

**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.

**Decoupling.** For objects whose thickness is small compared with their other dimensions,
$P(q) \approx P_{cs}(q)\,P'(q)$ (Pedersen 1997): the cross-section factor $P_{cs}$ (per unit length or area) times
the form factor $P'$ of the infinitely thin object (line, disc, shell); see the structure-factor slot functions
{ref}`sq_p__q___rod`, {ref}`sq_p__q___thin_disc`, {ref}`sq_p__q___thin_ellipsoidal_shell` and
{ref}`sq_p__q___thin_hollow_cylinder`.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R0` | R₀: core semi-axis (median) | nm | 5 | [0, ∞) |
| 1 | `sigma_R0` | σ_R0: width of the log-normal of R | – | 0 | [0, ∞) |
| 2 | `epsilon` | ε: axis ratio of the core ellipse (semi-axes R, εR) | – | 1 | (0, ∞) |
| 3 | `t0` | t₀: shell thickness (median) | nm | 2 | [0, ∞) |
| 4 | `sigma_t0` | σ_t0: width of the log-normal of t | – | 0 | [0, ∞) |
| 5 | `dummy` | unused (rod: L₀; worms: see the variants) | – |  | unused |
| 6 | `dummy` | unused | – |  | unused |
| 7 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 8 | `eta_shell` | η_shell: scattering length density of the shell | nm⁻² | 0.5 | ℝ |
| 9 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_pcs_ellcylsh_plot.svg
:alt: plot of ff_pcs_ellcylsh
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

:::{figure} fig/ff_pcs_ellcylsh_objects.svg
:alt: Rod (L = 100 nm) and worms (l_b = 20 nm, L = 500 nm) with the default cross section.
:width: 560px

Rod (L = 100 nm) and worms (l_b = 20 nm, L = 500 nm) with the default cross section.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.351e+04 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 5.538 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.122 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_pcs_ellcylsh")
p = f.defaults()[:10]  # [R0, sigma_R0, epsilon, t0, sigma_t0, dummy, dummy, eta_core, eta_shell, eta_solv] = [5, 0, 1, 2, 0, 0, 0, 1, 0.5, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## History

- 2026-11-24: P_cs for ε ≠ 1 was not divided by π/2; the worm variants passed their own parameter vector to P_cs (methods 1–3 read l_b as σ_t, Kholodenko read the contrasts one place too early) (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_pcs_homogeneouscyl`, {ref}`sq_p__q___rod`, {ref}`ff_worms_ps3_`, {ref}`sq_p__q___worm_ps3_`, {ref}`sq_p__q___kholodenko_worm`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_pcs_ellcylsh` with ε = 1 and t₀ = 0 (or η_shell = η_solv) is {ref}`ff_pcs_homogeneouscyl`.
- {ref}`ff_rod_sd_ellcylsh` is {ref}`sq_p__q___rod` (L₀, σ_L₀) times the cross section `ff_pcs_ellcylsh`.
- {ref}`ff_worm_ps3_sd_ellcylsh` is {ref}`sq_p__q___worm_ps3_` without excluded volume (exvol = 0) times the cross section `ff_pcs_ellcylsh`.
- {ref}`ff_worm_kholodenko_sd_ellcylsh` is {ref}`sq_p__q___kholodenko_worm` times the cross section `ff_pcs_ellcylsh`.
