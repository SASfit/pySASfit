```{raw} latex
\clearpage
```

(ff_RobertusSHS_Fuzzy)=
(ff_RobertusSHS_GenericDemo)=
(ff_RobertusSHS_CoreShell)=
# Polydisperse sticky hard spheres (Robertus)

`ff_RobertusSHS_CoreShell` · form factor · plugin `robertus_shs`

| | |
|---|---|
| **Function** | `sasfit_ff_RobertusSHS_CoreShell`, `sasfit_ff_RobertusSHS_Fuzzy`, `sasfit_ff_RobertusSHS_GenericDemo` |
| **Type** | form factor |
| **Plugin** | `robertus_shs` |
| **SASfit menu** | RobertusSHS (core-shell) (group `ff_user1`, header `sasfit_robertus_shs.h`) |
| **C source** | `src/plugins/robertus_shs/sasfit_ff_RobertusSHS_CoreShell.c` |
| **Python port** | `pysasfit.studio.ports.leftovers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Intensity of polydisperse adhesive (sticky) hard spheres from the multicomponent Percus–Yevick solution (Robertus et al., Perram & Smith), with core-shell or fuzzy-sphere particles; the size distribution is discretised into classes.

## Sketch

:::{image} fig/ff_RobertusSHS_CoreShell_sketch.svg
:alt: sketch of Polydisperse sticky hard spheres (Robertus)
:width: 360px
:::

## Mathematics

The size distribution is discretised into nclass classes (number fractions $x_i$) on a log-spaced grid; the
quadratic Percus–Yevick equations for the stickiness parameters $\lambda_{ij}$ are solved and the intensity is

$$
I(q) = \sum_{ij}\sqrt{x_ix_j}\,F_iF_j\,S_{ij}(q) = \big|Q^{-T}\mathbf a\big|^2,\qquad a_i = \sqrt{x_i}F_i,
$$

with the Baxter factor matrix Q (Robertus et al. 1989, eq. 14). Particle amplitudes: core-shell sphere (core
$R - t$), or fuzzy sphere $F_{\rm sphere}e^{-q^2\sigma_{\rm fuzzy}^2/2}$ (`ff_RobertusSHS_Fuzzy`: σ_fuzzy,
ρ_particle, ρ_solv at p[6..8]); `ff_RobertusSHS_GenericDemo` (R, σ_rel, φ, τ, nclass, Δρ) demonstrates the generic
interface with homogeneous spheres.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: mean radius | nm | 30 | (0, ∞) |
| 1 | `sigma_rel` | σ_rel: relative width of the size distribution | – | 0.1 | [0, 1) |
| 2 | `phi` | φ: volume fraction | – | 0.2 | (0, 1) |
| 3 | `tau` | τ: Baxter stickiness parameter (small τ: strong adhesion) | – | 1 | (0, ∞) |
| 4 | `dist` | dist: 1 Schulz–Zimm, 2 log-normal, 3 Gaussian, 4 Weibull, 5 bi-log-normal | – | 2 | [1, 5] |
| 5 | `nclass` | nclass: number of size classes | – | 15 | [1, ∞) |
| 6 | `t_shell` | t_shell: shell thickness | nm | 3 | [0, ∞) |
| 7 | `rho_core` | ρ_core | nm⁻² | 3.000e-06 | ℝ |
| 8 | `rho_shell` | ρ_shell | nm⁻² | 1.000e-06 | ℝ |
| 9 | `rho_solv` | ρ_solv | nm⁻² | 0 | ℝ |
| 10 | `Rmean2` | R_mean2: mean radius of the second mode (dist = 5) | nm | 60 | (0, ∞) |
| 11 | `sigma_rel2` | σ_rel2: width of the second mode | – | 0.1 | [0, 1) |
| 12 | `w1` | w₁: weight of the first mode | – | 0.5 | [0, 1] |

Conditions between parameters (checked before evaluation):

- error if `phi out of (0,1)`
- error if `w1 out of [0,1]`

The plots and numbers below use the defaults with `rho_core` = 1, `rho_shell` = 0.5.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_RobertusSHS_CoreShell_plot.svg
:alt: plot of ff_RobertusSHS_CoreShell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tau`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5903 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -14.03 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -5.155 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_RobertusSHS_CoreShell")
p = f.defaults()[:13]  # [R, sigma_rel, phi, tau, dist, nclass, t_shell, rho_core, rho_shell, rho_solv, Rmean2, sigma_rel2, w1] = [30, 0.1, 0.2, 1, 2, 15, 3, 3.000e-06, 1.000e-06, 0, 60, 0.1, 0.5]
p[7] = 1  # rho_core, as in the plots
p[8] = 0.5  # rho_shell, as in the plots
q = np.logspace(-2, 0, 200)
I = f.intensity(q, p)
```

## Notes

- The default SLDs are 0; the plot uses ρ_core = 1, ρ_shell = 0.5.
- The PY system is solved with scipy hybr (nclass ≤ 48) or Newton–Krylov (C: SUNDIALS KINSOL).
- Port notes: multicomponent PY sticky hard spheres (Robertus et al. 1989); dist 1 Schulz-Zimm, 2 lognormal, 3 Gaussian, 4 Weibull, 5 bi-lognormal (p[10..12]); PY system by scipy hybr (nclass <= 48) or Newton-Krylov (C: SUNDIALS KINSOL, GSL hybrids fallback); solution cached per parameter set

## References

1. Robertus, C., Philipse, W. H., Joosten, J. G. H. & Levine, Y. K. (1989). Solution of the Percus–Yevick approximation of the multicomponent adhesive spheres system applied to the small angle x-ray scattering from microemulsions. J. Chem. Phys. 90, 4482–4490. [doi:10.1063/1.456635](https://doi.org/10.1063/1.456635)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_sticky_hard_sphere`, {ref}`sq_RFA1`
