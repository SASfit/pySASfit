```{raw} latex
\clearpage
```

(ff_pcs_homogeneouscyl)=
# Cross section of a homogeneous cylinder

`ff_pcs_homogeneouscyl` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_pcs_homogeneouscyl` |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | Pcs:homogeneousCyl (group `ff_plugins_pcslocalcylindrical`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_pcs_homogeneouscyl.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Cross-section factor P_cs(q) of a long homogeneous cylinder with a log-normal radius, for the decoupling approximation of rods and worms.

## Sketch

:::{figure} fig/sasfit_anisotropic_SketchdiffXSWorm.png
:alt: Locally cylindrical objects
:width: 420px

Locally cylindrical objects: the cross-section factor P_cs(q) combined with the form factor of a rod or a worm-like chain (here with an elliptical core-shell cross section). (Figure from the SASfit manual.)
:::

## Mathematics

$$
P_{cs}(q) = \Big\langle\Big(\pi R^2(\eta_{\rm core} - \eta_{\rm sol})\,\frac{2J_1(qR)}{qR}\Big)^2\Big\rangle_R,
$$

per unit length; $P_{cs} \propto q^{-3}$ at high q (times $q^{-1}$ of the rod: Porod $q^{-4}$).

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
| 0 | `R` | R: radius (median) | nm | 5 | [0, ∞) |
| 1 | `sigma_R` | σ_R: width of the log-normal | – | 0 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `dummy` | unused | – |  | unused |
| 5 | `dummy` | unused | – |  | unused |
| 6 | `dummy` | unused | – |  | unused |
| 7 | `eta_core` | η_core: scattering length density | nm⁻² | 1 | ℝ |
| 8 | `dummy` | unused | – |  | unused |
| 9 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_pcs_homogeneouscyl_plot.svg
:alt: plot of ff_pcs_homogeneouscyl
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma_R`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6169 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 4.33 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.984 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_pcs_homogeneouscyl")
p = f.defaults()[:10]  # [R, sigma_R, dummy, dummy, dummy, dummy, dummy, eta_core, dummy, eta_sol] = [5, 0, 0, 0, 0, 0, 0, 1, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_pcs_ellcylsh`, {ref}`ff_pcs_homogeneousplate`, {ref}`ff_paracryst_hex_cyl_perp`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_paracryst_hex_cyl_perp` with ΔR = 0 and no lattice order (Δa/a ≫ 1, lattice factor Z = 1) is {ref}`ff_pcs_homogeneouscyl` with η_core − η_sol = 1 (before 2026-12-24 it was {ref}`ff_pcs_homogeneouscyl`/4: the code used the amplitude $\pi R^2 J_1(qR)/(qR)$).
- {ref}`ff_pcs_ellcylsh` with ε = 1 and t₀ = 0 (or η_shell = η_solv) is {ref}`ff_pcs_homogeneouscyl`.
