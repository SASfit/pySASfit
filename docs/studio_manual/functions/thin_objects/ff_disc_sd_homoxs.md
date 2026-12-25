```{raw} latex
\clearpage
```

(ff_disc_sd_bilayergauss)=
(ff_disc_sd_homoxs)=
# Thin disc with homogeneous or Gaussian-bilayer cross section

`ff_disc_sd_homoxs` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_disc_sd_homoxs`, `sasfit_ff_disc_sd_bilayergauss` |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | Disc+SD+homoXS (group `ff_plugins_localplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_disc_sd_homoxs.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Form factor of a thin disc (radius R with log-normal distribution) as P_cs · P'_disc: with a homogeneous plate cross section, or with the Gaussian bilayer cross section (ff_disc_sd_bilayergauss); bicelles, clay platelets, lipid discs.

## Sketch

:::{figure} fig/sasfit_anisotropic_localplanar.png
:alt: Locally planar objects
:width: 420px

Locally planar objects: disc and closed cylindrical shell. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = P_{cs}(q)\,\Big\langle(\pi R^2)^2\,\frac{2}{(qR)^2}\Big(1 - \frac{J_1(2qR)}{qR}\Big)\Big\rangle_R,
$$

the thin-disc factor (series below $qR = 0.1$), with $P_{cs}$ of the homogeneous plate
({ref}`ff_pcs_homogeneousplate`). In `ff_disc_sd_bilayergauss`, p[6..9] are σ_out, b_out, σ_core, b_core of the
Gaussian bilayer, with D = t and σ_D = σ_t.

**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t` | t: thickness (median) | nm | 4 | [0, ∞) |
| 1 | `sigma_t` | σ_t: width of the log-normal of t | – | 0 | [0, ∞) |
| 2 | `R0` | R₀: disc radius (median) | nm | 50 | [0, ∞) |
| 3 | `sigma_R0` | σ_R0: width of the log-normal of R | – | 0 | [0, ∞) |
| 4 | `dummy` | unused | – |  | unused |
| 5 | `dummy` | unused | – |  | unused |
| 6 | `eta_l` | η_l: scattering length density of the layer | nm⁻² | 1 | ℝ |
| 7 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_disc_sd_homoxs_plot.svg
:alt: plot of ff_disc_sd_homoxs
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R0`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.870e+08 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 35.41 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.814 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_disc_sd_homoxs")
p = f.defaults()[:8]  # [t, sigma_t, R0, sigma_R0, dummy, dummy, eta_l, eta_sol] = [4, 0, 50, 0, 0, 0, 1, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## History

- 2026-11-24: P'_disc was 0/0 at q = 0 and lost digits at small qR; ff_disc_sd_homoxs used R₀/2 as the radius (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_p__q___thin_disc`, {ref}`ff_pcs_homogeneousplate`, {ref}`ff_ellsh_sd_homoxs`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_disc_sd_homoxs` is {ref}`sq_p__q___thin_disc` (R₀, σ_R₀) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast), as coded (decoupling approximation).
