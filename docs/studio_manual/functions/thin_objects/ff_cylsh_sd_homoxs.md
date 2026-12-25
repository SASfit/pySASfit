```{raw} latex
\clearpage
```

(ff_cylsh_sd_bilayergauss)=
(ff_cylsh_sd_homoxs)=
# Thin closed cylindrical shell with homogeneous or Gaussian-bilayer cross section

`ff_cylsh_sd_homoxs` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_cylsh_sd_homoxs`, `sasfit_ff_cylsh_sd_bilayergauss` |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | CylSh+SD+homoXS (closed) (group `ff_plugins_localplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_cylsh_sd_homoxs.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of a thin closed cylindrical shell (radius R, height H, both log-normal) as P_cs · P': tubular vesicles or capsules with a membrane of homogeneous or Gaussian-bilayer profile.

## Sketch

:::{figure} fig/sasfit_anisotropic_localplanar.png
:alt: Locally planar objects
:width: 420px

Locally planar objects: disc and closed cylindrical shell. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_anisotropic_ThinHollowCylinder.png
:alt: Thin closed cylindrical shell of radius R and height H
:width: 300px

Thin closed cylindrical shell of radius R and height H. (Figure from the SASfit manual.)
:::

## Mathematics

$$
P'(q) = \Big\langle\int_0^1\Big(2\pi R^2\Lambda(qR\sin\alpha)\cos\big(\tfrac{qH}{2}\cos\alpha\big)
 + 2\pi RH\,J_0(qR\sin\alpha)\,j_0\big(\tfrac{qH}{2}\cos\alpha\big)\Big)^2\mathrm d\cos\alpha\Big\rangle_{R,H},
$$

(end caps plus mantle, $\Lambda(u) = 2J_1(u)/u$), $I = P_{cs}P'$ with $P_{cs}$ of the homogeneous plate or
(`ff_cylsh_sd_bilayergauss`, p[6..9] = σ_out, b_out, σ_core, b_core) of the Gaussian bilayer.

**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t` | t: thickness (median) | nm | 4 | [0, ∞) |
| 1 | `sigma_t` | σ_t: width of the log-normal of t | – | 0 | [0, ∞) |
| 2 | `R` | R: radius (median) | nm | 50 | [0, ∞) |
| 3 | `sigma_R` | σ_R: width of the log-normal of R | – | 0 | [0, ∞) |
| 4 | `H` | H: height (median) | nm | 100 | [0, ∞) |
| 5 | `sigma_H` | σ_H: width of the log-normal of H | – | 0 | [0, ∞) |
| 6 | `eta_l` | η_l: scattering length density of the layer | nm⁻² | 1 | ℝ |
| 7 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_cylsh_sd_homoxs_plot.svg
:alt: plot of ff_cylsh_sd_homoxs
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `H`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.553e+10 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 58.96 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.871 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_cylsh_sd_homoxs")
p = f.defaults()[:8]  # [t, sigma_t, R, sigma_R, H, sigma_H, eta_l, eta_sol] = [4, 0, 50, 0, 100, 0, 1, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The C functions have no amplitude and no volume function.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_p__q___thin_hollow_cylinder`, {ref}`ff_ellsh_sd_homoxs`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cylsh_sd_homoxs` is {ref}`sq_p__q___thin_hollow_cylinder` (R, H and their widths) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast).
