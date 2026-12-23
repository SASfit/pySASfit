```{raw} latex
\clearpage
```

(ff_azimuthal_sheared_cylinders_gauss)=
(ff_azimuthal_sheared_cylinders_boltzmann)=
(ff_azimuthal_sheared_cylinders_onsager)=
(ff_azimuthal_sheared_cylinders_heavyside)=
(ff_azimuthal_sheared_cylinders_hayterpenfold)=
(ff_azimuthal_sheared_spheroid_maier_saupe)=
(ff_azimuthal_sheared_spheroid_gauss)=
(ff_azimuthal_sheared_spheroid_boltzmann)=
(ff_azimuthal_sheared_spheroid_onsager)=
(ff_azimuthal_sheared_spheroid_heavyside)=
(ff_azimuthal_sheared_spheroid_hayterpenfold)=
(ff_azimuthal_sheared_cylinders_maier_saupe)=
# Azimuthal intensity I(ψ) of sheared cylinders and spheroids

`ff_azimuthal_sheared_cylinders_maier_saupe` · form factor · plugin `azimuthal`

| | |
|---|---|
| **Function** | `sasfit_ff_azimuthal_sheared_cylinders_maier_saupe`, `sasfit_ff_azimuthal_sheared_cylinders_gauss`, `sasfit_ff_azimuthal_sheared_cylinders_boltzmann`, `sasfit_ff_azimuthal_sheared_cylinders_onsager`, `sasfit_ff_azimuthal_sheared_cylinders_heavyside`, `sasfit_ff_azimuthal_sheared_cylinders_hayterpenfold`, `sasfit_ff_azimuthal_sheared_spheroid_maier_saupe`, `sasfit_ff_azimuthal_sheared_spheroid_gauss`, `sasfit_ff_azimuthal_sheared_spheroid_boltzmann`, `sasfit_ff_azimuthal_sheared_spheroid_onsager`, `sasfit_ff_azimuthal_sheared_spheroid_heavyside`, `sasfit_ff_azimuthal_sheared_spheroid_hayterpenfold` |
| **Type** | form factor |
| **Plugin** | `azimuthal` |
| **SASfit menu** | Sheared Cylinders (Maier-Saupe) azimuthal (group `ff_azimuthal`, header `sasfit_azimuthal.h`) |
| **C source** | `src/plugins/azimuthal/sasfit_ff_azimuthal_sheared_cylinders_maier_saupe.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

The intensity of the sheared core-shell cylinders or spheroids along a ring of fixed Q as a function of the detector angle ψ, for fitting azimuthal profiles (e.g. extracted from a 2D pattern in a q band).

## Sketch

:::{figure} fig/sasfit_manual_shear_cuette_SANS_geometry.png
:alt: Couette shear cell
:width: 420px

Couette shear cell: flow direction x (ψ = 0), shear gradient y along the beam, cylinder axis at the angles θ, φ. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_manual_sheared_cylinders_n_phi0.png
:alt: Rods aligned in the flow of a Couette cell and the anisotropic pattern on the detector
:width: 560px

Rods aligned in the flow of a Couette cell and the anisotropic pattern on the detector. (Figure from the SASfit manual.)
:::

## Mathematics

$I(\psi) = I_{\rm sheared}(Q, \psi)$ of {ref}`ff_sheared_cylinders__maier_saupe_` (shape `cylinders`) or
{ref}`ff_sheared_spheroids__maier_saupe_` (shape `spheroid`) with the same orientation distribution (suffix), at
the fixed modulus Q = p[6]. The abscissa is ψ in degrees.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius (spheroid: equatorial core semi-axis R_eq) | nm | 10 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 2 | [0, ∞) |
| 2 | `L` | L: cylinder length (spheroid: polar core semi-axis R_pol, along the axis) | nm | 100 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 4 | `eta_shell` | η_shell: scattering length density of the shell | nm⁻² | 2 | ℝ |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |
| 6 | `Q` | Q: fixed modulus of the scattering vector | nm⁻¹ | 0.05 | (0, ∞) |
| 7 | `sigma` | σ: width of the size distribution (0: monodisperse) | – | 0 | [0, ∞) |
| 8 | `kappa` | κ: width parameter of the orientation distribution (Legendre: S₂) | – | 2 | ℝ |
| 9 | `dummy` | unused (Legendre: S₄) | – |  | unused |
| 10 | `dummy` | unused (Legendre: S₆) | – |  | unused |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_azimuthal_sheared_cylinders_maier_saupe_plot.svg
:alt: plot of ff_azimuthal_sheared_cylinders_maier_saupe
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `kappa`.

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_azimuthal_sheared_cylinders_maier_saupe")
p = f.defaults()[:11]  # [R, t, L, eta_core, eta_shell, eta_solv, Q, sigma, kappa, dummy, dummy] = [10, 2, 100, 1, 2, 0, 0.05, 0, 2, 0, 0]
x = np.linspace(0, 360, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: ports/sheared.py at Q = p[6] as a function of ψ (deg)

## History

- 2026-11-17: the C plugin was corrected (integer abs() of θ in five distributions, a quarter of the sphere without the factor 4, an extra factor 2 in the cylinder amplitude, the missing half of Hayter–Penfold, uninitialised pointers, wrong Heaviside limits for |κ| > 2/π); older SASfit builds give different results.

## References

1. Maier, W. & Saupe, A. (1959). Eine einfache molekular-statistische Theorie der nematischen kristallinflüssigen Phase. Teil I. Z. Naturforsch. A 14, 882–889.
2. Hayter, J. B. & Penfold, J. (1984). Use of viscous shear alignment to study anisotropic micellar structure by small-angle neutron scattering. J. Phys. Chem. 88, 4589–4593. [doi:10.1021/j150664a028](https://doi.org/10.1021/j150664a028)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sheared_cylinders__maier_saupe_`, {ref}`ff_maiersaupe__deg_`
