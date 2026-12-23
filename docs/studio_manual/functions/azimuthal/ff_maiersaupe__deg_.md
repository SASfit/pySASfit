```{raw} latex
\clearpage
```

(ff_maiersaupe__rad_)=
(ff_a_bsin2_csin4__deg_)=
(ff_a_bsin2_csin4__rad_)=
(ff_affine_shrinkage_deg)=
(ff_affine_shrinkage_rad)=
(ff_elliptically_averaged_deg_)=
(ff_elliptically_averaged_rad_)=
(ff_maiersaupe__deg_)=
# Azimuthal profiles: Maier–Saupe, A + B sin² + C sin⁴, affine, elliptical

`ff_maiersaupe__deg_` · form factor · plugin `azimuthal`

| | |
|---|---|
| **Function** | `sasfit_ff_maiersaupe__deg_`, `sasfit_ff_maiersaupe__rad_`, `sasfit_ff_a_bsin2_csin4__deg_`, `sasfit_ff_a_bsin2_csin4__rad_`, `sasfit_ff_affine_shrinkage_deg`, `sasfit_ff_affine_shrinkage_rad`, `sasfit_ff_elliptically_averaged_deg_`, `sasfit_ff_elliptically_averaged_rad_` |
| **Type** | form factor |
| **Plugin** | `azimuthal` |
| **SASfit menu** | MaierSaupe (deg) (group `ff_azimuthal`, header `sasfit_azimuthal.h`) |
| **C source** | `src/plugins/azimuthal/sasfit_ff_maiersaupe__deg_.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Empirical and simple model functions for azimuthal intensity profiles I(ψ) of oriented samples: a Maier–Saupe peak, a polynomial in sin²(ψ − Δ), the affine-shrinkage profile and the elliptically averaged power law.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_partly_aligned_cylinders.png
:alt: Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ)
:width: 440px

Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ). (Figure from the SASfit manual.)
:::

## Mathematics

**Maier–Saupe** (`ff_maiersaupe__deg_`, `_rad_`):

$$
I(\psi) = I_0 + A\,\frac{\exp\big(\kappa\cos^2(\psi-\delta)\big)}{e^{\kappa/2}\,I_0(\kappa/2)},
$$

normalised so that the oriented part has the mean A over ψ ($I_0(\cdot)$ the modified Bessel function).

**Polynomial** (`ff_a_bsin2_csin4__deg_`, parameters A, B, C, Δ): $I = A + B\sin^2(\psi-\Delta) + C\sin^4(\psi-\Delta)$,
the general form of the ψ dependence of polarised SANS of magnetic samples (nuclear, interference and magnetic terms).

**Affine shrinkage** (`ff_affine_shrinkage_deg`, parameters I₀, A, λ, δ): the projected orientation of rods in a
network deformed affinely by the stretch ratio λ,

$$
I = I_0 + A\,\frac{\pi}{2}\,\frac{k(d)}{\int_0^{\pi/2}k\,\mathrm dd},\qquad
k(d) = \frac{\lambda^2}{(\cos^2d + \lambda^2\sin^2d)^{3/2}},
$$

with $d$ = ψ − δ folded into [0, π/2] (λ = 0 is refused).

**Elliptically averaged** (`ff_elliptically_averaged_deg_`, parameters A, B, C, N, Δ): a power law $q^{-N}$ of an
affinely deformed sample on a ring, $I = \big[(\cos(\psi-\Delta)/A)^2 + (\sin(\psi-\Delta)/B)^2\big]^{-N/2} + C$.

**deg / rad.** Each function exists with the angle in degrees (`_deg`) and in radians (`_rad`); the offset δ (Δ) is
in the same unit as the abscissa.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | I₀: isotropic background | – | 0 | ℝ |
| 1 | `A` | A: amplitude of the oriented part | – | 1 | ℝ |
| 2 | `kappa` | κ: Maier–Saupe orientation parameter | – | 2 | ℝ |
| 3 | `delta` | δ: direction of the maximum | deg | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_maiersaupe__deg__plot.svg
:alt: plot of ff_maiersaupe__deg_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `kappa`.

:::{figure} fig/ff_maiersaupe__deg__others.svg
:alt: The other profiles with their default parameters (deg versions).
:width: 560px

The other profiles with their default parameters (deg versions).
:::

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_maiersaupe__deg_")
p = f.defaults()[:4]  # [I0, A, kappa, delta] = [0, 1, 2, 0]
x = np.linspace(0, 360, 200)
y = f.intensity(x, p)  # f(x)
```

## History

- 2026-11-25: affine_shrinkage_rad converted ψ as if in degrees; elliptically_averaged_rad raised the root to −N/2 instead of −N; maiersaupe_rad was not normalised like the deg version (C fixed).

## References

1. Maier, W. & Saupe, A. (1959). Eine einfache molekular-statistische Theorie der nematischen kristallinflüssigen Phase. Teil I. Z. Naturforsch. A 14, 882–889.
2. Fan, S. M., Luckhurst, G. R. & Picken, S. J. (1994). A deuterium nuclear magnetic resonance investigation of orientational order and director kinetics in aramid solutions. The Journal of Chemical Physics 101, 3255–3267. [doi:10.1063/1.467573](https://doi.org/10.1063/1.467573)
3. Makarova, V. V., Tolstykh, M. Yu., Picken, S. J., Mendes, E. & Kulichikhin, V. G. (2013). Rheology–Structure Interrelationships of Hydroxypropylcellulose Liquid Crystal Solutions and Their Nanocomposites under Flow. Macromolecules 46, 1144–1157. [doi:10.1021/ma301095t](https://doi.org/10.1021/ma301095t)
4. Picken, S. J., Aerts, J., Visser, R. & Northolt, M. G. (1990). Structure and rheology of aramid solutions: x-ray scattering measurements. Macromolecules 23, 3849–3854. [doi:10.1021/ma00218a021](https://doi.org/10.1021/ma00218a021)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_longstructures__kratky_ms_deg_`, {ref}`ff_azimuthal_sheared_cylinders_maier_saupe`
