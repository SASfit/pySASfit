```{raw} latex
\clearpage
```

(ff_longstructures__kratky_ms_rad_)=
(ff_longstructures__kratky_onsager_deg_)=
(ff_longstructures__kratky_onsager_rad_)=
(ff_longstructures__ln_ms_deg_)=
(ff_longstructures__ln_ms_rad_)=
(ff_longstructures__ln_onsager_deg_)=
(ff_longstructures__ln_onsager_rad_)=
(ff_longstructures__kratky_ms_deg_)=
# Azimuthal profiles of oriented long structures (Kratky, Leadbetter–Norris)

`ff_longstructures__kratky_ms_deg_` · form factor · plugin `azimuthal`

| | |
|---|---|
| **Function** | `sasfit_ff_longstructures__kratky_ms_deg_`, `sasfit_ff_longstructures__kratky_ms_rad_`, `sasfit_ff_longstructures__kratky_onsager_deg_`, `sasfit_ff_longstructures__kratky_onsager_rad_`, `sasfit_ff_longstructures__ln_ms_deg_`, `sasfit_ff_longstructures__ln_ms_rad_`, `sasfit_ff_longstructures__ln_onsager_deg_`, `sasfit_ff_longstructures__ln_onsager_rad_` |
| **Type** | form factor |
| **Plugin** | `azimuthal` |
| **SASfit menu** | azimuthal (long cyl.,MS,K,deg) (group `ff_azimuthal`, header `sasfit_azimuthal.h`) |
| **C source** | `src/plugins/azimuthal/sasfit_ff_longstructures__kratky_ms_deg_.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07 (the C code integrates numerically with SASfit's precision setting). |

## Description

Azimuthal intensity of the equatorial streak of oriented fibrils or rods: the orientation distribution (Maier–Saupe or Onsager) projected on the detector with the Kratky or the Leadbetter–Norris kernel.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_partly_aligned_cylinders.png
:alt: Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ)
:width: 440px

Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ). (Figure from the SASfit manual.)
:::

## Mathematics

For long objects the scattering is concentrated in the plane perpendicular to the object axis. The azimuthal
intensity of the equatorial reflection is a projection of the orientation distribution $f(\theta)$:

$$
\text{Kratky:}\quad I(\psi) \propto \int_{\psi}^{\pi/2} \frac{f(\theta)\,\sin\theta}{\sqrt{\sin^2\theta - \sin^2\psi}}\,\mathrm d\theta,
\qquad
\text{Leadbetter–Norris:}\quad I(\psi) \propto \int_{\psi}^{\pi/2} \frac{f(\theta)\,\sin\theta\,\sec^2\psi}{\sqrt{\tan^2\theta - \tan^2\psi}}\,\mathrm d\theta,
$$

with ψ measured from the director (ψ − 90° − Δ folded into [0, 90°]). The ODF is
$f = \exp(\kappa\cos^2\theta)$ (Maier–Saupe, `_ms_`) or $\cosh(\kappa\cos\theta)$ (κ > 0), $\cosh(\kappa\sin\theta)$
(κ < 0) (Onsager). The result is $I = I_0 + A\,I_{\rm kernel}/\langle I_{\rm kernel}\rangle_\psi$. For the Kratky
kernel with the Maier–Saupe ODF the integral is analytic,
$I \propto e^{\kappa\cos^2\psi/2}\,I_0(\kappa\cos^2\psi/2)$ (used by the deg version).

**deg / rad.** Each function exists with the angle in degrees (`_deg`) and in radians (`_rad`); the offset δ (Δ) is
in the same unit as the abscissa.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | I₀: isotropic background | – | 0 | ℝ |
| 1 | `A` | A: amplitude (the oriented part has the mean A over ψ) | – | 1 | ℝ |
| 2 | `kappa` | κ: width parameter of the orientation distribution | – | 2 | ℝ |
| 3 | `Delta` | Δ: offset of the director from the vertical | deg | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_longstructures__kratky_ms_deg__plot.svg
:alt: plot of ff_longstructures__kratky_ms_deg_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `kappa`.

:::{figure} fig/ff_longstructures__kratky_ms_deg__kernels.svg
:alt: Kernel and ODF combinations for κ = 5 (deg versions).
:width: 560px

Kernel and ODF combinations for κ = 5 (deg versions).
:::

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_longstructures__kratky_ms_deg_")
p = f.defaults()[:4]  # [I0, A, kappa, Delta] = [0, 1, 2, 0]
x = np.linspace(0, 360, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The port substitutes u = tan θ to remove the inverse square-root end-point singularity and reduces the normalisation to a single integral.

## History

- 2026-11-25: OnsagerODF used the integer abs on a double (θ truncated to 0 or 1 rad) (C fixed).

## References

1. Kratky, O. (1933). Zum Deformationsmechanismus der Faser, I. Kolloid-Z. 64, 213–222.
2. Leadbetter, A. J. & Norris, E. K. (1979). Distribution functions in three liquid crystals from X-ray diffraction measurements. Mol. Phys. 38, 669–686. [doi:10.1080/00268977900101961](https://doi.org/10.1080/00268977900101961)
3. Burger, C., Hsiao, B. S. & Chu, B. (2010). Preferred orientation in polymer fiber scattering. Polym. Rev. 50, 91–111. [doi:10.1080/15583720903503460](https://doi.org/10.1080/15583720903503460)
4. Maier, W. & Saupe, A. (1959). Eine einfache molekular-statistische Theorie der nematischen kristallinflüssigen Phase. Teil I. Z. Naturforsch. A 14, 882–889.
5. Onsager, L. (1949). The effects of shape on the interaction of colloidal particles. Ann. N. Y. Acad. Sci. 51, 627–659. [doi:10.1111/j.1749-6632.1949.tb27296.x](https://doi.org/10.1111/j.1749-6632.1949.tb27296.x)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_maiersaupe__deg_`
