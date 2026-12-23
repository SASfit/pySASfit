```{raw} latex
\clearpage
```

(ff_sheared_spheroids__maier_saupe__schulz_)=
(ff_sheared_spheroids__gauss_)=
(ff_sheared_spheroids__gauss__schulz_)=
(ff_sheared_spheroids__boltzmann_)=
(ff_sheared_spheroids__boltzmann__schulz_)=
(ff_sheared_spheroids__onsager_)=
(ff_sheared_spheroids__onsager__schulz_)=
(ff_sheared_spheroids__heavyside_)=
(ff_sheared_spheroids__heavyside__schulz_)=
(ff_sheared_spheroids__hayterpenfold_)=
(ff_sheared_spheroids__hayterpenfold__schulz_)=
(ff_sheared_spheroids__maier_saupe_)=
# Sheared core-shell spheroids

`ff_sheared_spheroids__maier_saupe_` · form factor · plugin `sheared_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_sheared_spheroids__maier_saupe_`, `sasfit_ff_sheared_spheroids__maier_saupe__schulz_`, `sasfit_ff_sheared_spheroids__gauss_`, `sasfit_ff_sheared_spheroids__gauss__schulz_`, `sasfit_ff_sheared_spheroids__boltzmann_`, `sasfit_ff_sheared_spheroids__boltzmann__schulz_`, `sasfit_ff_sheared_spheroids__onsager_`, `sasfit_ff_sheared_spheroids__onsager__schulz_`, `sasfit_ff_sheared_spheroids__heavyside_`, `sasfit_ff_sheared_spheroids__heavyside__schulz_`, `sasfit_ff_sheared_spheroids__hayterpenfold_`, `sasfit_ff_sheared_spheroids__hayterpenfold__schulz_` |
| **Type** | form factor |
| **Plugin** | `sheared_objects` |
| **SASfit menu** | Sheared Spheroids (Maier-Saupe) (group `ff_plugins_partly_aligned_ellsh`, header `sasfit_sheared_objects.h`) |
| **C source** | `src/plugins/sheared_objects/sasfit_ff_sheared_spheroids__maier_saupe_.c` |
| **Python port** | `pysasfit.studio.ports.sheared` |
| **Orientation** | ψ-dependent (2D): ψ = p[6], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Core-shell spheroids partly aligned by shear or a field: the form factor averaged over an orientation distribution of the symmetry axes and over a size distribution, as a 2D detector pattern.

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

$$
I(q,\psi) = \Big\langle \int_{S^2} p(\hat{\mathbf u})\,\big|A(q,\gamma)\big|^2\,\mathrm d\Omega \Big\rangle_\nu,\qquad
A = (\eta_c-\eta_s)\,V_c\,\Phi(x_c) + (\eta_s-\eta_{\rm solv})\,V_t\,\Phi(x_t),
$$

$\Phi(x) = 3(\sin x - x\cos x)/x^3$, $x_c = q\sqrt{R_{\rm pol}^2\cos^2\gamma + R_{\rm eq}^2\sin^2\gamma}$, and the same
with $R_{\rm pol}+t$, $R_{\rm eq}+t$ for the outer surface ($V_c = \frac{4\pi}{3}R_{\rm eq}^2R_{\rm pol}$). γ is the
angle between $\mathbf q$ and the symmetry axis. The Schulz–Zimm versions average analytically over the size.

**Orientation distributions.** The particle axis $\hat{\mathbf u}(\theta,\varphi)$ has the distribution $p$ with
$\int p\,\mathrm d\Omega = 1$; the axially symmetric ones depend on θ (the angle to the director) through
$t = \min(\theta, \pi-\theta)$ and κ = p[8]:

| suffix | $p(\theta)$ (unnormalised) |
|---|---|
| `maier_saupe` | $\exp(\kappa\cos^2\theta)$; κ < 0 favours the plane perpendicular to the director |
| `gauss` | κ > 0: $\exp(-(\kappa t)^2)$; κ < 0: $\exp(-(\lvert\kappa\rvert(\pi/2-t))^2)$ |
| `boltzmann` | $\exp(-\kappa t)$ |
| `onsager` | κ > 0: $\cosh(\kappa\cos\theta)$; κ < 0: $\cosh(\kappa\sin\theta)$ |
| `heavyside` | κ > 0: 1 for $t < 1/\kappa$ (cone); κ < 0: 1 for $\lvert\theta-\pi/2\rvert < 1/\lvert\kappa\rvert$ (band); $\lvert\kappa\rvert < 0.1$ uniform |
| `hayterpenfold` | $\frac{(1-\cos2\varphi_0)(1+\sin^2\theta\cos2\varphi_0)^{3/2}}{4\pi\,(1-\sin^2\theta\cos2\varphi_0\cos2(\varphi-\varphi_0))^2}$, $2\varphi_0 = \arctan(8/\kappa)$ |

The axially symmetric distributions are normalised numerically. For them the director lies in the detector plane
along ψ = 0 ($q_x$ in the maps), $\cos\gamma = \cos\psi\cos\theta + \sin\psi\sin\theta\cos\varphi$, so aligned rods
give a streak along ψ = 90°. Hayter–Penfold describes rods in a Couette flow seen along the velocity gradient, with
$\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\cos\theta$; the rods are tilted by $\varphi_0$ from the flow
direction ψ = 0 in the plane of flow and vorticity, and $\varphi_0 \to 0$ for large κ.

**Size distribution.** A scale factor ν multiplies all lengths. In the plain versions ν has a log-normal distribution
of width σ and median 1 (24-point Gauss–Hermite quadrature in ln ν); σ = 0 is monodisperse. The `_schulz_` versions
use a Schulz–Zimm distribution of mean 1 and relative standard deviation σ (< 1) instead; they exist only in
pySASstudio.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_equatorial` | R: core radius (spheroid: equatorial core semi-axis R_eq) | nm | 10 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 2 | [0, ∞) |
| 2 | `R_polar` | L: cylinder length (spheroid: polar core semi-axis R_pol, along the axis) | nm | 50 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 4 | `eta_shell` | η_shell: scattering length density of the shell | nm⁻² | 2 | ℝ |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |
| 6 | `psi` | ψ: direction of q on the detector | deg | 0 | ℝ |
| 7 | `sigma` | σ: width of the size distribution (0: monodisperse) | – | 0 | [0, ∞) |
| 8 | `kappa` | κ: width parameter of the orientation distribution (Legendre: S₂) | – | 2 | ℝ |
| 9 | `dummy` | unused (Legendre: S₄) | – |  | unused |
| 10 | `dummy` | unused (Legendre: S₆) | – |  | unused |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sheared_spheroids__maier_saupe__map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_sheared_spheroids__maier_saupe__cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.746e+09 | evaluated at q = 3.000e-05, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sheared_spheroids__maier_saupe_")
p = f.defaults()[:11]  # [R_equatorial, t, R_polar, eta_core, eta_shell, eta_solv, psi, sigma, kappa, dummy, dummy] = [10, 2, 50, 1, 2, 0, 0, 0, 2, 0, 0]
p[6] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 0.3, 200)
I = f.intensity(q, p)
```

## Notes

- For σ > 0 the C code integrates ν up to the 99.9 % point of the ν⁶-weighted log-normal; the port agrees to ≈ 1e-5 then (≈ 1e-13 for σ = 0).
- The port evaluates the orientation average by a Legendre expansion of p and of |A|², which makes 2D maps fast.
- Port notes: C corrected on 2026-11-17 (older SASfit builds are wrong); compared with sigma = 0

## History

- 2026-11-17: the C plugin was corrected (integer abs() of θ in five distributions, a quarter of the sphere without the factor 4, an extra factor 2 in the cylinder amplitude, the missing half of Hayter–Penfold, uninitialised pointers, wrong Heaviside limits for |κ| > 2/π); older SASfit builds give different results.

## References

1. Maier, W. & Saupe, A. (1959). Eine einfache molekular-statistische Theorie der nematischen kristallinflüssigen Phase. Teil I. Z. Naturforsch. A 14, 882–889.
2. Onsager, L. (1949). The effects of shape on the interaction of colloidal particles. Ann. N. Y. Acad. Sci. 51, 627–659. [doi:10.1111/j.1749-6632.1949.tb27296.x](https://doi.org/10.1111/j.1749-6632.1949.tb27296.x)
3. Hayter, J. B. & Penfold, J. (1984). Use of viscous shear alignment to study anisotropic micellar structure by small-angle neutron scattering. J. Phys. Chem. 88, 4589–4593. [doi:10.1021/j150664a028](https://doi.org/10.1021/j150664a028)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sheared_cylinders__maier_saupe_`, {ref}`ff_azimuthal_sheared_spheroid_maier_saupe`
