```{raw} latex
\clearpage
```

(ff_spheroid_V)=
(ff_spheroid_nu)=
(ff_spheroid_R)=
# Homogeneous spheroid (by radii, volume or axis ratio)

`ff_spheroid_R` · form factor · plugin `ellipsoidal_shell`

| | |
|---|---|
| **Function** | `sasfit_ff_spheroid_R`, `sasfit_ff_spheroid_V`, `sasfit_ff_spheroid_nu`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `ellipsoidal_shell` |
| **SASfit menu** | spheroid R (group `ff_spheroid_obj`, header `sasfit_ellipsoidal_shell.h`) |
| **C source** | `src/plugins/ellipsoidal_shell/sasfit_ff_spheroid_R.c` |
| **Python port** | `pysasfit.studio.ports.ellipsoidal_shell` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Randomly oriented homogeneous spheroid given by its two radii (spheroid_R), by its volume and equatorial radius (spheroid_V) or by the axis ratio ν = R_p/R_e and the equatorial radius (spheroid_nu).

## Sketch

:::{figure} fig/sasfit_Ellipsoid_OblateSpheroid.png
:alt: Oblate spheroid (polar radius smaller than the equatorial one)
:width: 260px

Oblate spheroid (polar radius smaller than the equatorial one). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_Ellipsoid_ProlateSpheroid.png
:alt: Prolate spheroid (polar radius larger than the equatorial one)
:width: 200px

Prolate spheroid (polar radius larger than the equatorial one). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \Big[(\eta_{\rm core}-\eta_{\rm solv})\frac{4\pi}{3}R_pR_e^2\Big]^2\int_0^1\Phi^2\Big(q\sqrt{R_p^2\mu^2 + R_e^2(1-\mu^2)}\Big)\mathrm d\mu,
$$

with $R_p = 3V/(4\pi R_e^2)$ (`spheroid_V`) or $R_p = \nu R_e$ (`spheroid_nu`).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_polar` | R_polar (spheroid_V: volume V; spheroid_nu: ν = R_p/R_e) | nm | 10 | [0, ∞) |
| 1 | `R_equatorial` | R_equatorial | nm | 5 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `dummy` | unused | – |  | unused |
| 5 | `eta_core` | η_core: scattering length density | nm⁻² | 1 | ℝ |
| 6 | `dummy` | unused | – |  | unused |
| 7 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_spheroid_R_plot.svg
:alt: plot of ff_spheroid_R
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R_polar`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.097e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1047 |  |
| R_g (Guinier, from I(q) at small q) | 5.477 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.057 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_spheroid_R")
p = f.defaults()[:8]  # [R_polar, R_equatorial, dummy, dummy, dummy, eta_core, dummy, eta_solv] = [10, 5, 0, 0, 0, 1, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_polar = p[0]
```

## History

- 2026-11-24: spheroid_V put R_equatorial into the polar axis (I(0) was not (ΔηV)²) (C fixed).

## References

1. Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron Scattering. New York: Plenum.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellipsoidal_shell_0`, {ref}`ff_spheroid_w__sz_distr`, {ref}`ff_sphere`, {ref}`ff_triax_ellip_shell`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_spheroid_nu` and {ref}`ff_spheroid_R` are the same spheroid in two parametrisations.
- {ref}`ff_spheroid_V` and {ref}`ff_spheroid_R` are the same spheroid in two parametrisations.
- {ref}`ff_spheroid_R` with $R_p = R_e$ is {ref}`ff_sphere`.
- {ref}`ff_spheroid_w__sz_distr` is {ref}`ff_spheroid_nu` averaged over a Schulz–Zimm (gamma) distribution of $R_e$ with shape k and scale $R_e/(k-1)$ (closed form against the numerical average: $3\cdot10^{-9}$).
- {ref}`ff_triax_ellip_shell` with a = b and t = 0 is {ref}`ff_spheroid_R`.

The same model in other packages:

- SasView `ellipsoid`: same model
- Jscatter `ff.ellipsoid`: same model
- pySCAtter `Ellipsoid` (for `ff_spheroid_nu`): same (R = R_e, ν)
