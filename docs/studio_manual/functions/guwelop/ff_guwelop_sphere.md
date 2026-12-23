```{raw} latex
\clearpage
```

(ff_guwelop_cyl_Pcs)=
(ff_guwelop_planar_Pcs)=
(ff_guwelop_profile)=
(ff_guwelop_sphere)=
# GUWELOP radial profile: sphere, cylinder and planar cross sections

`ff_guwelop_sphere` · form factor · plugin `guwelop`

| | |
|---|---|
| **Function** | `sasfit_ff_guwelop_sphere`, `sasfit_ff_guwelop_cyl_Pcs`, `sasfit_ff_guwelop_planar_Pcs`, `sasfit_ff_guwelop_profile`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `guwelop` |
| **SASfit menu** | GUWELOP sph-xs (group `ff_plugins_fuzzy_sph`, header `sasfit_guwelop.h`) |
| **C source** | `src/plugins/guwelop/sasfit_ff_guwelop_sphere.c` |
| **Python port** | `pysasfit.studio.ports.guwelop` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Scattering of a radial density profile η(x) = η (1 − F(x)) given by the complementary cumulative GUWELOP distribution, for a sphere, the cross section of a long cylinder and a planar layer. Useful for smoothly decaying shells or diffuse interfaces with a flexible shape.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_guwelop_sphere_sketch.svg
:alt: sketch of GUWELOP radial profile: sphere, cylinder and planar cross sections
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_guwelop_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

With the GUWELOP distribution of {ref}`sd_p_guwelop`,

$$
F(x) = 1 - \frac{\exp\big(\theta(1 - e^{-b(x)})\big) - 1}{e^\theta - 1},\qquad
b(x) = \frac{\beta}{\big(e^{(x/\lambda)^\alpha} - 1\big)^{1/\gamma}},
$$

the profile is $\eta(x) = \eta\,(1 - F(x))$ for $0 \le x \le b_u$ (and up to the quantile $1 - 10^{-14}$), 0 beyond.
The amplitudes are

| function | amplitude |
|---|---|
| `ff_guwelop_sphere` | $F(q) = \int_0^{b_u} 4\pi x^2\,\eta(x)\,\frac{\sin qx}{qx}\,\mathrm dx$ |
| `ff_guwelop_cyl_Pcs` | $F(q) = \int_0^{b_u} 2\pi x\,\eta(x)\,J_0(qx)\,\mathrm dx$ (cross section of a long cylinder) |
| `ff_guwelop_planar_Pcs` | $F(q) = \int_0^{b_u} 2\,\eta(x)\cos(qx)\,\mathrm dx$ (symmetric planar layer) |

and $I = F^2$. The cylinder and planar versions are cross-section factors $P_{cs}(q)$ for the local
cylinder/planar approximation. `ff_guwelop_profile` returns η(x).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `eta` | η: scattering length density at the centre | nm⁻² | 1 | ℝ |
| 1 | `dummy` | unused (lower bound; the profile starts at 0) | – |  | unused |
| 2 | `bu` | b_u: the profile is cut at r = b_u | nm | 50 | (0, ∞) |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `theta` | θ: Poisson parameter (≠ 0) | – | 1 | ℝ∖{0} |
| 5 | `alpha` | α: Weibull exponent | – | 2 | (0, ∞) |
| 6 | `beta` | β: scale of the inner term | – | 1 | (0, ∞) |
| 7 | `gamma` | γ: exponent of the inner term | – | 1 | (0, ∞) |
| 8 | `lambda` | λ: length scale | nm | 5 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `theta == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_guwelop_sphere_plot.svg
:alt: plot of ff_guwelop_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.612e+05 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 5.587 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -7.643 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_guwelop_sphere")
p = f.defaults()[:9]  # [eta, dummy, bu, dummy, theta, alpha, beta, gamma, lambda] = [1, 0, 50, 0, 1, 2, 1, 1, 5]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- The Fourier integrals use Gauss–Legendre panels at quantiles of F, graded towards 0, fine enough for the kernel oscillations (C and port).
- Port notes: C fixed 2026-12-23: the port's quantile panels (cut at 1 - 1e-14, was 1 - nriq) and N (1 - F)

## History

- 2026-12-23 (C): the four functions computed N (1 − N F) instead of N (1 − F) since 2026-11-24, when sasfit_sd_p_guwelop_f began to return N F (wrong for N ≠ 1); fixed. The Fourier integrals now use the quantile panels of the port (sasfit_integrate up to the quantile 1 − nriq lost accuracy for qλ > 15).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sd_p_guwelop`, {ref}`ff_metalog_clipped_profile_sphere`
