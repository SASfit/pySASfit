```{raw} latex
\clearpage
```

(ff_radial_profile_of_fuzzysphere)=
(ff_fuzzysphere)=
# Fuzzy sphere

`ff_fuzzysphere` · form factor · plugin `fuzzysphere`

| | |
|---|---|
| **Function** | `sasfit_ff_fuzzysphere`, `sasfit_ff_radial_profile_of_fuzzysphere`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `fuzzysphere` |
| **SASfit menu** | FuzzySphere (group `ff_plugins_fuzzy_sph`, header `sasfit_fuzzysphere.h`) |
| **C source** | `src/plugins/fuzzysphere/sasfit_ff_fuzzysphere.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Sphere with a smeared surface: a homogeneous sphere convolved with a Gaussian of width σ, as used for microgels. ff_radial_profile_of_fuzzysphere returns the radial SLD profile.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_fuzzysphere_sketch.svg
:alt: sketch of Fuzzy sphere
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_fuzzysphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

$$
I(q) = \Big[(\eta_{\rm sph}-\eta_{\rm sol})\,\frac{4\pi}{3}R^3\,\Phi(qR)\,e^{-q^2\sigma^2/2}\Big]^2,\qquad
\Phi(x) = \frac{3(\sin x - x\cos x)}{x^3}.
$$

The amplitude is the Fourier transform of the box profile convolved with a 3D Gaussian of width σ; the profile is

$$
\eta(r) = \eta_{\rm sol} + \Delta\eta\Big[\tfrac12\,\mathrm{erf}\tfrac{r+R}{\sqrt2\sigma} - \tfrac12\,\mathrm{erf}\tfrac{r-R}{\sqrt2\sigma}
 + \frac{\sigma}{\sqrt{2\pi}\,r}\big(e^{-(r+R)^2/2\sigma^2} - e^{-(r-R)^2/2\sigma^2}\big)\Big].
$$

Stieger et al. used a parabolic surface profile of total width 2σ instead; the Gaussian smearing gives practically
the same intensity at the q values where the sphere oscillations are visible.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius of the homogeneous sphere (half-height radius of the profile) | nm | 20 | [0, ∞) |
| 1 | `sigma` | σ: width of the smeared surface | nm | 2 | [0, ∞) |
| 2 | `eta_sph` | η_sph: scattering length density of the sphere | nm⁻² | 1 | ℝ |
| 3 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fuzzysphere_plot.svg
:alt: plot of ff_fuzzysphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.123e+09 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 3.351e+04 |  |
| R_g (Guinier, from I(q) at small q) | 15.87 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -8.965 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fuzzysphere")
p = f.defaults()[:4]  # [R, sigma, eta_sph, eta_sol] = [20, 2, 1, 0]
q = np.logspace(-2, 0.301, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## History

- 2026-11-23: stable small-q forms in the C code (it had lost all digits at q R = 1e-6).

## References

1. Stieger, M., Richtering, W., Pedersen, J. S. & Lindner, P. (2004). Small-angle neutron scattering study of structural changes in temperature sensitive microgel colloids. J. Chem. Phys. 120, 6197–6206. [doi:10.1063/1.1665752](https://doi.org/10.1063/1.1665752)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_coreshellmicrogel`, {ref}`ff_linshell`, {ref}`ff_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_fuzzysphere` with σ = 0 is {ref}`ff_sphere`.

The same model in other packages:

- SasView `fuzzy_sphere`: same model
- Jscatter `ff.sphereFuzzySurface`: same model
