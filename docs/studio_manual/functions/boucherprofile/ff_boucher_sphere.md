```{raw} latex
\clearpage
```

(ff_boucher_sphere2)=
(ff_boucher_profiles)=
(ff_boucher_profiles2)=
(ff_boucher_sphere)=
# Boucher sphere

`ff_boucher_sphere` · form factor · plugin `boucherprofile`

| | |
|---|---|
| **Function** | `sasfit_ff_boucher_sphere`, `sasfit_ff_boucher_sphere2`, `sasfit_ff_boucher_profiles`, `sasfit_ff_boucher_profiles2`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `boucherprofile` |
| **SASfit menu** | Boucher Sphere (group `ff_plugins_fuzzy_sph`, header `sasfit_boucherprofile.h`) |
| **C source** | `src/plugins/boucherprofile/sasfit_ff_boucher_sphere.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Sphere with the radial profile Δη (1 − r²/R²)^(α/2 − 2) of Boucher et al., which interpolates between a homogeneous sphere (α = 4) and smooth, diffuse particles; its amplitude is a Bessel function.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_boucher_sphere_sketch.svg
:alt: sketch of Boucher sphere
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_boucher_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

For the profile $\Delta\eta\,(1 - r^2/R^2)^{\alpha/2-2}$ ($r \le R$) the amplitude is

$$
F(q) = \Delta\eta\,(\sqrt\pi R)^3\,\frac{\Gamma(\alpha/2 - 1)}{\Gamma(\alpha/2 + 1/2)}\;
{}_0F_1\Big(;\frac{\alpha+1}{2}; -\frac{q^2R^2}{4}\Big),
$$

with ${}_0F_1(;b;-x^2/4) = \Gamma(b)(x/2)^{1-b}J_{b-1}(x)$, and $I = F^2$. At high q, $I \propto q^{-\alpha}$
(Porod for α = 4). `ff_boucher_sphere2` normalises the amplitude to $F(0) = \Delta\eta\,\frac{4\pi}{3}R^3$
(constant forward scattering when α changes); `ff_boucher_profiles` and `ff_boucher_profiles2` return the
corresponding profiles (abscissa r).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: outer radius | nm | 10 | [0, ∞) |
| 1 | `alpha` | α: exponent; α = 4 homogeneous sphere, α > 4 smooth decay to zero at R, 2 < α < 4 rising towards R | – | 4 | (2, ∞) |
| 2 | `Delta_eta` | Δη: contrast at the centre (Sphere2 / Profiles2: forward amplitude Δη 4π/3 R³) | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_boucher_sphere_plot.svg
:alt: plot of ff_boucher_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.755e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 4189 |  |
| R_g (Guinier, from I(q) at small q) | 7.746 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.256 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_boucher_sphere")
p = f.defaults()[:3]  # [R, alpha, Delta_eta] = [10, 4, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## Notes

- α ≤ 2 is refused (the profile is not integrable); the volume function returns 4π/3 R³.

## References

1. Boucher, B., Chieux, P., Convert, P. & Tournarie, M. (1983). Small-angle neutron scattering determination of the structure of amorphous Ni63Nb37 and Cu60Ti40 alloys. J. Phys. F: Met. Phys. 13, 1339–1355. [doi:10.1088/0305-4608/13/7/007](https://doi.org/10.1088/0305-4608/13/7/007)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gen__exp__sphere`, {ref}`ff_power_law`, {ref}`ff_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_boucher_sphere` with α = 4 is {ref}`ff_sphere` (also `ff_boucher_sphere2`).
