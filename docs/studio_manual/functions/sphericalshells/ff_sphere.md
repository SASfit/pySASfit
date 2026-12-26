```{raw} latex
\clearpage
```

(ff_sphere)=
# Sphere

`ff_sphere` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_sphere`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | sphere (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_sphere.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Homogeneous sphere of radius $R$ with a scattering length density that differs by $\eta$ from the surrounding
medium. It is the basic building block of most particle models in SASfit: combine it with a size distribution for
polydisperse spheres and with a structure factor for concentrated systems.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_sphere_sketch.svg
:alt: sketch of Sphere
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

The scattering amplitude and the intensity of one sphere are

$$
F(q) = \eta\, V(R)\, \Phi(qR), \qquad I(q) = F(q)^2 ,
$$

with the normalised amplitude of a homogeneous sphere

$$
\Phi(x) = \frac{3\,(\sin x - x\cos x)}{x^3}, \qquad \Phi(0) = 1, \qquad V(R) = \frac{4\pi}{3}R^3 .
$$

Limits: $I(0) = \eta^2 V^2$, Guinier region $I(q) \simeq \eta^2V^2 \exp(-q^2R_g^2/3)$ with $R_g^2 = \tfrac35 R^2$,
Porod region $\langle I(q)\rangle \simeq 2\pi\eta^2 S\, q^{-4}$ with $S = 4\pi R^2$. The minima of $I(q)$ are at
the roots of $\tan(qR) = qR$, i.e. $qR = 4.493, 7.725, 10.904, \dots$

The amplitude function `sasfit_ff_sphere_f` returns $F(q)$ (used by the decoupling and local monodisperse
approximations); the volume function `sasfit_ff_sphere_v` returns $V(x)$ for the distributed radius $x$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius | nm | 10 | [0, ∞) |
| 1 | `dummy` | unused |  |  | unused |
| 2 | `dummy` | unused |  |  | unused |
| 3 | `eta` | scattering length density contrast to the solvent | [η] | 1.000e+10 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphere_plot.svg
:alt: plot of ff_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.755e+27 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 4189 |  |
| R_g (Guinier, from I(q) at small q) | 7.746 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.256 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphere")
p = f.defaults()[:4]  # [R, dummy, dummy, eta] = [10, 0, 0, 1.000e+10]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## Notes

- The intensity is per particle. For a volume fraction φ of spheres, multiply by φ/V (or let SASfit's size distribution N carry the number density).
- Below qR = 0.05 the Python port uses the Taylor series of Φ (to x⁸) to avoid the cancellation in sin x − x cos x.

## References

1. Rayleigh, Lord (1911). The incidence of light upon a transparent sphere of dimensions comparable with the wave-length. Proc. R. Soc. Lond. A 84, 25–46. [doi:10.1098/rspa.1911.0008](https://doi.org/10.1098/rspa.1911.0008)
2. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spherical_shell_i`, {ref}`ff_spherical_shell_iii`, {ref}`ff_fuzzysphere`, {ref}`sd_std_lognorm`, {ref}`sq_hard_sphere__py_`, {ref}`ff_spheroid_R`, {ref}`ff_ellipsoid_opo_random`, {ref}`ff_superegg_opo_random`, {ref}`ff_boucher_sphere`, {ref}`ff_sphere_with_3_shells`, {ref}`ff_js_multishell_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_fuzzysphere` with σ = 0 is {ref}`ff_sphere`.
- {ref}`ff_spheroid_R` with $R_p = R_e$ is {ref}`ff_sphere`.
- {ref}`ff_ellipsoid_opo_random` with μ = ν = 1 is {ref}`ff_sphere`.
- {ref}`ff_superegg_opo_random` with ε = 1 and μ = ν = 1 is {ref}`ff_sphere`.
- {ref}`ff_boucher_sphere` with α = 4 is {ref}`ff_sphere` (also `ff_boucher_sphere2`).
- {ref}`ff_sphere_with_3_shells` with equal scattering length densities of core and shells is {ref}`ff_sphere` with $R = R_{core} + t_1 + t_2 + t_3$.
- {ref}`ff_js_multishell_sphere` with n = 1 is {ref}`ff_sphere`.

The same model in other packages:

- SasView `sphere`: same model
- pySCAtter `Sphere`: same model
- Jscatter `ff.sphere`: same model
- pyCADsas icosphere mesh: 10⁻⁶ with 5120 triangles (mesh error ∝ h²)
