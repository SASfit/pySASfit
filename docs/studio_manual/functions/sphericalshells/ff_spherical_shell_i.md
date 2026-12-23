```{raw} latex
\clearpage
```

(ff_spherical_shell_i)=
# Spherical shell i

`ff_spherical_shell_i` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_spherical_shell_i`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | spherical shell i (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_spherical_shell_i.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Sphere of outer radius $R_1$ with a concentric core of radius $R_2$. The shell has the contrast $\eta$ to the
solvent, the core the contrast $\mu\eta$. With $\mu = 0$ the core is filled with solvent (hollow sphere, vesicle),
with $\mu = 1$ the particle is a homogeneous sphere of radius $R_1$, and $\mu < 0$ describes a core whose
scattering length density lies on the other side of the solvent value than the shell (contrast matching series).

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_spherical_shell_i_sketch.svg
:alt: sketch of Spherical shell i
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_spherical_shell_i_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

The contrast profile is $\eta(r) = \mu\eta$ for $r < R_2$, $\eta$ for $R_2 \le r < R_1$ and 0 outside. Writing the
particle as a sphere of radius $R_1$ (contrast $\eta$) minus a sphere of radius $R_2$ (contrast
$(1-\mu)\eta$) gives

$$
F(q) = \eta\left[V(R_1)\,\Phi(qR_1) - (1-\mu)\, V(R_2)\,\Phi(qR_2)\right], \qquad I(q) = F(q)^2 ,
$$

with the normalised amplitude of a homogeneous sphere

$$
\Phi(x) = \frac{3\,(\sin x - x\cos x)}{x^3}, \qquad \Phi(0) = 1, \qquad V(R) = \frac{4\pi}{3}R^3 .
$$

Forward scattering: $I(0) = \eta^2\left[V(R_1) - (1-\mu)V(R_2)\right]^2$. It vanishes when
$\mu = 1 - (R_1/R_2)^3$, where the average contrast of the particle is zero; the curve then starts with $q^4$
($I \propto q^4$ for $q \to 0$) and has its maximum at finite $q$.

The volume function `_v` returns the volume $V(R_1)$ of the whole particle.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R1` | outer radius of the shell | nm | 10 | [R2, ∞) |
| 1 | `R2` | radius of the core (inner radius of the shell) | nm | 8 | [0, R1] |
| 2 | `mu` | contrast of the core relative to the shell: η_core = μ η | – | -2 | (-∞, ∞) |
| 3 | `eta` | scattering length density contrast of the shell to the solvent | [η] | 1.000e+10 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `R2 > R1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_spherical_shell_i_plot.svg
:alt: plot of ff_spherical_shell_i
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `mu`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.041e+26 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 4189 |  |
| R_g² (Guinier) | -1.899 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -3.938 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_spherical_shell_i")
p = f.defaults()[:4]  # [R1, R2, mu, eta] = [10, 8, -2, 1.000e+10]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R1 = p[0]
```

## Notes

- R2 > R1 is rejected (C check added 2026-11-24); R2 = R1 gives a sphere of radius R1 with contrast μη, R2 = 0 a homogeneous sphere with contrast η.
- The default μ = −2 is a strongly contrasted core (sign opposite to the shell), which shows the shift of the minima; μ = 0 is the empty shell.

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere`, {ref}`ff_spherical_shell_ii`, {ref}`ff_spherical_shell_iii`, {ref}`ff_hollow_sphere`, {ref}`ff_sphere_with_3_shells`

The same model in other packages:

- SasView `core_shell_sphere`: same model
