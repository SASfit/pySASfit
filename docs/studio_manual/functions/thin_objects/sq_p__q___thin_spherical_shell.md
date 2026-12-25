```{raw} latex
\clearpage
```

(sq_p__q___thin_spherical_shell)=
# P'(q) of a thin spherical shell

`sq_p__q___thin_spherical_shell` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_p__q___thin_spherical_shell` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): Thin Spherical Shell (group `sq_plugins_pprimelocalplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_p__q___thin_spherical_shell.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Form factor factor P'(q) of an infinitely thin spherical shell (vesicle) of radius R with log-normal R.

## Sketch

:::{figure} fig/sasfit_anisotropic_Sphere_thin.png
:alt: Thin spherical shell (cut open)
:width: 300px

Thin spherical shell (cut open). (Figure from the SASfit manual.)
:::

## Mathematics

$$
P'(q) = \Big\langle \big(4\pi R^2\,j_0(qR)\big)^2 \Big\rangle_R,\qquad j_0(x) = \frac{\sin x}{x},
$$

monodisperse for $\sigma \le 10^{-6}$; $P'(0) = \langle (4\pi R^2)^2\rangle$, $P' \propto q^{-2}$ at large $q$.

**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: shell radius (median) | nm | 50 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `sigma` | σ: width of the log-normal of R | – | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p__q___thin_spherical_shell_plot.svg
:alt: plot of sq_p__q___thin_spherical_shell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 9.870e+08 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 50 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.977 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_p__q___thin_spherical_shell")
p = f.defaults()[:3]  # [R, dummy, sigma] = [50, 0, 0]
q = np.logspace(-3, 0, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_p__q___thin_ellipsoidal_shell`, {ref}`ff_hollow_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___thin_ellipsoidal_shell` with ε = 1 is {ref}`sq_p__q___thin_spherical_shell`, also with the log-normal distribution of R.
- {ref}`sq_p__q___thin_spherical_shell` is the limit ΔR → 0 of {ref}`ff_hollow_sphere`/(η ΔR)² (inner radius R); the difference decreases ∝ ΔR.
