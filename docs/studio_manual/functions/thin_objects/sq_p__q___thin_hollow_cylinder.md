```{raw} latex
\clearpage
```

(sq_p__q___thin_hollow_cylinder)=
# P'(q) of a thin closed cylindrical shell

`sq_p__q___thin_hollow_cylinder` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_p__q___thin_hollow_cylinder` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): Thin Hollow Cylinder (closed) (group `sq_plugins_pprimelocalplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_p__q___thin_hollow_cylinder.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor factor P'(q) of an infinitely thin closed cylindrical shell (mantle plus two end discs), log-normal radius and height.

## Sketch

:::{figure} fig/sasfit_anisotropic_ThinHollowCylinder.png
:alt: Thin closed cylindrical shell of radius R and height H
:width: 300px

Thin closed cylindrical shell of radius R and height H. (Figure from the SASfit manual.)
:::

## Mathematics

$$
P'(q) = \Big\langle \int_0^{\pi/2} \Big(2\pi R^2\,\Lambda(qR\sin\alpha)\cos\frac{qH\cos\alpha}{2}
+ 2\pi R H\,J_0(qR\sin\alpha)\,j_0\frac{qH\cos\alpha}{2}\Big)^2 \sin\alpha\,\mathrm d\alpha\Big\rangle_{R,H},
$$

$\Lambda(x) = 2J_1(x)/x$: the two end discs at $\pm H/2$ and the mantle. $P'(0) = \langle(2\pi R^2 + 2\pi RH)^2\rangle$
(the total surface squared).

**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius (median) | nm | 20 | [0, ∞) |
| 1 | `H` | H: height (median) | nm | 100 | [0, ∞) |
| 2 | `sigma_R` | σ_R: width of the log-normal of R | – | 0 | [0, ∞) |
| 3 | `sigma_H` | σ_H: width of the log-normal of H | – | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p__q___thin_hollow_cylinder_plot.svg
:alt: plot of sq_p__q___thin_hollow_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `H`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 2.274e+08 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 38.44 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.761 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_p__q___thin_hollow_cylinder")
p = f.defaults()[:4]  # [R, H, sigma_R, sigma_H] = [20, 100, 0, 0]
q = np.logspace(-3, 0, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylsh_sd_homoxs`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cylsh_sd_homoxs` is {ref}`sq_p__q___thin_hollow_cylinder` (R, H and their widths) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast).
