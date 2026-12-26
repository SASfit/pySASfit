```{raw} latex
\clearpage
```

(sq__d_hard_disks__rosenfeld_aligned)=
(sq__d_hard_disks__rosenfeld_random)=
# 2D hard disks (Rosenfeld)

`sq__d_hard_disks__rosenfeld_random` · structure factor · plugin `two_dim_fluid`

| | |
|---|---|
| **Function** | `sasfit_sq__d_hard_disks__rosenfeld_random`, `sasfit_sq__d_hard_disks__rosenfeld_aligned` |
| **Type** | structure factor |
| **Plugin** | `two_dim_fluid` |
| **SASfit menu** | 2D hard disks (Rosenfeld, random) (group `sq_plugins_hard_sphere`, header `sasfit_two_dim_fluid.h`) |
| **C source** | `src/plugins/two_dim_fluid/sasfit_sq__d_hard_disks__rosenfeld_random.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Structure factor of a two-dimensional fluid of hard disks from Rosenfeld's fundamental-measure theory, for disks in a plane of random orientation (e.g. particles adsorbed at interfaces); the aligned version fixes the plane.

## Sketch

:::{image} fig/sq__d_hard_disks__rosenfeld_random_sketch.svg
:alt: sketch of 2D hard disks (Rosenfeld)
:width: 360px
:::

## Mathematics

$$
S_{2D}(q) = \Big[1 + 4\eta\Big(A\,j^2 + B\,J_0(qR)\,j + 2G\,\frac{J_1(2qR)}{2qR}\Big)\Big]^{-1},\qquad j = \frac{J_1(qR)}{qR},
$$

$$
G = \frac{1}{1-\eta},\quad \chi = \frac{1+\eta}{(1-\eta)^3},\quad
A = \frac{1 + (2\eta-1)\chi + 2\eta G}{\eta},\quad B = \frac{(1-\eta)\chi - 1 - 3\eta G}{\eta}.
$$

**Aligned and random versions.** The disks lie in a plane with normal $\hat{\mathbf n}(\theta, \varphi)$; only the
in-plane component $q\sin\gamma$ of $\mathbf Q$ enters, with
$\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\sin\theta\sin\varphi$ (ψ: direction of $\mathbf Q$ on the
detector). The random version averages over the plane orientation,
$S(q) = \int_0^1 S_{2D}\big(q\sqrt{1-x^2}\big)\,\mathrm dx$ ($x$ the cosine of the angle between $\mathbf Q$ and
the plane normal).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius of the disks | nm | 10 | [0, ∞) |
| 1 | `eta` | η: surface coverage (area fraction) | – | 0.3 | (0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq__d_hard_disks__rosenfeld_random_plot.svg
:alt: plot of sq__d_hard_disks__rosenfeld_random
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2638 |  |
| main peak position q* | 0.3138 |  |
| main peak height S(q*) | 1.042 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq__d_hard_disks__rosenfeld_random")
p = f.defaults()[:2]  # [R, eta] = [10, 0.3]
q = np.linspace(0, 1, 200)
S = f.intensity(q, p)
```

## References

1. Rosenfeld, Y. (1990). Free-energy model for the inhomogeneous hard-sphere fluid in D dimensions: structure factors for the hard-disk (D = 2) mixtures in simple explicit form. Phys. Rev. A 42, 5978–5989. [doi:10.1103/PhysRevA.42.5978](https://doi.org/10.1103/PhysRevA.42.5978)
2. Engel, M., Stühn, B., Schneider, J. J., Cornelius, T. & Naumann, M. (2009). Small-angle X-ray scattering (SAXS) off parallel, cylindrical, well-defined nanopores: from random pore distribution to highly ordered samples. Applied Physics A 97, 99–108. [doi:10.1007/s00339-009-5346-4](https://doi.org/10.1007/s00339-009-5346-4)
3. Guo, X. & Riebel, U. (2006). Theoretical direct correlation function for two-dimensional fluids of monodisperse hard spheres. The Journal of Chemical Physics 125, 144504. [doi:10.1063/1.2358133](https://doi.org/10.1063/1.2358133)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq__d_hard_disks__guo_random`

The same model in other packages:

- Jscatter `sf.PercusYevick2D` (for `sq__d_hard_disks__rosenfeld_aligned`): same (q in the plane, θ = 0)
