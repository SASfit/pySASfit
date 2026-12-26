```{raw} latex
\clearpage
```

(sq_one_d_hard_spheres_aligned)=
(sq_one_d_hard_spheres_random_orient)=
# 1D hard spheres (hard rods)

`sq_one_d_hard_spheres_random_orient` · structure factor · plugin `hard_spheres_1d`

| | |
|---|---|
| **Function** | `sasfit_sq_one_d_hard_spheres_random_orient`, `sasfit_sq_one_d_hard_spheres_aligned` |
| **Type** | structure factor |
| **Plugin** | `hard_spheres_1d` |
| **SASfit menu** | 1D hard spheres (random orient.) (group `sq_plugins_hard_sphere`, header `sasfit_hard_spheres_1d.h`) |
| **C source** | `src/plugins/hard_spheres_1d/sasfit_sq_one_d_hard_spheres_random_orient.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Exact structure factor of a one-dimensional fluid of hard rods (hard spheres on a line, Percus), averaged over the orientation of the line; the aligned version keeps the line fixed.

## Sketch

:::{image} fig/sq_one_d_hard_spheres_random_orient_sketch.svg
:alt: sketch of 1D hard spheres (hard rods)
:width: 360px
:::

## Mathematics

For hard rods of length $D = 2R$ at line density $n = \eta/D$ the direct correlation function is known exactly
(Percus); its Fourier transform is

$$
c(q) = -2\Big[\frac{D}{1-\eta}\,\frac{\sin qD}{qD} + \frac{n}{q^2(1-\eta)^2}\,(1-\cos qD)\Big],\qquad
S(q) = \frac{1}{1 - n\,c(q)},
$$

with $S(0) = (1-\eta)^2$ (1D compressibility). $R = 0$ or $\eta = 0$ give $S = 1$.

**Aligned version.** The aligned function has the extra parameters θ, φ (direction of the stacking axis, deg) and
ψ (direction of $\mathbf Q$ on the detector). Only the component of $\mathbf Q$ along the axis matters,
$t = q\cos\gamma$ with

$$
\cos\gamma = \cos\psi\cos\theta + \sin\psi\sin\theta\cos\varphi
$$

(θ = 0: axis along $x$, the direction ψ = 0 of the detector). The random version averages over the axis direction,
$S(q) = \int_0^1 S_{\rm aligned}(q x)\,\mathrm dx$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius of the particles (rod length 2R) | nm | 10 | [0, ∞) |
| 1 | `eta` | η: packing fraction η = 2Rn along the line (n: number per length) | – | 0.3 | [0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_one_d_hard_spheres_random_orient_plot.svg
:alt: plot of sq_one_d_hard_spheres_random_orient
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.49 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_one_d_hard_spheres_random_orient")
p = f.defaults()[:2]  # [R, eta] = [10, 0.3]
q = np.linspace(0, 1.5, 200)
S = f.intensity(q, p)
```

## References

1. Percus, J. K. (1976). Equilibrium state of a classical fluid of hard rods in an external field. J. Stat. Phys. 15, 505–511. [doi:10.1007/BF01020803](https://doi.org/10.1007/BF01020803)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_paracrystal_1d_random`

The same model in other packages:

- Jscatter `sf.PercusYevick1D` (for `sq_one_d_hard_spheres_aligned`): same (q along the line, θ = 0)
