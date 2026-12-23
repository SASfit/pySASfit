```{raw} latex
\clearpage
```

(sq__d_hard_disks__guo_aligned)=
(sq__d_hard_disks__guo_random)=
# 2D hard disks (Guo)

`sq__d_hard_disks__guo_random` · structure factor · plugin `two_dim_fluid`

| | |
|---|---|
| **Function** | `sasfit_sq__d_hard_disks__guo_random`, `sasfit_sq__d_hard_disks__guo_aligned` |
| **Type** | structure factor |
| **Plugin** | `two_dim_fluid` |
| **SASfit menu** | 2D hard disks (Guo,random) (group `sq_plugins_hard_sphere`, header `sasfit_two_dim_fluid.h`) |
| **C source** | `src/plugins/two_dim_fluid/sasfit_sq__d_hard_disks__guo_random.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Structure factor of a two-dimensional hard-disk fluid from the analytical direct correlation function of Guo and Riebel, for a plane of random orientation; the aligned version fixes the plane.

## Sketch

:::{image} fig/sq__d_hard_disks__guo_random_sketch.svg
:alt: sketch of 2D hard disks (Guo)
:width: 360px
:::

## Mathematics

With $\sigma = 2R$, $\rho = \eta/(\pi R^2)$ and the direct correlation function ($r$ in units of $\sigma$, $r < 1$)

$$
c(r) = -\frac{1 - p\eta^2}{(1 - 2\eta + p\eta^2)^2}\Big[1 - a^2\eta + \frac{2a^2\eta}{\pi}\Big(\arccos\frac ra
- \frac ra\sqrt{1 - \frac{r^2}{a^2}}\Big)\Big],
$$

$p = (4\sqrt3\pi - 12)/\pi^2$, $a(\eta) = 0.3699\eta^4 - 1.2511\eta^3 + 2.0199\eta^2 - 2.2373\eta + 2.1$,

$$
C(Q) = \int_0^1 2\pi\sigma^2\,c(r)\,J_0(Q\sigma r)\,r\,\mathrm dr,\qquad S_{2D}(Q) = \frac{1}{1 - \rho\,C(Q)}.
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
| 1 | `eta` | η: surface coverage (area fraction) | – | 0.3 | [0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq__d_hard_disks__guo_random_plot.svg
:alt: plot of sq__d_hard_disks__guo_random
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2625 |  |
| main peak position q* | 0.3121 |  |
| main peak height S(q*) | 1.043 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq__d_hard_disks__guo_random")
p = f.defaults()[:2]  # [R, eta] = [10, 0.3]
q = np.linspace(0, 1, 200)
S = f.intensity(q, p)
```

## Notes

- Port notes: C fixed 2026-11-27: in-plane q sqrt(1 - x²) as in the Rosenfeld version (was q x)

## History

- 2026-11-27: the random version used the in-plane component q x instead of q √(1 − x²).

## References

1. Guo, X. & Riebel, U. (2006). Theoretical direct correlation function for two-dimensional fluids of monodisperse hard spheres. J. Chem. Phys. 125, 144504.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq__d_hard_disks__rosenfeld_random`
