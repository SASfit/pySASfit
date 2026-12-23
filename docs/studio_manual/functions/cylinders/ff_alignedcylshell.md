```{raw} latex
\clearpage
```

(ff_alignedcylshell)=
# Aligned core-shell cylinder

`ff_alignedcylshell` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_alignedcylshell`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | alignedCylShell (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_alignedcylshell.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[7], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Core-shell cylinder with a fixed orientation in the lab frame (2D detector pattern), e.g. rods aligned by flow or a field.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_cylshell2D.png
:alt: Core-shell cylinder in section
:width: 420px

Core-shell cylinder in section: core radius R, shell thickness t, length L; left the shell on the mantle only, right also on the end caps. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_cylindrical_obj_partly_aligned_cylinders.png
:alt: Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ)
:width: 440px

Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ). (Figure from the SASfit manual.)
:::

## Mathematics

The cylinder axis is $\hat{\mathbf u} = (\sin\theta\cos\varphi, \cos\theta, \sin\theta\sin\varphi)$ and
$\mathbf Q = q(\cos\psi, \sin\psi, 0)$, so $\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\cos\theta$. Then

$$
I(q,\psi) = \Big[\pi R^2L(\eta_c-\eta_{sh})\,j_0\big(\tfrac{qL}{2}\cos\gamma\big)\Lambda(qR\sin\gamma)
 + \pi(R+t)^2L(\eta_{sh}-\eta_{\rm solv})\,j_0\big(\tfrac{qL}{2}\cos\gamma\big)\Lambda(q(R+t)\sin\gamma)\Big]^2 .
$$

θ = 90°, φ = 0 puts the axis along the detector x axis (streak along y).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius | nm | 10 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 2 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `L` | L: length | nm | 50 | [0, ∞) |
| 4 | `eta_core` | η_core | nm⁻² | 1 | ℝ |
| 5 | `eta_shell` | η_shell | nm⁻² | 0.5 | ℝ |
| 6 | `eta_solv` | η_solv | nm⁻² | 0 | ℝ |
| 7 | `psi` | ψ: direction of q on the detector | deg | 0 | ℝ |
| 8 | `theta` | θ: polar angle of the axis from the detector y axis (beam along z) | deg | 90 | ℝ |
| 9 | `phi` | φ: azimuth of the axis | deg | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_alignedcylshell_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_alignedcylshell_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.672e+08 | evaluated at q = 1.000e-04, ψ = 0 |
| V (volume function `_v`) | 2.262e+04 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_alignedcylshell")
p = f.defaults()[:10]  # [R, t, dummy, L, eta_core, eta_shell, eta_solv, psi, theta, phi] = [10, 2, 0, 50, 1, 0.5, 0, 0, 90, 0]
p[7] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder_opo`, {ref}`ff_sheared_cylinders__maier_saupe_`
