```{raw} latex
\clearpage
```

(sq_flat_panel_correction)=
(sq_solid_angle_correction)=
# Solid angle and transmission correction

`sq_solid_angle_correction` · structure factor · plugin `solid_angle`

| | |
|---|---|
| **Function** | `sasfit_sq_solid_angle_correction`, `sasfit_sq_flat_panel_correction` |
| **Type** | structure factor |
| **Plugin** | `solid_angle` |
| **SASfit menu** | solid angle correction (group `sq_plugins_devel`, header `sasfit_solid_angle.h`) |
| **C source** | `src/plugins/solid_angle/sasfit_sq_solid_angle_correction.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Angle-dependent correction factor for flat 2D detectors and sample self-absorption, used as a multiplicative 'structure factor' to correct data or models.

## Mathematics

With the scattering angle $2\theta = 2\arcsin(q\lambda/4\pi)$ and $u = 1/\cos 2\theta - 1$,

$$
S(q) = \cos^3 2\theta \;\cdot\; \frac{T_0\,\ln T_0\;u}{T_0^{1+u} - T_0},
$$

the solid angle of a pixel of a flat detector ($\cos^3 2\theta$) times the self-absorption correction of a flat
sample perpendicular to the beam (longer path $d/\cos 2\theta$ of the scattered beam), normalised to 1 at
$2\theta = 0$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lambda` | λ: wavelength | nm | 0.6 | [0, ∞) |
| 1 | `T0` | T₀: transmission of the sample at 2θ = 0 | – | 0.8 | (0, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_solid_angle_correction_plot.svg
:alt: plot of sq_solid_angle_correction
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `T0`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_solid_angle_correction")
p = f.defaults()[:2]  # [lambda, T0] = [0.6, 0.8]
q = np.linspace(0, 15, 200)
S = f.intensity(q, p)
```

## Notes

- sq_flat_panel_correction (parameters λ, T0sample, T0flat, D_sample, D_flat) is the ratio of the angle-dependent transmission factors of the sample and of a flat-field (calibration) scatterer, including a multiple-incoherent-scattering term; its C code is a Mathematica expression with exponential integrals and is ported literally.
- Port notes: C fixed: 0/0 at q = 0

## References

1. Brûlet, A., Lairez, D., Lapp, A. & Cotton, J.-P. (2007). Improvement of data treatment in small-angle neutron scattering. J. Appl. Cryst. 40, 165–177. [doi:10.1107/S0021889806051442](https://doi.org/10.1107/S0021889806051442)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
