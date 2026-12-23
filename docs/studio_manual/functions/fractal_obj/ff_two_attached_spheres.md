```{raw} latex
\clearpage
```

(ff_two_attached_spheres_w_distr)=
(ff_dumbbellshell)=
(ff_two_attached_spheres)=
# Two attached spheres

`ff_two_attached_spheres` · form factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_ff_two_attached_spheres`, `sasfit_ff_two_attached_spheres_w_distr`, `sasfit_ff_dumbbellshell`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | two_attached_spheres (group `ff_clusters`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_ff_two_attached_spheres.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Two touching spheres of radii R₁ and R₂ and different contrasts (e.g. Janus or dumbbell particles, heterodimers), randomly oriented; the _w_distr version has log-normal distributions of both radii.

## Sketch

:::{image} fig/ff_two_attached_spheres_sketch.svg
:alt: sketch of Two attached spheres
:width: 360px
:::

## Mathematics

With $f_i = (\eta_i - \eta_0)\frac{4\pi}{3}R_i^3\Phi(qR_i)$:

$$
I(q) = f_1^2 + f_2^2 + 2f_1f_2\,\frac{\sin q(R_1+R_2)}{q(R_1+R_2)} .
$$

`ff_two_attached_spheres_w_distr` averages over independent log-normal distributions of R₁ and R₂ (medians R₁, R₂,
widths σ₁, σ₂).

**Dumbbell of core-shell spheres** (`ff_dumbbellshell`: R, ΔR, L, η_c, η_sh): two equal core-shell spheres at the
centre distance $R_{12} = 2(R + \Delta R) + L$: $I = 2A^2\big(1 + \mathrm{sinc}(qR_{12})\big)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R1` | R₁: radius of sphere 1 (median) | nm | 5 | [0, ∞) |
| 1 | `dummy` | unused (w_distr: σ₁) | – |  | [0, ∞) |
| 2 | `R2` | R₂: radius of sphere 2 (median) | nm | 3 | [0, ∞) |
| 3 | `dummy` | unused (w_distr: σ₂) | – |  | [0, ∞) |
| 4 | `eta_0` | η₀: SLD of the solvent | nm⁻² | 0 | ℝ |
| 5 | `eta_1` | η₁: SLD of sphere 1 | nm⁻² | 1 | ℝ |
| 6 | `eta_2` | η₂: SLD of sphere 2 | nm⁻² | 2 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_two_attached_spheres_plot.svg
:alt: plot of ff_two_attached_spheres
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.622e+05 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 636.7 |  |
| R_g (Guinier, from I(q) at small q) | 5.058 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.321 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_two_attached_spheres")
p = f.defaults()[:7]  # [R1, dummy, R2, dummy, eta_0, eta_1, eta_2] = [5, 0, 3, 0, 0, 1, 2]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R1 = p[0]
```

## History

- 2026-11-18: two_attached_spheres_v used 4/.3 instead of 4/3; the w_distr version used the median of R1 for both distributions (C fixed).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_doubleshellchain`, {ref}`ff_sphere`
