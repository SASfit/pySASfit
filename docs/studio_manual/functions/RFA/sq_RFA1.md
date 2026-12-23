```{raw} latex
\clearpage
```

(sq_RFA2)=
(sq_RFA1_3step)=
(sq_RFA2_3step)=
(sq_RFA1)=
# Rational-function approximation for square-well/shoulder fluids

`sq_RFA1` · structure factor · plugin `RFA`

| | |
|---|---|
| **Function** | `sasfit_sq_RFA1`, `sasfit_sq_RFA2`, `sasfit_sq_RFA1_3step`, `sasfit_sq_RFA2_3step` |
| **Type** | structure factor |
| **Plugin** | `RFA` |
| **SASfit menu** | RFA1 (rational-function approximation, single step) (group `sq_plugins_user1`, header `sasfit_RFA.h`) |
| **C source** | `src/plugins/RFA/sasfit_sq_RFA1.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Structure factor of hard spheres with a square well or shoulder (one step, or three steps) in the rational-function approximation of Santos, Yuste and López de Haro; RFA1 fixes the step amplitudes by the contact values, RFA2 solves for all coefficients.

## Sketch

:::{image} fig/sq_RFA1_sketch.svg
:alt: sketch of Rational-function approximation for square-well/shoulder fluids
:width: 360px
:::

## Mathematics

In the RFA the Laplace transform of $rg(r)$ is a rational function of s times exponentials,

$$
G(s) = \frac{s\,F(s)e^{-s}}{1 + 12\eta F(s)e^{-s}},\qquad
F(s) = -\sum_j\frac{A_j + B_js}{12\eta(1 + S_1s + S_2s^2 + S_3s^3)}e^{-(\lambda_j-1)s},
$$

with coefficients fixed by the regularity of $\tilde h(k)$ at $k \to 0$ and by the contact conditions of the
piecewise-constant potential; $S(k) = 1 - 2\pi\rho\,(G(ik) - G(-ik))/(ik)$ ($k = 2qR$, series at small k). The
`_3step` versions (λ₁ < λ₂ < λ₃, ε₁, ε₂, ε₃) have three steps. The plugin returns 1 (port: error) when no solution
exists or g(r) < 0 in the first shell.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RADIUS` | RADIUS: hard-sphere radius | nm | 50 | (0, ∞) |
| 1 | `LAMBDA` | λ: range of the step in units of the diameter (> 1) | – | 1.2 | (1, ∞) |
| 2 | `EPSILON_OVER_KT` | ε/kT: height of the step (> 0 shoulder, < 0 well) | – | 0.5 | ℝ |
| 3 | `VOLFRACTION` | η: volume fraction | – | 0.2 | (0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_RFA1_plot.svg
:alt: plot of sq_RFA1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `EPSILON_OVER_KT`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.1489 |  |
| main peak position q* | 0.05739 |  |
| main peak height S(q*) | 1.285 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_RFA1")
p = f.defaults()[:4]  # [RADIUS, LAMBDA, EPSILON_OVER_KT, VOLFRACTION] = [50, 1.2, 0.5, 0.2]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- Port notes: RFA1 (Santos, Yuste, Lopez de Haro) for a square well/shoulder; MINPACK hybr instead of GSL hybrids (residual 1e-11 in C); the C plugin returns 1 (with a message) where the port raises: no convergence or g(r) < 0 in the first shell

## References

1. Santos, A., Yuste, S. B., López de Haro, M., Ođadžić, V. et al. (2018). Rational-function approximation for fluids interacting via piecewise-constant potentials. Phys. Rev. E 98, 012138. [doi:10.1103/PhysRevE.98.012138](https://doi.org/10.1103/PhysRevE.98.012138)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_two_piecewise_constant`, {ref}`sq_square_well_potential`
