```{raw} latex
\clearpage
```

(ff_torus)=
# Torus with shell

`ff_torus` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_torus`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | torus (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_torus.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Randomly oriented ring torus (major radius R, tube radius a) with a shell Δa around the tube and a height scale factor ν (elliptical tube cross section).

## Sketch

:::{figure} fig/sasfit_manual_torus.png
:alt: Torus
:width: 300px

Torus. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_manual_torus_sh_xsect.png
:alt: Cross section
:width: 380px

Cross section: core with semi-axes a and νa, shell Δa, distance R of the tube centre from the axis. (Figure from the SASfit manual.)
:::

## Mathematics

For a tube radius $a$ the amplitude at the angle θ between q and the torus axis is

$$
K(\theta; a) = \int 4\pi r\gamma(r)\,J_0(qr\sin\theta)\,j_0\big(q\gamma(r)\cos\theta\big)\,\mathrm dr,\qquad
\gamma = \nu\sqrt{a^2 - (r-R)^2},\ r \ge 0,
$$

$A = (\eta_{sh}-\eta_{sol})K(a+\Delta a) + (\eta_c-\eta_{sh})K(a)$ and $P = \int_0^{\pi/2}A^2\sin\theta\,\mathrm d\theta$.
For $a > R$ (horn/spindle torus) only $r \ge 0$ counts.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: major radius (centre of the tube) | nm | 10 | [0, ∞) |
| 1 | `a` | a: tube radius of the core | nm | 3 | [0, ∞) |
| 2 | `Delta_a` | Δa: shell thickness | nm | 0 | [0, ∞) |
| 3 | `nu` | ν: height scale of the tube cross section | – | 1 | (0, ∞) |
| 4 | `eta_c` | η_c: scattering length density of the core | nm⁻² | 1 | ℝ |
| 5 | `eta_sh` | η_sh: scattering length density of the shell | nm⁻² | 0.5 | ℝ |
| 6 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_torus_plot.svg
:alt: plot of ff_torus
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `a`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.156e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 10.44 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.473 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_torus")
p = f.defaults()[:7]  # [R, a, Delta_a, nu, eta_c, eta_sh, eta_sol] = [10, 3, 0, 1, 1, 0.5, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## History

- 2026-11-24: the core integral started at R − a < 0 for a > R (C fixed).

## References

1. Kawaguchi, T. (2001). Radii of gyration and scattering functions of a torus and its derivatives. Journal of Applied Crystallography 34, 580–584. [doi:10.1107/s0021889801009517](https://doi.org/10.1107/s0021889801009517)
2. Förster, S., Hermsdorf, N., Leube, W., Schnablegger, H., Regenbrecht, M., Akari, S. et al. (1999). Fusion of Charged Block Copolymer Micelles into Toroid Networks. The Journal of Physical Chemistry B 103, 6657–6668. [doi:10.1021/jp990076l](https://doi.org/10.1021/jp990076l)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`
