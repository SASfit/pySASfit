```{raw} latex
\clearpage
```

(ff_longcylshell)=
# Long core-shell cylinder (decoupling approximation)

`ff_longcylshell` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_longcylshell` |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | LongCylShell (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_longcylshell.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Long core-shell cylinder as the product of the circular core-shell cross-section factor and the form factor of a thin rod of length L.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_cylshell2D.png
:alt: Core-shell cylinder in section
:width: 420px

Core-shell cylinder in section: core radius R, shell thickness t, length L; left the shell on the mantle only, right also on the end caps. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \Big[\pi R^2(\eta_c-\eta_{sh})\Lambda(qR) + \pi(R+t)^2(\eta_{sh}-\eta_{\rm solv})\Lambda(q(R+t))\Big]^2
L^2\Big[\frac{2\,\mathrm{Si}(qL)}{qL} - \Big(\frac{\sin(qL/2)}{qL/2}\Big)^2\Big],
$$

valid for $L \gg R + t$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius | nm | 5 | [0, ∞) |
| 1 | `t` | t: shell thickness | nm | 1 | [0, ∞) |
| 2 | `L` | L: length | nm | 200 | [0, ∞) |
| 3 | `eta_core` | η_core | nm⁻² | 1 | ℝ |
| 4 | `eta_shell` | η_shell | nm⁻² | 0.5 | ℝ |
| 5 | `eta_solv` | η_solv | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_longcylshell_plot.svg
:alt: plot of ff_longcylshell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `t`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.672e+08 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 57.94 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.306 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_longcylshell")
p = f.defaults()[:6]  # [R, t, L, eta_core, eta_shell, eta_solv] = [5, 1, 200, 1, 0.5, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellcylshell1`, {ref}`ff_pcs_ellcylsh`
