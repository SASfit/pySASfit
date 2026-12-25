```{raw} latex
\clearpage
```

(ff_rod)=
# Infinitely thin rod

`ff_rod` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_rod` |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | Rod (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_rod.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Form factor of a randomly oriented, infinitely thin rod of length L (the cross section enters only through the scattering length per length η).

## Sketch

:::{figure} fig/sasfit_manual_thin_rod.png
:alt: Rod of length L; ff_rod is the limit R → 0
:width: 300px

Rod of length L; ff_rod is the limit R → 0. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \eta^2L^2\Big[\frac{2\,\mathrm{Si}(qL)}{qL} - \Big(\frac{\sin(qL/2)}{qL/2}\Big)^2\Big],\qquad
\mathrm{Si}(x) = \int_0^x\frac{\sin t}{t}\,\mathrm dt,
$$

$I \to \eta^2\pi L/q$ for $qL \gg 1$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `L` | L: rod length | nm | 100 | [0, ∞) |
| 1 | `dummy` | unused | – |  | unused |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `eta` | η: scattering length per length | – | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rod_plot.svg
:alt: plot of ff_rod
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1e+04 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 28.87 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -0.9954 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rod")
p = f.defaults()[:4]  # [L, dummy, dummy, eta] = [100, 0, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_disc`, {ref}`ff_longcylinder`, {ref}`sq_p__q___rod`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___rod` with σ = 0 is {ref}`ff_rod` with η = 1.
