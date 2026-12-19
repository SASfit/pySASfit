```{raw} latex
\clearpage
```

(sq_scaling)=
# Scaling factor l^(−α)

`sq_scaling` · structure factor · plugin `scaling`

| | |
|---|---|
| **Function** | `sasfit_sq_scaling` |
| **Type** | structure factor |
| **Plugin** | `scaling` |
| **SASfit menu** | scaling (group `sq_plugins_devel`, header `sasfit_scaling.h`) |
| **C source** | `src/plugins/scaling/sasfit_sq_scaling.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-14. |

## Description

Constant factor l^(−α), independent of q; combined with a size distribution over l it converts number, volume or intensity weighted distributions.

## Mathematics

$$
S(q) = l^{-\alpha}\qquad (0 \text{ for } l = 0,\ \alpha > 0).
$$

Used together with a size distribution over the parameter $l$: multiplying by $l^{-3}$ or $l^{-6}$ turns a volume
or intensity weighted distribution into a number distribution (and vice versa with a negative effective
exponent of the distribution).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `l` | l: length | nm | 1 | [0, ∞) |
| 1 | `alpha` | α: exponent (e.g. 3 or 6 to change the weighting) | – | 0 | [0, ∞) |

The plots and numbers below use the defaults with `alpha` = 1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_scaling_plot.svg
:alt: plot of sq_scaling
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `l`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_scaling")
p = f.defaults()[:2]  # [l, alpha] = [1, 0]
p[1] = 1  # alpha, as in the plots
q = np.linspace(0, 1, 200)
S = f.intensity(q, p)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
