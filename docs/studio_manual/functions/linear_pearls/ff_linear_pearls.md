```{raw} latex
\clearpage
```

(ff_linear_pearls)=
# Linear pearls

`ff_linear_pearls` · form factor · plugin `linear_pearls`

| | |
|---|---|
| **Function** | `sasfit_ff_linear_pearls`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `linear_pearls` |
| **SASfit menu** | linear string of spheres (group `ff_plugins_spheres_shells`, header `sasfit_linear_pearls.h`) |
| **C source** | `src/plugins/linear_pearls/sasfit_ff_linear_pearls.c` |
| **Python port** | `pysasfit.studio.ports.pearls` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

N spheres on a straight line with constant edge separation (rigid pearl chain).

## Sketch

:::{image} fig/ff_linear_pearls_sketch.svg
:alt: sketch of Linear pearls
:width: 360px
:::

## Mathematics

With $d = {\rm edge\_sep} + 2R$:

$$
I = \Big(\Delta\eta\frac{4\pi}{3}R^3\Phi(qR)\Big)^2\Big[N + 2\sum_{k=1}^{N-1}(N-k)\frac{\sin(qdk)}{qdk}\Big],
\qquad I(0) = (\Delta\eta NV)^2 .
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: pearl radius | nm | 5 | [0, ∞) |
| 1 | `edge_sep` | edge_sep: gap between neighbouring pearls | nm | 2 | [0, ∞) |
| 2 | `num_pearls` | N: number of pearls (non-integer: linear interpolation) | – | 5 | [1, ∞) |
| 3 | `eta` | η: SLD of the pearls | nm⁻² | 1 | ℝ |
| 4 | `eta_sol` | η_sol: SLD of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_linear_pearls_plot.svg
:alt: plot of ff_linear_pearls
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `num_pearls`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.854e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 2618 |  |
| R_g (Guinier, from I(q) at small q) | 17.41 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.34 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_linear_pearls")
p = f.defaults()[:5]  # [R, edge_sep, num_pearls, eta, eta_sol] = [5, 2, 5, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## History

- 2026-11-18: the C code divided by N V (SASview convention); now I(0) = (Δη N V)².

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_pearl_necklace`

The same model in other packages:

- SasView `linear_pearls`: same model
- Jscatter `ff.linearPearls`: same with cr = 0, smooth = 0 and a fine orientation grid (relError ≈ 1500); its default smooth = 7 averages I(q) over 7 neighbouring points
