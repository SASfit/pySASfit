```{raw} latex
\clearpage
```

(sq_sq_oz_2)=
(sq_sq_oz_3)=
(sq_sq_oz_4)=
(sq_sq_oz_5)=
(sq_sq_oz_6)=
(sq_sq_oz_1)=
# Structure factor tables of the OZ solver

`sq_sq_oz_1` · structure factor · plugin `sq_of_oz_solver`

| | |
|---|---|
| **Function** | `sasfit_sq_sq_oz_1`, `sasfit_sq_sq_oz_2`, `sasfit_sq_sq_oz_3`, `sasfit_sq_sq_oz_4`, `sasfit_sq_sq_oz_5`, `sasfit_sq_sq_oz_6` |
| **Type** | structure factor |
| **Plugin** | `sq_of_oz_solver` |
| **SASfit menu** | SQ oz 1 (group `sq_plugins_oz_solver`, header `sasfit_sq_of_oz_solver.h`) |
| **C source** | `src/plugins/sq_of_oz_solver/sasfit_sq_sq_oz_1.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Six slots for structure factors computed by the Ornstein–Zernike solver of SASfit (or pyOZsolver): the solver fills a table S(qσ), and sq_sq_oz_n interpolates it at q·2R.

## Mathematics

$S(q) = S_{\rm table}(q\cdot2R)$ by Akima interpolation of table n (n = 1 … 6); without a table or outside its range
the function returns 1. In pySASstudio the tables are set with `pysasfit.studio.ports.sqliquid.set_oz_table(n,
qsigma, S)`, e.g. from pyOZsolver results. The plot shows table 1 filled with the Percus–Yevick hard-sphere S(q) of
φ = 0.3 as an example.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius of the particles (σ = 2R) | nm | 50 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_sq_oz_1_plot.svg
:alt: plot of sq_sq_oz_1
:width: 560px
:::

Computed with the Python port for the default parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1 |  |
| main peak position q* | 0.06339 |  |
| main peak height S(q*) | 1.516 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_sq_oz_1")
p = f.defaults()[:1]  # [R] = [50]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- Port notes: S(q) table set with ports.sqliquid.set_oz_table (C: filled by the SASfit OZ solver); Akima interpolation in q 2R, 1 outside the table

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__py_`
