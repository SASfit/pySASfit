```{raw} latex
\clearpage
```

(ff_js_polygon_beads)=
# Regular polygon of beads

`ff_js_polygon_beads` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_polygon_beads`, `ff_py_js_polygon_beads` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Bead models ▸ Regular polygon of beads |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Regular N-gon of side L with n beads per side (ring-like aggregates, cyclic proteins): exact Debye sum.

## Sketch

:::{image} fig/ff_js_polygon_beads_sketch.svg
:alt: sketch of Regular polygon of beads
:width: 360px
:::

## Mathematics

$Nn$ beads at spacing $L/n$ along the perimeter (every corner carries one bead):

$$
I(q) = b^2\Phi^2(qR_{bead})\sum_{i,j}\frac{\sin qr_{ij}}{qr_{ij}},\qquad I(0) = (Nnb)^2 .
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `L` | side length L | nm | 5 | (0, ∞) |
| 1 | `n` | beads n per side | – | 10 | [1, ∞) |
| 2 | `N` | number N of sides | – | 6 | [3, ∞) |
| 3 | `R_bead` | bead radius R_bead (0: point scatterers) | nm | 0.25 | [0, ∞) |
| 4 | `b` | scattering length b per bead | [b] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_polygon_beads_plot.svg
:alt: plot of ff_js_polygon_beads
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3600 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 4.573 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.102 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_polygon_beads")
p = f.defaults()[:5]  # [L, n, N, R_bead, b] = [5, 10, 6, 0.25, 1]
q = np.logspace(-2, 1.3, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `polygonPoints` repeats the first bead at the end (N n + 1 points; 2–3 % difference at the first minimum for N n ≈ 30); its `polygon` ignores the argument R.
- Port notes: Regular N-gon of side L with n beads per side (N n beads, scattering length b, sphere radius R_bead); exact Debye sum, I(0) = (N n b)^2. Jscatter polygon adds the starting bead twice (N n + 1 points).

## References

1. Debye, P. (1915). Zerstreuung von Röntgenstrahlen. Ann. Phys. 351, 809–823. [doi:10.1002/andp.19153510606](https://doi.org/10.1002/andp.19153510606)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_ideal_helix`, {ref}`ff_js_ring_orz`

The same model in other packages:

- Jscatter `ff.polygon`: Jscatter adds the first bead twice
