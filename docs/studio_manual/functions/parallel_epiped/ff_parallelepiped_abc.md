```{raw} latex
\clearpage
```

(ff_parallelepiped_abc1)=
(ff_parallelepiped_abc2)=
(ff_parallelepiped_abc3)=
(ff_parallelepiped_abc)=
# Parallelepiped (rectangular box)

`ff_parallelepiped_abc` · form factor · plugin `parallel_epiped`

| | |
|---|---|
| **Function** | `sasfit_ff_parallelepiped_abc`, `sasfit_ff_parallelepiped_abc1`, `sasfit_ff_parallelepiped_abc2`, `sasfit_ff_parallelepiped_abc3`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `parallel_epiped` |
| **SASfit menu** | Parallelepiped_abc (group `ff_plugins_polyhedra`, header `sasfit_parallel_epiped.h`) |
| **C source** | `src/plugins/parallel_epiped/sasfit_ff_parallelepiped_abc.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Randomly oriented rectangular parallelepiped with edges A, B, C; the variants abc1, abc2, abc3 add a log-normal distribution of the scale of one, two or all three edges.

## Sketch

:::{figure} fig/sasfit_anisotropic_rectangularparallelepiped.png
:alt: Rectangular parallelepiped with the edges A, B and C
:width: 340px

Rectangular parallelepiped with the edges A, B and C. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \eta^2(ABC)^2\Big\langle\Big[j_0\big(\tfrac{qA}{2}\sin\theta\cos\varphi\big)\,
j_0\big(\tfrac{qB}{2}\sin\theta\sin\varphi\big)\,j_0\big(\tfrac{qC}{2}\cos\theta\big)\Big]^2\Big\rangle_{\theta,\varphi}
$$

(Mittelbach & Porod). In `ff_parallelepiped_abcN` the first N edges are multiplied by a common factor ν with a
log-normal distribution (median 1, width σ, Gauss–Hermite in ln ν).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: edge length (abc1–3: median ν·a) | nm | 10 | [0, ∞) |
| 1 | `B` | B: edge length (abc2, abc3: median ν·b) | nm | 20 | [0, ∞) |
| 2 | `C` | C: edge length (abc3: median ν·c) | nm | 30 | [0, ∞) |
| 3 | `dummy` | σ: width of the log-normal scale distribution (unused for abc) | – |  | [0, ∞) |
| 4 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_parallelepiped_abc_plot.svg
:alt: plot of ff_parallelepiped_abc
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `C`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.600e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 6000 |  |
| R_g (Guinier, from I(q) at small q) | 10.8 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.122 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_parallelepiped_abc")
p = f.defaults()[:5]  # [A, B, C, dummy, eta] = [10, 20, 30, 0, 1]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for A = p[0]
```

## References

1. Mittelbach, P. & Porod, G. (1961). Zur Röntgenkleinwinkelstreuung verdünnter kolloider Systeme. Die Berechnung der Streukurven von Parallelepipeden. Acta Phys. Austriaca 14, 185–211.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_parallelepiped_opo`, {ref}`ff_hexahedra__opo_random_`, {ref}`ff_parallelepiped_opo_random`, `ff_ba_box`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_parallelepiped_opo_random` is {ref}`ff_parallelepiped_abc` with the half edges a, μa, νa.
- `ff_ba_box` and {ref}`ff_parallelepiped_abc` are the same box.

The same model in other packages:

- SasView `parallelepiped`: same model
- pySCAtter `Parallelepiped`: same (edges 2R, 2bR, 2cR)
- Jscatter `ff.cuboid`: same model
- pyCADsas box mesh: same (10⁻¹³)
