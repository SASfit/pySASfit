```{raw} latex
\clearpage
```

(ff_js_multishell_disc)=
# Multi-shell disc

`ff_js_multishell_disc` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multishell_disc`, `ff_py_js_multishell_disc` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multi-shell disc |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Disc whose up to four shells enclose it on all sides: radial thicknesses r_i and axial thicknesses t_i on both faces.

## Sketch

:::{image} fig/ff_js_multishell_disc_sketch.svg
:alt: sketch of Multi-shell disc
:width: 360px
:::

## Mathematics

Nested bodies: shell $i$ (outermost $n$) has the outer size of body $i$ and SLD $\eta_i$; with
$\eta_{n+1} = \eta_{solv}$ the amplitude is

$$
F(\mathbf q) = \sum_{i=1}^n(\eta_i - \eta_{i+1})V_if_i(\mathbf q),
$$

$f_i$ the normalised amplitude of body $i$, and $I(q) = \langle F^2\rangle$ over random orientations
($\mu = \cos$ of the angle between $\mathbf q$ and the axis, Gauss–Legendre).

Body $i$ is a cylinder of radius $R_i = \sum_{j\le i}r_j$ and thickness $D_i = 2\sum_{j\le i}t_j$:
$V_if_i = \pi R_i^2D_i\Lambda(qR_i\sqrt{1-\mu^2})\frac{\sin(q\mu D_i/2)}{q\mu D_i/2}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | number n of shells | – | 2 | [1, 4] |
| 1 | `r1` | radial thickness r1 of shell 1 (r1: core radius) | nm | 10 | [0, ∞) |
| 2 | `r2` | radial thickness r2 of shell 2 (r1: core radius) | nm | 1 | [0, ∞) |
| 3 | `r3` | radial thickness r3 of shell 3 (r1: core radius) | nm | 1 | [0, ∞) |
| 4 | `r4` | radial thickness r4 of shell 4 (r1: core radius) | nm | 1 | [0, ∞) |
| 5 | `t1` | axial thickness t1 of shell 1 on each face (t1: half the core thickness) | nm | 1.5 | [0, ∞) |
| 6 | `t2` | axial thickness t2 of shell 2 on each face (t1: half the core thickness) | nm | 1 | [0, ∞) |
| 7 | `t3` | axial thickness t3 of shell 3 on each face (t1: half the core thickness) | nm | 1 | [0, ∞) |
| 8 | `t4` | axial thickness t4 of shell 4 on each face (t1: half the core thickness) | nm | 1 | [0, ∞) |
| 9 | `eta1` | SLD η1 of shell 1 | [η] | 1 | (-∞, ∞) |
| 10 | `eta2` | SLD η2 of shell 2 | [η] | 2 | (-∞, ∞) |
| 11 | `eta3` | SLD η3 of shell 3 | [η] | 1 | (-∞, ∞) |
| 12 | `eta4` | SLD η4 of shell 4 | [η] | 1 | (-∞, ∞) |
| 13 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multishell_disc_plot.svg
:alt: plot of ff_js_multishell_disc
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `r1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.173e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1901 |  |
| R_g (Guinier, from I(q) at small q) | 8.154 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.44 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multishell_disc")
p = f.defaults()[:14]  # [n, r1, r2, r3, r4, t1, t2, t3, t4, eta1, eta2, eta3, eta4, eta_solv] = [2, 10, 1, 1, 1, 1.5, 1, 1, 1, 1, 2, 1, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for n = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- n = 1 is `ff_cylinder` with L = 2 t1; identical to Jscatter `multiShellDisc`.
- Port notes: Shells enclose the disc in radius (r_i) and thickness (t_i on both faces; the core has thickness 2 t1); identical to Jscatter multiShellDisc.

## References

1. Dos Santos Morais, R., Delalande, O., Pérez, J., Mouret, L., Bondon, A., Martel, A., Appavou, M.-S., Le Rumeur, E., Hubert, J.-F. & Combet, S. (2017). Contrast-matched isotropic bicelles: a versatile tool to specifically probe the solution structure of peripheral membrane proteins using SANS. Langmuir 33, 6572–6580. [doi:10.1021/acs.langmuir.7b01369](https://doi.org/10.1021/acs.langmuir.7b01369)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_js_multishell_bicelle`, {ref}`ff_js_multishell_cylinder`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_multishell_disc` with n = 1 is {ref}`ff_cylinder` with R = r1 and L = 2 t1.

The same model in other packages:

- Jscatter `ff.multiShellDisc`: same model
