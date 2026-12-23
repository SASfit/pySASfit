```{raw} latex
\clearpage
```

(ff_js_multishell_sphere)=
# Multi-shell sphere

`ff_js_multishell_sphere` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multishell_sphere`, `ff_py_js_multishell_sphere` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multi-shell sphere |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Sphere of up to six concentric shells of constant scattering length density (core = shell 1).

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_js_multishell_sphere_sketch.svg
:alt: sketch of Multi-shell sphere
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_js_multishell_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

Nested bodies: shell $i$ (outermost $n$) has the outer size of body $i$ and SLD $\eta_i$; with
$\eta_{n+1} = \eta_{solv}$ the amplitude is

$$
F(\mathbf q) = \sum_{i=1}^n(\eta_i - \eta_{i+1})V_if_i(\mathbf q),
$$

$f_i$ the normalised amplitude of body $i$, and $I(q) = \langle F^2\rangle$ over random orientations
($\mu = \cos$ of the angle between $\mathbf q$ and the axis, Gauss–Legendre).

For spheres $R_i = \sum_{j\le i}t_j$, $V_i = \tfrac{4\pi}3R_i^3$, $f_i = \Phi(qR_i)$ (no orientation average needed).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | number n of shells | – | 3 | [1, 6] |
| 1 | `t1` | thickness t1 of shell 1 (t1: core radius) | nm | 4 | [0, ∞) |
| 2 | `t2` | thickness t2 of shell 2 (t1: core radius) | nm | 1 | [0, ∞) |
| 3 | `t3` | thickness t3 of shell 3 (t1: core radius) | nm | 2 | [0, ∞) |
| 4 | `t4` | thickness t4 of shell 4 (t1: core radius) | nm | 1 | [0, ∞) |
| 5 | `t5` | thickness t5 of shell 5 (t1: core radius) | nm | 1 | [0, ∞) |
| 6 | `t6` | thickness t6 of shell 6 (t1: core radius) | nm | 1 | [0, ∞) |
| 7 | `eta1` | SLD η1 of shell 1 | [η] | 1 | (-∞, ∞) |
| 8 | `eta2` | SLD η2 of shell 2 | [η] | 2 | (-∞, ∞) |
| 9 | `eta3` | SLD η3 of shell 3 | [η] | 0.5 | (-∞, ∞) |
| 10 | `eta4` | SLD η4 of shell 4 | [η] | 1 | (-∞, ∞) |
| 11 | `eta5` | SLD η5 of shell 5 | [η] | 1 | (-∞, ∞) |
| 12 | `eta6` | SLD η6 of shell 6 | [η] | 1 | (-∞, ∞) |
| 13 | `eta_solv` | SLD η_solv of the solvent | [η] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multishell_sphere_plot.svg
:alt: plot of ff_js_multishell_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.527e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1437 |  |
| R_g (Guinier, from I(q) at small q) | 4.954 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.599 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multishell_sphere")
p = f.defaults()[:14]  # [n, t1, t2, t3, t4, t5, t6, eta1, eta2, eta3, eta4, eta5, eta6, eta_solv] = [3, 4, 1, 2, 1, 1, 1, 1, 2, 0.5, 1, 1, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for n = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- n = 1 is `ff_sphere`; identical to Jscatter `multiShellSphere` (which also allows linear SLD ramps by sub-shells).
- Port notes: Up to 6 concentric shells (t_i thickness, eta_i SLD); identical to Jscatter multiShellSphere.

## References

1. Bartlett, P. & Ottewill, R. H. (1992). A neutron scattering study of the structure of a bimodal colloidal crystal. J. Chem. Phys. 96, 3306–3318. [doi:10.1063/1.461926](https://doi.org/10.1063/1.461926)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere`, {ref}`ff_js_multishell_ellipsoid`, {ref}`ff_js_multishell_cylinder`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_multishell_sphere` with n = 1 is {ref}`ff_sphere`.

The same model in other packages:

- Jscatter `ff.multiShellSphere`: same model
