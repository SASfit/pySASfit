```{raw} latex
\clearpage
```

(ff_js_multishell_ellipsoid)=
# Multi-shell ellipsoid of revolution

`ff_js_multishell_ellipsoid` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multishell_ellipsoid`, `ff_py_js_multishell_ellipsoid` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multi-shell ellipsoid of revolution |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Ellipsoid of revolution with up to four shells whose thickness differs along the pole (tp) and the equator (te).

## Sketch

:::{image} fig/ff_js_multishell_ellipsoid_sketch.svg
:alt: sketch of Multi-shell ellipsoid of revolution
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

With $R_{p,i} = \sum_{j\le i}tp_j$, $R_{e,i} = \sum_{j\le i}te_j$: $V_i = \tfrac{4\pi}3R_{e,i}^2R_{p,i}$ and
$f_i = \Phi\big(q\sqrt{R_{e,i}^2(1-\mu^2) + R_{p,i}^2\mu^2}\big)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | number n of shells | – | 2 | [1, 4] |
| 1 | `tp1` | polar thickness tp1 of shell 1 | nm | 8 | [0, ∞) |
| 2 | `tp2` | polar thickness tp2 of shell 2 | nm | 1 | [0, ∞) |
| 3 | `tp3` | polar thickness tp3 of shell 3 | nm | 1 | [0, ∞) |
| 4 | `tp4` | polar thickness tp4 of shell 4 | nm | 1 | [0, ∞) |
| 5 | `te1` | equatorial thickness te1 of shell 1 | nm | 3 | [0, ∞) |
| 6 | `te2` | equatorial thickness te2 of shell 2 | nm | 1 | [0, ∞) |
| 7 | `te3` | equatorial thickness te3 of shell 3 | nm | 1 | [0, ∞) |
| 8 | `te4` | equatorial thickness te4 of shell 4 | nm | 1 | [0, ∞) |
| 9 | `eta1` | SLD η1 of shell 1 | [η] | 1 | (-∞, ∞) |
| 10 | `eta2` | SLD η2 of shell 2 | [η] | 2 | (-∞, ∞) |
| 11 | `eta3` | SLD η3 of shell 3 | [η] | 1 | (-∞, ∞) |
| 12 | `eta4` | SLD η4 of shell 4 | [η] | 1 | (-∞, ∞) |
| 13 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multishell_ellipsoid_plot.svg
:alt: plot of ff_js_multishell_ellipsoid
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tp1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.186e+05 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 603.2 |  |
| R_g (Guinier, from I(q) at small q) | 4.967 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.366 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multishell_ellipsoid")
p = f.defaults()[:14]  # [n, tp1, tp2, tp3, tp4, te1, te2, te3, te4, eta1, eta2, eta3, eta4, eta_solv] = [2, 8, 1, 1, 1, 3, 1, 1, 1, 1, 2, 1, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for n = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- n = 2 equals `ff_ellipsoidal_shell_0`; identical to Jscatter `multiShellEllipsoid`.
- Port notes: Up to 4 shells with polar thickness tp_i and equatorial thickness te_i; identical to Jscatter multiShellEllipsoid (which integrates adaptively).

## References

1. Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron Scattering. New York: Plenum Press. [doi:10.1007/978-1-4757-6624-0](https://doi.org/10.1007/978-1-4757-6624-0)
2. Kotlarchyk, M. & Chen, S.-H. (1983). Analysis of small angle neutron scattering spectra from polydisperse interacting colloids. J. Chem. Phys. 79, 2461–2469. [doi:10.1063/1.446055](https://doi.org/10.1063/1.446055)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellipsoidal_shell_0`, {ref}`ff_js_multishell_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_multishell_ellipsoid` with n = 2, tp1 = $R_p$, te1 = $R_e$, tp2 = te2 = t is {ref}`ff_ellipsoidal_shell_0` (agreement $10^{-14}$).

The same model in other packages:

- Jscatter `ff.multiShellEllipsoid`: same model
