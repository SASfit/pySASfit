```{raw} latex
\clearpage
```

(ff_js_multishell_cylinder)=
# Multi-shell cylinder with optional spherical caps

`ff_js_multishell_cylinder` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multishell_cylinder`, `ff_py_js_multishell_cylinder` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multi-shell cylinder (optional spherical caps) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Cylinder of length L with up to four radial shells; optionally every shell ends in spherical caps (Kaya & Souza), from lens-shaped to barbell-like ends.

## Sketch

:::{image} fig/ff_js_multishell_cylinder_sketch.svg
:alt: sketch of Multi-shell cylinder with optional spherical caps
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

Body $i$ has radius $r_i = \sum_{j\le i}t_j$ and length $L$:
$V_if_i = \pi r_i^2L\,\Lambda(qr_i\sqrt{1-\mu^2})\,\frac{\sin(q\mu L/2)}{q\mu L/2}$, $\Lambda(x) = 2J_1(x)/x$. The caps
are spheres of radius $R_i = \sqrt{r_i^2+h^2}$ centred at $\pm(L/2 + h)$ (Kaya & Souza 2004):

$$
A_{caps} = 4\pi R_i^3\int_{-h/R_i}^1\cos\!\big[q\mu(R_it + h + L/2)\big](1-t^2)\,
\frac{J_1\!\big(qR_i\sqrt{1-\mu^2}\sqrt{1-t^2}\big)}{qR_i\sqrt{1-\mu^2}\sqrt{1-t^2}}\,\mathrm dt ,
$$

one cap has the volume $\pi(R_i+h)^2(2R_i-h)/3$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | number n of shells | – | 2 | [1, 4] |
| 1 | `L` | length L of the flat part | nm | 30 | [0, ∞) |
| 2 | `t1` | radial thickness t1 of shell 1 (t1: core radius) | nm | 3 | [0, ∞) |
| 3 | `t2` | radial thickness t2 of shell 2 (t1: core radius) | nm | 1 | [0, ∞) |
| 4 | `t3` | radial thickness t3 of shell 3 (t1: core radius) | nm | 1 | [0, ∞) |
| 5 | `t4` | radial thickness t4 of shell 4 (t1: core radius) | nm | 1 | [0, ∞) |
| 6 | `eta1` | SLD η1 of shell 1 | [η] | 1 | (-∞, ∞) |
| 7 | `eta2` | SLD η2 of shell 2 | [η] | 2 | (-∞, ∞) |
| 8 | `eta3` | SLD η3 of shell 3 | [η] | 1 | (-∞, ∞) |
| 9 | `eta4` | SLD η4 of shell 4 | [η] | 1 | (-∞, ∞) |
| 10 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 11 | `caps` | 0: flat ends, 1: spherical caps | – | 0 | {0, 1} |
| 12 | `h` | cap centres lie h beyond the flat ends (h < 0: lens, h > 0: barbell) | nm | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `L > 0 (or caps)`

The plots and numbers below use the defaults with `caps` = 1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multishell_cylinder_plot.svg
:alt: plot of ff_js_multishell_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `h`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.712e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1776 |  |
| R_g (Guinier, from I(q) at small q) | 10.81 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.372 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multishell_cylinder")
p = f.defaults()[:13]  # [n, L, t1, t2, t3, t4, eta1, eta2, eta3, eta4, eta_solv, caps, h] = [2, 30, 3, 1, 1, 1, 1, 2, 1, 1, 0, 0, 0]
p[11] = 1  # caps, as in the plots
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for n = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- n = 1 equals `ff_cylinder` (flat) and `ff_capped_cylinder` with σ = 0 (caps, any h); n = 2 with flat ends equals `ff_cylshell1`.
- Equals Jscatter `multiShellCylinder` for flat ends and h = 0 (Jscatter's orientation weights are interpolated: ~3·10⁻⁵). For h ≠ 0 Jscatter uses the cylinder radius r instead of the cap radius R in the cap integrand, so its caps have the wrong volume (I(0) 29 % low for r = 3, h = 2).
- Port notes: Radial shells of common length L; caps = 1 adds spherical caps (Kaya & Souza 2004) of radius sqrt(r_i^2 + h^2) to every shell. Identical to Jscatter multiShellCylinder for flat ends and for h = 0; for h != 0 Jscatter uses the cylinder radius instead of the cap radius in the cap integrand.

## References

1. Kaya, H. & de Souza, N.-R. (2004). Scattering from capped cylinders. Addendum. J. Appl. Cryst. 37, 508–509. [doi:10.1107/S0021889804005709](https://doi.org/10.1107/S0021889804005709)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_capped_cylinder`, {ref}`ff_cylshell1`, {ref}`ff_js_multishell_disc`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_multishell_cylinder` with n = 1 and flat ends is {ref}`ff_cylinder`.
- {ref}`ff_js_multishell_cylinder` with n = 1 and caps is {ref}`ff_capped_cylinder` with $\sigma_r = \sigma_L = 0$, for every h (agreement $10^{-12}$).
- {ref}`ff_js_multishell_cylinder` with n = 2 and flat ends is {ref}`ff_cylshell1` with ε = 1.

The same model in other packages:

- Jscatter `ff.multiShellCylinder`: same for flat ends and h = 0; wrong cap radius for h ≠ 0
