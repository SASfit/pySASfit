```{raw} latex
\clearpage
```

(ff_js_multishell_bicelle)=
# Multi-shell bicelle (disc with superellipse rim)

`ff_js_multishell_bicelle` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multishell_bicelle`, `ff_py_js_multishell_bicelle` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multi-shell bicelle (disc with superellipse rim) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Bicelle or nanodisc: a flat disc of radius R built from layers along its axis (e.g. tails and heads of a bilayer) and a rim of up to four layers whose cross section is a superellipse (round to rectangular).

## Sketch

:::{image} fig/ff_js_multishell_bicelle_sketch.svg
:alt: sketch of Multi-shell bicelle (disc with superellipse rim)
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

The flat part: cylinders of radius $R$ and thickness $D_i = 2\sum_{j\le i}t_j$ with contrasts $\eta_i - \eta_{i+1}$.
The rim of layer $i$ occupies, for $|z| < D_i/2$, the annulus $R < \rho < R + r_i^{\rm cum}\,[1 - (2|z|/D_i)^{2p}]^{1/(2p)}$
($r_i^{\rm cum} = \sum_{j\le i}r_j$), contrast $\eta r_i - \eta r_{i+1}$:

$$
A_{rim,i} = 2\int_0^{D_i/2}\cos(q\mu z)\,\frac{2\pi}{k}\big[\rho_{out}(z)J_1(k\rho_{out}(z)) - RJ_1(kR)\big]\,
\mathrm dz,\qquad k = q\sqrt{1-\mu^2}
$$

(tanh-sinh quadrature in $z$, which resolves the infinite slope of the rim at $z = D_i/2$). The rim volume is
$2\pi(D_i/2)\big[2Rr\,I(\tfrac1{2p}) + r^2I(\tfrac1p)\big]$, $I(m) = \Gamma(1+m)\Gamma(1+\tfrac1{2p})/\Gamma(1+m+\tfrac1{2p})$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | number n of layers | – | 2 | [1, 4] |
| 1 | `R` | radius R of the flat disc (inner radius of the rim) | nm | 10 | [0, ∞) |
| 2 | `t1` | axial thickness t1 of layer 1 on each face (t1: half the core) | nm | 1.5 | [0, ∞) |
| 3 | `t2` | axial thickness t2 of layer 2 on each face (t1: half the core) | nm | 1 | [0, ∞) |
| 4 | `t3` | axial thickness t3 of layer 3 on each face (t1: half the core) | nm | 1 | [0, ∞) |
| 5 | `t4` | axial thickness t4 of layer 4 on each face (t1: half the core) | nm | 1 | [0, ∞) |
| 6 | `r1` | rim thickness r1 of layer 1 at the equator | nm | 1.5 | [0, ∞) |
| 7 | `r2` | rim thickness r2 of layer 2 at the equator | nm | 1 | [0, ∞) |
| 8 | `r3` | rim thickness r3 of layer 3 at the equator | nm | 1 | [0, ∞) |
| 9 | `r4` | rim thickness r4 of layer 4 at the equator | nm | 1 | [0, ∞) |
| 10 | `p_rim` | superellipse exponent p of the rim (1: round, ≫1: rectangular) | – | 1 | (0, ∞) |
| 11 | `eta1` | SLD η1 of disc layer 1 | [η] | 0 | (-∞, ∞) |
| 12 | `eta2` | SLD η2 of disc layer 2 | [η] | 1 | (-∞, ∞) |
| 13 | `eta3` | SLD η3 of disc layer 3 | [η] | 1 | (-∞, ∞) |
| 14 | `eta4` | SLD η4 of disc layer 4 | [η] | 1 | (-∞, ∞) |
| 15 | `etar1` | SLD ηr1 of rim layer 1 | [η] | 0.5 | (-∞, ∞) |
| 16 | `etar2` | SLD ηr2 of rim layer 2 | [η] | 1 | (-∞, ∞) |
| 17 | `etar3` | SLD ηr3 of rim layer 3 | [η] | 1 | (-∞, ∞) |
| 18 | `etar4` | SLD ηr4 of rim layer 4 | [η] | 1 | (-∞, ∞) |
| 19 | `eta_solv` | SLD η_solv | [η] | 0.2 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multishell_bicelle_plot.svg
:alt: plot of ff_js_multishell_bicelle
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `p_rim`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.504e+05 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 2253 |  |
| R_g (Guinier, from I(q) at small q) | 9.884 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.701 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multishell_bicelle")
p = f.defaults()[:20]  # [n, R, t1, t2, t3, t4, r1, r2, r3, r4, p_rim, eta1, eta2, eta3, eta4, etar1, etar2, etar3, etar4, eta_solv] = [2, 10, 1.5, 1, 1, 1, 1.5, 1, 1, 1, 1, 0, 1, 1, 1, 0.5, 1, 1, 1, 0.2]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for n = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Equals Jscatter `multiShellBicelle` with dR = 0 (Jscatter's default smears R by 1 %). Jscatter integrates the rim with 17 fixed Gauss points over the thickest layer: deviations of 0.3 % (p = 1) to 2 % (p = 2.5) for two rim layers and 1.6 % at q = 2 nm⁻¹ for one; this port is converged (checked against the analytic rim volume).
- Port notes: Disc of radius R with layers t_i (core thickness 2 t1) and a rim whose layer i has thickness r_i at the equator and the shape (x/r)^(2p) + (z/(D/2))^(2p) = 1 (p = 1 round, p >> 1 rectangular). Equals Jscatter multiShellBicelle with dR = 0 (Jscatter's default smears R by 1 %).

## References

1. Dos Santos Morais, R., Delalande, O., Pérez, J., Mouret, L., Bondon, A., Martel, A., Appavou, M.-S., Le Rumeur, E., Hubert, J.-F. & Combet, S. (2017). Contrast-matched isotropic bicelles: a versatile tool to specifically probe the solution structure of peripheral membrane proteins using SANS. Langmuir 33, 6572–6580. [doi:10.1021/acs.langmuir.7b01369](https://doi.org/10.1021/acs.langmuir.7b01369)
2. Kaya, H. & de Souza, N.-R. (2004). Scattering from capped cylinders. Addendum. J. Appl. Cryst. 37, 508–509. [doi:10.1107/S0021889804005709](https://doi.org/10.1107/S0021889804005709)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_multishell_disc`, {ref}`ff_cylinder`

The same model in other packages:

- Jscatter `ff.multiShellBicelle`: same with dR = 0 up to its 17-point rim quadrature (0.3–2 %)
