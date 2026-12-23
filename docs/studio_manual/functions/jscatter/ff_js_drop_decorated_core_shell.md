```{raw} latex
\clearpage
```

(ff_js_drop_decorated_core_shell)=
# Core-shell sphere decorated with drops

`ff_js_drop_decorated_core_shell` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_drop_decorated_core_shell`, `ff_py_js_drop_decorated_core_shell` (pySASstudio), `_f` (amplitude) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Decorated and inhomogeneous ▸ Core-shell sphere decorated with drops |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Liposome or core-shell particle with adsorbed nanoparticles: up to three shells around a core and N_drop spheres whose centres lie at R_out + H_drop; drops may dip into the shells.

## Sketch

:::{image} fig/ff_js_drop_decorated_core_shell_sketch.svg
:alt: sketch of Core-shell sphere decorated with drops
:width: 360px
:::

## Mathematics

The decorations sit at $N$ independent, uniformly distributed positions (overlaps between decorations neglected).
Averaging over positions and orientations,

$$
I(q) = A_{cs}^2 + 2NA_{cs}\langle a\rangle + N\langle|a|^2\rangle + N(N-1)\langle a\rangle^2 ,
$$

$A_{cs}$ the amplitude of the core-shell sphere (radii $R_1 = R_{core} < R_2 < \dots < R_{out}$). The excess density
$\Delta\rho$ of one decoration (its SLD minus that of the region it occupies) is axially symmetric about the radius
through it:

* $\langle a\rangle = \int 4\pi r^2\frac{\sin qr}{qr}w(r)\Delta\rho(r)\,\mathrm dr$, with $w(r)$ the fraction of the
  sphere of radius $r$ covered by the decoration (its amplitude spherically averaged about the particle centre);
* $\langle|a|^2\rangle = \int_0^1|A(q,\mu)|^2\mathrm d\mu$ from slices perpendicular to the axis: at height $z$ the
  decoration is a set of annuli between the crossings $\sqrt{R_j^2-z^2}$ of the shell boundaries, each with its own
  $\Delta\rho_j$,
  $A = \int\mathrm dz\,e^{iq\mu z}\sum_j\Delta\rho_j\frac{2\pi}{k}\big[\rho J_1(k\rho)\big]_{\rho_j}^{\rho_{j+1}}$,
  $k = q\sqrt{1-\mu^2}$.

For a drop of radius $R_d$ centred at $D = R_{out} + H$: $w(r) = \tfrac12\big[1 - \mathrm{clip}\big(\frac{r^2+D^2-R_d^2}
{2rD}\big)\big]$; $\Delta\rho = \eta_{drop} - \eta(r)$ (cut = 0) or $\eta_{drop}-\eta_{solv}$ outside $R_{out}$ and 0
inside (cut = 1). A drop entirely outside gives $\langle a\rangle = (\eta_{drop}-\eta_{solv})V_d\Phi(qR_d)
\frac{\sin qD}{qD}$, $\langle|a|^2\rangle = [(\eta_{drop}-\eta_{solv})V_d\Phi(qR_d)]^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | core radius R_core | nm | 10 | [0, ∞) |
| 1 | `n_sh` | number n_sh of shells | – | 1 | [0, 3] |
| 2 | `t1` | thickness t1 of shell 1 | nm | 2 | [0, ∞) |
| 3 | `t2` | thickness t2 of shell 2 | nm | 1 | [0, ∞) |
| 4 | `t3` | thickness t3 of shell 3 | nm | 1 | [0, ∞) |
| 5 | `eta_core` | SLD η_core | [η] | 1 | (-∞, ∞) |
| 6 | `eta1` | SLD η1 of shell 1 | [η] | 0.5 | (-∞, ∞) |
| 7 | `eta2` | SLD η2 of shell 2 | [η] | 0.5 | (-∞, ∞) |
| 8 | `eta3` | SLD η3 of shell 3 | [η] | 0.5 | (-∞, ∞) |
| 9 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 10 | `R_drop` | drop radius R_drop | nm | 2 | (0, ∞) |
| 11 | `N_drop` | number N_drop of drops | – | 20 | [0, ∞) |
| 12 | `H_drop` | drop centres at R_out + H_drop | nm | 1 | (-∞, ∞) |
| 13 | `eta_drop` | SLD η_drop of the drops | [η] | 2 | (-∞, ∞) |
| 14 | `cut` | 0: drops replace core/shell where they overlap, 1: only the part outside R_out | – | 0 | {0, 1} |

Conditions between parameters (checked before evaluation):

- error if `R_out + H_drop >= 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_drop_decorated_core_shell_plot.svg
:alt: plot of ff_js_drop_decorated_core_shell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N_drop`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.910e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 9.703 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.202 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_drop_decorated_core_shell")
p = f.defaults()[:15]  # [R_core, n_sh, t1, t2, t3, eta_core, eta1, eta2, eta3, eta_solv, R_drop, N_drop, H_drop, eta_drop, cut] = [10, 1, 2, 1, 1, 1, 0.5, 0.5, 0.5, 0, 2, 20, 1, 2, 0]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `dropDecoratedCoreShell` builds the drops from hcp grid points but gives every point the scattering length η·V_cell of a whole hcp unit cell, which holds two points: its drop excess is twice too large. With the excess doubled the two agree to 0.2 % at low q; at q ≳ 2π/(drop distance) the Fibonacci or quasi-random placement of Jscatter adds inter-drop structure that this model (independent positions) does not have.
- Size polydispersity of the core (Jscatter's dR) is done in pySASfit by a size distribution.
- Port notes: N_drop spheres (radius R_drop, SLD eta_drop) with centres at R_out + H_drop, independent random positions (no inter-drop structure); cut = 0: the drop replaces core/shell where it overlaps them, cut = 1: only the part outside R_out exists. Jscatter dropDecoratedCoreShell places the drops on a Fibonacci lattice or quasi-randomly and builds them from grid points: agreement at low q.

## References

1. Hoffmann, I., Michel, R., Sharp, M., Holderer, O., Appavou, M.-S., Polzer, F., Farago, B. & Gradzielski, M. (2014). Softening of phospholipid membranes by the adhesion of silica nanoparticles – as seen by neutron spin-echo (NSE). Nanoscale 6, 6945–6952. [doi:10.1039/C4NR00774C](https://doi.org/10.1039/C4NR00774C)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_s_pp_pickering`, {ref}`ff_js_raft_decorated_core_shell`, {ref}`ff_js_multishell_sphere`

The same model in other packages:

- Jscatter `ff.dropDecoratedCoreShell`: grid model with doubled drop excess (hcp cell volume)
