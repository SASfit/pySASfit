```{raw} latex
\clearpage
```

(ff_js_raft_decorated_core_shell)=
# Core-shell sphere with rafts in the shell

`ff_js_raft_decorated_core_shell` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_raft_decorated_core_shell`, `ff_py_js_raft_decorated_core_shell` (pySASstudio), `_f` (amplitude) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Decorated and inhomogeneous ▸ Core-shell sphere with rafts in the shell |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Vesicle with lipid rafts: patches of the shell (columns of radius R_raft along a radius through all shell layers) whose layers have their own SLD.

## Sketch

:::{image} fig/ff_js_raft_decorated_core_shell_sketch.svg
:alt: sketch of Core-shell sphere with rafts in the shell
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

A raft is the part of the shell ($R_{core} < r < R_{out}$, one side) within the distance $R_r$ from its axis:
$w(r) = \tfrac12\big[1 - \sqrt{1-(R_r/r)^2}\big]$ ($\tfrac12$ for $r < R_r$), $\Delta\rho = \eta r_j - \eta_j$ in shell
layer $j$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | core radius R_core | nm | 10 | [0, ∞) |
| 1 | `n_sh` | number n_sh of shells | – | 2 | [1, 3] |
| 2 | `t1` | thickness t1 of shell 1 | nm | 1 | [0, ∞) |
| 3 | `t2` | thickness t2 of shell 2 | nm | 1 | [0, ∞) |
| 4 | `t3` | thickness t3 of shell 3 | nm | 1 | [0, ∞) |
| 5 | `eta_core` | SLD η_core | [η] | 0 | (-∞, ∞) |
| 6 | `eta1` | SLD η1 of shell 1 | [η] | 1 | (-∞, ∞) |
| 7 | `eta2` | SLD η2 of shell 2 | [η] | 0.4 | (-∞, ∞) |
| 8 | `eta3` | SLD η3 of shell 3 | [η] | 0.5 | (-∞, ∞) |
| 9 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 10 | `R_raft` | raft radius R_raft | nm | 4 | (0, ∞) |
| 11 | `N_raft` | number N_raft of rafts | – | 10 | [0, ∞) |
| 12 | `etar1` | SLD of the raft in shell 1 | [η] | 1.5 | (-∞, ∞) |
| 13 | `etar2` | SLD of the raft in shell 2 | [η] | 0.8 | (-∞, ∞) |
| 14 | `etar3` | SLD of the raft in shell 3 | [η] | 0.5 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `rafts need n_sh >= 1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_raft_decorated_core_shell_plot.svg
:alt: plot of ff_js_raft_decorated_core_shell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N_raft`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.353e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 10.86 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.987 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_raft_decorated_core_shell")
p = f.defaults()[:15]  # [R_core, n_sh, t1, t2, t3, eta_core, eta1, eta2, eta3, eta_solv, R_raft, N_raft, etar1, etar2, etar3] = [10, 2, 1, 1, 1, 0, 1, 0.4, 0.5, 0, 4, 10, 1.5, 0.8, 0.5]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `raftDecoratedCoreShell` has the same doubled excess as dropDecoratedCoreShell (hcp cell volume for each of its two points); with the raft excess doubled the two agree to 0.3 % at low q.
- Port notes: N_raft patches of the shell (columns of radius R_raft along a radius, through all shell layers) with their own SLD etar_i per layer, at independent random positions. Jscatter raftDecoratedCoreShell builds the rafts from grid points on a Fibonacci lattice: agreement at low q.

## References

1. Chakraborty, S. et al. (2020). How cholesterol stiffens unsaturated lipid membranes. Proc. Natl. Acad. Sci. USA 117, 21896–21905. [doi:10.1073/pnas.2004807117](https://doi.org/10.1073/pnas.2004807117)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_drop_decorated_core_shell`, {ref}`ff_js_multishell_sphere`

The same model in other packages:

- Jscatter `ff.raftDecoratedCoreShell`: grid model with doubled raft excess (hcp cell volume)
