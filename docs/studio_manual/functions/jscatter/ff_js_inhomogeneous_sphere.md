```{raw} latex
\clearpage
```

(ff_js_inhomogeneous_sphere)=
# Inhomogeneous sphere (drops inside a core-shell sphere)

`ff_js_inhomogeneous_sphere` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_inhomogeneous_sphere`, `ff_py_js_inhomogeneous_sphere` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Decorated and inhomogeneous ▸ Inhomogeneous sphere (drops inside a core-shell sphere) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Sphere (optionally with a shell) containing small drops of another SLD at random positions, e.g. hydrophobic domains in a microgel or polymer aggregate.

## Sketch

:::{image} fig/ff_js_inhomogeneous_sphere_sketch.svg
:alt: sketch of Inhomogeneous sphere (drops inside a core-shell sphere)
:width: 360px
:::

## Mathematics

$N_k = V_k/D_{drops}^3$ drops (sphere amplitude $a_k = (\eta_{drop}-\eta_k)V_d\Phi(qR_d)$) at independent uniform
positions in region $k$ (core or shell) whose normalised amplitude — the Fourier transform of the uniform position
density — is $F_k$:

$$
I = \Big\langle\Big|A_{host} + \sum_kN_ka_kF_k\Big|^2 + \sum_kN_ka_k^2\big(1 - F_k^2\big)\Big\rangle_{\rm orient}.
$$

The first term is the particle with the mean density of host and drops, the second the incoherent scattering of the
drops about it.

Core: $F = \Phi(qR_c)$; shell: $F = [R_o^3\Phi(qR_o) - R_c^3\Phi(qR_c)]/(R_o^3-R_c^3)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | core radius R_core | nm | 20 | (0, ∞) |
| 1 | `t_shell` | shell thickness t_shell | nm | 0 | [0, ∞) |
| 2 | `R_drop` | drop radius R_drop | nm | 1.5 | [0, ∞) |
| 3 | `D_drops` | mean drop distance D_drops (one drop per D³) | nm | 6 | (0, ∞) |
| 4 | `eta_core` | SLD η_core | [η] | 1 | (-∞, ∞) |
| 5 | `eta_shell` | SLD η_shell | [η] | 0.5 | (-∞, ∞) |
| 6 | `eta_drop` | SLD η_drop | [η] | 0 | (-∞, ∞) |
| 7 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 8 | `where` | drops in 0: core, 1: shell, 2: core and shell | – | 0 | {0, 1, 2} |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_inhomogeneous_sphere_plot.svg
:alt: plot of ff_js_inhomogeneous_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta_drop`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.808e+08 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 3.351e+04 |  |
| R_g (Guinier, from I(q) at small q) | 15.49 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.596 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_inhomogeneous_sphere")
p = f.defaults()[:9]  # [R_core, t_shell, R_drop, D_drops, eta_core, eta_shell, eta_drop, eta_solv, where] = [20, 0, 1.5, 6, 1, 0.5, 0, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `inhomogeneousSphere` places the drops on a random, quasi-random or fcc lattice: agreement to 0.3 % at q < 1/R_drop with the random lattice; ordered lattices add their structure near q ~ 2π/D_drops.
- Port notes: Drops of radius R_drop, on average one per volume D_drops^3, at independent uniform positions in the core (where = 0), the shell (1) or both (2). Jscatter inhomogeneousSphere places them on a (quasi-)random or fcc lattice: agreement up to the inter-drop structure at q ~ 2π/D_drops.

## References

1. Kostyurina, E. et al. (2022). Controlled LCST behavior and structure formation of alternating amphiphilic copolymers in water. Macromolecules 55, 1552–1565. [doi:10.1021/acs.macromol.1c02324](https://doi.org/10.1021/acs.macromol.1c02324)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_inhomogeneous_cylinder`, {ref}`ff_js_multishell_sphere`

The same model in other packages:

- Jscatter `ff.inhomogeneousSphere`: lattice of drops instead of independent positions
