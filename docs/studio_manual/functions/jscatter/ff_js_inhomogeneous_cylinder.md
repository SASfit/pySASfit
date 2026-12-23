```{raw} latex
\clearpage
```

(ff_js_inhomogeneous_cylinder)=
# Inhomogeneous cylinder (drops inside a cylinder)

`ff_js_inhomogeneous_cylinder` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_inhomogeneous_cylinder`, `ff_py_js_inhomogeneous_cylinder` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Decorated and inhomogeneous ▸ Inhomogeneous cylinder (drops inside a cylinder) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Cylinder (optionally with a radial shell and spherical caps) containing small drops at random positions.

## Sketch

:::{image} fig/ff_js_inhomogeneous_cylinder_sketch.svg
:alt: sketch of Inhomogeneous cylinder (drops inside a cylinder)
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

$F_k(q,\mu)$ is the normalised amplitude of the core (shell) region of the (capped) cylinder, as in
`ff_js_multishell_cylinder`; the orientation average runs over both terms.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | core radius R_core | nm | 8 | (0, ∞) |
| 1 | `t_shell` | radial shell thickness t_shell | nm | 0 | [0, ∞) |
| 2 | `L` | length L of the flat part | nm | 50 | [0, ∞) |
| 3 | `caps` | 0: flat ends, 1: spherical caps | – | 0 | {0, 1} |
| 4 | `h` | cap centres lie h beyond the flat ends | nm | 0 | (-∞, ∞) |
| 5 | `R_drop` | drop radius R_drop | nm | 1 | [0, ∞) |
| 6 | `D_drops` | mean drop distance D_drops | nm | 4 | (0, ∞) |
| 7 | `eta_core` | SLD η_core | [η] | 1 | (-∞, ∞) |
| 8 | `eta_shell` | SLD η_shell | [η] | 0.5 | (-∞, ∞) |
| 9 | `eta_drop` | SLD η_drop | [η] | 0 | (-∞, ∞) |
| 10 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 11 | `where` | drops in 0: core, 1: shell, 2: core and shell | – | 0 | {0, 1, 2} |

Conditions between parameters (checked before evaluation):

- error if `L > 0 (or caps)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_inhomogeneous_cylinder_plot.svg
:alt: plot of ff_js_inhomogeneous_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta_drop`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.827e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1.005e+04 |  |
| R_g (Guinier, from I(q) at small q) | 15.5 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.582 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_inhomogeneous_cylinder")
p = f.defaults()[:12]  # [R_core, t_shell, L, caps, h, R_drop, D_drops, eta_core, eta_shell, eta_drop, eta_solv, where] = [8, 0, 50, 0, 0, 1, 4, 1, 0.5, 0, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `inhomogeneousCylinder` averages nconf grid configurations: agreement to 1.5 % at q < 1/R_drop (random lattice).
- Port notes: Cylinder (core radius R_core, radial shell t_shell, length L, optional caps as ff_js_multishell_cylinder) with drops at independent uniform positions in the core (where = 0), shell (1) or both (2). Jscatter inhomogeneousCylinder averages nconf grid configurations: agreement up to the inter-drop structure.

## References

1. Kostyurina, E. et al. (2022). Controlled LCST behavior and structure formation of alternating amphiphilic copolymers in water. Macromolecules 55, 1552–1565. [doi:10.1021/acs.macromol.1c02324](https://doi.org/10.1021/acs.macromol.1c02324)
2. Kaya, H. & de Souza, N.-R. (2004). Scattering from capped cylinders. Addendum. J. Appl. Cryst. 37, 508–509. [doi:10.1107/S0021889804005709](https://doi.org/10.1107/S0021889804005709)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_inhomogeneous_sphere`, {ref}`ff_js_multishell_cylinder`

The same model in other packages:

- Jscatter `ff.inhomogeneousCylinder`: averaged grid configurations
