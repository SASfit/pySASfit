```{raw} latex
\clearpage
```

(sq_s_pp_mc_pickering)=
(sq_s_pp_pickering)=
# Structure factor of particles on a droplet (Pickering emulsion)

`sq_s_pp_pickering` · structure factor · plugin `pickering`

| | |
|---|---|
| **Function** | `sasfit_sq_s_pp_pickering`, `sasfit_sq_s_pp_mc_pickering` |
| **Type** | structure factor |
| **Plugin** | `pickering` |
| **SASfit menu** | S_pp pickering (group `sq_plugins_devel`, header `sasfit_pickering.h`) |
| **C source** | `src/plugins/pickering/sasfit_sq_s_pp_pickering.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Particle–particle structure factor of n particles (radius R_p) adsorbed at the surface of a droplet of radius R_o: random positions on the sphere (analytic) or a Monte-Carlo configuration with or without overlap.

## Sketch

:::{image} fig/sq_s_pp_pickering_sketch.svg
:alt: sketch of Structure factor of particles on a droplet (Pickering emulsion)
:width: 360px
:::

## Mathematics

For independent positions on the sphere of radius $R = R_o + \delta R_p$:

$$
S(q) = 1 + (n-1)\Big(\frac{\sin qR}{qR}\Big)^2 .
$$

`sq_s_pp_mc_pickering` (p[4] = exvol ≠ 0: no overlap of the particles) averages $\frac1n|\sum_je^{i\mathbf q\cdot\mathbf r_j}|^2$
over Monte-Carlo configurations and directions (port: PCG64 with fixed seed, C: GSL with a time seed, so they agree
statistically).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_o` | R_o: droplet radius | nm | 500 | (0, ∞) |
| 1 | `R_p` | R_p: particle radius | nm | 20 | (0, ∞) |
| 2 | `delta` | δ: radial position of the particle centres, R = R_o + δR_p | – | 0.5 | ℝ |
| 3 | `n` | n: number of particles | – | 50 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_s_pp_pickering_plot.svg
:alt: plot of sq_s_pp_pickering
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 50 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_s_pp_pickering")
p = f.defaults()[:4]  # [R_o, R_p, delta, n] = [500, 20, 0.5, 50]
q = np.linspace(0, 0.05, 200)
S = f.intensity(q, p)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere`
