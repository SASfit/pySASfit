```{raw} latex
\clearpage
```

(sq_extended_cluster_sq)=
# Hard spheres plus clusters (extended cluster structure factor)

`sq_extended_cluster_sq` · structure factor · plugin `extended_cluster_structure_factor`

| | |
|---|---|
| **Function** | `sasfit_sq_extended_cluster_sq` |
| **Type** | structure factor |
| **Plugin** | `extended_cluster_structure_factor` |
| **SASfit menu** | extended cluster Sq (group `sq_plugins_fractal_objects`, header `sasfit_extended_cluster_structure_factor.h`) |
| **C source** | `src/plugins/extended_cluster_structure_factor/sasfit_sq_extended_cluster_sq.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Structure factor of hard spheres (Percus–Yevick) of which a part is collected in clusters with a Debye–Anderson–
Brumberger-like density profile: $S = S_{HS} + (N - S_{HS})\,P_c(q)$, where $P_c$ is the normalised form factor of a
cluster and $N$ the number of particles it contains. Adds a cluster contribution at small q to a liquid-like
structure factor.

## Sketch

:::{image} fig/sq_extended_cluster_sq_sketch.svg
:alt: sketch of Hard spheres plus clusters (extended cluster structure factor)
:width: 360px
:::

## Mathematics

$$
S(q) = S_{HS}(q; R, \phi) + \big[N - S_{HS}(q; R, \phi)\big]\,P_c(q), \qquad
N = \frac{V_c}{\tfrac{4\pi}{3}R^3}, \quad V_c = 8\pi\varepsilon\,\xi^3,
$$

with the Percus–Yevick hard-sphere structure factor $S_{HS}$ (`sq_hard_sphere__py_`) and the normalised form factor
$P_c(q) = I_{DAB}(q; \xi, \varepsilon)/V_c^2$ of `ff_dab_epsilon` (for $\varepsilon = 1$:
$P_c = 1/(1 + q^2\xi^2)^2$). At $q = 0$, $P_c = 1$ and $S(0) = N$; at large $q$, $P_c \to 0$ and $S \to S_{HS}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | hard-sphere radius R of the particles | nm | 50 | (0, ∞) |
| 1 | `phi` | volume fraction φ of the particles | – | 0.1 | [0, 1] |
| 2 | `xi` | correlation length ξ of the clusters (ξ = 0: no clusters) | nm | 100 | [0, ∞) |
| 3 | `epsilon` | anisotropy ε of the DAB clusters | – | 1 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_extended_cluster_sq_plot.svg
:alt: plot of sq_extended_cluster_sq
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `xi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 48 | evaluated at q = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_extended_cluster_sq")
p = f.defaults()[:4]  # [R, phi, xi, epsilon] = [50, 0.1, 100, 1]
q = np.logspace(-4, 0, 200)
S = f.intensity(q, p)
```

## Notes

- The particles in the clusters are not removed from the liquid: S_HS is evaluated at the full φ.
- ξ = 0 returns S_HS (was NaN before 2026-12-13); R = 0 is refused.

## History

- 2026-12-13 (C): errors of the sub-functions are passed on; ξ = 0 gives S_HS (was 0/0); R > 0 required (R = 0 gave N = ∞).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__py_`, {ref}`sq_mass_fractal__exp_cut_off_`
