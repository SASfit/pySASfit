```{raw} latex
\clearpage
```

(sq_oneyukawa_on_fractal_incl_nn)=
# Yukawa fluid of fractal clusters

`sq_oneyukawa_on_fractal_incl_nn` · structure factor · plugin `oneyukawafractalwith_nn`

| | |
|---|---|
| **Function** | `sasfit_sq_oneyukawa_on_fractal_incl_nn` |
| **Type** | structure factor |
| **Plugin** | `oneyukawafractalwith_nn` |
| **SASfit menu** | OneYukawa_on_fractal_incl_nn (group `sq_plugins_fractal_objects`, header `sasfit_oneyukawafractalwith_nn.h`) |
| **C source** | `src/plugins/oneyukawafractalwith_nn/sasfit_sq_oneyukawa_on_fractal_incl_nn.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-05 (the C code integrates numerically with SASfit's precision setting). |

## Description

Phenomenological structure factor of a fluid of fractal clusters: the one-Yukawa MSA structure factor
(`sq_one_yukawa`) describes the interaction between clusters of radius $R_{cluster}$, the mass-fractal structure factor
with nearest-neighbour shell (`sq_mass_fractal_incl__nn_pertubation`) the arrangement of the $N$ particles inside a
cluster.

## Sketch

:::{image} fig/sq_oneyukawa_on_fractal_incl_nn_sketch.svg
:alt: sketch of Yukawa fluid of fractal clusters
:width: 360px
:::

## Mathematics

$$
S(q) = S_{1Y}(q;\ R_{cluster}, K, \lambda, \phi)\ \cdot\ S_{nn}(q;\ R, z_1, \xi, D, N),
$$

see the sheets of the two factors for their definitions. $S(0) = N\,S_{1Y}(0)$. The product is a decoupling
approximation (clusters treated as spheres for their mutual interaction); it is meant as a fit function.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rcluster` | radius of the clusters (hard core of the Yukawa fluid) | nm | 50 | [0, ∞) |
| 1 | `K` | Yukawa strength K in k_BT between clusters (K > 0 attraction, K < 0 repulsion) | k_BT | -1 | (-∞, ∞) |
| 2 | `lambda` | Yukawa range λ in units of 2R_cluster | 2R_cluster | 0.5 | (0, ∞) |
| 3 | `phi` | volume fraction of the clusters | – | 0.1 | [0, 1) |
| 4 | `molarity` | cluster concentration; if > 0 it replaces φ | mol/l | 0 | [0, ∞) |
| 5 | `R` | radius R of the particles in a cluster | nm | 5 | [0, ∞) |
| 6 | `z1` | number z₁ of nearest neighbours | – | 3 | [0, N − 1] |
| 7 | `xi` | cut-off length ξ of the fractal | nm | 100 | (0, ∞) |
| 8 | `D` | mass fractal dimension D | – | 2 | (1, 3] |
| 9 | `N` | number N of particles per cluster | – | 100 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_oneyukawa_on_fractal_incl_nn_plot.svg
:alt: plot of sq_oneyukawa_on_fractal_incl_nn
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `K`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 22.77 | evaluated at q = 0 |
| main peak position q* | 1.074e-04 |  |
| main peak height S(q*) | 22.77 |  |
| slope d ln(S − 1) / d ln q | -0.8726 | for q = 0.02324 … 0.1681 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_oneyukawa_on_fractal_incl_nn")
p = f.defaults()[:10]  # [Rcluster, K, lambda, phi, molarity, R, z1, xi, D, N] = [50, -1, 0.5, 0.1, 0, 5, 3, 100, 2, 100]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- Errors of the two factors (e.g. no MSA solution) are reported by this function since 2026-12-13.
- Port notes: needs sq_one_yukawa (sub-batch sqliquid)

## History

- 2026-12-13 (C): errors of the sub-functions were lost (S = 0 without an error); q = 0 gave NaN (from the fractal factor). Menu group devel plugins → fractal obj.

## References

1. Dimon, P., Sinha, S. K., Weitz, D. A., Safinya, C. R., Smith, G. S., Varady, W. A. & Lindsay, H. M. (1986). Structure of aggregated gold colloids. Phys. Rev. Lett. 57, 595–598. [doi:10.1103/PhysRevLett.57.595](https://doi.org/10.1103/PhysRevLett.57.595)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_one_yukawa`, {ref}`sq_mass_fractal_incl__nn_pertubation`, {ref}`sq_clusteryukawa`
