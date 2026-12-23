```{raw} latex
\clearpage
```

(sq_cluster__tetrahedron_)=
(sq_cluster__linear_chain_)=
# Cluster structure factors (linear chain, tetrahedron)

`sq_cluster__linear_chain_` · structure factor · plugin `simple_clusters`

| | |
|---|---|
| **Function** | `sasfit_sq_cluster__linear_chain_`, `sasfit_sq_cluster__tetrahedron_` |
| **Type** | structure factor |
| **Plugin** | `simple_clusters` |
| **SASfit menu** | Cluster (linear chain) (group `sq_plugins_devel`, header `sasfit_simple_clusters.h`) |
| **C source** | `src/plugins/simple_clusters/sasfit_sq_cluster__linear_chain_.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Structure factor of a small rigid cluster of n identical particles: equidistant linear chain, or tetrahedral arrangement (up to 5 particles), averaged over orientation.

## Sketch

:::{image} fig/sq_cluster__linear_chain__sketch.svg
:alt: sketch of Cluster structure factors (linear chain, tetrahedron)
:width: 360px
:::

## Mathematics

For $n$ particles at the distances $r_{ij}$ the orientation-averaged (Debye) structure factor is

$$
S(q) = \frac1n\sum_{i,j=1}^{n} \frac{\sin(q r_{ij})}{q r_{ij}},\qquad S(0) = n.
$$

**Linear chain** (`sq_cluster__linear_chain_`): $r_{ij} = 2(L/2)\,|i - j|$.

**Tetrahedron** (`sq_cluster__tetrahedron_`): the first $n$ of five particles; all pairs at $2(L/2)$ except
$r_{45} = \sqrt{2}\cdot 2(L/2)$ (as in the C code), i.e. 1–4 particles form a regular tetrahedron (or a part of it)
and the fifth particle is attached to a face.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `L_2` | L/2: half of the nearest-neighbour distance | nm | 10 | [0, ∞) |
| 1 | `n` | n: number of particles (integer part) | – | 5 | [1, ∞) (chain), [1, 5] (tetrahedron) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_cluster__linear_chain__plot.svg
:alt: plot of sq_cluster__linear_chain_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 5 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_cluster__linear_chain_")
p = f.defaults()[:2]  # [L_2, n] = [10, 5]
q = np.linspace(0, 0.6, 200)
S = f.intensity(q, p)
```

## Notes

- S(0) = n (not 1): the function multiplies the form factor of one particle by the cluster factor.

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_paracrystal_1d_random`
