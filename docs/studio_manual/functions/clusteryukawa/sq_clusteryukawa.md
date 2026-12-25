```{raw} latex
\clearpage
```

(sq_clusteryukawa)=
# Yukawa fluid of small linear clusters

`sq_clusteryukawa` · structure factor · plugin `clusteryukawa`

| | |
|---|---|
| **Function** | `sasfit_sq_clusteryukawa` |
| **Type** | structure factor |
| **Plugin** | `clusteryukawa` |
| **SASfit menu** | ClusterYukawa (group `sq_plugins_yukawa`, header `sasfit_clusteryukawa.h`) |
| **C source** | `src/plugins/clusteryukawa/sasfit_sq_clusteryukawa.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06. |

## Description

A heuristic structure factor for particles that form small clusters: the one-Yukawa MSA structure factor of the
particles (as `sq_one_yukawa`) multiplied by the orientation-averaged structure factor of a one-dimensional
paracrystal of $n$ particles with mean distance $D$ and Gaussian spread $\Delta$ (as `sq_paracrystal_1d_random`).
The first factor describes the interaction between particles, the second the arrangement inside a cluster.

## Sketch

:::{image} fig/sq_clusteryukawa_sketch.svg
:alt: sketch of Yukawa fluid of small linear clusters
:width: 360px
:::

## Mathematics

$$
S(q) = S_{1Y}(q; R, K, \lambda, \phi)\; S_{pc}(q; D, \Delta, n),
$$

where $S_{1Y}$ is the one-Yukawa MSA structure factor (`sq_one_yukawa`, interaction
$U/k_BT = -K e^{-(x-1)/\lambda}/x$, $x = r/2R$) and $S_{pc}$ the structure factor of a randomly oriented linear
chain of $n$ particles with Gaussian distributed distances (`sq_paracrystal_1d_random`),

$$
S_{pc}(q) = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\int_0^1 \cos(kDq\mu)\,e^{-k q^2\mu^2\Delta^2/2}\,d\mu ,
$$

the average over the angle $\mu = \cos\gamma$ between $q$ and the chain axis. For $q \to 0$,
$S_{pc} \to n$, so $S(0) = n\,S_{1Y}(0)$: the forward value grows with the cluster size.

The product is not a solution of a liquid-state theory (the clusters and their interaction are not treated
consistently); it is meant as a phenomenological fit function.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the hard core of a particle; contact distance σ = 2R | nm | 20 | [0, ∞) |
| 1 | `K` | Yukawa strength K in k_BT, U(σ⁺)/k_BT = −K: K > 0 attraction, K < 0 repulsion | k_BT | -1 | (-∞, ∞) |
| 2 | `lambda` | Yukawa range λ in units of σ = 2R; Z = 1/λ | σ | 0.5 | (0, ∞) |
| 3 | `phi` | volume fraction of the particles (used if molarity = 0) | – | 0.1 | (0, 1) |
| 4 | `molarity` | particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴ | mol/l | 0 | [0, ∞) |
| 5 | `D` | mean distance D between neighbouring particles in a cluster | nm | 50 | [0, ∞) |
| 6 | `n` | number n of particles per cluster (non-integer n interpolates between ⌊n⌋ and ⌊n⌋+1) | – | 3 | [1, ∞) |
| 7 | `Delta` | standard deviation Δ of the distance between neighbours | nm | 5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_clusteryukawa_plot.svg
:alt: plot of sq_clusteryukawa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Interaction potential and pair correlation

:::{image} fig/sq_clusteryukawa_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. 

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.5568 | isothermal compressibility |
| main peak position q* | 0.1464 |  |
| main peak height S(q*) | 1.22 |  |
| second virial coefficient B₂ | 3.882e+05 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_clusteryukawa")
p = f.defaults()[:8]  # [R, K, lambda, phi, molarity, D, n, Delta] = [20, -1, 0.5, 0.1, 0, 50, 3, 5]
q = np.linspace(0, 0.5, 200)
S = f.intensity(q, p)
```

## Notes

- Δ = 0 is refused by the paracrystal part ("sigma != 0 required"); n < 1 likewise.
- D is independent of R; physically D ≥ 2R for touching particles.
- The interaction panel shows the Yukawa potential of the particles only; no g(r) is drawn, because the product structure factor does not belong to one pair potential.
- Port notes: needs the port of sq_paracrystal_1d_random (sq_1d, sub-batch sqother)

## History

- 2026-12-13: header texts written (they were the plugin template), menu group "devel plugins" → "Yukawa like". The one-Yukawa part no longer changes its parameters (see sq_one_yukawa).
- 2026-12-13 (C): errors of the two factors (no MSA solution, Δ = 0, n < 1) were lost and the function returned 0 without an error; they are now passed on.

## References

1. Høye, J. S. & Blum, L. (1977). Solution of the Yukawa closure of the Ornstein–Zernike equation. J. Stat. Phys. 16, 399–413.
2. Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, 109–118. [doi:10.1080/00268978100100091](https://doi.org/10.1080/00268978100100091)
3. Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, 044507.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_one_yukawa`, {ref}`sq_paracrystal_1d_random`, {ref}`sq_two_yukawa`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_clusteryukawa` is {ref}`sq_one_yukawa` (R, K, λ, φ, molarity) times the 1D paracrystal `sq_paracrystal_1d_random` (D, σ = Δ, N = n).
- {ref}`sq_clusteryukawa` is `sq_one_yukawa` times {ref}`sq_paracrystal_1d_random` with σ = Δ and N = n.
