```{raw} latex
\clearpage
```

(sq_random_flight)=
# Random flight of n points

`sq_random_flight` · structure factor · plugin `random_flight`

| | |
|---|---|
| **Function** | `sasfit_sq_random_flight` |
| **Type** | structure factor |
| **Plugin** | `random_flight` |
| **SASfit menu** | random flight (group `sq_plugins_fractal_objects`, header `sasfit_random_flight.h`) |
| **C source** | `src/plugins/random_flight/sasfit_sq_random_flight.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Interference function of $n$ point scatterers connected by a random flight (freely jointed chain) with fixed step
length $D$ and no excluded volume. Describes e.g. short chains of beads or particles.

## Sketch

:::{image} fig/sq_random_flight_sketch.svg
:alt: sketch of Random flight of n points
:width: 360px
:::

## Mathematics

For a random flight the bond vectors are independent and uniformly oriented, so
$\langle \exp(i\mathbf q\cdot\mathbf r_{jk})\rangle = a^{|j-k|}$ with $a = \sin(qD)/(qD)$:

$$
S_n(q) = \frac1n\sum_{j,k=1}^{n} a^{|j-k|} = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\,a^k
= \frac{1+a}{1-a} - \frac{2a\,(1-a^n)}{n\,(1-a)^2}.
$$

$S_n(0) = n$; for large $q$, $S_n \to 1$. A non-integer $n$ interpolates linearly between $\lfloor n\rfloor$ and
$\lfloor n\rfloor + 1$. Where $1 - a < 0.1$ the closed form cancels and the direct sum is used, for $qD < 10^{-3}$ a
Taylor series. The same closed form and interpolation are used by Larsen, Pedersen & Arleth (2020, Eqs. 23–24)
for aggregates of $N$ particles with step $2R$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `D` | step length D between neighbouring points | nm | 50 | [0, ∞) |
| 1 | `n` | number n of points (non-integer: linear interpolation) | – | 10 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_random_flight_plot.svg
:alt: plot of sq_random_flight
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 10 | evaluated at q = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_random_flight")
p = f.defaults()[:2]  # [D, n] = [50, 10]
q = np.logspace(-3, 0, 200)
S = f.intensity(q, p)
```

## Notes

- The radius of gyration of the chain is R_g² = D²(n² − 1)/(6n) (from the Taylor series of S_n).
- Port notes: direct sum (C closed form cancels for small q D; fixed)

## History

- 2026-11-27 (C): direct sum where the closed form cancels (small qD).
- 2026-12-13 (C): qD in a local copy of the parameters (was written into p[MAXPAR−1] of the caller).

## References

1. Burchard, W. & Kajiwara, K. (1970). The statistics of stiff chain molecules. I. The particle scattering factor. Proc. R. Soc. London Ser. A 316, 185–199. [doi:10.1098/rspa.1970.0073](https://doi.org/10.1098/rspa.1970.0073)
2. Larsen, A. H., Pedersen, J. S. & Arleth, L. (2020). Assessment of structure factors for analysis of small-angle scattering data from desired or undesired aggregates. J. Appl. Cryst. 53. [doi:10.1107/S1600576720006500](https://doi.org/10.1107/S1600576720006500)
3. Giehm, L., Oliveira, C. L. P., Christiansen, G., Pedersen, J. S. & Otzen, D. E. (2010). SDS-Induced Fibrillation of α-Synuclein: An Alternative Fibrillation Pathway. Journal of Molecular Biology 401, 115–133. [doi:10.1016/j.jmb.2010.05.060](https://doi.org/10.1016/j.jmb.2010.05.060)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_pc_random_flight`, {ref}`sq_cluster__linear_chain_`
