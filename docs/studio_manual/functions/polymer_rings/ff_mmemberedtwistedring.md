```{raw} latex
\clearpage
```

(ff_mmemberedtwistedring)=
# Multiply twisted ring (chain of m loops)

`ff_mmemberedtwistedring` · form factor · plugin `polymer_rings`

| | |
|---|---|
| **Function** | `sasfit_ff_mmemberedtwistedring` |
| **Type** | form factor |
| **Plugin** | `polymer_rings` |
| **SASfit menu** | mMemberedTwistedRing (group `ff_polymer_rings`, header `sasfit_polymer_rings.h`) |
| **C source** | `src/plugins/polymer_rings/sasfit_ff_mmemberedtwistedring.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

A Gaussian ring twisted $m - 1$ times forms a linear sequence of $m$ loops, each joined to the next at two opposite
points (Burchard, Michel & Trappe 1996). $m = 1$ is the Casassa ring; $R_{g,1r}$ is the radius of gyration of one
loop.

## Sketch

:::{image} fig/ff_mmemberedtwistedring_sketch.svg
:alt: sketch of Multiply twisted ring (chain of m loops)
:width: 360px
:::

## Mathematics

With the Casassa form factor $P_{1r}$ of one loop (which is also its amplitude about any of its points) and the
phase factor $e^{-q^2R_{g,1r}^2/2}$ between two opposite points of a loop
($\langle r^2\rangle = Nb^2/4 = 3R_{g,1r}^2$),

$$
I(q) = I_0\left[\frac{P_{1r}}{m} + \frac{2}{m^2}\,P_{1r}^2\sum_{j=1}^{m-1}(m - j)\,
       e^{-q^2R_{g,1r}^2(j-1)/2}\right], \qquad P_{1r} = \frac{\sqrt2}{u}D\!\left(\frac{u}{\sqrt2}\right),
\quad u = qR_{g,1r} .
$$

Two loops $j$ apart are separated by $j - 1$ intermediate loops. For non-integer $m$ the result is interpolated
linearly between $\lfloor m\rfloor$ and $\lfloor m\rfloor + 1$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg,1r` | radius of gyration R_g,1r of one loop | nm | 10 | [0, ∞) |
| 1 | `m` | number m of loops | – | 3 | [1, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_mmemberedtwistedring_plot.svg
:alt: plot of ff_mmemberedtwistedring
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `m`.

:::{figure} fig/ff_mmemberedtwistedring_kratky.svg
:alt: Kratky plot against qR_g,1r for m = 1, 3, 8.
:width: 560px

Kratky plot against qR_g,1r for m = 1, 3, 8.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10.8 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.008 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_mmemberedtwistedring")
p = f.defaults()[:4]  # [Rg,1r, m, dummy, I0] = [10, 3, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- pySEBpolymers cannot build this structure (loops joined at two points form closed cycles; the Svaneborg–Pedersen formalism covers trees of sub-units).
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-27: m < 1 rejected.
- 2026-12-10: the junction factor was exp(−qR_g(j−1)/2) (odd in q, no Guinier law); now exp(−q²R_g²(j−1)/2).
- 2026-12-13: unreachable old code removed.

## References

1. Burchard, W., Michel, E. & Trappe, V. (1996). Conformational properties of multiply twisted ring systems and daisy-like structures. Macromolecules 29, 5934–5939. [doi:10.1021/ma9603286](https://doi.org/10.1021/ma9603286)
2. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerCasassa`, {ref}`ff_ringpolymerBMB`, {ref}`ff_ringpolymerBZ`, {ref}`ff_daisylikering`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`
