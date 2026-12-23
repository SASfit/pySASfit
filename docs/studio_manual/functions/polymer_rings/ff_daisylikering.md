```{raw} latex
\clearpage
```

(ff_daisylikering)=
# Daisy-like ring (m loops joined at one point)

`ff_daisylikering` · form factor · plugin `polymer_rings`

| | |
|---|---|
| **Function** | `sasfit_ff_daisylikering` |
| **Type** | form factor |
| **Plugin** | `polymer_rings` |
| **SASfit menu** | DaisyLikeRing (group `ff_polymer_rings`, header `sasfit_polymer_rings.h`) |
| **C source** | `src/plugins/polymer_rings/sasfit_ff_daisylikering.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

$m$ Gaussian rings (petals) joined at one common point (Burchard, Michel & Trappe 1996): a star whose arms are
loops. $m = 1$ is the Casassa ring; $R_{g,1r}$ is the radius of gyration of one loop.

## Sketch

:::{image} fig/ff_daisylikering_sketch.svg
:alt: sketch of Daisy-like ring (m loops joined at one point)
:width: 360px
:::

## Mathematics

For a Gaussian ring the amplitude about any of its points equals its form factor $P_{1r}$, so the combinatorial star
of $m$ loops (see `ff_benoitstar`) gives

$$
I(q) = \frac{I_0}{m}\Big[P_{1r} + (m - 1)\,P_{1r}^2\Big], \qquad
P_{1r} = \frac{\sqrt2}{u}D\!\left(\frac{u}{\sqrt2}\right), \quad u = qR_{g,1r} .
$$

For non-integer $m$ the result is interpolated linearly between $\lfloor m\rfloor$ and $\lfloor m\rfloor + 1$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg,1r` | radius of gyration R_g,1r of one loop | nm | 10 | [0, ∞) |
| 1 | `m` | number m of loops | – | 3 | [1, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_daisylikering_plot.svg
:alt: plot of ff_daisylikering
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `m`.

:::{figure} fig/ff_daisylikering_seb.svg
:alt: Cross-check with pySEBpolymers (m GaussianLoop sub-units linked at one contour point)
:width: 560px

Cross-check with pySEBpolymers (m GaussianLoop sub-units linked at one contour point): agreement to 1e-14.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 9.129 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.01 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_daisylikering")
p = f.defaults()[:4]  # [Rg,1r, m, dummy, I0] = [10, 3, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-27: I₀ was applied twice (I₀³ scaling); m < 1 rejected.

## References

1. Burchard, W., Michel, E. & Trappe, V. (1996). Conformational properties of multiply twisted ring systems and daisy-like structures. Macromolecules 29, 5934–5939. [doi:10.1021/ma9603286](https://doi.org/10.1021/ma9603286)
2. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerCasassa`, {ref}`ff_ringpolymerBMB`, {ref}`ff_ringpolymerBZ`, {ref}`ff_mmemberedtwistedring`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_benoitstar`

The same model in other packages:

- pySEBpolymers star of GaussianLoop: same model
