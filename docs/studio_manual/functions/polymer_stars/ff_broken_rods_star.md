```{raw} latex
\clearpage
```

(ff_broken_rods_star)=
# Star of rigid rods

`ff_broken_rods_star` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_broken_rods_star` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | star polymer with arms of rigid rods (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_broken_rods_star.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Star of $f$ thin rigid rods of length $L$ hinged at a common end (combinatorial star, Huber & Burchard 1989): the
stiff limit of `ff_broken_worms_star`.

## Sketch

:::{image} fig/ff_broken_rods_star_sketch.svg
:alt: sketch of Star of rigid rods
:width: 360px
:::

## Mathematics

**Combinatorial star.** For $f$ identical arms joined at one point and oriented independently of each other
(Huber & Burchard 1989), the double sum over all segment pairs splits into pairs on the same arm and pairs on two
different arms:

$$
P_\mathrm{star}(q) = \frac{1}{f}\Big[P_\mathrm{arm}(q) + (f-1)\,P_\mathrm{ib}(q)\Big], \qquad
P_\mathrm{ib}(q) = A(q)^2 ,
$$

where $P_\mathrm{arm}$ is the form factor of one arm and $A$ its amplitude about the end at the centre. This is the
same rule as in the formalism of Svaneborg & Pedersen (2012) that pySEBpolymers (`pysasfit.seb`) implements, so
these stars can be cross-checked there.

For a thin rod seen from one end,

$$
P_\mathrm{arm} = \frac{2\,\mathrm{Si}(qL)}{qL} - j_0^2\!\left(\frac{qL}{2}\right), \qquad
A = \frac{\mathrm{Si}(qL)}{qL},
$$

with the sine integral $\mathrm{Si}$ and $j_0(x) = \sin x/x$. $R_g^2 = L^2(4f-3)/(12f)$ ($L^2/12$ for one rod; the
centre of mass of the star is not the centre of the star). At large $q$, $I \simeq \pi I_0/(fqL)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 1 | `L` | length L of one rod (arm) | nm | 10 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `f` | number of arms f | – | 6 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_broken_rods_star_plot.svg
:alt: plot of ff_broken_rods_star
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

:::{figure} fig/ff_broken_rods_star_seb.svg
:alt: Cross-check with pySEBpolymers (star of f ThinRod arms)
:width: 560px

Cross-check with pySEBpolymers (star of f ThinRod arms): agreement to 1e-15.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 5.401 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.104 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_broken_rods_star")
p = f.defaults()[:5]  # [I0, L, dummy, dummy, f] = [1, 10, 0, 0, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: cosmetic (`fabs(u<1e-6)` → `u < 1e-6`).

## References

1. Huber, K. & Burchard, W. (1989). Scattering behavior of wormlike star macromolecules. Macromolecules 22, 3332. [doi:10.1021/ma00198a024](https://doi.org/10.1021/ma00198a024)
2. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_broken_worms_star`, {ref}`ff_benoitstar`, {ref}`ff_rod`

The same model in other packages:

- pySEBpolymers star of ThinRod arms: same model
