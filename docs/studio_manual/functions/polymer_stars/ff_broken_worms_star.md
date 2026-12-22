```{raw} latex
\clearpage
```

(ff_broken_worms_star)=
# Star of worm-like arms (Koyama statistics)

`ff_broken_worms_star` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_broken_worms_star` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | star with semi-flexible arms (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_broken_worms_star.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07 (the C code integrates numerically with SASfit's precision setting). |

## Description

Star of $f$ semiflexible arms (contour length $L$, Kuhn length $l_b$) hinged at the centre (Huber & Burchard 1989),
with the arms described by Koyama's approximation for the worm-like chain. It interpolates between the Benoit star
($l_b \ll L$) and the star of rods ($l_b \gg L$).

## Sketch

:::{image} fig/ff_broken_worms_star_sketch.svg
:alt: sketch of Star of worm-like arms (Koyama statistics)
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

Koyama replaces the distance distribution of two points a contour length $s$ apart by a shifted Gaussian that has
the exact second and fourth moments of the worm-like chain. With $x = 2s/l_b$, $X = 2L/l_b$ and $\sigma = ql_b/2$:

$$
\phi(x) = \exp\!\Big(-\frac{\sigma^2}{3}\,x f(x)\Big)\; j_0\big(\sigma\,x g(x)\big),\qquad
P_\mathrm{arm} = \frac{2}{X^2}\int_0^X (X - x)\,\phi(x)\,\mathrm dx, \qquad
A = \frac1X\int_0^X \phi(x)\,\mathrm dx ,
$$

$$
x^2g^2 = \frac{2\langle r^2\rangle}{l_b^2}\sqrt{10\Big(1 - \frac{3K}{5}\Big)},\qquad
xf = \frac{2\langle r^2\rangle}{l_b^2} - \frac{x^2g^2}{2},\qquad K = \frac{\langle r^4\rangle}{\langle r^2\rangle^2},
$$

$$
\langle r^2\rangle = \frac{l_b^2}{2}\big(x - 1 + e^{-x}\big),\qquad
\langle r^4\rangle = \frac{l_b^4}{4}\Big[\frac53x^2 - \frac{52}{9}x - \frac{2}{27}\big(1 - e^{-3x}\big)
 + 8\big(1 - e^{-x}\big) - 2xe^{-x}\Big] .
$$

($a = l_b\,xg/2$ is the shift and $l_b^2 xf/2$ the variance of the Gaussian, so that
$\langle \sin qr/qr\rangle = e^{-q^2\sigma_r^2/6}\,j_0(qa)$.)

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |
| 1 | `L` | contour length L of one arm | nm | 100 | (0, ∞) |
| 2 | `lb` | Kuhn length l_b of the arms (2 × persistence length) | nm | 20 | (0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `f` | number of arms f | – | 6 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_broken_worms_star_plot.svg
:alt: plot of ff_broken_worms_star
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lb`.

:::{figure} fig/ff_broken_worms_star_seb.svg
:alt: The same star built with pySEBpolymers from WormLikeChain arms (Kholodenko's worm)
:width: 560px

The same star built with pySEBpolymers from WormLikeChain arms (Kholodenko's worm): the arm models differ by up to 15–20 % around q l_b ≈ 4.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 26.93 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.019 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_broken_worms_star")
p = f.defaults()[:5]  # [I0, L, lb, dummy, f] = [1, 100, 20, 0, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Accuracy of the arm model: against a Monte Carlo simulation of a discrete worm-like chain (single arm, l_b = 20 nm) Koyama's P_arm is within 1 % for q l_b < 1 and q l_b > 10 but 9 % (L/l_b = 5) to 13 % (L/l_b = 20) too low around q l_b ≈ 4; Kholodenko's worm (pySEBpolymers WormLikeChain) is within 4–5 % there (check of 2026-12-13).
- The integrals are done numerically for every q (slower than the closed-form stars).
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: the integration wrote into the caller's parameters (p[MAXPAR−1], moreparam): now on a local copy (reentrant), integration errors are passed on.

## References

1. Huber, K. & Burchard, W. (1989). Scattering behavior of wormlike star macromolecules. Macromolecules 22, 3332. [doi:10.1021/ma00198a024](https://doi.org/10.1021/ma00198a024)
2. Kholodenko, A. L. (1993). Analytical calculation of the scattering function for polymers of arbitrary flexibility using the Dirac propagator. Macromolecules 26, 4179–4183.
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_broken_rods_star`, {ref}`ff_benoitstar`, {ref}`ff_koyama_worm`, {ref}`ff_kholodenko_worm`
