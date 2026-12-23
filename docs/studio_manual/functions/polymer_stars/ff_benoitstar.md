```{raw} latex
\clearpage
```

(ff_benoitstar)=
# Star of Gaussian arms (Benoit)

`ff_benoitstar` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_benoitstar` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | BenoitStar (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_benoitstar.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Form factor of a star polymer with $f$ identical Gaussian arms (Benoit 1953): the reference model of star polymers in
a θ-solvent. The parameter $R_g$ is the radius of gyration of the whole star.

## Sketch

:::{image} fig/ff_benoitstar_sketch.svg
:alt: sketch of Star of Gaussian arms (Benoit)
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

With Gaussian arms ($P_\mathrm{arm}$ the Debye function, $A = (1 - e^{-v})/v$) this gives

$$
I(q) = I_0\,\frac{2}{f v^2}\Big[v - 1 + e^{-v} + \frac{f-1}{2}\big(1 - e^{-v}\big)^2\Big],
\qquad v = \frac{f}{3f-2}\,q^2R_g^2 ,
$$

with $v = q^2R_{g,\mathrm{arm}}^2$ and $R_g^2 = \frac{3f-2}{f}R_{g,\mathrm{arm}}^2$. $I \simeq I_0(1 - q^2R_g^2/3)$ at
small $q$ and $I \simeq 2(3f-2)I_0/(f^2q^2R_g^2)$ at large $q$; $f = 1$ and $f = 2$ are the Debye function of a linear
chain. For $v < 0.05$ the code sums the Taylor series of $v - 1 + e^{-v}$ (cancellation).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 1 | `Rg` | radius of gyration R_g of the star | nm | 10 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `f` | number of arms f | – | 6 | (2/3, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_benoitstar_plot.svg
:alt: plot of ff_benoitstar
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

:::{figure} fig/ff_benoitstar_kratky.svg
:alt: Kratky plot
:width: 560px

Kratky plot: from f ≈ 3 on, the star shows a maximum (more compact than a linear chain of the same R_g).
:::

:::{figure} fig/ff_benoitstar_seb.svg
:alt: Cross-check with pySEBpolymers
:width: 560px

Cross-check with pySEBpolymers: star of f GaussianPolymer arms with R_g,arm² = f R_g²/(3f−2). Agreement to 1e-13.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.013 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_benoitstar")
p = f.defaults()[:5]  # [I0, Rg, dummy, dummy, f] = [1, 10, 0, 0, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- f is a real number; values between 2/3 and 1 have no physical meaning.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: C before 2026-11-18: digits lost for small q

## History

- 2026-11-18: Taylor series for small v (digits were lost by cancellation).
- 2026-12-13: f = 2/3 (division by zero) is rejected.

## References

1. Benoit, H. (1953). On the effect of branching and polydispersity on the angular distribution of the light scattered by Gaussian coils. J. Polym. Sci. 11, 507–510.
2. Huber, K. & Burchard, W. (1989). Scattering behavior of wormlike star macromolecules. Macromolecules 22, 3332. [doi:10.1021/ma00198a024](https://doi.org/10.1021/ma00198a024)
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_polydispersestar`, {ref}`ff_gauss_exvol_star`, {ref}`ff_broken_rods_star`, {ref}`ff_broken_worms_star`, {ref}`ff_dozierstar`, {ref}`ff_gauss`, {ref}`ff_js_star_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_benoitstar` with f = 1 or 2 is {ref}`ff_gauss` with the same $R_g$.
- {ref}`ff_gauss_exvol_star` with ν = 1/2 is {ref}`ff_benoitstar`; the arm radius of gyration of {ref}`ff_gauss_exvol_star` is $R_g\sqrt{f/(3f-2)}$ of the star.
- {ref}`ff_js_star_orz` with g = 0 tends to {ref}`ff_benoitstar` with $R_g^2 = nl^2(3f-2)/(6f)$: 0.25 % (n = 400) for ql < 0.2.

The same model in other packages:

- SasView `star_polymer`: same model
- SasView marketplace `star_polymer_v2`: same (its `rg` is $R_g$, not $R_g^2$)
- pySEBpolymers star of GaussianPolymer arms: same model
