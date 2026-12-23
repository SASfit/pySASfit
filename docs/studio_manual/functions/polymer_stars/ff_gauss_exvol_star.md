```{raw} latex
\clearpage
```

(ff_gauss_exvol_star)=
# Star of arms with excluded volume

`ff_gauss_exvol_star` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_gauss_exvol_star` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | star of polymer arms with excl. vol. (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_gauss_exvol_star.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Star of $f$ arms that are generalized Gaussian coils with Flory exponent $\nu$ (Hammouda), i.e. with excluded volume
within each arm. Two arms joined at the centre are treated as one chain of twice the arm length (Li et al. 2014).
For $\nu = 1/2$ it is the Benoit star.

## Sketch

:::{image} fig/ff_gauss_exvol_star_sketch.svg
:alt: sketch of Star of arms with excluded volume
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

The arms are generalized Gaussian coils, $P_\mathrm{arm}(q) = P_\nu(q, R_g)$ (see `ff_generalized_gaussian_coil`).
For the pairs on two different arms the path between them runs through the centre; two arms are treated as one
chain of $2N$ segments, whose radius of gyration is $2^\nu R_g$ (Li et al. 2014; SASfit manual, Huber & Burchard
1989). From $(2N)^2P_{2N} = 2N^2P_N + 2N^2P_\mathrm{ib}$:

$$
P_\mathrm{ib}(q) = 2P_\nu(q, 2^\nu R_g) - P_\nu(q, R_g) ,
\qquad
I(q) = \frac{I_0}{f}\Big[P_\nu(q,R_g) + (f-1)\,P_\mathrm{ib}(q)\Big] .
$$

For $f = 2$ this is exactly the generalized Gaussian coil of twice the length. In this ansatz the distance of two
segments on different arms has $\langle r^2\rangle \propto (i + j)^{2\nu}$; the combinatorial star with independent
arms ($P_\mathrm{ib} = A^2$, as built by pySEBpolymers from FloryPolymer arms) has
$\langle r^2\rangle \propto i^{2\nu} + j^{2\nu}$ instead. Both are the same for $\nu = 1/2$ (Benoit star); for
$\nu = 0.588$ they differ by up to 3 % ($f = 2$) to 10 % ($f = 12$) around $qR_g \approx 2$ (plot below).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 1 | `Rg` | radius of gyration R_g of one arm | nm | 10 | [0, ∞) |
| 2 | `nu` | Flory exponent ν of the arms (1/2 θ-solvent, 0.588 good solvent) | – | 0.588 | (0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `f` | number of arms f | – | 6 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_gauss_exvol_star_plot.svg
:alt: plot of ff_gauss_exvol_star
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

:::{figure} fig/ff_gauss_exvol_star_seb.svg
:alt: The same star built with pySEBpolymers from FloryPolymer arms (P_ib = A², independent arms), ν = 0.588
:width: 560px

The same star built with pySEBpolymers from FloryPolymer arms (P_ib = A², independent arms), ν = 0.588: the two approximations differ by up to 3 % (f = 2) … 10 % (f = 12); for ν = 1/2 they agree to 1e-14.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 17.6 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.708 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gauss_exvol_star")
p = f.defaults()[:5]  # [I0, Rg, nu, dummy, f] = [1, 10, 0.588, 0, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- R_g is the radius of gyration of one arm, not of the star.
- The SASfit manual writes 2^{2ν} R_g for the chain of two arms; the code (correctly) uses 2^ν R_g (R_g ∝ N^ν).
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: C before 2026-11-18: exp(-q²Rg²/3) for q Rg < 0.1 (c_compat); C overwrites p[3]

## History

- 2026-11-18: p[3] was overwritten with 0 (a switch between two versions of P_ib); exp(−q²R_g²/3) for qR_g < 0.1 in the arm form factor.

## References

1. Li, X., Do, C., Liu, Y., Sánchez-Díaz, L., Smith, G. & Chen, W.-R. (2014). A scattering function of star polymers including excluded volume effects. J. Appl. Cryst. 47 (early view article, 5 pp.). [doi:10.1107/S1600576714022249](https://doi.org/10.1107/S1600576714022249)
2. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
3. Huber, K. & Burchard, W. (1989). Scattering behavior of wormlike star macromolecules. Macromolecules 22, 3332. [doi:10.1021/ma00198a024](https://doi.org/10.1021/ma00198a024)
4. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
5. Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_benoitstar`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_dozierstar`, {ref}`ff_broken_worms_star`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_gauss_exvol_star` with ν = 1/2 is {ref}`ff_benoitstar`; the arm radius of gyration of {ref}`ff_gauss_exvol_star` is $R_g\sqrt{f/(3f-2)}$ of the star.

The same model in other packages:

- SasView marketplace `star_excl_vol`: same with $R_g = bn^\nu/\sqrt{(2\nu+1)(2\nu+2)}$
- pySEBpolymers star of FloryPolymer arms: same for ν = 1/2, 3–10 % apart for ν = 0.588
