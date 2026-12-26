```{raw} latex
\clearpage
```

(ff_ringpolymerCasassa)=
# Gaussian ring polymer (Casassa)

`ff_ringpolymerCasassa` · form factor · plugin `polymer_rings`

| | |
|---|---|
| **Function** | `sasfit_ff_ringpolymerCasassa` |
| **Type** | form factor |
| **Plugin** | `polymer_rings` |
| **SASfit menu** | RingPolymerCasassa (group `ff_polymer_rings`, header `sasfit_polymer_rings.h`) |
| **C source** | `src/plugins/polymer_rings/sasfit_ff_ringpolymerCasassa.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Form factor of a flexible ring polymer with Gaussian statistics (θ-solvent), Casassa 1965: the ring analogue of the
Debye function.

## Sketch

:::{image} fig/ff_ringpolymerCasassa_sketch.svg
:alt: sketch of Gaussian ring polymer (Casassa)
:width: 360px
:::

## Mathematics

Two points of a Gaussian ring a contour fraction $x$ apart are connected by two Gaussian paths of $xN$ and
$(1 - x)N$ segments in parallel: $\langle r^2\rangle = Nb^2x(1 - x)$, $R_g^2 = Nb^2/12$. Averaging
$e^{-q^2\langle r^2\rangle/6}$ over $x$ gives

$$
I(q) = I_0\,\frac{\sqrt2}{u}\,D\!\left(\frac{u}{\sqrt2}\right), \qquad u = qR_g, \qquad
D(x) = e^{-x^2}\int_0^x e^{t^2}\,\mathrm dt
$$

(Dawson function). $I \simeq I_0(1 - u^2/3)$ at small $q$ and $I \simeq I_0/u^2$ at large $q$: the Kratky plot
$u^2I/I_0$ has a maximum and tends to 1, half the plateau of a linear Gaussian chain (Burchard & Schmidt 1980); the
$q^{-2}$ tail itself equals that of a linear chain of the same $N$ (whose $R_g^2$ is twice as large).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the ring | nm | 10 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ringpolymerCasassa_plot.svg
:alt: plot of ff_ringpolymerCasassa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Rg`.

:::{figure} fig/ff_ringpolymerCasassa_kratky.svg
:alt: Kratky plot against qR_g
:width: 560px

Kratky plot against qR_g: ring (maximum, plateau 1) and linear Gaussian chain (plateau 2).
:::

:::{figure} fig/ff_ringpolymerCasassa_seb.svg
:alt: Cross-check with pySEBpolymers (GaussianLoop)
:width: 560px

Cross-check with pySEBpolymers (GaussianLoop): agreement to 1e-14.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 7.071 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.003 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ringpolymerCasassa")
p = f.defaults()[:4]  # [Rg, dummy, dummy, I0] = [10, 0, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).

## References

1. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
2. Burchard, W. & Schmidt, M. (1980). Static and dynamic structure factors calculated for flexible ring macromolecules. Polymer 21, 745. [doi:10.1016/0032-3861(80)90289-X](https://doi.org/10.1016/0032-3861(80)90289-X)
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerBMB`, {ref}`ff_ringpolymerBZ`, {ref}`ff_mmemberedtwistedring`, {ref}`ff_daisylikering`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_js_flowerlike_micelle`, {ref}`ff_js_ring_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_flowerlike_micelle` with ν = 1/2, $\eta_{sphere} = \eta_{solv}$ and one loop is {ref}`ff_ringpolymerCasassa` with $R_g^2 = N_{mon}a^2/12$.
- {ref}`ff_js_ring_orz` tends to {ref}`ff_ringpolymerCasassa` with $R_g^2 = Nl^2/12$: below $10^{-5}$ for ql < 0.2 at N = 500.

The same model in other packages:

- pySEBpolymers `GaussianLoop`: same model
- Jscatter `ff.ringPolymer`: same model
