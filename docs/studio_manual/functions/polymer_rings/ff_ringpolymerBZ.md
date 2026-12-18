```{raw} latex
\clearpage
```

(ff_ringpolymerBZ)=
# Ring polymer with excluded volume (Bloomfield–Zimm)

`ff_ringpolymerBZ` · form factor · plugin `polymer_rings`

| | |
|---|---|
| **Function** | `sasfit_ff_ringpolymerBZ` |
| **Type** | form factor |
| **Plugin** | `polymer_rings` |
| **SASfit menu** | RingPolymerBZ (group `ff_polymer_rings`, header `sasfit_polymer_rings.h`) |
| **C source** | `src/plugins/polymer_rings/sasfit_ff_ringpolymerBZ.c` |
| **Python port** | `pysasfit.studio.ports.deformed_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Ring polymer with excluded volume in the Bloomfield–Zimm picture: the two arcs between two points of the ring act
like two chains with excluded volume in parallel. $\nu = 1/2$ gives the Casassa ring.

## Sketch

:::{image} fig/ff_ringpolymerBZ_sketch.svg
:alt: sketch of Ring polymer with excluded volume (Bloomfield–Zimm)
:width: 360px
:::

## Mathematics

For a ring of $N$ segments the mean square distance of two points depends only on the contour fraction $x$ between
them, $\langle r^2\rangle = A\,s(x)$ with $s(x) = s(1 - x)$. With the Gaussian approximation for the distance
distribution,

$$
P(q) = 2\int_0^1 (1 - x)\,e^{-q^2A s(x)/6}\,\mathrm dx = 2\int_0^{1/2} e^{-\mu s(x)}\,\mathrm dx, \qquad
\mu = \frac{q^2R_g^2}{6K}, \qquad K = \int_0^1 (1 - x)\,s(x)\,\mathrm dx ,
$$

($R_g^2 = A K$), $P(0) = 1$ and $P \simeq 1 - q^2R_g^2/3$. With $\epsilon = 2\nu - 1$:


$$
s(x) = \frac{\big[x(1 - x)\big]^{1+\epsilon}}{(1 - x)^{1+\epsilon} + x^{1+\epsilon}}
= \left[\frac{1}{x^{1+\epsilon}} + \frac{1}{(1-x)^{1+\epsilon}}\right]^{-1}
$$

(Bloomfield & Zimm 1966; Bensafi et al. 2000), $K$ by numerical integration. For nearby points both models give
$s \simeq x^{1+\epsilon}$, but they differ in how the distance levels off towards $x = 1/2$; at the same $R_g$ the
form factors differ by up to 14 % ($\nu = 0.4$), 9 % ($\nu = 0.588$) and 18 % ($\nu = 0.7$) from
`ff_ringpolymerBMB` (plot below). For $\nu = 1/2$ both are the Casassa ring. The integration is cut where
$\mu s(x) > 90$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the ring | nm | 10 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `nu` | Flory exponent ν = (1 + ε)/2 (1/2 θ-solvent, 0.588 good solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ringpolymerBZ_plot.svg
:alt: plot of ff_ringpolymerBZ
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

:::{figure} fig/ff_ringpolymerBZ_models.svg
:alt: Kratky plot against qR_g for ν = 0.588
:width: 560px

Kratky plot against qR_g for ν = 0.588: Bloomfield–Zimm, Bensafi–Maschke–Benmouna (= pySEB FloryLoop) and the Gaussian (Casassa) ring.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.003 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ringpolymerBZ")
p = f.defaults()[:4]  # [Rg, dummy, nu, I0] = [10, 0, 0.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: tanh-sinh quadrature

## History

- 2026-11-17: the integration is cut at the end-point layer (see `ff_ringpolymerBMB`).
- 2026-12-13: scratch values on a local copy of the parameters (reentrant), errors passed on.

## References

1. Bloomfield, V. & Zimm, B. H. (1966). Viscosity, sedimentation, et cetera, of ring- and straight-chain polymers in dilute solution. J. Chem. Phys. 44, 315–323. [doi:10.1063/1.1726463](https://doi.org/10.1063/1.1726463)
2. Bensafi, A., Maschke, U. & Benmouna, M. (2000). Cyclic polymers in good solvents. Polym. Int. 49, 175–183. [doi:10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M](https://doi.org/10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M)
3. Gooßen, S., Brás, A. R., Pyckhout-Hintzen, W., Wischnewski, A., Richter, D., Rubinstein, M., Roovers, J., Lutz, P. J., Jeong, Y., Chang, T. & Vlassopoulos, D. (2015). Influence of the solvent quality on ring polymer dimensions. Macromolecules 48, 1598–1605. [doi:10.1021/ma502518p](https://doi.org/10.1021/ma502518p)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerCasassa`, {ref}`ff_ringpolymerBMB`, {ref}`ff_mmemberedtwistedring`, {ref}`ff_daisylikering`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`
