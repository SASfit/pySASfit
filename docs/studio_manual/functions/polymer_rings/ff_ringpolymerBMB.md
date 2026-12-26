```{raw} latex
\clearpage
```

(ff_ringpolymerBMB)=
# Ring polymer with excluded volume (Bensafi–Maschke–Benmouna)

`ff_ringpolymerBMB` · form factor · plugin `polymer_rings`

| | |
|---|---|
| **Function** | `sasfit_ff_ringpolymerBMB` |
| **Type** | form factor |
| **Plugin** | `polymer_rings` |
| **SASfit menu** | RingPolymerBMB (group `ff_polymer_rings`, header `sasfit_polymer_rings.h`) |
| **C source** | `src/plugins/polymer_rings/sasfit_ff_ringpolymerBMB.c` |
| **Python port** | `pysasfit.studio.ports.deformed_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Ring polymer with excluded volume (Flory exponent $\nu$): the Casassa distances $x(1-x)$ are raised to the power
$2\nu$ (Bensafi, Maschke & Benmouna 2000). It is the ring counterpart of the generalized Gaussian coil;
$\nu = 1/2$ gives the Casassa ring.

## Sketch

:::{image} fig/ff_ringpolymerBMB_sketch.svg
:alt: sketch of Ring polymer with excluded volume (Bensafi–Maschke–Benmouna)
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
s(x) = \big[x(1 - x)\big]^{1+\epsilon}, \qquad K = B(2+\epsilon,\,3+\epsilon)
= \frac{\Gamma(2+\epsilon)\,\Gamma(3+\epsilon)}{\Gamma(5+2\epsilon)} .
$$

At large $q$, $I \propto q^{-1/\nu}$. The integrand of $2\int_0^{1/2}$ is concentrated near $x = 0$ for large
$qR_g$; the integration is cut where $\mu s(x) > 45$ (integrand < 3·10⁻²⁰). This is the FloryLoop sub-unit of
pySEBpolymers (same $s(x)$, $R_g^2 = A\,B(2\nu+1, 2\nu+1)/2$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the ring | nm | 10 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `nu` | Flory exponent ν = (1 + ε)/2 (1/2 θ-solvent, 0.588 good solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ringpolymerBMB_plot.svg
:alt: plot of ff_ringpolymerBMB
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

:::{figure} fig/ff_ringpolymerBMB_seb.svg
:alt: Cross-check with pySEBpolymers (FloryLoop) for ν = 0.4, 0.5, 0.588
:width: 560px

Cross-check with pySEBpolymers (FloryLoop) for ν = 0.4, 0.5, 0.588: agreement to 1e-13.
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

f = ports.get("ff_ringpolymerBMB")
p = f.defaults()[:4]  # [Rg, dummy, nu, I0] = [10, 0, 0.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The name BMB refers to Bensafi, Maschke and Benmouna.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: tanh-sinh quadrature

## History

- 2026-11-17: the integration is cut at the end-point layer (adaptive integration over [0, 1] returned 0 or wrong values for qR_g ≳ 300).
- 2026-12-13: the scratch values (p[MAXPAR−4 … MAXPAR−1]) were written into the caller's parameters; now a local copy (reentrant), integration errors are passed on.

## References

1. Bensafi, A., Maschke, U. & Benmouna, M. (2000). Cyclic polymers in good solvents. Polym. Int. 49, 175–183. [doi:10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M](https://doi.org/10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M)
2. Gooßen, S., Brás, A. R., Pyckhout-Hintzen, W., Wischnewski, A., Richter, D., Rubinstein, M., Roovers, J., Lutz, P. J., Jeong, Y., Chang, T. & Vlassopoulos, D. (2015). Influence of the solvent quality on ring polymer dimensions. Macromolecules 48, 1598–1605. [doi:10.1021/ma502518p](https://doi.org/10.1021/ma502518p)
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerCasassa`, {ref}`ff_ringpolymerBZ`, {ref}`ff_mmemberedtwistedring`, {ref}`ff_daisylikering`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`

The same model in other packages:

- pySEBpolymers `FloryLoop`: same model
- Jscatter ff.ringPolymer with ν: same for ν = 1/2 only: Jscatter follows Hammouda (2016), ⟨r²(s)⟩ ∝ s^(2ν) (1 − s^(2ν)), which is not symmetric in s ↔ 1 − s; 20 % apart at ν = 0.6
