```{raw} latex
\clearpage
```

(ff_comb_regular)=
# Regular comb of Gaussian chains (Casassa–Berry)

`ff_comb_regular` · form factor · plugin `hyperbranched_polymer`

| | |
|---|---|
| **Function** | `sasfit_ff_comb_regular` |
| **Type** | form factor |
| **Plugin** | `hyperbranched_polymer` |
| **SASfit menu** | comb (regular) (group `ff_polymer_branched`, header `sasfit_hyperbranched_polymer.h`) |
| **C source** | `src/plugins/hyperbranched_polymer/sasfit_ff_comb_regular.c` |
| **Python port** | `pysasfit.studio.ports.hyperbranched` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Comb polymer with $f$ identical Gaussian side chains grafted at equal distances to a Gaussian backbone, which is
divided into $f + 1$ equal sections (Casassa & Berry 1966, the "regular, symmetrical comb"). $\lambda$ is the
fraction of the segments in the backbone.

## Sketch

:::{image} fig/ff_comb_regular_sketch.svg
:alt: sketch of Regular comb of Gaussian chains (Casassa–Berry)
:width: 360px
:::

## Mathematics

**Model.** A backbone of $N_0 = \lambda N$ segments carries $f$ side chains of $n_b = (1-\lambda)N/f$ segments each;
all sections are Gaussian (random flight). With $k = q^2b^2/6$ the double sum over all segment pairs of a comb with
the side chains at the backbone positions $i_1 \dots i_f$ is (Casassa & Berry 1966, eq. 2)

$$
\frac{k^2N^2P}{2} = e^{-kN_0} - 1 + kN_0 + f\,(e^{-kn_b} - 1 + kn_b)
 + (1 - e^{-kn_b})\sum_{p}\big(2 - e^{-ki_p} - e^{-k(N_0-i_p)}\big)
 + (1 - e^{-kn_b})^2\sum_{p<v} e^{-k|i_p - i_v|} .
$$

In the variables of the function, $x^2 = q^2R_g^2 = kN$, with $R_g$ the radius of gyration of a **linear chain of
all $N$ segments**, the backbone and side-chain Debye variables are $b = \lambda x^2$ and $a = (1-\lambda)x^2/f$.

For equal spacing, $i_p = pN_0/(f+1)$, the sums are geometric series (Casassa & Berry, eq. 4). The code evaluates
them with $c = b/(f+1)$ and the positive auxiliary functions $g(z) = (e^{-z} - 1 + z)/z^2$, $h(z) = (1-e^{-z})/z$,
$G_+(c) = (e^{c} - 1 - c)/c^2$, $H_+(c) = (e^{c} - 1)/c$:

$$
\frac{I}{I_0} = \frac{2}{x^4}\Big[f a^2 g(a) + b^2 g(b) + 2 f a\,h(a)\,c\Big(\frac{G_+(c)}{H_+(c)}
 + f\,\frac{g(fc)}{H_+(c)}\Big) + (f-1)\,a^2h(a)^2\Big(\frac{G_+(c)}{H_+(c)^2} + (f-1)\frac{g((f-1)c)}{H_+(c)^2}\Big)\Big],
$$

which has no cancelling terms. $\lambda = 1$ is the Debye function of the linear chain; for $\lambda = 0$ the comb
degenerates into a star of $f$ arms. The radius of gyration of the comb is smaller than $R_g$; the ratio
$g = R_{g,\mathrm{comb}}^2/R_g^2$ is listed under the characteristic values.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_g of a linear chain with the same total number of segments (not the R_g of the comb) | nm | 5 | (0, ∞) |
| 1 | `zeta` | number of side chains f | – | 10 | (1, ∞) |
| 2 | `lambda` | fraction λ of the segments in the backbone | – | 0.5 | [0, 1] |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_comb_regular_plot.svg
:alt: plot of ff_comb_regular
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lambda`.

:::{figure} fig/ff_comb_regular_kratky.svg
:alt: Kratky plots of the three comb models (f = 10, λ = 0.5) and of the linear chain of the same mass
:width: 560px

Kratky plots of the three comb models (f = 10, λ = 0.5) and of the linear chain of the same mass: the comb is more compact; random placement and a distribution of the number of side chains change the curve only a little (Casassa & Berry).
:::

:::{figure} fig/ff_comb_regular_seb.svg
:alt: Cross-check with pySEBpolymers
:width: 560px

Cross-check with pySEBpolymers: the same comb built from GaussianPolymer sub-units (f + 1 backbone sections, f side chains). Agreement to 1e-14.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 3.703 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.1 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_comb_regular")
p = f.defaults()[:4]  # [Rg, zeta, lambda, I0] = [5, 10, 0.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- R_g is not the radius of gyration of the comb but that of the linear chain of all segments, R_g² = N b²/6.
- f is a real number in the formula; physically meaningful are integers ≥ 2.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-24: written with positive auxiliary functions (the direct formula cancelled O(x²) terms, overflowed in exp(x²λ/(f+1)) and returned 2I₀/x² for its NaN, e.g. at λ = 0).

## References

1. Casassa, E. F. & Berry, G. C. (1966). Angular distribution of intensity of Rayleigh scattering from comblike branched molecules. J. Polym. Sci. A-2 4, 881–897. [doi:10.1002/pol.1966.160040601](https://doi.org/10.1002/pol.1966.160040601)
2. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_comb_random`, {ref}`ff_comb_hetero`, {ref}`ff_benoitstar`, {ref}`ff_gauss`
