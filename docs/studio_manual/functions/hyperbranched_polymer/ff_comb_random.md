```{raw} latex
\clearpage
```

(ff_comb_random)=
# Comb with randomly grafted side chains (Casassa–Berry)

`ff_comb_random` · form factor · plugin `hyperbranched_polymer`

| | |
|---|---|
| **Function** | `sasfit_ff_comb_random` |
| **Type** | form factor |
| **Plugin** | `hyperbranched_polymer` |
| **SASfit menu** | comb (random) (group `ff_polymer_branched`, header `sasfit_hyperbranched_polymer.h`) |
| **C source** | `src/plugins/hyperbranched_polymer/sasfit_ff_comb_random.c` |
| **Python port** | `pysasfit.studio.ports.hyperbranched` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Comb polymer whose $f$ identical Gaussian side chains are grafted at random points of the backbone; the form factor
is the average over all placements (Casassa & Berry 1966, "random combs"). All molecules have the same mass.

## Sketch

:::{image} fig/ff_comb_random_sketch.svg
:alt: sketch of Comb with randomly grafted side chains (Casassa–Berry)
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

Averaging over independent uniform grafting points gives

$$
\frac{I}{I_0} = \frac{2}{x^4}\Big[f a^2 g(a) + g(b)\Big(b^2 + 2 f a b\,h(a) + f(f-1)\,a^2h(a)^2\Big)\Big],
$$

with $g$ and $h$ as for the regular comb. For $\lambda = 1$ it is the Debye function.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | R_g of a linear chain with the same total number of segments | nm | 5 | (0, ∞) |
| 1 | `zeta` | number of side chains f | – | 10 | (1, ∞) |
| 2 | `lambda` | fraction λ of the segments in the backbone | – | 0.5 | [0, 1] |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_comb_random_plot.svg
:alt: plot of ff_comb_random
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lambda`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 3.742 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.114 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_comb_random")
p = f.defaults()[:4]  # [a, zeta, lambda, I0] = [5, 10, 0.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- R_g is the radius of gyration of the linear chain of all segments, not of the comb.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-24: written with positive auxiliary functions (the direct formula cancelled O(x²) terms and returned 2I₀/x² for its NaN, e.g. at λ = 0).

## References

1. Casassa, E. F. & Berry, G. C. (1966). Angular distribution of intensity of Rayleigh scattering from comblike branched molecules. J. Polym. Sci. A-2 4, 881–897. [doi:10.1002/pol.1966.160040601](https://doi.org/10.1002/pol.1966.160040601)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_comb_regular`, {ref}`ff_comb_hetero`
