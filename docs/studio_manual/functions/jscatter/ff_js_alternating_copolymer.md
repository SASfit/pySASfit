```{raw} latex
\clearpage
```

(ff_js_alternating_copolymer)=
# Alternating (AB)ₙ block copolymer (Hammouda)

`ff_js_alternating_copolymer` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_alternating_copolymer`, `ff_py_js_alternating_copolymer` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Alternating (AB)n copolymer (Hammouda) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Absolute scattering of a single alternating block copolymer chain A-B-A-B… of N blocks with n_a and n_b monomers, contrasts b_a and b_b per monomer and Flory exponents ν_a, ν_b (Hammouda 1993).

## Sketch

:::{image} fig/ff_js_alternating_copolymer_sketch.svg
:alt: sketch of Alternating (AB)ₙ block copolymer (Hammouda)
:width: 360px
:::

## Mathematics

With $a_X = q^2l_X^2/6$ and, for a block of $n$ monomers with Flory exponent $\nu$ (Hammouda 1993, eqs. 2.13–2.15),

$$
E_X = e^{-a_X(n_X-1)^{2\nu_X}},\quad F_X = \frac1{n_X}\sum_{i=1}^{n_X}e^{-a_X(i-1)^{2\nu_X}},\quad
P_X = \frac1{n_X^2}\sum_{i,j}e^{-a_X|i-j|^{2\nu_X}} ,
$$

the chain of $N_A = \lceil N/2\rceil$ A blocks and $N_B = \lfloor N/2\rfloor$ B blocks scatters (eqs. 3.9–3.13)

$$
\begin{aligned}
I(q) ={}& N_A b_a^2n_a^2P_A + N_B b_b^2n_b^2P_B
+ 2b_a^2n_a^2F_A^2\sum_{k=1}^{N_A-1}(N_A-k)E_A^{k-1}E_B^{k}
+ 2b_b^2n_b^2F_B^2\sum_{k=1}^{N_B-1}(N_B-k)E_A^{k}E_B^{k-1}\\
&+ 2b_ab_bn_an_bF_AF_B\sum_{k\ge1}\big[(N_A-k)_+ + (N_B-k+1)_+\big](E_AE_B)^{k-1},
\end{aligned}
$$

$I(0) = (N_An_ab_a + N_Bn_bb_b)^2$. The model connects blocks without an extra junction bond (relative error
$O(1/n)$ for short blocks).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | number N of blocks (A first) | – | 10 | [1, ∞) |
| 1 | `n_a` | monomers n_a per A block | – | 20 | [1, ∞) |
| 2 | `n_b` | monomers n_b per B block | – | 20 | [1, ∞) |
| 3 | `b_a` | excess scattering length b_a of an A monomer | [b] | 1 | (-∞, ∞) |
| 4 | `b_b` | excess scattering length b_b of a B monomer | [b] | 0.5 | (-∞, ∞) |
| 5 | `l_a` | segment length l_a | nm | 0.3 | [0, ∞) |
| 6 | `l_b` | segment length l_b | nm | 0.3 | [0, ∞) |
| 7 | `nu_a` | Flory exponent ν_a | – | 0.5 | (0, 1] |
| 8 | `nu_b` | Flory exponent ν_b | – | 0.5 | (0, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_alternating_copolymer_plot.svg
:alt: plot of ff_js_alternating_copolymer
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `b_b`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.25e+04 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 1.687 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.568 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_alternating_copolymer")
p = f.defaults()[:9]  # [N, n_a, n_b, b_a, b_b, l_a, l_b, nu_a, nu_b] = [10, 20, 20, 1, 0.5, 0.3, 0.3, 0.5, 0.5]
q = np.logspace(-2, 1.3, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Identical to Jscatter `alternatingCoPolymer` (relative deviation < 10⁻¹⁴).
- With b_b = -b_a·n_a/n_b (zero average contrast) the forward scattering vanishes and a correlation peak at the block period appears.
- Port notes: Absolute scale: I(0) = (N_a n_a b_a + N_b n_b b_b)^2 per chain. Identical to Jscatter alternatingCoPolymer.

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. In: Polymer Characteristics, Adv. Polym. Sci. 106, 87–133. Springer. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
2. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_linear_chain_orz`, {ref}`ff_generalized_gaussian_coil`

The same model in other packages:

- Jscatter `ff.alternatingCoPolymer`: same model
