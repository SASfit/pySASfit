```{raw} latex
\clearpage
```

(ff_js_linear_chain_orz)=
# Linear bead chain (freely rotating chain, ORZ statics)

`ff_js_linear_chain_orz` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_linear_chain_orz`, `ff_py_js_linear_chain_orz` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Linear bead chain (FRC, ORZ statics) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Static form factor of a linear chain of N Gaussian beads with freely-rotating-chain bond correlations, as used in the optimized Rouse–Zimm model of chain dynamics; exact sum over the beads (from short oligomers to the Debye limit of long chains).

## Sketch

:::{image} fig/ff_js_linear_chain_orz_sketch.svg
:alt: sketch of Linear bead chain (freely rotating chain, ORZ statics)
:width: 360px
:::

## Mathematics

The bead positions of a Gaussian bead-spring chain are Gaussian distributed; the static structure factor needs only
the mean square distances $\langle r_{ij}^2\rangle$ between beads $i$ and $j$:

$$
I(q) = \frac{I_0}{N^2}\sum_{i,j=1}^{N} \exp\!\left(-\frac{q^2\langle r_{ij}^2\rangle}{6}\right).
$$

The *optimized Rouse–Zimm* (ORZ) model (Zwanzig 1974; Perico, Ganazzoli & Allegra 1987) uses for the chain statistics
the freely rotating chain (FRC): bonds of length $l$ with $\langle \mathbf l_i\cdot\mathbf l_j\rangle = l^2 g^{|i-j|}$,
$g = \langle\cos\theta\rangle$. Summing the bond correlations,

$$
\frac{\langle r^2(n)\rangle}{l^2} = n\,\frac{1+g}{1-g} - \frac{2g\,(1-g^n)}{(1-g)^2}
$$

for two beads $n$ bonds apart ($g = 0$: freely jointed, $\langle r^2\rangle = nl^2$; large $n$: Kuhn length
$l(1+g)/(1-g)$). The double sum is evaluated exactly as $\sum_n w_n e^{-q^2\langle r^2(n)\rangle/6}$ with the
multiplicities $w_0 = N$, $w_n = 2(N-n)$.

$R_g^2 = N^{-2}\sum_{n=1}^{N-1}(N-n)\langle r^2(n)\rangle$; for $N\to\infty$ and $g = 0$ the function becomes the
Debye function of `ff_gauss` with $R_g^2 = Nl^2/6$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | number N of beads | – | 100 | [1, ∞) |
| 1 | `l` | bond length l | nm | 0.5 | (0, ∞) |
| 2 | `cos_theta` | bond correlation g = ⟨cos θ⟩ of consecutive bonds (0: freely jointed) | – | 0 | (-1, 1) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_linear_chain_orz_plot.svg
:alt: plot of ff_js_linear_chain_orz
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `cos_theta`.

:::{figure} fig/ff_js_linear_chain_orz_debye.svg
:alt: Long chain (N = 2000, g = 0) and the Debye function with R_g² = N l²/6
:width: 560px

Long chain (N = 2000, g = 0) and the Debye function with R_g² = N l²/6: equal for q l ≪ 1.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 2.041 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.098 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_linear_chain_orz")
p = f.defaults()[:4]  # [N, l, cos_theta, I0] = [100, 0.5, 0, 1]
q = np.logspace(-2, 1.3, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `linearChainORZ` omits the factor 1/6 in the Gaussian: its I(q) equals this function at q·√6 (its attribute Rg is correct). It also sets bond correlations below 10⁻³ to zero (relative deviation ~3·10⁻⁴ for g = 0.5).
- The bead model has no internal bead structure; multiply by a bead form factor if q l ≳ 1 matters.
- Port notes: Gaussian bead chain with freely rotating chain correlations; I(0) = I0. Jscatter linearChainORZ(q) equals this function at q*sqrt(6) (Jscatter omits the 1/6 in the Gaussian).

## References

1. Zwanzig, R. (1974). Theoretical basis for the Rouse-Zimm model in polymer solution dynamics. J. Chem. Phys. 60, 2717–2720. [doi:10.1063/1.1681433](https://doi.org/10.1063/1.1681433)
2. Perico, A., Ganazzoli, F. & Allegra, G. (1987). A hierarchy of models for the dynamics of polymer chains in dilute solution. J. Chem. Phys. 87, 3677–3686. [doi:10.1063/1.452966](https://doi.org/10.1063/1.452966)
3. Rubinstein, M. & Colby, R. H. (2003). Polymer Physics. Oxford University Press.
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss`, {ref}`ff_js_star_orz`, {ref}`ff_js_ring_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_linear_chain_orz` with g = 0 tends to {ref}`ff_gauss` with $R_g^2 = Nl^2/6$: below $10^{-5}$ for ql < 0.2 at N = 500.
- {ref}`ff_js_star_orz` with f = 2 is {ref}`ff_js_linear_chain_orz` with N = 2n + 1 for every g (agreement $10^{-15}$).

The same model in other packages:

- Jscatter `ff.linearChainORZ`: Jscatter omits the 1/6 in the Gaussian: its I(q) is this one at q√6
