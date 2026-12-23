```{raw} latex
\clearpage
```

(ff_js_star_orz)=
# Star of bead chains (freely rotating chain, ORZ statics)

`ff_js_star_orz` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_star_orz`, `ff_py_js_star_orz` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Star of bead chains (FRC, ORZ statics) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Static form factor of a star polymer of f arms with n Gaussian beads each, joined at a central bead, with freely-rotating-chain bond correlations along the arms and the inter-arm correlations of Guenza & Perico.

## Sketch

:::{image} fig/ff_js_star_orz_sketch.svg
:alt: sketch of Star of bead chains (freely rotating chain, ORZ statics)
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

For the star ($N = fn + 1$ beads, bead $k$ of an arm $k$ bonds from the centre, bonds pointing outwards) the bond
correlations of different arms are (Guenza & Perico 1993, $a = 1/(1-f)$)

$$
\langle\mathbf l_{a,k}\cdot\mathbf l_{b,m}\rangle = -\frac{l^2 g^{k+m-1}}{f-1}, \qquad a\neq b ,
$$

so that $f = 2$ is the linear chain of $2n+1$ beads. Beads on arms $a\neq b$ are then
$\langle r^2\rangle = \langle r^2(k)\rangle + \langle r^2(m)\rangle + \frac{2l^2g}{f-1}\,
\frac{(1-g^k)(1-g^m)}{(1-g)^2}$ apart. For $g = 0$ and large $n$ the function becomes Benoit's Gaussian star
(`ff_benoitstar`) with $R_g^2 = nl^2(3f-2)/(6f)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `f` | number f of arms | – | 4 | [1, ∞) |
| 1 | `n` | number n of beads per arm (without the centre) | – | 25 | [1, ∞) |
| 2 | `l` | bond length l | nm | 0.5 | (0, ∞) |
| 3 | `cos_theta` | bond correlation g = ⟨cos θ⟩ | – | 0 | (-1, 1) |
| 4 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_star_orz_plot.svg
:alt: plot of ff_js_star_orz
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

:::{figure} fig/ff_js_star_orz_benoit.svg
:alt: Star with long arms (f = 5, n = 400, g = 0) and Benoit's Gaussian star.
:width: 560px

Star with long arms (f = 5, n = 400, g = 0) and Benoit's Gaussian star.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 1.636 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.142 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_star_orz")
p = f.defaults()[:5]  # [f, n, l, cos_theta, I0] = [4, 25, 0.5, 0, 1]
q = np.logspace(-2, 1.3, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `multiArmStarORZ` omits the 1/6 (its I(q) equals this function at q·√6) and uses positive inter-arm correlations +g^(k+m-2)/(f-1) (f > 2) or +g^(k+m-1) (f = 2): for g > 0 its f = 2 star is not the linear chain (R_g 2.51 instead of 2.67 nm for n = 10, l = 1, g = 0.4). Both agree for g = 0.
- Port notes: f arms of n beads on a central bead; inter-arm bond correlations -g^(k+m-1)/(f-1) (Guenza & Perico 1993). Jscatter multiArmStarORZ(q) equals this function at q*sqrt(6) for cos_theta = 0 only.

## References

1. Guenza, M. & Perico, A. (1993). Static and dynamic structure factors for star polymers in θ conditions. Macromolecules 26, 4196–4202. [doi:10.1021/ma00068a020](https://doi.org/10.1021/ma00068a020)
2. Benoit, H. (1953). On the effect of branching and polydispersity on the angular distribution of the light scattered by Gaussian coils. J. Polym. Sci. 11, 507–510. [doi:10.1002/pol.1953.120110512](https://doi.org/10.1002/pol.1953.120110512)
3. Perico, A., Ganazzoli, F. & Allegra, G. (1987). A hierarchy of models for the dynamics of polymer chains in dilute solution. J. Chem. Phys. 87, 3677–3686. [doi:10.1063/1.452966](https://doi.org/10.1063/1.452966)
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_benoitstar`, {ref}`ff_js_linear_chain_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_star_orz` with g = 0 tends to {ref}`ff_benoitstar` with $R_g^2 = nl^2(3f-2)/(6f)$: 0.25 % (n = 400) for ql < 0.2.
- {ref}`ff_js_star_orz` with f = 2 is {ref}`ff_js_linear_chain_orz` with N = 2n + 1 for every g (agreement $10^{-15}$).

The same model in other packages:

- Jscatter `ff.multiArmStarORZ`: 1/6 omitted (q√6) and positive inter-arm bond correlations: same for g = 0 only
