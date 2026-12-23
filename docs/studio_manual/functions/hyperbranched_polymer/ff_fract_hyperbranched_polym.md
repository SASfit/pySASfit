```{raw} latex
\clearpage
```

(ff_fract_hyperbranched_polym)=
# Hyperbranched polymer, fractal approach (Burchard 2004)

`ff_fract_hyperbranched_polym` · form factor · plugin `hyperbranched_polymer`

| | |
|---|---|
| **Function** | `sasfit_ff_fract_hyperbranched_polym` |
| **Type** | form factor |
| **Plugin** | `hyperbranched_polymer` |
| **SASfit menu** | fract hyperbranched polym (group `ff_polymer_branched`, header `sasfit_hyperbranched_polymer.h`) |
| **C source** | `src/plugins/hyperbranched_polymer/sasfit_ff_fract_hyperbranched_polym.c` |
| **Python port** | `pysasfit.studio.ports.hyperbranched` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Hyperbranched (AB₂-type) macromolecules, also in a good solvent: Burchard's particle scattering factor of
unperturbed hyperbranched chains generalised to a fractal dimension $d$ of the chain sections (Burchard 2004).
$1/C$ is the number of branching points per molecule.

## Sketch

:::{image} fig/ff_fract_hyperbranched_polym_sketch.svg
:alt: sketch of Hyperbranched polymer, fractal approach (Burchard 2004)
:width: 360px
:::

## Mathematics

For unperturbed hyperbranched chains (Gaussian sections) Burchard derived

$$
P_\mathrm{hb}(u) = \frac{1 + C u^2/3}{\big[1 + (C+1)u^2/6\big]^2}, \qquad u = qR_g,
$$

the ratio of a Debye–Bueche term and the particle scattering factor of polydisperse linear chains. Both are replaced
by the corresponding fractal functions (Fourier transform of $r^{d-3}e^{-r/\xi}$):

$$
\frac{I}{I_0} = \frac{P_\mathrm{DB}(q\xi_b)}{P_\mathrm{lin}(q\xi_l)},\qquad
P_\mathrm{lin}(x) = \frac{\sin\big[(d-1)\arctan x\big]}{(d-1)\,x\,(1+x^2)^{(d-1)/2}},\qquad
P_\mathrm{DB} = P_\mathrm{lin}^2,
$$

$$
\xi_b^2 = \frac{C+1}{d(d+1)}R_g^2, \qquad \xi_l^2 = \frac{2C}{d(d+1)}R_g^2
$$

(Burchard 2004, eqs. 12–13), chosen so that the initial slope is $-R_g^2/3$ for every $d$ and $C$. $d = 2$ gives
$P_\mathrm{hb}$, $C = 1$ polydisperse linear chains, $C = 0$ the Debye–Bueche structure. At large $q$,
$P_\mathrm{lin} \propto q^{-d}$, so $I \propto q^{-d}$ for $C > 0$ (fractal of dimension $d$) and $q^{-2d}$ for
$C = 0$. For
$d \to 1$ the limit $\arctan(x)/x\,[1 - \tfrac{d-1}{2}\ln(1+x^2)]$ is used.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the molecule | nm | 5 | (0, ∞) |
| 1 | `d` | fractal dimension d (2: θ solvent, ≈ 1.7: good solvent) | – | 2 | [1, 3] |
| 2 | `C` | branching parameter C (1/C branching points per molecule) | – | 0.5 | [0, 1] |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fract_hyperbranched_polym_plot.svg
:alt: plot of ff_fract_hyperbranched_polym
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `C`.

:::{figure} fig/ff_fract_hyperbranched_polym_kratky.svg
:alt: Kratky plots for C = 0.05 … 1 in a θ-solvent (d = 2) and a good solvent (d = 1.7).
:width: 560px

Kratky plots for C = 0.05 … 1 in a θ-solvent (d = 2) and a good solvent (d = 1.7).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 5 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.973 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fract_hyperbranched_polym")
p = f.defaults()[:4]  # [Rg, d, C, I0] = [5, 2, 0.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The extension to d ≠ 2 is Burchard's conjecture by analogy (the convolution of fractal correlation functions has no closed form); it reproduces the measured Kratky plots of hyperbranched polyesters.
- No amplitude and no volume function (`_f`, `_v` return 0).

## References

1. Burchard, W. (2004). Angular dependence of scattered light from hyperbranched structures in a good solvent. A fractal approach. Macromolecules 37, 3841–3849. [doi:10.1021/ma049950l](https://doi.org/10.1021/ma049950l)
2. Burchard, W. & Schweins, R. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. I. Unperturbed structures. The Journal of Chemical Physics 143, 114906. [doi:10.1063/1.4928962](https://doi.org/10.1063/1.4928962)
3. Burchard, W., Schweins, R. & Werner, M. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. II. Influence of excluded volume interactions. The Journal of Chemical Physics 143, 114907. [doi:10.1063/1.4928963](https://doi.org/10.1063/1.4928963)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_f_funct_homo_polym`, {ref}`ff_ideal_dendrimer`, {ref}`ff_polydispersestar`
