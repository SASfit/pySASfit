```{raw} latex
\clearpage
```

(ff_ideal_dendrimer)=
# Ideal tri-functional dendrimer

`ff_ideal_dendrimer` · form factor · plugin `hyperbranched_polymer`

| | |
|---|---|
| **Function** | `sasfit_ff_ideal_dendrimer` |
| **Type** | form factor |
| **Plugin** | `hyperbranched_polymer` |
| **SASfit menu** | ideal dendrimer (group `ff_polymer_branched`, header `sasfit_hyperbranched_polymer.h`) |
| **C source** | `src/plugins/hyperbranched_polymer/sasfit_ff_ideal_dendrimer.c` |
| **Python port** | `pysasfit.studio.ports.hyperbranched` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Dendrimer of Gaussian segments of equal length (Burchard, Kajiwara & Nerger 1982; Hammouda 1992): three branches
start at the core and every segment ends in a tri-functional branching point from which two further segments grow,
up to $g$ shells. Exact for ideal (θ-solvent) statistics; the segments are not swollen and do not avoid each other.

## Sketch

:::{image} fig/ff_ideal_dendrimer_sketch.svg
:alt: sketch of Ideal tri-functional dendrimer
:width: 360px
:::

## Mathematics

**Structure.** With $g$ shells the molecule has $n = 3(2^g - 1)$ segments: $g = 1$ is a star of three arms,
$g = 2 \dots 10$ have $9, 21, 45, 93, 189, 381, 765, 1533, 3069$ segments ($g = 0$: linear chain). The parameter
$a$ is the radius of gyration of the linear chain of all $n$ segments, so one segment has
$R_{g,s}^2 = a^2/n$ and Debye variable $v = q^2a^2/n$.

**Form factor.** Summing over all pairs of segments, a pair separated by $d$ segments contributes
$h(v)^2e^{-dv}$ (each segment seen from its end, Gaussian path between them), a segment with itself the Debye
function:

$$
\frac{I}{I_0} = \frac{1}{n^2}\Big[2n\,g(v) + h(v)^2\sum_{d\ge 0} N_d\,e^{-dv}\Big],\qquad
g(v) = \frac{e^{-v} - 1 + v}{v^2},\quad h(v) = \frac{1 - e^{-v}}{v},
$$

where $N_d$ is the number of ordered pairs of different segments with $d$ segments between them. For the regular
tree it follows from counting pairs through their lowest common branch point ($l_i, l_j$ = shells of the two
segments, $m$ = shell of the branch point):

$$
N_d = \sum_{l_i,l_j}\Big[6\cdot 2^{l_j-1}\,\delta_{d,\,l_j-l_i-1}^{(l_j>l_i)}
 + 6\cdot 2^{l_i+l_j-2}\,\delta_{d,\,l_i+l_j-2}
 + \sum_{m=1}^{\min(l_i,l_j)-1} 3\cdot 2^{l_i+l_j-m-2}\,\delta_{d,\,l_i+l_j-2m-2}\Big],
$$

which reproduces the path counts $w_{d+2} = N_d/2$ of Jura & Bishop (2023, Table I) for all their generations.
All terms are positive. $R_g^2/a^2$ (the $g$-ratio of the dendrimer) is 1, 0.7778, 0.6049, 0.4415, 0.3051,
0.2009, 0.1271, 0.0777, 0.0462, 0.0269, 0.0153 for $g = 0 \dots 10$ (Jura & Bishop, Table II): the dendrimer
becomes ever more compact, and at large $g$ the Kratky plot shows the maximum of a soft sphere.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | R_g of the linear chain of all n segments (a² = n R²_g,segment) | nm | 1 | (0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `g` | number of branching shells g (non-integer values interpolate) | – | 3 | [0, 10] |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ideal_dendrimer_plot.svg
:alt: plot of ff_ideal_dendrimer
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `g`.

:::{figure} fig/ff_ideal_dendrimer_kratky.svg
:alt: Kratky plots against q R_g of the dendrimer (its own radius of gyration) for g = 0 … 8
:width: 560px

Kratky plots against q R_g of the dendrimer (its own radius of gyration) for g = 0 … 8: from the plateau of the linear chain to the maximum of a soft sphere.
:::

:::{figure} fig/ff_ideal_dendrimer_seb.svg
:alt: Cross-check with pySEBpolymers (builders.dendrimer with GaussianPolymer segments)
:width: 560px

Cross-check with pySEBpolymers (builders.dendrimer with GaussianPolymer segments): agreement to 1e-14.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 0.6645 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.7 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ideal_dendrimer")
p = f.defaults()[:4]  # [a, dummy, g, I0] = [1, 0, 3, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Numbering: g counts the shells of segments (Burchard). Jura & Bishop count generations from the 9-segment dendrimer on, their generation G is g − 1 here.
- For non-integer g the function interpolates linearly between the neighbouring integer dendrimers (useful only as a continuous fit parameter).
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-24: closed forms rewritten with positive terms (the sums of exponentials with coefficients up to 786432 lost digits at small q); fractional g interpolated instead of rounded.
- 2026-12-18: the tabulated closed forms of 2026-11-24 skipped the dendrimer with 45 segments, so g = 4 … 9 were the dendrimers with 5 … 10 shells. Replaced by the general pair-count formula (checked against Jura & Bishop and pySEBpolymers); g now runs to 10.

## References

1. Burchard, W., Kajiwara, K. & Nerger, D. (1982). Static and dynamic scattering behavior of regularly branched chains: a model of soft-sphere microgels. J. Polym. Sci. Polym. Phys. Ed. 20, 157–171. [doi:10.1002/pol.1982.180200201](https://doi.org/10.1002/pol.1982.180200201)
2. Hammouda, B. (1992). Structure factor for starburst dendrimers. J. Polym. Sci. B Polym. Phys. 30, 1387–1390. [doi:10.1002/polb.1992.090301209](https://doi.org/10.1002/polb.1992.090301209)
3. Jura, M. & Bishop, M. (2023). The scattering functions of ideal tri-functional comb and dendrimer polymers. J. Chem. Phys. 159, 034906. [doi:10.1063/5.0160446](https://doi.org/10.1063/5.0160446)
4. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_benoitstar`, {ref}`ff_fract_hyperbranched_polym`, {ref}`ff_f_funct_homo_polym`, {ref}`ff_gauss`
