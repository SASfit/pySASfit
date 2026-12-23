```{raw} latex
\clearpage
```

(ff_freely_joined_chain_of_rods)=
# Freely jointed chain of rods

`ff_freely_joined_chain_of_rods` · form factor · plugin `polymer_semi_flexible`

| | |
|---|---|
| **Function** | `sasfit_ff_freely_joined_chain_of_rods` |
| **Type** | form factor |
| **Plugin** | `polymer_semi_flexible` |
| **SASfit menu** | freely joined chain of rods (group `ff_polymer_worm`, header `sasfit_polymer_semi_flexible.h`) |
| **C source** | `src/plugins/polymer_semi_flexible/sasfit_ff_freely_joined_chain_of_rods.c` |
| **Python port** | `pysasfit.studio.ports.worms` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

$N = L/l_b$ thin rigid rods of length $l_b$ joined by free hinges: a discrete model of a stiff chain with kinks at
the joints. Same Gaussian and rod limits as the worm-like chain, but a different crossover.

## Sketch

:::{image} fig/ff_freely_joined_chain_of_rods_sketch.svg
:alt: sketch of Freely jointed chain of rods
:width: 360px
:::

## Mathematics

With $x = ql_b$, the amplitude of a rod about its end $G = \mathrm{Si}(x)/x$, $\gamma = \sin x/x$ (the phase factor
between the two ends of a rod) and $N = L/l_b$,

$$
S(q) = \frac{2}{N}\Big[G - \tfrac12 j_0^2(x/2)\Big]
     + \frac{2}{N}\,G^2\,\frac{N(1 - \gamma) - 1 + \gamma^N}{N(1 - \gamma)^2}:
$$

the form factor of one rod (per segment) plus the correlations of all pairs of segments $i < j$, which carry the
factor $G^2\gamma^{\,j-i-1}$. For non-integer $N$ and $\gamma < 0$, $\gamma^N = |\gamma|^N\cos(\pi N)$. $R_g^2 =
Nl_b^2/6 + \dots$ for large $N$ (Gaussian chain of $N$ steps of length $l_b$); at large $q$, $S \simeq \pi/(qL)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | length l_b of one rod (segment) | nm | 10 | (0, ∞) |
| 1 | `L` | contour length L | nm | 200 | (0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_freely_joined_chain_of_rods_plot.svg
:alt: plot of ff_freely_joined_chain_of_rods
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

:::{figure} fig/ff_freely_joined_chain_of_rods_accuracy.svg
:alt: All models divided by a Monte Carlo simulation of the worm-like chain (this model bold)
:width: 560px

All models divided by a Monte Carlo simulation of the worm-like chain (this model bold): the freely jointed chain is a different model (kinks instead of a continuous bending). Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; statistical scatter below 1 %.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 17.81 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.029 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_freely_joined_chain_of_rods")
p = f.defaults()[:4]  # [lb, L, dummy, I0] = [10, 200, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since 2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the caller's parameters), errors are passed on.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-23: series for small q l_b (cancellation); γ^N NaN for γ < 0 and non-integer N (now |γ|^N cos πN).
- 2026-12-13: local copy of the parameters.

## References

1. Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to analytical theory. Macromol. Theory Simul. 9, 345–353.
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Hermans, J. & Hermans, J. J. (1958). Light Scattering by Zig-zag and Worm-like Chains. The Journal of Physical Chemistry 62, 1543–1546. [doi:10.1021/j150570a018](https://doi.org/10.1021/j150570a018)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_worms_ps3_`, {ref}`ff_kholodenko_worm`, {ref}`ff_koyama_worm`, {ref}`ff_broken_worms_star`, {ref}`ff_gauss`
