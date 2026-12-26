```{raw} latex
\clearpage
```

(ff_kholodenko_worm)=
# Worm-like chain (Kholodenko)

`ff_kholodenko_worm` · form factor · plugin `polymer_semi_flexible`

| | |
|---|---|
| **Function** | `sasfit_ff_kholodenko_worm` |
| **Type** | form factor |
| **Plugin** | `polymer_semi_flexible` |
| **SASfit menu** | Kholodenko worm (group `ff_polymer_worm`, header `sasfit_polymer_semi_flexible.h`) |
| **C source** | `src/plugins/polymer_semi_flexible/sasfit_ff_kholodenko_worm.c` |
| **Python port** | `pysasfit.studio.ports.worms` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Kholodenko's analytical approximation for the semiflexible chain (Dirac propagator, 1993): exact rod and Gaussian
limits and a smooth crossover; one integral over the contour.

## Sketch

:::{image} fig/ff_kholodenko_worm_sketch.svg
:alt: sketch of Worm-like chain (Kholodenko)
:width: 360px
:::

## Mathematics

**Worm-like chain.** A chain of contour length $L$ whose tangent decorrelates along the contour,
$\langle\mathbf t(s)\cdot\mathbf t(s')\rangle = e^{-|s-s'|/l_p}$, with the Kuhn length $l_b = 2l_p$. Two points a
contour length $s$ apart have $\langle r^2\rangle = l_b s - \tfrac{l_b^2}{2}\big(1 - e^{-2s/l_b}\big)$; the radius of
gyration is (Benoit & Doty 1953)

$$
R_{g,0}^2 = \frac{Ll_b}{6}\left[1 - \frac{3}{2n} + \frac{3}{2n^2} - \frac{3}{4n^3}\big(1 - e^{-2n}\big)\right],
\qquad n = \frac{L}{l_b} .
$$

$I(q) = I_0\,S(q)$ with $S(0) = 1$; the chain is Gaussian for $q \ll 1/l_b$ ($S \simeq 2/(q^2R_g^2)$ for $L \gg l_b$)
and rod-like for $q \gg 1/l_b$ ($S \simeq \pi/(qL)$, the plateau $\pi$ of the Holtzer plot $qL\,S$). With excluded
volume the chain swells, $R_g^2 = \alpha(n)^2R_{g,0}^2$ with
$\alpha^2 = [1 + (n/3.12)^2 + (n/8.67)^3]^{0.170/3}$ (Pedersen & Schurtenberger 2004, eqs. 3–4), and the Gaussian
regime becomes $S \propto q^{-1/0.585}$.

**Kholodenko.** With $X = 3L/l_b$,

$$
S(q) = \frac{2}{X}\int_0^X\Big(1 - \frac{x}{X}\Big) f(x)\,\mathrm dx, \qquad
f(x) = \begin{cases}
\dfrac{\sinh(Ex)}{E\sinh x}, & E = \sqrt{1 - (ql_b/3)^2},\; ql_b < 3,\\[2mm]
\dfrac{x}{\sinh x}, & ql_b = 3,\\[2mm]
\dfrac{\sin(Fx)}{F\sinh x}, & F = \sqrt{(ql_b/3)^2 - 1},\; ql_b > 3 .
\end{cases}
$$

Beyond $q = 10\pi/l_b$ ($L > l_b$) or $10\pi/L$ ($L \le l_b$) the oscillating integral is replaced by its asymptote

$$
S \simeq \frac{\pi}{L\sqrt{q^2 - 9/l_b^2}} - \frac{2}{(qL)^2}
$$

($\int_0^\infty \sin(Fx)/\sinh x\,\mathrm dx = \tfrac\pi2\tanh\tfrac{\pi F}{2}$ plus the end-point term of the rod);
relative error < 2·10⁻⁴ at the switch.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | Kuhn length l_b (= 2 × persistence length) | nm | 10 | (0, ∞) |
| 1 | `L` | contour length L | nm | 200 | (0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_kholodenko_worm_plot.svg
:alt: plot of ff_kholodenko_worm
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

:::{figure} fig/ff_kholodenko_worm_accuracy.svg
:alt: All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13)
:width: 560px

All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; statistical scatter below 1 %.
:::

:::{figure} fig/ff_kholodenko_worm_seb.svg
:alt: Cross-check with pySEBpolymers WormLikeChain (Kholodenko's two-point function integrated independently)
:width: 560px

Cross-check with pySEBpolymers WormLikeChain (Kholodenko's two-point function integrated independently): agreement to 4·10⁻⁴.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 17.81 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.014 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_kholodenko_worm")
p = f.defaults()[:4]  # [lb, L, dummy, I0] = [10, 200, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Against the Monte Carlo reference: within 4.5 % (L/l_b = 1), 3.3 % (5), 4.4 % (20) for q l_b ≤ 30.
- The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since 2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the caller's parameters), errors are passed on.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: beyond the switch q the rod asymptote π/(qL) was used (up to 2 % off for L ≈ l_b); now π/(L√(q² − 9/l_b²)) − 2/(qL)². Local copy of the parameters.

## References

1. Kholodenko, A. L. (1993). Analytical calculation of the scattering function for polymers of arbitrary flexibility using the Dirac propagator. Macromolecules 26, 4179–4183.
2. Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to analytical theory. Macromol. Theory Simul. 9, 345–353.
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Pedersen, J. S. & Schurtenberger, P. (1996). Scattering Functions of Semiflexible Polymers with and without Excluded Volume Effects. Macromolecules 29, 7602–7612. [doi:10.1021/ma9607630](https://doi.org/10.1021/ma9607630)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_worms_ps3_`, {ref}`ff_koyama_worm`, {ref}`ff_freely_joined_chain_of_rods`, {ref}`ff_broken_worms_star`, {ref}`ff_gauss`, {ref}`sq_p__q___kholodenko_worm`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___kholodenko_worm` is L² × {ref}`ff_kholodenko_worm`/I₀ (same $l_b$, L).

The same model in other packages:

- pySEBpolymers worm-like chain: within 10⁻³
- Jscatter `ff.wormlikeChain`: same with N = L and a = l_b/2 (persistence length), 3·10⁻⁴
