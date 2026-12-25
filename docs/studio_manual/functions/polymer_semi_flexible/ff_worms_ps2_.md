```{raw} latex
\clearpage
```

(ff_worms_ps2_)=
# Worm-like chain (Pedersen–Schurtenberger, method 2)

`ff_worms_ps2_` · form factor · plugin `polymer_semi_flexible`

| | |
|---|---|
| **Function** | `sasfit_ff_worms_ps2_` |
| **Type** | form factor |
| **Plugin** | `polymer_semi_flexible` |
| **SASfit menu** | Worms(PS2) (group `ff_polymer_worm`, header `sasfit_polymer_semi_flexible.h`) |
| **C source** | `src/plugins/polymer_semi_flexible/sasfit_ff_worms_ps2_.c` |
| **Python port** | `pysasfit.studio.ports.worms` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Form factor of a semiflexible chain without excluded volume in the interpolation (method 2) of Pedersen &
Schurtenberger (1996): a Gaussian-chain function at small $q$ and the local rod-like form at large $q$, joined by a
fitted crossover. Pötschke et al. (2000) found it the most accurate of the analytical expressions.

## Sketch

:::{image} fig/ff_worms_ps2__sketch.svg
:alt: sketch of Worm-like chain (Pedersen–Schurtenberger, method 2)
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

**Method 2.**

$$
S(q) = S_0(q)\,e^{-(ql_b/q_1)^{p_1}} + S_\mathrm{loc}(q)\Big[1 - e^{-(ql_b/q_1)^{p_1}}\Big], \qquad
S_\mathrm{loc} = \frac{a_1}{Ll_bq^2} + \frac{\pi}{qL},
$$

with the Sharp–Bloomfield function $S_0 = S_\mathrm{SB}$ ($R_g^2 = Ll_b/6$), $a_1 = 1$, $q_1 = 5.53$, $p_1 = 5.33$ for
$L/l_b > 2$, and the Debye function of $R_{g,0}$ with $a_1 = 0.0625$, $q_1 = 11.7\,l_b/L$, $p_1 = 3.95$ for
$L/l_b \le 2$. The Sharp–Bloomfield (Daniels) function is

$$
S_\mathrm{SB}(q) = P_\mathrm D(u) + \frac{l_b}{L}\left[\frac{4}{15} + \frac{7}{15u}
 - \Big(\frac{11}{15} + \frac{7}{15u}\Big)e^{-u}\right], \qquad u = q^2R_g^2 ,
$$

with the Debye function $P_\mathrm D$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | Kuhn length l_b (= 2 × persistence length) | nm | 10 | (0, ∞) |
| 1 | `L` | contour length L | nm | 200 | (0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_worms_ps2__plot.svg
:alt: plot of ff_worms_ps2_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

:::{figure} fig/ff_worms_ps2__holtzer.svg
:alt: Holtzer plot qL·I/I₀ against q l_b for L = 20, 100, 1000 nm (l_b = 10 nm)
:width: 560px

Holtzer plot qL·I/I₀ against q l_b for L = 20, 100, 1000 nm (l_b = 10 nm): Gaussian coil at small q l_b, rod plateau π at large q l_b.
:::

:::{figure} fig/ff_worms_ps2__accuracy.svg
:alt: All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13)
:width: 560px

All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; statistical scatter below 1 %.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 17.56 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.011 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_worms_ps2_")
p = f.defaults()[:4]  # [lb, L, dummy, I0] = [10, 200, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Against the Monte Carlo reference: within 3.2 % (L/l_b = 1), 1.5 % (5), 2.5 % (20) for q l_b ≤ 30.
- The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since 2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the caller's parameters), errors are passed on.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-23: 1 − e^{−x} by expm1 (thin_objects).
- 2026-12-13: local copy of the parameters.

## References

1. Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and without excluded volume effects. Macromolecules 29, 7602–7612. [doi:10.1021/ma9607630](https://doi.org/10.1021/ma9607630)
2. Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to analytical theory. Macromol. Theory Simul. 9, 345–353.
3. Benoit, H. & Doty, P. (1953). Light scattering from non-Gaussian chains. J. Phys. Chem. 57, 958–963.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps3_`, {ref}`ff_kholodenko_worm`, {ref}`ff_koyama_worm`, {ref}`ff_freely_joined_chain_of_rods`, {ref}`ff_broken_worms_star`, {ref}`ff_gauss`, {ref}`sq_p__q___worm_ps2_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___worm_ps2_` is L² × {ref}`ff_worms_ps2_`/I₀ (same $l_b$, L).
