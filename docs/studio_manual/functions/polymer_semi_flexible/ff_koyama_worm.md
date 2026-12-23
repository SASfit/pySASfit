```{raw} latex
\clearpage
```

(ff_koyama_worm)=
# Worm-like chain (Koyama)

`ff_koyama_worm` · form factor · plugin `polymer_semi_flexible`

| | |
|---|---|
| **Function** | `sasfit_ff_koyama_worm` |
| **Type** | form factor |
| **Plugin** | `polymer_semi_flexible` |
| **SASfit menu** | Koyama worm (group `ff_polymer_worm`, header `sasfit_polymer_semi_flexible.h`) |
| **C source** | `src/plugins/polymer_semi_flexible/sasfit_ff_koyama_worm.c` |
| **Python port** | `pysasfit.studio.ports.worms` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Koyama's approximation (1973): the distribution of the distance of two points of the worm-like chain is replaced by a
shifted Gaussian with the exact second and fourth moments. Exact for rods and Gaussian chains, but up to 14 % too low
in the crossover region of long chains (see the comparison below).

## Sketch

:::{image} fig/ff_koyama_worm_sketch.svg
:alt: sketch of Worm-like chain (Koyama)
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

**Koyama.** With $x = 2s/l_b$, $X = 2L/l_b$ and $\sigma = ql_b/2$,

$$
S = \frac{2}{X^2}\int_0^X (X - x)\,\phi(x)\,\mathrm dx, \qquad
\phi(x) = \exp\!\Big(-\frac{\sigma^2}{3}\,xf(x)\Big)\; j_0\big(\sigma\,xg(x)\big),
$$

$$
x^2g^2 = \frac{2\langle r^2\rangle}{l_b^2}\sqrt{10\Big(1 - \frac{3K}{5}\Big)},\quad
xf = \frac{2\langle r^2\rangle}{l_b^2} - \frac{x^2g^2}{2},\quad K = \frac{\langle r^4\rangle}{\langle r^2\rangle^2},
$$

with $\langle r^2\rangle = \tfrac{l_b^2}{2}(x - 1 + e^{-x})$ and
$\langle r^4\rangle = \tfrac{l_b^4}{4}\big[\tfrac53x^2 - \tfrac{52}{9}x - \tfrac{2}{27}(1 - e^{-3x}) + 8(1 - e^{-x})
- 2xe^{-x}\big]$ of the worm-like chain.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | Kuhn length l_b (= 2 × persistence length) | nm | 10 | (0, ∞) |
| 1 | `L` | contour length L | nm | 200 | (0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_koyama_worm_plot.svg
:alt: plot of ff_koyama_worm
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

:::{figure} fig/ff_koyama_worm_accuracy.svg
:alt: All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13)
:width: 560px

All worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; statistical scatter below 1 %.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 17.59 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.016 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_koyama_worm")
p = f.defaults()[:4]  # [lb, L, dummy, I0] = [10, 200, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Against the Monte Carlo reference: within 1.9 % (L/l_b = 1) but 9.7 % (5) and 13.6 % (20) too low around q l_b ≈ 4; Pötschke et al. (2000) found the same. Prefer `ff_worms_ps2_` or `ff_worms_ps3_`.
- The star of worm-like arms `ff_broken_worms_star` uses the same arm model.
- The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since 2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the caller's parameters), errors are passed on.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: the integral was evaluated two or three times per call (a check for non-finite values); now once. Local copy of the parameters.

## References

1. Koyama, R. (1973). Light scattering of stiff chain polymers. J. Phys. Soc. Jpn. 34, 1029–1038.
2. Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to analytical theory. Macromol. Theory Simul. 9, 345–353.
3. Koyama, R. (1974). Light Scattering of Stiff Chain Polymers. II. Journal of the Physical Society of Japan 36, 1409–1417. [doi:10.1143/jpsj.36.1409](https://doi.org/10.1143/jpsj.36.1409)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_worms_ps3_`, {ref}`ff_kholodenko_worm`, {ref}`ff_freely_joined_chain_of_rods`, {ref}`ff_broken_worms_star`, {ref}`ff_gauss`
