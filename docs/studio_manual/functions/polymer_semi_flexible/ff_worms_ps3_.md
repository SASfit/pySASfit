```{raw} latex
\clearpage
```

(ff_worms_ps3_)=
# Worm-like chain (Pedersen–Schurtenberger, method 3), with or without excluded volume

`ff_worms_ps3_` · form factor · plugin `polymer_semi_flexible`

| | |
|---|---|
| **Function** | `sasfit_ff_worms_ps3_` |
| **Type** | form factor |
| **Plugin** | `polymer_semi_flexible` |
| **SASfit menu** | Worms(PS3) (group `ff_polymer_worm`, header `sasfit_polymer_semi_flexible.h`) |
| **C source** | `src/plugins/polymer_semi_flexible/sasfit_ff_worms_ps3_.c` |
| **Python port** | `pysasfit.studio.ports.worms` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Semiflexible chain in method 3 of Pedersen & Schurtenberger (1996): the exact low-$q$ function (Sharp–Bloomfield or
Debye, or the excluded-volume function $S_\mathrm{EXV}$) up to $q_0$, a fitted power-law tail with the rod term
$\pi/(qL)$ above, matched in value and slope at $q_0$. The variant with excluded volume (`exvol` ≥ 1) is the basis of
most worm-like micelle models.

## Sketch

:::{image} fig/ff_worms_ps3__sketch.svg
:alt: sketch of Worm-like chain (Pedersen–Schurtenberger, method 3), with or without excluded volume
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

**Method 3.** For $ql_b < q_0$:

* without excluded volume: $S_\mathrm{SB}$ with $R_g^2 = Ll_b/6$ ($L > 4l_b$) or the Debye function of $R_{g,0}$;
* with excluded volume ($L > 4l_b$): $S = S_\mathrm{EXV}(q) + C(n)\,\frac{l_b}{L}\Big[\frac{4}{15} + \frac{7}{15u} -
  \Big(\frac{11}{15} + \frac{7}{15u}\Big)e^{-u}\Big]$, $C = 3.06\,n^{-0.44}$ for $n > 10$, else 1, with

$$
S_\mathrm{EXV} = (1 - w)\,P_\mathrm D(u) + w\,\big[1.22\,x^{-1/\nu} + 0.4288\,x^{-2/\nu} - 1.651\,x^{-3/\nu}\big],
\quad w = \tfrac12\Big[1 + \tanh\frac{x - 1.523}{0.1477}\Big], \quad x = qR_g ,
$$

$\nu = 0.585$, $R_g^2 = \alpha^2Ll_b/6$ (the tail term is dropped where it would make $S$ increase, correction of
Chen et al. 2006).

For $ql_b > q_0$: $S = a_1(ql_b)^{-p_1} + a_2(ql_b)^{-p_2} + \pi/(qL)$ with $(p_1, p_2) = (4.95, 5.29)$ (no EV,
$L > 4l_b$), $(5.13, 7.47)$ (no EV, short), $(4.12, 4.42)$ (EV, long), $(5.36, 5.62)$ (EV, short) and $a_1, a_2$ from the
continuity of $S$ and $\mathrm dS/\mathrm dq$ at $q_0$ ($q_0 l_b = 3.1$ for $L > 4l_b$).

**Radius of gyration with excluded volume.** For $L > 4l_b$ method 3 uses $R_g^2 = \alpha^2 Ll_b/6$ in
$S_\mathrm{EXV}$ (Pedersen & Schurtenberger 1996; Chen, Butler & Magid 2006, eq. A.2): the finite length enters
through the $l_b/L$ term of the Sharp–Bloomfield correction. The finite-size $R_g^2 = \alpha^2R_{g,0}^2$ of Pedersen &
Schurtenberger (2004, eqs. 3–4) is the one of method 1 (`ff_worms_ps1_`) and of the short-chain branch $L \le 4l_b$.
Until 2026-12-13 SASfit used $\alpha^2R_{g,0}^2$ also here (up to 22 % off around $ql_b \approx 3$ for $L = 5l_b$).
The remaining difference to sasmodels/pySEB (plot below, ≤ 2 %) comes from the exponent of $\alpha^2$:
$\epsilon = 0.170$ (Pedersen & Schurtenberger, used here) vs $0.176$ (Chen et al., sasmodels).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | Kuhn length l_b (= 2 × persistence length) | nm | 10 | (0, ∞) |
| 1 | `L` | contour length L | nm | 200 | (0, ∞) |
| 2 | `exvol` | excluded volume switch: < 1 without, ≥ 1 with excluded volume | – | 0 | [0, ∞) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

The plots and numbers below use the defaults with `L` = 1000.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_worms_ps3__plot.svg
:alt: plot of ff_worms_ps3_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `exvol`.

:::{figure} fig/ff_worms_ps3__accuracy.svg
:alt: Without excluded volume
:width: 560px

Without excluded volume: all worm models divided by a Monte Carlo simulation of the worm-like chain (this model bold). Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; statistical scatter below 1 %.
:::

:::{figure} fig/ff_worms_ps3__seb.svg
:alt: With excluded volume against pySEBpolymers WormLikeChainEV (sasmodels code)
:width: 560px

With excluded volume against pySEBpolymers WormLikeChainEV (sasmodels code): the remaining difference comes from ε = 0.170 vs 0.176 in α², see above.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 40.52 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.003 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_worms_ps3_")
p = f.defaults()[:4]  # [lb, L, exvol, I0] = [10, 200, 0, 1]
p[1] = 1000  # L, as in the plots
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Against the Monte Carlo reference (no excluded volume): within 2.5 % (L/l_b = 1), 1.7 % (5), 2.4 % (20) for q l_b ≤ 30.
- The excluded-volume branch for L ≤ 4 l_b uses the Debye function of α R_g,0 below q₀.
- The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since 2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the caller's parameters), errors are passed on.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-23: dS/dq at q₀ with a relative step (thin_objects); finite-size R_g² series for L ≪ l_b.
- 2026-12-13: local copy of the parameters; with excluded volume and L > 4 l_b R_g² = α²Ll_b/6 (was α²R_g,0², patch 15z7).

## References

1. Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and without excluded volume effects. Macromolecules 29, 7602–7612. [doi:10.1021/ma9607630](https://doi.org/10.1021/ma9607630)
2. Pedersen, J. S. & Schurtenberger, P. (2004). Scattering functions of semidilute solutions of polymers in a good solvent. J. Polym. Sci. B: Polym. Phys. 42, 3081.
3. Chen, W.-R., Butler, P. D. & Magid, L. J. (2006). Incorporating intermicellar interactions in the fitting of SANS data from cationic wormlike micelles. Langmuir 22, 6539–6548.
4. Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to analytical theory. Macromol. Theory Simul. 9, 345–353.
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_kholodenko_worm`, {ref}`ff_koyama_worm`, {ref}`ff_freely_joined_chain_of_rods`, {ref}`ff_broken_worms_star`, {ref}`ff_gauss`, {ref}`sq_p__q___worm_ps3_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___worm_ps3_` is L² × {ref}`ff_worms_ps3_`/I₀ (same $l_b$, L and exvol).

The same model in other packages:

- SasView `flexible_cylinder`: same chain with excluded volume for a thin cylinder; ≤ 1 % apart (exponent ε = 0.170 here, 0.176 in sasmodels)
