```{raw} latex
\clearpage
```

(sq_p__q___worm_ps1_)=
(sq_p__q___worm_ps2_)=
(sq_p__q___kholodenko_worm)=
(sq_koyama_worms)=
(sq_freely_joined_chain_of_rods)=
(sq_p__q___worm_ps3_)=
# P'(q) of a worm-like chain (L² S(q))

`sq_p__q___worm_ps3_` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_p__q___worm_ps3_`, `sasfit_sq_p__q___worm_ps1_`, `sasfit_sq_p__q___worm_ps2_`, `sasfit_sq_p__q___kholodenko_worm`, `sasfit_sq_koyama_worms`, `sasfit_sq_freely_joined_chain_of_rods` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): Worm(PS3) (group `sq_plugins_pprimelocalcylindrical`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_p__q___worm_ps3_.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

L² S(q) of a semiflexible (worm-like) chain, for the decoupling P'(q) P_cs(q) of worm-like micelles; method 3 of Pedersen and Schurtenberger, with variants for methods 1 and 2 and the Kholodenko, Koyama and freely-jointed-rod chain models.

## Sketch

:::{image} fig/sq_p__q___worm_ps3__sketch.svg
:alt: sketch of P'(q) of a worm-like chain (L² S(q))
:width: 360px
:::

## Mathematics

$$
P'(q) = L^2\,S(q),\qquad S(0) = 1,
$$

where $S(q)$ is the normalised single-chain scattering function of the chain model:

| function | $S(q)$ | parameters |
|---|---|---|
| `sq_p__q___worm_ps3_` | Pedersen–Schurtenberger method 3 (parametrised Monte-Carlo fit, Daniels/Debye at low $q$, rod-like tail) | l_b, L, exvol |
| `sq_p__q___worm_ps1_` | method 1 | l_b, L, exvol |
| `sq_p__q___worm_ps2_` | method 2 (no excluded volume) | l_b, L |
| `sq_p__q___kholodenko_worm` | Kholodenko's worm | l_b, L |
| `sq_koyama_worms` | Koyama's stiff chain | l_b, L |
| `sq_freely_joined_chain_of_rods` | $N = L/l_b$ rods of length $l_b$, freely jointed | l_b, L |

The chain functions are the same as in the form factors `ff_worms_ps3_`, `ff_worms_ps1_`, `ff_worms_ps2_`,
`ff_kholodenko_worm`, `ff_koyama_worm` and `ff_freely_joined_chain_of_rods`, whose sheets give the formulas; here they
are multiplied by $L^2$ instead of the scattering contrast and volume.

**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | l_b: Kuhn length | nm | 20 | (0, ∞) |
| 1 | `L` | L: contour length | nm | 1000 | (0, ∞) |
| 2 | `exvol` | exvol: excluded volume switch (< 1 without, ≥ 1 with) | – | 1 | [0, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p__q___worm_ps3__plot.svg
:alt: plot of sq_p__q___worm_ps3_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lb`.

:::{figure} fig/sq_p__q___worm_ps3__compare.svg
:alt: The six chain models for l_b = 20 nm, L = 1000 nm (exvol = 1 where it applies).
:width: 560px

The six chain models for l_b = 20 nm, L = 1000 nm (exvol = 1 where it applies).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1.000e+06 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 68.08 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.026 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_p__q___worm_ps3_")
p = f.defaults()[:3]  # [lb, L, exvol] = [20, 1000, 1]
q = np.logspace(-3, 0.301, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and without excluded volume effects. Macromolecules 29, 7602–7612. [doi:10.1021/ma9607630](https://doi.org/10.1021/ma9607630)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worms_ps3_`, {ref}`ff_kholodenko_worm`, {ref}`ff_koyama_worm`, {ref}`ff_freely_joined_chain_of_rods`, {ref}`ff_worm_ps3_sd_ellcylsh`, {ref}`ff_worm_kholodenko_sd_ellcylsh`, {ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_worm_ps3_sd_ellcylsh` is {ref}`sq_p__q___worm_ps3_` without excluded volume (exvol = 0) times the cross section `ff_pcs_ellcylsh`.
- {ref}`ff_worm_kholodenko_sd_ellcylsh` is {ref}`sq_p__q___kholodenko_worm` times the cross section `ff_pcs_ellcylsh`.
- {ref}`sq_p__q___worm_ps1_` is L² × {ref}`ff_worms_ps1_`/I₀ (same $l_b$, L and exvol).
- {ref}`sq_p__q___worm_ps2_` is L² × {ref}`ff_worms_ps2_`/I₀ (same $l_b$, L).
- {ref}`sq_p__q___worm_ps3_` is L² × {ref}`ff_worms_ps3_`/I₀ (same $l_b$, L and exvol).
- {ref}`sq_p__q___kholodenko_worm` is L² × {ref}`ff_kholodenko_worm`/I₀ (same $l_b$, L).
