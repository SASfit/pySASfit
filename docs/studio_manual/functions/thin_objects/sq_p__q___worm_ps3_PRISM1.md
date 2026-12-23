```{raw} latex
\clearpage
```

(sq_p__q___worm_ps3_RPA)=
(sq_p__q___worm_ps3_PRISM2)=
(sq_p__q___worm_ps3_PRISM3)=
(sq_p__q___worm_ps3_PRISM1)=
# Worm-like chains with PRISM / RPA interactions

`sq_p__q___worm_ps3_PRISM1` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_p__q___worm_ps3_PRISM1`, `sasfit_sq_p__q___worm_ps3_RPA`, `sasfit_sq_p__q___worm_ps3_PRISM2`, `sasfit_sq_p__q___worm_ps3_PRISM3` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): Worm(PS3,PRISM1) (group `sq_plugins_pprimelocalcylindrical`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_p__q___worm_ps3_PRISM1.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

L² S(q) of worm-like chains (Pedersen–Schurtenberger method 3) with intermolecular interactions in the RPA or PRISM form, optionally averaged over an exponential length distribution.

## Sketch

:::{image} fig/sq_p__q___worm_ps3_PRISM1_sketch.svg
:alt: sketch of Worm-like chains with PRISM / RPA interactions
:width: 360px
:::

## Mathematics

$$
I(q) = \frac{S_{wc}(q)}{1 + \beta\,c(q)\,S_{wc}(q)/S_0},\qquad S_0 = 2L^2,
$$

with $S_{wc} = L^2 S_{ps3}(q)$ of the single chain (`sq_p__q___worm_ps3_`) or, for CLD > 0, its average over the
exponential distribution $e^{-x/L}/L$ of contour lengths $x$ (rod scattering for $x < l_b/3$). The functions differ in
the normalised direct correlation function $c(q)$, $c(0) = 1$:

| function | $c(q)$ |
|---|---|
| `sq_p__q___worm_ps3_RPA` | 1 (random phase approximation) |
| `sq_p__q___worm_ps3_PRISM1` | $\dfrac{\sin qR_c}{qR_c}\,e^{-q^2\sigma^2}$, $\sigma = e^{R_c/2 - 2}$ |
| `sq_p__q___worm_ps3_PRISM2` | rod of length $L_c$: $\dfrac{2\,\mathrm{Si}(qL_c)}{qL_c} - \Big(\dfrac{\sin(qL_c/2)}{qL_c/2}\Big)^2$ |
| `sq_p__q___worm_ps3_PRISM3` | sphere of radius $R_c$: $3\,j_1(2qR_c)/(2qR_c)$ |

Positive $\beta$ (repulsion) lowers the low-$q$ intensity and produces the correlation peak of semidilute worm-like
micelles; $\beta = 0$ is the single chain.

**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `lb` | l_b: Kuhn length | nm | 20 | (0, ∞) |
| 1 | `L` | L: contour length (mean for CLD > 0) | nm | 1000 | (0, ∞) |
| 2 | `exvol` | exvol: excluded volume switch (< 1 without, ≥ 1 with) | – | 1 | [0, 1] |
| 3 | `beta` | β: interaction strength (proportional to the concentration) | – | 1 | (-∞, ∞) |
| 4 | `Rc` | R_c (PRISM1, PRISM3) / L_c (PRISM2): size in the direct correlation function | nm | 50 | [0, ∞) |
| 5 | `CLD` | CLD: > 0: exponential contour length distribution with mean L; 0: monodisperse | – | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p__q___worm_ps3_PRISM1_plot.svg
:alt: plot of sq_p__q___worm_ps3_PRISM1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `beta`.

:::{figure} fig/sq_p__q___worm_ps3_PRISM1_compare.svg
:alt: The four interaction forms for β = 5 (defaults otherwise; R_c = L_c = 50 nm).
:width: 560px

The four interaction forms for β = 5 (defaults otherwise; R_c = L_c = 50 nm).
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

f = ports.get("sq_p__q___worm_ps3_PRISM1")
p = f.defaults()[:6]  # [lb, L, exvol, beta, Rc, CLD] = [20, 1000, 1, 1, 50, 0]
q = np.logspace(-3, 0.301, 200)
I = f.intensity(q, p)
```

## Notes

- PRISM1: the width σ = exp(R_c/2 − 2) is taken from the C code. It grows exponentially with R_c (σ ≈ 10¹⁰ nm for the default R_c = 50 nm), so that c(q) ≈ 0 for all q > 0 and the interaction has no visible effect (the β curves of the plot coincide). This form is not in Pedersen & Schurtenberger (2004), which uses a rod-like c(q) with a parametrised R_g and a hard-sphere c(q); listed as an open question.
- RPA, PRISM2 and PRISM3 behave as expected (see the comparison plot).

## References

1. Pedersen, J. S. & Schurtenberger, P. (2004). Scattering functions of semidilute solutions of polymers in a good solvent. J. Polym. Sci. B Polym. Phys. 42, 3081–3094. [doi:10.1002/polb.20173](https://doi.org/10.1002/polb.20173)
2. Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and without excluded volume effects. Macromolecules 29, 7602–7612. [doi:10.1021/ma9607630](https://doi.org/10.1021/ma9607630)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_p__q___worm_ps3_`
