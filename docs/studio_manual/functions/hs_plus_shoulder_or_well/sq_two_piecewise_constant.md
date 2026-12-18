```{raw} latex
\clearpage
```

(sq_two_piecewise_constant)=
# Hard spheres with two square steps (RFA)

`sq_two_piecewise_constant` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_two_piecewise_constant` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | two piecewise constant (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_two_piecewise_constant.c` |
| **Python port** | `pysasfit.studio.ports.leftovers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Structure factor of hard spheres with a two-step piecewise-constant potential beyond contact (any combination of
square shoulders and wells), in the rational-function approximation (RFA) of Santos, Yuste and López de Haro.
Useful for soft-shell colloids, star polymers and micelles with a repulsive corona, or shoulder-plus-well
interactions.

## Sketch

:::{image} fig/sq_two_piecewise_constant_sketch.svg
:alt: sketch of Hard spheres with two square steps (RFA)
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS}$, the step positions $\lambda_1 = 1 + \Delta_1/\sigma$, $\lambda_2 = 1 + (\Delta_1 + \Delta_2)/\sigma$
and the Laplace variable $s$ (units $1/\sigma$), the RFA writes

$$
F(s) = -\frac{1}{12\eta}\,
\frac{\sum_{j=0}^{2}(A_j + B_j s)\,e^{-(\lambda_j - 1)s}}{1 + S_1 s + S_2 s^2 + S_3 s^3},
\qquad
G(s) = \frac{s F(s)\,e^{-s}}{1 + 12\eta F(s)\,e^{-s}},
$$

($\lambda_0 = 1$) and

$$
S(q) = 1 - 12\eta\,\frac{G(s) - G(-s)}{s}\bigg|_{s = \mathrm i q\sigma} .
$$

$A_0 = 1 - A_1 - A_2$; with $C_k = \sum_{j=1}^{2}\left[A_j(\lambda_j-1)^k - kB_j(\lambda_j-1)^{k-1}\right]$ the exact
small-$s$ behaviour fixes

$$
B_0 = C_1 + \frac{\eta\,(6C_2 + 4C_3 + C_4)}{2(1+2\eta)} + \frac{1 + \eta/2}{1 + 2\eta}, \quad
S_1 = B_0 - C_1 - 1, \quad S_2 = \tfrac12 - B_0 + C_1 + \tfrac12 C_2,
$$

$$
S_3 = \tfrac12(B_0 - C_1 - C_2) - \tfrac16 C_3 - \frac{1+2\eta}{12\eta}.
$$

The remaining coefficients follow from the continuity of the cavity function $y(r) = g(r)\,e^{U(r)/k_BT}$ at the
steps: in **RFA1** $A_1 = e^{-E_2/k_BT} - e^{-E_1/k_BT}$ and $A_2 = 1 - e^{-E_2/k_BT}$ (the jumps of $g$) and
$B_1$, $B_2$ are solved numerically; in **RFA2** $A_j$ and $B_j$ are all solved. SASfit's setting `robertus_p`
selects RFA1 (1), RFA2 (2) or, by default, the mean of both.

**Interaction.**

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ E_1, & \sigma < r < \lambda_1\sigma \\ E_2, & \lambda_1\sigma < r < \lambda_2\sigma
\\ 0, & r > \lambda_2\sigma, \end{cases}
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left[1 - \sum_{j=1}^{2}\left(e^{-E_j/k_BT} - 1\right)(\lambda_j^3 - \lambda_{j-1}^3)\right].
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 10 | (0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `eta` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 3 | `delta1` | width of the first step (σ < r < σ + Δ₁) | nm | 2 | (0, ∞) |
| 4 | `E1/kBT` | height of the first step E₁/k_BT (> 0 shoulder, < 0 well) | – | 0.5 | (-∞, ∞) |
| 5 | `delta2` | width of the second step (σ + Δ₁ < r < σ + Δ₁ + Δ₂) | nm | 2 | (0, ∞) |
| 6 | `E2/kBT` | height of the second step E₂/k_BT (> 0 shoulder, < 0 well) | – | -0.3 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_two_piecewise_constant_plot.svg
:alt: plot of sq_two_piecewise_constant
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `E2/kBT`.

## Interaction potential and pair correlation

:::{image} fig/sq_two_piecewise_constant_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.1992 | isothermal compressibility |
| main peak position q* | 0.3021 |  |
| main peak height S(q*) | 1.283 |  |
| second virial coefficient B₂ | 1.661e+04 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_two_piecewise_constant")
p = f.defaults()[:7]  # [RHS, dummy, eta, delta1, E1/kBT, delta2, E2/kBT] = [10, 0, 0.2, 2, 0.5, 2, -0.3]
q = np.linspace(0, 1, 200)
S = f.intensity(q, p)
```

## Notes

- The second parameter is a placeholder (dummy).
- The B_j (and A_j) are found with a Newton–Powell solver; the port starts from (10, 0, 0, 0) like C and falls back to a continuation in the step heights; C warm-starts from the previous call of the same thread (thread-local since 2026-12-13), so results can differ by ~10⁻¹⁰ depending on the call order.
- For qσ < 0.25 S is evaluated with Cauchy's integral formula on |qσ| = 0.5 (the RFA expression cancels to third order at q = 0).
- Port notes: RFA for a two-step potential (Delta in units of the length of R; lambda_j = 1 + sum Delta/(2R)); variant from SASfit's eps robertus_p (ROBERTUS_P, SASfit default 13 = mean of RFA1 and RFA2); scipy hybr from (10,0,0,0) as the C start value (C warm-starts from the previous call)

## History

- 2026-12-12 (C): small-q evaluation by Cauchy's integral formula as in the port; before, S(q) was wrong below qσ ≈ 0.03 (≈ 10⁹ at qσ = 10⁻⁴) and undefined at q = 0.

## References

1. Santos, A., Yuste, S. B. & López de Haro, M. (2012). Rational-function approximation for fluids interacting via piece-wise constant potentials. Condens. Matter Phys. 15, 23602. [doi:10.5488/CMP.15.23602](https://doi.org/10.5488/CMP.15.23602)
2. Santos, A., Yuste, S. B., López de Haro, M., Bárcenas, M. & Orea, P. (2013). Structural properties of fluids interacting via piece-wise constant potentials with a hard core. J. Chem. Phys. 139, 074505. [doi:10.1063/1.4818601](https://doi.org/10.1063/1.4818601)
3. López de Haro, M., Rodríguez-Rivas, Á., Yuste, S. B. & Santos, A. (2018). Structural properties of the Jagla fluid. Phys. Rev. E 98, 012138. [doi:10.1103/PhysRevE.98.012138](https://doi.org/10.1103/PhysRevE.98.012138)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_square_well_potential`, {ref}`sq_square_well_zepeda_lopez`, {ref}`sq_hard_sphere__cs_`
