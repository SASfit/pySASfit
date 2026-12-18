```{raw} latex
\clearpage
```

(sq_modifiedcaille_sum)=
# Finite stack with bending fluctuations (modified Caillé theory) — Gaussian distribution of N (sum)

`sq_modifiedcaille_sum` · structure factor · plugin `multi_lamellar`

| | |
|---|---|
| **Function** | `sasfit_sq_modifiedcaille_sum` |
| **Type** | structure factor |
| **Plugin** | `multi_lamellar` |
| **SASfit menu** | Modified Caille (polydisp.,sum.) (group `sq_plugins_multi_lamellar`, header `sasfit_multi_lamellar.h`) |
| **C source** | `src/plugins/multi_lamellar/sasfit_sq_modifiedcaille_sum.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Structure factor of a finite smectic stack of $N$ flexible membranes, e.g. multilamellar lipid vesicles, in the
modified Caillé theory (Zhang, Suter & Nagle 1994). Thermal undulations make the positional correlations decay
logarithmically, so that the Bragg peaks acquire power-law tails whose strength is set by the Caillé parameter
$\eta$.

Here the stack sizes follow a Gaussian distribution, summed over the integer sizes around $|N|$.

## Sketch

:::{image} fig/sq_modifiedcaille_sum_sketch.svg
:alt: sketch of Finite stack with bending fluctuations (modified Caillé theory) — Gaussian distribution of N (sum)
:width: 360px
:::

## Mathematics

**Finite stack.** For $N$ layers at the positions $z_j$, $S_N(q) = \big\langle\big|\sum_j e^{iqz_j}\big|^2\big\rangle$.
With a disorder that depends only on the distance $k = |j - l|$ of two layers in the stack,

$$
S(q) = \nu + S_N(q), \qquad S_N(q) = N + 2\sum_{k=1}^{N-1}(N-k)\,c_k(q),
$$

with

$$
c_k(q) = \cos(kqd)\,\exp\!\Big[-\Big(\frac{qd}{2\pi}\Big)^{2}\eta\,\big(\gamma_E + \ln \pi k\big)\Big]
$$

where $\gamma_E = 0.5772$ is Euler's constant, i.e. $c_k = \cos(kqd)\,e^{-(qd/2\pi)^2\eta\gamma_E}\,(\pi k)^{-(qd/2\pi)^2\eta}$
(Pabst et al. 2000, Eq. 10). The Caillé parameter

$$
\eta = \frac{\pi k_B T}{2 d^2 \sqrt{B K}}
$$

contains the bulk compression modulus $B$ and the bending modulus $K = \kappa/d$ of the stack. Large $\eta$ (soft
stacks) suppress the higher orders: at the $n$-th Bragg peak the correlations decay like $(\pi k)^{-n^2\eta}$
with the distance $k$ in the stack.

$S_N(0) = N^2$, and between the Bragg peaks $S_N$ tends to $N$. The structure factor is not normalised by $N$: the
intensity of randomly oriented stacks of layers with the (orientation-averaged) layer form factor
$P_\mathrm{layer}(q)$ is approximately $I(q) \propto P_\mathrm{layer}(q)\,S(q)/N$ per layer. $\nu$ adds a constant
for diffuse scattering.

**Non-integer N.** $|N|$ is interpolated linearly between the integer stack sizes:
$S_N = (1 - w)\,S_{\lfloor |N|\rfloor} + w\,S_{\lfloor |N|\rfloor + 1}$ with $w = |N| - \lfloor |N|\rfloor$. The
sign of $N$ does not change the result.

**Distribution of N (sum).** Stacks of different sizes scatter incoherently:

$$
S(q) = \nu + \frac{\sum_n g_n\,\big[(1-w)\,S_n(q) + w\,S_{n+1}(q)\big]}{\sum_n g_n}, \qquad
g_n = \exp\!\Big[-\frac{(n - \lfloor |N|\rfloor)^2}{2\sigma^2}\Big],
$$

summed over the integers $n$ from $\mathrm{round}(\lfloor |N|\rfloor - 2\sigma)$ to
$\mathrm{round}(\lfloor |N|\rfloor + 2\sigma)$, with the width

$$
\sigma = \sqrt{|N|} \;\; (|N| \ge 5), \qquad \sigma = \tfrac12(|N| - 1) \;\; (1 < |N| < 5).
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | mean number N of layers (|N| is used) | – | 10 | |N| > 1 |
| 1 | `d` | stacking (repeat) distance d | nm | 50 | [0, ∞) |
| 2 | `eta` | Caillé parameter η | – | 0.1 | [0, ∞) |
| 3 | `Nu` | additive constant ν (diffuse scattering) | – | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `|N| <= 1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_modifiedcaille_sum_plot.svg
:alt: plot of sq_modifiedcaille_sum
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

:::{figure} fig/sq_modifiedcaille_sum_distribution.svg
:alt: Single stack size N compared with the Gaussian distributions of N (sum and integral) for the default parameters.
:width: 560px

Single stack size N compared with the Gaussian distributions of N (sum and integral) for the default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 107.9 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_modifiedcaille_sum")
p = f.defaults()[:4]  # [N, d, eta, Nu] = [10, 50, 0.1, 0]
q = np.linspace(0.001, 0.6, 200)
S = f.intensity(q, p)
```

## Notes

- Typical values for fluid lipid bilayers are η ≈ 0.05–0.15.
- |N| ≤ 1 is refused (σ = (|N| − 1)/2 must be positive).
- The width rule jumps at |N| = 5 (σ = 2 below, √5 = 2.24 above).
- The _f and _v functions of the plugin return 0 (no closed form / no volume).
- Port notes: exact finite sums; C fixed 2026-11-27: fractional part of |N| (abs() of int / N - floor(N) for N < 0), closed forms of the _f branches (N < 0), n = 0 term of the _sum, NU of the _sd; 2026-12-13: weights of the N distribution normalised (_sum, _sd), no scratch writes into the parameter block

## History

- 2026-11-27 (C): fractional part of |N| (abs() of an int gave w = 0), k = N term only for N ≥ 1, closed forms of the N < 0 branches (cancellation, uninitialised series variables).
- 2026-11-27 (C): n = 0 term (S₁ = 1) and fractional |N| of the sum.
- 2026-12-13 (C): the weights are normalised; the continuous normalisation 1/(σ√(2π)) gave a total weight of 0.96 for |N| ≥ 5 and up to 8 for |N| → 1, where only n = 1 is summed. σ is a local variable (was written into p[MAXPAR−2] of the caller).
- 2026-12-13 (C): N < 0 is accepted as in the other lamellar models (|N| is used).

## References

1. Zhang, R., Suter, R. M. & Nagle, J. F. (1994). Theory of the structure factor of lipid bilayers. Phys. Rev. E 50, 5047–5060. [doi:10.1103/PhysRevE.50.5047](https://doi.org/10.1103/PhysRevE.50.5047)
2. Pabst, G., Rappolt, M., Amenitsch, H. & Laggner, P. (2000). Structural information from multilamellar liposomes at full hydration: full q-range fitting with high quality x-ray data. Phys. Rev. E 62, 4000–4009. [doi:10.1103/PhysRevE.62.4000](https://doi.org/10.1103/PhysRevE.62.4000)
3. Caillé, A. (1972). Remarques sur la diffusion des rayons X dans les smectiques A. C. R. Acad. Sci. Paris, Sér. B 274, 891–893.
4. Frühwirth, T., Fritz, G., Freiberger, N. & Glatter, O. (2004). Structure and order in lamellar phases determined by small-angle scattering. J. Appl. Cryst. 37, 703–710. [doi:10.1107/S0021889804012956](https://doi.org/10.1107/S0021889804012956)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_modifiedcaille`, {ref}`sq_modifiedcaille_sd`, {ref}`sq_perfect_ordered_sum`, {ref}`sq_thermaldisorder_sum`, {ref}`sq_paracrystalline_sum`
