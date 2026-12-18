```{raw} latex
\clearpage
```

(sq_modifiedcaille_sd)=
# Finite stack with bending fluctuations (modified Caillé theory) — Gaussian distribution of N (integral)

`sq_modifiedcaille_sd` · structure factor · plugin `multi_lamellar`

| | |
|---|---|
| **Function** | `sasfit_sq_modifiedcaille_sd` |
| **Type** | structure factor |
| **Plugin** | `multi_lamellar` |
| **SASfit menu** | Modified Caille (polydisp.,int.) (group `sq_plugins_multi_lamellar`, header `sasfit_multi_lamellar.h`) |
| **C source** | `src/plugins/multi_lamellar/sasfit_sq_modifiedcaille_sd.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Structure factor of a finite smectic stack of $N$ flexible membranes, e.g. multilamellar lipid vesicles, in the
modified Caillé theory (Zhang, Suter & Nagle 1994). Thermal undulations make the positional correlations decay
logarithmically, so that the Bragg peaks acquire power-law tails whose strength is set by the Caillé parameter
$\eta$.

Here the stack size is a continuous Gaussian variable of mean $|N|$ (the structure factor is continued linearly between the integers).

## Sketch

:::{image} fig/sq_modifiedcaille_sd_sketch.svg
:alt: sketch of Finite stack with bending fluctuations (modified Caillé theory) — Gaussian distribution of N (integral)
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

**Distribution of N (integral).** $S_x$ is continued linearly between the integers (as for non-integer $N$) and
averaged over a Gaussian $G(x)$ of mean $|N|$ and width $\sigma$:

$$
S(q) = \nu + \frac{\int_a^b G(x)\,S_x(q)\,dx}{\int_a^b G(x)\,dx}, \qquad a = |N| - 2\sigma, \quad b = |N| + 12\sigma,
$$

with $\sigma = \sqrt{|N|}$ for $|N| \ge 5$ and $\sigma = \frac12(|N| - 1)$ below. The lower limit keeps the stack
size above $\approx 1$; the integral is evaluated exactly on each interval $[m, m+1]$ with the error function.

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

:::{image} fig/sq_modifiedcaille_sd_plot.svg
:alt: plot of sq_modifiedcaille_sd
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

:::{figure} fig/sq_modifiedcaille_sd_distribution.svg
:alt: Single stack size N compared with the Gaussian distributions of N (sum and integral) for the default parameters.
:width: 560px

Single stack size N compared with the Gaussian distributions of N (sum and integral) for the default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 112.6 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_modifiedcaille_sd")
p = f.defaults()[:4]  # [N, d, eta, Nu] = [10, 50, 0.1, 0]
q = np.linspace(0.001, 0.6, 200)
S = f.intensity(q, p)
```

## Notes

- Typical values for fluid lipid bilayers are η ≈ 0.05–0.15.
- |N| ≤ 1 is refused (σ = (|N| − 1)/2 must be positive).
- The width rule jumps at |N| = 5 (σ = 2 below, √5 = 2.24 above).
- The _f and _v functions of the plugin return 0 (no closed form / no volume).
- Port notes: exact finite sums; C fixed 2026-11-27: fractional part of |N| (abs() of int / N - floor(N) for N < 0), closed forms of the _f branches (N < 0), n = 0 term of the _sum, NU of the _sd; 2026-12-13: weights of the N distribution normalised (_sum, _sd), no scratch writes into the parameter block; exact per integer interval (C: sasfit_intdeo, replaced 2026-11-27: errors up to 70%)

## History

- 2026-11-27 (C): fractional part of |N| (abs() of an int gave w = 0), k = N term only for N ≥ 1, closed forms of the N < 0 branches (cancellation, uninitialised series variables).
- 2026-11-27 (C): sasfit_intdeo (a rule for Fourier integrals) replaced by the exact integral per interval (errors up to 70 % at large q); ν added once.
- 2026-12-13 (C): divided by the weight 0.977 of the truncated Gaussian; S_x is evaluated with a local copy of the parameters (N and p[MAXPAR−4…MAXPAR−1] of the caller were modified, a race when threads share them); errors of S_x are passed on.
- 2026-12-13 (C): N < 0 is accepted as in the other lamellar models (|N| is used).

## References

1. Zhang, R., Suter, R. M. & Nagle, J. F. (1994). Theory of the structure factor of lipid bilayers. Phys. Rev. E 50, 5047–5060. [doi:10.1103/PhysRevE.50.5047](https://doi.org/10.1103/PhysRevE.50.5047)
2. Pabst, G., Rappolt, M., Amenitsch, H. & Laggner, P. (2000). Structural information from multilamellar liposomes at full hydration: full q-range fitting with high quality x-ray data. Phys. Rev. E 62, 4000–4009. [doi:10.1103/PhysRevE.62.4000](https://doi.org/10.1103/PhysRevE.62.4000)
3. Caillé, A. (1972). Remarques sur la diffusion des rayons X dans les smectiques A. C. R. Acad. Sci. Paris, Sér. B 274, 891–893.
4. Frühwirth, T., Fritz, G., Freiberger, N. & Glatter, O. (2004). Structure and order in lamellar phases determined by small-angle scattering. J. Appl. Cryst. 37, 703–710. [doi:10.1107/S0021889804012956](https://doi.org/10.1107/S0021889804012956)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_modifiedcaille`, {ref}`sq_modifiedcaille_sum`, {ref}`sq_perfect_ordered_sd`, {ref}`sq_thermaldisorder_sd`, {ref}`sq_paracrystalline_sd`
