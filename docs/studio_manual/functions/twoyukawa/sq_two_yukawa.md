```{raw} latex
\clearpage
```

(sq_two_yukawa)=
# Two-Yukawa fluid (MSA)

`sq_two_yukawa` · structure factor · plugin `twoyukawa`

| | |
|---|---|
| **Function** | `sasfit_sq_two_yukawa` |
| **Type** | structure factor |
| **Plugin** | `twoyukawa` |
| **SASfit menu** | 2-Yukawa (group `sq_plugins_yukawa`, header `sasfit_twoyukawa.h`) |
| **C source** | `src/plugins/twoyukawa/sasfit_sq_two_yukawa.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06. |

## Description

Structure factor of hard spheres of diameter $\sigma = 2R$ with two Yukawa tails in the mean spherical
approximation (Liu, Chen & Chen 2005). The typical use is a short-range attraction plus a long-range repulsion
(SALR), which describes cluster formation of proteins and colloids (the default: $K_1 = 6$, $\lambda_1 = 0.1$,
$K_2 = -1$, $\lambda_2 = 0.5$); two attractive or two repulsive terms are also possible.

## Sketch

:::{image} fig/sq_two_yukawa_sketch.svg
:alt: sketch of Two-Yukawa fluid (MSA)
:width: 360px
:::

## Mathematics

**Interaction.** With $x = r/\sigma$ and $Z_j = 1/\lambda_j$,

$$
\frac{U(r)}{k_BT} = \begin{cases} \infty & x < 1 \\[2pt]
-K_1\,\dfrac{e^{-Z_1(x-1)}}{x} - K_2\,\dfrac{e^{-Z_2(x-1)}}{x} & x \ge 1, \end{cases}
$$

$K_j > 0$ attractive, $K_j < 0$ repulsive (SasView's `two_yukawa` uses the opposite sign of $K$). The solver needs
$Z_1 > Z_2$: the terms are swapped internally if $\lambda_1 > \lambda_2$ (the result does not depend on the order).
For $|Z_1 - Z_2| < 0.001$ the two terms are merged into one with $K = K_1 + K_2$.

**Mean spherical approximation.** The Ornstein–Zernike equation is closed by $g(r) = 0$ for $r < \sigma$ and
$c(r) = -U(r)/k_BT$ for $r > \sigma$. For hard spheres with Yukawa tails it has an analytic solution by Baxter's
factorisation (Høye & Blum 1977); with $k = q\sigma$ the structure factor has the form of the Percus–Yevick hard-sphere
result plus one term per Yukawa tail,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[a^2 f_2(k) + b_0 f_3(k) + \tfrac12\phi a^2 f_5(k) + \sum_j h(k; Z_j, K_j, v_j)\right],
$$

with the kernels $f_2 = (\sin k - k\cos k)/k^3$, $f_3 = (2k\sin k - (k^2-2)\cos k - 2)/k^4$,
$f_5 = ((4k^3-24k)\sin k - (k^4-12k^2+24)\cos k + 24)/k^6$ (as for the hard-sphere structure factors) and

$$
h(k; Z, K, v) = \frac{v}{Z}\Big(1 - \frac{v}{2KZe^{Z}}\Big)\Big[\frac{1-\cos k}{k^2} - \frac{1}{Z^2+k^2}\Big]
- \frac{v^2 (k\cos k - Z\sin k)}{4KZ^2 k (Z^2+k^2)}
+ \frac{k\cos k + Z\sin k}{k(Z^2+k^2)}\Big[\frac{v}{Ze^{Z}} - \frac{v^2}{4KZ^2e^{2Z}} - K\Big].
$$

Here $b_0 = -12\phi\big[\tfrac12(a+b)^2 + a\sum_j c_j e^{-Z_j}\big]$ and $v_j = 24\phi K_j e^{Z_j} g(Z_j)$, where $g(s)$ is
the Laplace transform of $r\,g(r)$. The coefficients $a, b, c_j, d_j$ follow from a set of linear equations and one
nonlinear equation per Yukawa term (the MSA closure at the Yukawa decay rates). For one Yukawa term this is a quartic
in $d$; for two terms the system reduces to a polynomial of degree 22 in $d_2$ (code of M. Hennig, after Liu, Chen &
Chen 2005). For one term, every real root is a candidate. For two terms, every real root with $a > 0$ is a candidate
after Newton iteration on the two nonlinear equations (since 2026-12-23; the condition $g(Z_j) > 0$ is not used,
because for repulsive short-ranged terms $g(Z_j)$ of the physical root is about zero and came out slightly negative).
If several candidates remain, the one whose $g(r)$ is closest to zero inside the core is chosen ($\sum |g|$ over the
core of a transform of $S$ on $2^{14}$ points). The truncated transform leaves a noise of its own in this sum; it is
measured with the hard-sphere (Percus–Yevick) $S(q)$, and candidates within 1.5 times this level are decided by the
smallest $|d|$ (two terms: $|d_1| + |d_2|$), i.e. the branch that ends in the hard-sphere solution ($d = 0$) for
$K \to 0$ (since 2026-12-23).

**Forward value.** $S(0) = 1/(1 - C(0))$ with $f_2(0) = \tfrac13$, $f_3(0) = \tfrac14$, $f_5(0) = \tfrac16$; it is the
isothermal compressibility in units of the ideal gas, from the compressibility route of the MSA.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the hard core; contact distance σ = 2R | nm | 50 | [0, ∞) |
| 1 | `K1` | strength K₁ in k_BT of the first Yukawa term (K > 0 attraction, K < 0 repulsion) | k_BT | 6 | (-∞, ∞) |
| 2 | `lambda1` | range λ₁ of the first term in units of σ = 2R; Z₁ = 1/λ₁ | σ | 0.1 | (0, ∞) |
| 3 | `K2` | strength K₂ in k_BT of the second Yukawa term | k_BT | -1 | (-∞, ∞) |
| 4 | `lambda2` | range λ₂ of the second term in units of σ; Z₂ = 1/λ₂ | σ | 0.5 | (0, ∞), λ₂ ≠ λ₁ |
| 5 | `phi` | volume fraction of the particles (used if molarity = 0) | – | 0.2 | [0, 1) |
| 6 | `molarity` | particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴ (R in nm) | mol/l | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_two_yukawa_plot.svg
:alt: plot of sq_two_yukawa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `K1`.

## Interaction potential and pair correlation

:::{image} fig/sq_two_yukawa_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.1622 | isothermal compressibility |
| main peak position q* | 0.07042 |  |
| main peak height S(q*) | 1.362 |  |
| second virial coefficient B₂ | -1.414e+07 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_two_yukawa")
p = f.defaults()[:7]  # [R, K1, lambda1, K2, lambda2, phi, molarity] = [50, 6, 0.1, -1, 0.5, 0.2, 0]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Checked against SasView two_yukawa (with K → −K) to 1e-6 and against the MatLab reference values S(q) = 0.242317, 0.869463 at q = 0.0012513, 0.0311018 Å⁻¹ (R = 50 Å, φ = 0.1, K₁ = 6, Z₁ = 10, K₂ = −2, Z₂ = 2) to 1e-8.
- The MSA has no solution beyond its spinodal (strong attraction, high φ): the C function reports "Could not solve the equations", the port raises an error. A low-q peak of S(q) indicates clusters (Liu, Chen & Chen 2005).
- The polynomial of degree 22 is solved with the Jenkins–Traub algorithm in C and with numpy.roots in the port; the roots are polished by Newton iteration on the two nonlinear equations (C and port), and the selected coefficients agree to about 1e-10.
- In 200 random parameter sets, 124 of them with a physical solution of the numerical OZ/MSA equations (pysasfit.oz), C and port agree with OZ/MSA in 122. The other two lie next to the spinodal, where the OZ grid limits the accuracy.
- Port notes: Polynomial of degree 22 solved with numpy.roots (C: Jenkins-Traub cpoly), roots polished by Newton iteration on the two nonlinear equations (C and port, 2026-12-23): the coefficients a..d2 agree to ~1e-10. All real roots with a > 0 are candidates, the most physical one (smallest mean |g(r)| inside the core; within the transform noise of the hard-sphere S(q) the smallest |d1| + |d2|, C and port 2026-12-23) is used; |K| < 1e-4 is set to +-1e-4 (was 1e-3); Liu's algorithm (sasmodels TwoYukawa, if installed) adds a candidate. Until 2026-12-23 a wrong coefficient (TY_A22) made C and port miss the physical root for some parameters (see sasfit_bugs.md)

## History

- 2026-12-13 (C): with λ₁ > λ₂ the function swapped K₁ and K₂ inside the caller's parameters, so every second call with the same parameter block paired K and Z wrongly (in a q loop: every second point 0 with an error). It also wrote φ and the molarity back (φ then followed R³) and kept the solver state in shared variables (several threads: wrong results and heap corruption). Now local parameters and thread-local solver state.
- 2026-12-23 (C and port): one coefficient of the reduction, TY_A22, had -2φ instead of -12φ in one term. With it the polynomial had no root at the physical solution for many parameters: wrong S(q), e.g. S(0) 8.08 instead of 4.54 for φ = 0.1, K₁ = 2, λ₁ = 0.3, K₂ → 0, or "Could not solve the equations". The filter g(Z_j) > 0 rejected the physical root of repulsive short-ranged terms. Now Newton polishing of the roots, selection by g(r) inside the core, and series for the hard-sphere moments at qσ < 0.5.
- 2026-12-23 (C and port): |K| < 10⁻⁴ is set to ±10⁻⁴ (was ±0.001: K₂ → 0 differed from sq_one_yukawa by up to 1 %, now 0.1 %; sasmodels uses 10⁻⁴ too). For small K the root with the smallest g(r) inside the core was often a spurious one with large d₁ (10²…10⁶), off by up to 10⁻² from the numerical OZ/MSA solution; candidates within the noise level of the transform are now decided by the smallest |d₁| + |d₂|.

## References

1. Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, 044507.
2. Høye, J. S. & Blum, L. (1977). Solution of the Yukawa closure of the Ornstein–Zernike equation. J. Stat. Phys. 16, 399–413.
3. SasView model two_yukawa (sasmodels 1.0.8 and later), with the test values of the MatLab code TYSQ22 of Y. Liu. [link](https://www.sasview.org/docs/user/models/two_yukawa.html)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_two_yukawa_potential`, {ref}`sq_two_yukawa_gr`, {ref}`sq_one_yukawa`, {ref}`sq_RMSA`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_two_yukawa` with $K_2 \to 0$ is {ref}`sq_one_yukawa`: up to $10^{-3}$ at $|K_2| = 10^{-4}$, the smallest value the code accepts (since 2026-12-23; before $10^{-3}$, with up to 1 %).

The same model in other packages:

- SasView `two_yukawa`: same with K = −k (K > 0 is repulsive there), within 10⁻⁷
- Jscatter `sf.twoYukawa`: Python version of the NCNR code that 2Y_TwoYukawa.c also comes from: the same results where that code finds the physical root, and the same wrong roots where it does not (22 of 124 random sets; SASfit fixed the cause, a wrong coefficient TY_A22, on 2026-12-23: with −12φ instead of −2φ in its A22 Jscatter equals this function to 10⁻¹⁰); scl = λ = 1/Z in units of σ for any R (its docstring says nm)
- pyOZsolver HardSphereDoubleYukawa, MSA closure: the numerical MSA solution agrees within 2·10⁻⁴ (grid), also where Jscatter is 2.5·10⁻³ off
