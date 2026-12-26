```{raw} latex
\clearpage
```

(sq_one_yukawa)=
# One-Yukawa fluid (MSA)

`sq_one_yukawa` · structure factor · plugin `twoyukawa`

| | |
|---|---|
| **Function** | `sasfit_sq_one_yukawa` |
| **Type** | structure factor |
| **Plugin** | `twoyukawa` |
| **SASfit menu** | 1-Yukawa (group `sq_plugins_yukawa`, header `sasfit_twoyukawa.h`) |
| **C source** | `src/plugins/twoyukawa/sasfit_sq_one_yukawa.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Structure factor of hard spheres of diameter $\sigma = 2R$ with one Yukawa tail, attractive ($K > 0$) or repulsive
($K < 0$), in the mean spherical approximation. For $K < 0$ this is the screened Coulomb (DLVO) structure factor of
Hayter & Penfold without the rescaling of `sq_RMSA`, i.e. with $K = -\beta U(\sigma^+)$ and $1/\lambda = \kappa\sigma$;
the physical parameters of charged colloids (charge, salt, temperature) are converted in `sq_RMSA`.

## Sketch

:::{image} fig/sq_one_yukawa_sketch.svg
:alt: sketch of One-Yukawa fluid (MSA)
:width: 360px
:::

## Mathematics

**Interaction.** With $x = r/\sigma$ and $Z = 1/\lambda$,

$$
\frac{U(r)}{k_BT} = \begin{cases} \infty & x < 1 \\ -K\,\dfrac{e^{-Z(x-1)}}{x} & x \ge 1, \end{cases}
$$

so $K > 0$ is an attraction of depth $K\,k_BT$ at contact and $K < 0$ a repulsion. The volume fraction is $\phi$, or
$\phi = \tfrac{4\pi}{3}R^3 N_A c$ for a molar concentration $c > 0$.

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

**Relation to `sq_RMSA`.** For $K < 0$, $Z = \kappa\sigma$ and $-K = \gamma e^{-\kappa\sigma}$ (the Hayter–Penfold
contact potential) the result is identical to the unrescaled Hayter–Penfold MSA (checked to $10^{-15}$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the hard core; contact distance σ = 2R | nm | 50 | [0, ∞) |
| 1 | `K` | strength K in k_BT, U(σ⁺)/k_BT = −K: K > 0 attraction, K < 0 repulsion | k_BT | -1 | ℝ, |K| ≥ 10⁻⁴ |
| 2 | `lambda` | range λ in units of σ = 2R; Z = 1/λ is the reduced inverse screening length | σ | 0.5 | (0, ∞) |
| 3 | `dummy` | unused |  |  | unused |
| 4 | `dummy` | unused |  |  | unused |
| 5 | `phi` | volume fraction of the particles (used if molarity = 0) | – | 0.1 | [0, 1) |
| 6 | `molarity` | particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴ (R in nm) | mol/l | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `phi or molarity must be > 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_one_yukawa_plot.svg
:alt: plot of sq_one_yukawa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `K`.

## Interaction potential and pair correlation

:::{image} fig/sq_one_yukawa_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.1856 | isothermal compressibility |
| main peak position q* | 0.05441 |  |
| main peak height S(q*) | 1.077 |  |
| second virial coefficient B₂ | 6.066e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_one_yukawa")
p = f.defaults()[:7]  # [R, K, lambda, dummy, dummy, phi, molarity] = [50, -1, 0.5, 0, 0, 0.1, 0]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Strong attraction (here K ≳ 1 at φ = 0.1, λ = 0.5) drives the MSA to its spinodal (S(0) → ∞) and beyond it the equations have no physical root: the C function reports "Could not solve the equations", the port raises an error.
- For strongly repulsive, dilute systems the MSA gives g(r) < 0 near contact; use sq_RMSA, which rescales the diameter (Hansen–Hayter) so that g(σ⁺) = 0.
- |K| < 10⁻⁴ is set to ±10⁻⁴ (until 2026-12-23: ±0.001) and Z < 0.001 to 0.001 (numerically degenerate equations).
- p[3] and p[4] are not used (the parameter list is shared with the two-Yukawa functions).
- Port notes: Like the C code: p[5] is the volume fraction, p[6] the molarity (used if > 0; the header listed only 6 parameters with p[5] = molarity). Roots of the quartic with numpy (C: cpoly), root selection by g(r) in the core; candidates within the transform noise of the hard-sphere S(q) are decided by the smallest |d| (the branch that ends in hard spheres for K -> 0; C and port 2026-12-23). |K| < 1e-4 is set to +-1e-4

## History

- 2026-12-13 (C): the parameters are no longer written back (φ and the molarity went into p[5], p[6], so that after the first call φ followed R³; a small negative K became +0.001); the cache of solutions is per thread, the work arrays of the root finder cpoly are thread-local.
- 2026-12-23 (C and port): for small K (about |K| < 10⁻³, short and long range) the selection by the smallest g(r) inside the core often took a spurious root with a large d, whose g(r) differs from the physical one by less than the noise of the transform: S(q) was off by more than 100 times the effect of the attraction (φ = 0.3, λ = 0.1, K = 10⁻⁴: 4.5·10⁻³ from the numerical OZ/MSA solution instead of < 10⁻⁶). Candidates within the noise level are now decided by the smallest |d|. The clamp of |K| was lowered from 0.001 to 10⁻⁴.

## References

1. Høye, J. S. & Blum, L. (1977). Solution of the Yukawa closure of the Ornstein–Zernike equation. J. Stat. Phys. 16, 399–413.
2. Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, 109–118. [doi:10.1080/00268978100100091](https://doi.org/10.1080/00268978100100091)
3. Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, 044507.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_RMSA`, {ref}`sq_two_yukawa`, {ref}`sq_clusteryukawa`, {ref}`sq_hard_sphere__py_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_two_yukawa` with $K_2 \to 0$ is {ref}`sq_one_yukawa`: up to $10^{-3}$ at $|K_2| = 10^{-4}$, the smallest value the code accepts (since 2026-12-23; before $10^{-3}$, with up to 1 %).
- {ref}`sq_one_yukawa` with K → 0 is {ref}`sq_hard_sphere__py_`: up to 5·10⁻⁴ (median 7·10⁻⁵) at |K| = 10⁻⁴, the smallest value the code accepts.
- {ref}`sq_clusteryukawa` is {ref}`sq_one_yukawa` (R, K, λ, φ, molarity) times the 1D paracrystal `sq_paracrystal_1d_random` (D, σ = Δ, N = n).

The same model in other packages:

- Jscatter sf.RMSA with rescale='no': same with γ = −K exp(1/λ) and the screening length 2Rλ (10⁻⁸)
- pyOZsolver Yukawa, MSA closure: the numerical MSA solution agrees within 3·10⁻⁵ (repulsive) and 5·10⁻⁴ (attractive); the attractive state K = 1, λ = 0.5, φ = 0.2 needs MDIIS, Picard or Biggs–Andrews: 'scipy Anderson' does not converge
