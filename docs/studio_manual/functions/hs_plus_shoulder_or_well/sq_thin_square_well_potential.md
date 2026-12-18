```{raw} latex
\clearpage
```

(sq_thin_square_well_potential)=
# Thin square well (Menon, Manohar & Rao)

`sq_thin_square_well_potential` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_thin_square_well_potential` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Thin Square Well Potential (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_thin_square_well_potential.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Hard spheres with a thin attractive square well of finite depth $U$ and relative width $\epsilon$, in the Percus–Yevick
treatment of Menon, Manohar and Rao. The well is mapped on Baxter's stickiness $\tau = e^{-U/k_BT}/(12\epsilon)$ and
the finite width is kept to first order. Describes short-range attraction with physically interpretable depth and
range.

## Sketch

:::{image} fig/sq_thin_square_well_potential_sketch.svg
:alt: sketch of Thin square well (Menon, Manohar & Rao)
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS}/(1-\epsilon)$ (outer edge of the well), $k = q\sigma$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 + C(k)},
$$

$$
\begin{aligned}
C(k) ={}& 24\phi\left[\alpha f_2(k) + \beta f_3(k) + \tfrac12\phi\alpha f_5(k)\right]
+ (2\phi\lambda\epsilon)^2\left[f_2(\epsilon k) - \tfrac12 f_3(\epsilon k)\right] \\
&+ 2(\phi\lambda)^2\left[f_1(k) - \epsilon^2 f_1(\epsilon k)\right]
- \frac{2\phi\lambda}{\epsilon}\left[f_1(k) - (1-\epsilon)^2 f_1\big((1-\epsilon)k\big)\right] \\
&- 24\phi\left[f_2(k) - (1-\epsilon)^3 f_2\big((1-\epsilon)k\big)\right],
\end{aligned}
$$

$$
\tau = \frac{e^{-U/k_BT}}{12\,\epsilon}, \quad \Delta_\tau = \tau + \frac{\phi}{1-\phi}, \quad
\Gamma = \frac{\phi(1+\phi/2)}{3(1-\phi)^2}, \quad
\lambda = \frac{6}{\phi}\left(\Delta_\tau - \sqrt{\Delta_\tau^2 - \Gamma}\right),
$$

$\mu = \lambda\phi(1-\phi)$ and $\alpha$, $\beta$ as for [sticky hard spheres](sq_sticky_hard_sphere.md). For
$\epsilon \to 0$ at fixed $\tau$ the result tends to Baxter's sticky hard spheres. A real $\lambda$ requires
$\Delta_\tau^2 \ge \Gamma$ (not too deep a well).

The Fourier transforms of the polynomial pieces of $c(r)$ inside the core are written with the kernels

$$
f_1(k) = \frac{1-\cos k}{k^2}, \quad f_2(k) = \frac{\sin k - k\cos k}{k^3}, \quad
f_3(k) = \frac{2k\sin k - (k^2-2)\cos k - 2}{k^4},
$$

$$
f_5(k) = \frac{(4k^3 - 24k)\sin k - (k^4 - 12k^2 + 24)\cos k + 24}{k^6},
$$

with $f_1(0) = \tfrac12$, $f_2(0) = \tfrac13$, $f_3(0) = \tfrac14$, $f_5(0) = \tfrac16$ (evaluated from their Taylor
series for $k < 1$).

**Interaction.** $U(r) = \infty$ for $r < 2R_{HS}$, $-U$ for $2R_{HS} < r < \sigma$, 0 beyond;
$B_2 = \tfrac{2\pi}{3}\left[(2R_{HS})^3 - (e^{U/k_BT} - 1)(\sigma^3 - (2R_{HS})^3)\right]$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; the well spans 2RHS < r < σ = 2RHS/(1 − ε) | nm | 50 | [0, ∞) |
| 1 | `U/kT` | well depth U/k_BT (> 0 attractive) | – | 0.5 | (-∞, ∞) |
| 2 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 3 | `epsilon` | relative width of the well ε = Δ/σ (Δ = σ − 2RHS); values up to about 0.05 | – | 0.05 | (0, 0.1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_thin_square_well_potential_plot.svg
:alt: plot of sq_thin_square_well_potential
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `U/kT`.

## Interaction potential and pair correlation

:::{image} fig/sq_thin_square_well_potential_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.3152 | isothermal compressibility |
| main peak position q* | 0.06442 |  |
| main peak height S(q*) | 1.183 |  |
| second virial coefficient B₂ | 1.868e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_thin_square_well_potential")
p = f.defaults()[:4]  # [RHS, U/kT, fp, epsilon] = [50, 0.5, 0.2, 0.05]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Parameter order: RHS, U/kT, fp, epsilon (the volume fraction is the third parameter).
- Too deep wells (Δ_τ² < Γ) have no solution; C and port then return NaN.
- τ = e^{−U/kT}/(12ε) is Eq. (21) of Menon, Manohar & Rao (1991), obtained by expanding in the perturbation parameter ε = Δ/(2RHS + Δ). The conventional mapping from the second virial coefficient, 1/τ = 4(e^{U/kT} − 1)[(σ/2RHS)³ − 1] (their Eq. 6), agrees with it for e^{U/kT} ≫ 1 and ε → 0.

## History

- 2026-12-12 (C and port): the kernels f₁…f₅ use their Taylor series for k < 1 (the closed forms cancelled: S(q) was wrong for qσ ≲ 0.1, e.g. at εqσ, and undefined at q = 0).

## References

1. Menon, S. V. G., Manohar, C. & Rao, K. S. (1991). A new interpretation of the sticky hard sphere model. J. Chem. Phys. 95, 9186–9190. [doi:10.1063/1.461199](https://doi.org/10.1063/1.461199)
2. Baxter, R. J. (1968). Percus–Yevick equation for hard spheres with surface adhesion. J. Chem. Phys. 49, 2770–2774. [doi:10.1063/1.1670482](https://doi.org/10.1063/1.1670482)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_sticky_hard_sphere`, {ref}`sq_sticky_hard_sphere_2`, {ref}`sq_square_well_potential`
