```{raw} latex
\clearpage
```

(sq_sticky_hard_sphere_2)=
# Sticky hard spheres with a well of width Δ

`sq_sticky_hard_sphere_2` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_sticky_hard_sphere_2` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Sticky Hard Sphere 2 (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_sticky_hard_sphere_2.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Baxter's adhesive hard spheres for particles with a hard core of radius $R_{HS}$ and an attractive layer of width
$\Delta$: the adhesive contact sits at $\sigma = 2R_{HS} + \Delta$ and the Percus–Yevick solution is evaluated for
spheres of diameter $\sigma$ at the corresponding volume fraction $\phi_\sigma = \phi\,(\sigma/2R_{HS})^3$. Written in
Baxter's factorised form.

## Sketch

:::{image} fig/sq_sticky_hard_sphere_2_sketch.svg
:alt: sketch of Sticky hard spheres with a well of width Δ
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS} + \Delta$, $k = q\sigma$ and $\phi_\sigma = \phi(\sigma/2R_{HS})^3$,

$$
S(q) = \frac{1}{a(k)^2 + b(k)^2},
$$

$$
a(k) = 1 - 12\phi_\sigma\left[\frac{C}{\sigma^2} I_0 + \frac{B}{\sigma} I_1 + A I_2\right], \qquad
b(k) = 12\phi_\sigma\left[\frac{C}{\sigma^2} J_0 + \frac{B}{\sigma} J_1 + A J_2\right],
$$

$$
I_0 = \frac{\sin k}{k}, \quad I_1 = I_0 - f_1(k), \quad I_2 = I_0 - 2f_2(k), \qquad
J_0 = k f_1(k), \quad J_1 = k f_2(k), \quad J_2 = k f_3(k),
$$

with Baxter's coefficients of $Q(r)$

$$
A = \frac{1 + 2\phi_\sigma - \mu}{2(1-\phi_\sigma)^2}, \qquad
B = \frac{\sigma(\mu - 3\phi_\sigma)}{2(1-\phi_\sigma)^2}, \qquad
C = -A\sigma^2 - B\sigma + \frac{\lambda\sigma^2}{12}, \qquad \mu = \lambda\phi_\sigma(1-\phi_\sigma),
$$

and $\lambda$ the root of smaller modulus of
$\tfrac{\phi_\sigma}{12}\lambda^2 - (\tau + \tfrac{\phi_\sigma}{1-\phi_\sigma})\lambda + (1+\phi_\sigma/2)/(1-\phi_\sigma)^2 = 0$.
The result equals [sq_sticky_hard_sphere](sq_sticky_hard_sphere.md) with radius $\sigma/2$ and volume fraction
$\phi_\sigma$; $\Delta = 0$ is the original Baxter model.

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

**Interaction.** In Baxter's construction the adhesion is the limit of a square well on $2R_{HS} < r < \sigma$ with
$e^{\varepsilon/k_BT} = \sigma/(12\tau\Delta)$. The $U(r)$ panel shows this well for the actual $\Delta$; its $B_2$
approaches $\tfrac{2\pi\sigma^3}{3}(1 - \tfrac{1}{4\tau})$ for $\Delta \ll \sigma$. The regular contact value is
$g(\sigma^+) = \lambda\tau$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 2 | `tau` | stickiness parameter τ (∝ inverse adhesion strength); a solution exists only above τ_min(φ_σ) | – | 1 | τ ≥ τ_min(φ_σ) |
| 3 | `Delta` | width of the attractive layer; contact distance σ = 2RHS + Δ | nm | 2 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `tau is too small (no solution of the Baxter equation)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_sticky_hard_sphere_2_plot.svg
:alt: plot of sq_sticky_hard_sphere_2
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tau`.

## Interaction potential and pair correlation

:::{image} fig/sq_sticky_hard_sphere_2_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2743 | isothermal compressibility |
| main peak position q* | 0.06442 |  |
| main peak height S(q*) | 1.209 |  |
| second virial coefficient B₂ | 1.677e+06 | −2π ∫ f(r) r² dr |
| contact value g(102+) | 1.433 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_sticky_hard_sphere_2")
p = f.defaults()[:4]  # [RHS, fp, tau, Delta] = [50, 0.2, 1, 2]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- The volume fraction parameter refers to the hard cores (radius RHS); the model internally uses φ_σ of the spheres of diameter 2RHS + Δ, which must stay below 1.
- τ below τ_min(φ_σ) has no solution ("tau is too small").

## History

- 2026-12-12 (C and port): I_j and J_j via the kernels f₁…f₃ (the closed forms cancelled at small k and were undefined at q = 0).

## References

1. Baxter, R. J. (1968). Percus–Yevick equation for hard spheres with surface adhesion. J. Chem. Phys. 49, 2770–2774. [doi:10.1063/1.1670482](https://doi.org/10.1063/1.1670482)
2. Menon, S. V. G., Manohar, C. & Rao, K. S. (1991). A new interpretation of the sticky hard sphere model. J. Chem. Phys. 95, 9186–9190. [doi:10.1063/1.461199](https://doi.org/10.1063/1.461199)
3. Regnaut, C. & Ravey, J. C. (1989). Application of the adhesive sphere model to the structure of colloidal suspensions. J. Chem. Phys. 91, 1211–1221. [doi:10.1063/1.457194](https://doi.org/10.1063/1.457194)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_sticky_hard_sphere`, {ref}`sq_thin_square_well_potential`, {ref}`sq_hard_sphere_hard_shell_py`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_sticky_hard_sphere_2` with Δ = 0 is {ref}`sq_sticky_hard_sphere`.

The same model in other packages:

- SasView `stickyhardsphere`: same with Δ = 2Rε/(1 − ε)
- Jscatter `sf.stickyHardSphere`: not the same: 20–50 % apart. Jscatter 1.9 uses η = φ(1 − ε)³ instead of φ/(1 − ε)³ and a λ that is not the root of Menon's quadratic (its formula, re-coded, reproduces it to 10⁻¹⁶); this function equals sasmodels' stickyhardsphere
