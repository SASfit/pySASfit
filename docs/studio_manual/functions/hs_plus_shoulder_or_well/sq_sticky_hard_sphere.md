```{raw} latex
\clearpage
```

(sq_sticky_hard_sphere)=
# Sticky hard spheres (Baxter)

`sq_sticky_hard_sphere` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_sticky_hard_sphere` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Sticky Hard Sphere (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_sticky_hard_sphere.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Structure factor of adhesive hard spheres in Baxter's model: hard spheres of diameter $\sigma = 2R_{HS}$ with an
infinitely deep and infinitely narrow attractive well at contact, whose strength is described by the stickiness
parameter $\tau$ (small $\tau$ = strong adhesion, $\tau \to \infty$ = hard spheres). Solved analytically in the
Percus–Yevick approximation. Standard model for weakly attractive colloids, microemulsion droplets and proteins
near their cloud point.

## Sketch

:::{image} fig/sq_sticky_hard_sphere_sketch.svg
:alt: sketch of Sticky hard spheres (Baxter)
:width: 360px
:::

## Mathematics

With $k = q\sigma = 2qR_{HS}$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[\alpha f_2(k) + \beta f_3(k) + \tfrac12\phi\alpha f_5(k)\right]
- 2(\phi\lambda)^2 f_1(k) + 2\phi\lambda\,\frac{\sin k}{k},
$$

$$
\alpha = \frac{(1 + 2\phi - \mu)^2}{(1-\phi)^4}, \qquad
\beta = -\frac{3\phi(2+\phi)^2 - 2\mu(1 + 7\phi + \phi^2) + \mu^2(2+\phi)}{2(1-\phi)^4}, \qquad
\mu = \lambda\phi(1-\phi),
$$

where $\lambda$ is the smaller root of Baxter's quadratic,

$$
\frac{\phi}{12}\lambda^2 - \Big(\tau + \frac{\phi}{1-\phi}\Big)\lambda + \frac{1 + \phi/2}{(1-\phi)^2} = 0
\;\Rightarrow\;
\lambda = \frac{6}{\phi}\left(\varepsilon - \sqrt{\varepsilon^2 - \gamma}\right),\quad
\varepsilon = \tau + \frac{\phi}{1-\phi},\quad \gamma = \frac{\phi(1+\phi/2)}{3(1-\phi)^2}.
$$

A real root requires $\varepsilon^2 \ge \gamma$, i.e. $\tau \ge \tau_{\min}(\phi)$ (about 0.09 at $\phi = 0.2$). The
forward value is

$$
S(0) = \frac{(1-\phi)^4}{(1 + 2\phi - \mu)^2},
$$

which grows without bound towards the spinodal; for $\lambda = 0$ ($\tau \to \infty$) everything reduces to the PY
hard-sphere result.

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

**Interaction.** Baxter's adhesive limit of a square well of width $\Delta \to 0$ and depth $\varepsilon \to \infty$ with
$e^{\varepsilon/k_BT}\,\Delta/\sigma \to 1/(12\tau)$. The Mayer function is

$$
f(r) = -\Theta(\sigma - r) + \frac{\sigma}{12\tau}\,\delta(r - \sigma),
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left(1 - \frac{1}{4\tau}\right),
$$

so the second virial coefficient changes sign at $\tau = 1/4$. $g(r)$ contains the contact peak
$\tfrac{\lambda\sigma}{12}\,\delta(r-\sigma)$ (smeared by the finite $q$ range in the $g(r)$ panel) and the regular
contact value $g(\sigma^+) = \lambda\tau$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 2 | `tau` | stickiness parameter τ (∝ inverse adhesion strength); a solution exists only above τ_min(η) ≈ 0.09 | – | 1 | τ ≥ τ_min(η) |

Conditions between parameters (checked before evaluation):

- error if `tau is too small (no solution of the Baxter equation)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_sticky_hard_sphere_plot.svg
:alt: plot of sq_sticky_hard_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tau`.

## Interaction potential and pair correlation

:::{image} fig/sq_sticky_hard_sphere_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2963 | isothermal compressibility |
| main peak position q* | 0.06552 |  |
| main peak height S(q*) | 1.191 |  |
| second virial coefficient B₂ | 1.570e+06 | −2π ∫ f(r) r² dr |
| contact value g(100+) | 1.401 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_sticky_hard_sphere")
p = f.defaults()[:3]  # [RHS, fp, tau] = [50, 0.2, 1]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- τ below τ_min(η) has no PY solution: the C function reports "tau is too small", the port raises an error. Near τ_min the fluid approaches its spinodal (S(0) → ∞) and the PY solution becomes unreliable.
- The g(r) panel is the Fourier transform of S(q); the δ peak at contact appears as a high, narrow maximum.
- For a well of finite width use sq_sticky_hard_sphere_2 (contact at 2RHS + Δ) or the square-well structure factors.
- Port notes: Baxter sticky hard spheres (PY); C 2026-12-12: wrong small-k series replaced by kernels with series

## History

- 2026-12-12 (C and port): the small-k branch (2qR ≤ 0.01) used a wrong series (S(0) = 0.714 instead of 0.296 at η = 0.2, τ = 1) and the closed form cancelled as 1/k⁶ above it. Now one expression with the kernels f₁…f₅ (Taylor series for k < 1) for all q.

## References

1. Baxter, R. J. (1968). Percus–Yevick equation for hard spheres with surface adhesion. J. Chem. Phys. 49, 2770–2774. [doi:10.1063/1.1670482](https://doi.org/10.1063/1.1670482)
2. Menon, S. V. G., Manohar, C. & Rao, K. S. (1991). A new interpretation of the sticky hard sphere model. J. Chem. Phys. 95, 9186–9190. [doi:10.1063/1.461199](https://doi.org/10.1063/1.461199)
3. Regnaut, C. & Ravey, J. C. (1989). Application of the adhesive sphere model to the structure of colloidal suspensions. J. Chem. Phys. 91, 1211–1221. [doi:10.1063/1.457194](https://doi.org/10.1063/1.457194)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_sticky_hard_sphere_2`, {ref}`sq_thin_square_well_potential`, {ref}`sq_hard_sphere__py_`, {ref}`sq_square_well_potential`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_sticky_hard_sphere` tends to {ref}`sq_hard_sphere__py_` for τ → ∞.
- {ref}`sq_sticky_hard_sphere_2` with Δ = 0 is {ref}`sq_sticky_hard_sphere`.

The same model in other packages:

- Jscatter `sf.adhesiveHardSphere`: the limit of zero well width δ (difference ∝ δ, 10⁻⁵ at δ = 10⁻⁴)
