```{raw} latex
\clearpage
```

(sq_square_well_zepeda_lopez)=
# Square-well potential (Zepeda-López et al.)

`sq_square_well_zepeda_lopez` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_square_well_zepeda_lopez` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Square Well (Zepeda-Lopez) (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_squarewell_zepeda_lopez.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Square-well fluid in the analytic approximation of Zepeda-López et al.: the direct correlation function is the
Percus–Yevick hard-sphere one with the Verlet–Weis correction inside the core plus the full Mayer function
$e^{\varepsilon/k_BT} - 1$ in the well. It contains the [Sharma–Sharma](sq_square_well_potential.md) model as its
linearisation and is more accurate at low temperature and low density.

## Sketch

:::{image} fig/sq_square_well_zepeda_lopez_sketch.svg
:alt: sketch of Square-well potential (Zepeda-López et al.)
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS}$, $k = q\sigma$ and the number density $n = 6\phi/(\pi\sigma^3)$,

$$
S(q) = \frac{1}{1 - \rho^*_{\mathrm{VW}}\,\hat c_0(k\,\sigma_{\mathrm{VW}}/\sigma;\ \phi_{\mathrm{VW}})
- \rho^*\,\hat c_1(k)},
\qquad \rho^* = n\sigma^3 = \frac{6\phi}{\pi}, \quad
\rho^*_{\mathrm{VW}} = n\sigma_{\mathrm{VW}}^3 = \frac{6\phi_{\mathrm{VW}}}{\pi},
$$

with the Verlet–Weis shifted hard-sphere reference, which keeps the number density
($\phi_{\mathrm{VW}}/\sigma_{\mathrm{VW}}^3 = \phi/\sigma^3$, Verlet & Weis Eq. 2.5),

$$
\phi_{\mathrm{VW}} = \phi\left(1 - \frac{\phi}{16}\right), \qquad
\sigma_{\mathrm{VW}} = \sigma\left(\frac{\phi_{\mathrm{VW}}}{\phi}\right)^{1/3},
$$

so that the hard-sphere term is the Percus–Yevick $1 - 1/S_{\mathrm{PY}}$ of spheres of diameter $\sigma_{\mathrm{VW}}$ at
$\phi_{\mathrm{VW}}$. Here $\hat c_0(k;\phi)$ is the transform (in units of its own diameter) of the PY direct
correlation function $c_0(r) = -\alpha - \beta r - \tfrac{\phi\alpha}{2}r^3$
($r < 1$; PY $\alpha$, $\beta$ as in [sq_hard_sphere__py_](../hard_spheres/sq_hard_sphere__py_.md)), and the transform of the Mayer
function of the well

$$
\hat c_1(k) = 4\pi\left(e^{\varepsilon/k_BT} - 1\right)\int_1^{\lambda} r^2\,\frac{\sin kr}{kr}\,\mathrm dr
= 4\pi\left(e^{\varepsilon/k_BT} - 1\right)\frac{k(\cos k - \lambda\cos\lambda k) + \sin\lambda k - \sin k}{k^3}.
$$

Expanding $e^{\varepsilon/k_BT} - 1 \approx \varepsilon/k_BT$ gives a Sharma–Sharma-type result.

**Interaction.** Square well, $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \lambda\sigma$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3}[1 - (e^{\varepsilon/k_BT} - 1)(\lambda^3 - 1)]$, which the model reproduces at low density.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 2 | `epsi/kT` | well depth ε/k_BT (> 0 attractive well, < 0 repulsive shoulder) | – | 0.5 | (-∞, ∞) |
| 3 | `lambda` | relative range of the well, λ > 1 | – | 1.5 | (1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_square_well_zepeda_lopez_plot.svg
:alt: plot of sq_square_well_zepeda_lopez
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsi/kT`.

## Interaction potential and pair correlation

:::{image} fig/sq_square_well_zepeda_lopez_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.449 | isothermal compressibility |
| main peak position q* | 0.06047 |  |
| main peak height S(q*) | 1.673 |  |
| second virial coefficient B₂ | -1.132e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_square_well_zepeda_lopez")
p = f.defaults()[:4]  # [RHS, fp, epsi/kT, lambda] = [50, 0.2, 0.5, 1.5]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Both transforms use Taylor series at small k (C and port).
- The paper (Eqs. 3.3, 3.9) writes S(k) = [1 − ρ*ĉ₀(k) − ρ*ĉ₁(k)]⁻¹ in units of σ and only states that the Verlet–Weis correction replaces φ by φ_VW = φ(1 − φ/16) with σ_VW = σ(φ_VW/φ)^{1/3}; how σ_VW enters ĉ₀ is not spelled out (nor in the follow-up J. Chem. Phys. 154, 174901 (2021), which uses the same S = 1/(nE), E = 1/n − c_HS^{PY/VW} − f_A). The density factor 6φ_VW/π used here follows from the conservation of the number density in Verlet & Weis' construction; for ε = 0 it gives S(0) = 0.2131 at φ = 0.2 (Carnahan–Starling 0.2123, PY 0.2090).
- The spinodal lies at ε/k_BT ≈ 0.80 for φ = 0.2, λ = 1.5 (S(0) → ∞); beyond it S(q) has a pole and negative values, which is why the plot stops at 0.7.
- Like the Sharma–Sharma closure, the model does not enforce g(r) = 0 inside the core (see the g(r) panel); the nonlinear ORPA does.

## History

- 2026-12-13 (C and port): the hard-sphere term is multiplied by 6φ_VW/π (was 6φ/π, too large by 1/(1 − φ/16)); S(0) at ε = 0, φ = 0.2 changes from 0.2110 to 0.2131. φ = 0 returns S = 1 (was NaN).

## References

1. Zepeda-López, J. B., Torres-Carbajal, A., Ramírez-González, P. E. & Medina-Noyola, M. (2019). Analytical treatment of the structure and thermodynamics of the square-well fluid. arXiv:1906.09894. [link](https://arxiv.org/abs/1906.09894)
2. Verlet, L. & Weis, J.-J. (1972). Equilibrium theory of simple liquids. Phys. Rev. A 5, 939–952. [doi:10.1103/PhysRevA.5.939](https://doi.org/10.1103/PhysRevA.5.939)
3. Sharma, R. V. & Sharma, K. C. (1977). The structure factor and the transport properties of dense fluids having molecules with square well potential, a possible generalization. Physica A 89, 213–218. [doi:10.1016/0378-4371(77)90151-0](https://doi.org/10.1016/0378-4371(77)90151-0)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_square_well_potential`, {ref}`sq_square_well_nonlin_orpa`, {ref}`sq_hard_sphere__gh_`
