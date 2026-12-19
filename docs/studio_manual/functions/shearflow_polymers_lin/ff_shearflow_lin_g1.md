```{raw} latex
\clearpage
```

(ff_shearflow_lin_g1)=
# Linear polymer in shear flow, averaged over the flow direction

`ff_shearflow_lin_g1` · form factor · plugin `shearflow_polymers_lin`

| | |
|---|---|
| **Function** | `sasfit_ff_shearflow_lin_g1` |
| **Type** | form factor |
| **Plugin** | `shearflow_polymers_lin` |
| **SASfit menu** | shearflow_lin_g1 (group `ff_devel`, header `sasfit_shearflow_polymers_lin.h`) |
| **C source** | `src/plugins/shearflow_polymers_lin/sasfit_ff_shearflow_lin_g1.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[11], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Three-axis two-stage model {ref}`ff_shearflow_lin` in the flow–vorticity plane, averaged uniformly over a range of
flow directions $\varphi_0 \pm \Delta\varphi/2$ (misalignment of the flow, finite sector of a Couette cell).

## Sketch

:::{image} fig/ff_shearflow_lin_g1_sketch.svg
:alt: sketch of Linear polymer in shear flow, averaged over the flow direction
:width: 360px
:::

## Mathematics

**Two-stage model in three dimensions.** The flow (f), vorticity (v) and velocity-gradient (g) axes of the shear
frame are rotated against the laboratory frame (detector x, y; beam z) by the Euler angles $\varphi, \vartheta, \psi$
(z–y–z convention, $M = R_z(\varphi)R_y(\vartheta)R_z(\psi)$; the columns of $M$ are the unit vectors of the flow,
vorticity and gradient axes). $\mathbf q = q(\cos\phi_q, \sin\phi_q, 0)$ on the detector ($\phi_q$ = varphi) has the
components $q_f, q_v, q_g$. With all angles 0 the flow is along x, the vorticity along y and the gradient along the
beam (flow–vorticity plane, as in the *under ShearFlow* functions); $\vartheta = 90°$ turns the gradient axis into
the detector plane (tangential Couette geometry, flow–gradient plane).

The two-stage mean-square distance of Korolkovas et al. (2019) with three slopes per stage,

$$
b = R_g^2\big(\alpha^2q_f^2 + \beta^2q_v^2 + \gamma^2q_g^2\big),\qquad
c = R_g^2\big(A^2q_f^2 + B^2q_v^2 + C^2q_g^2\big),
$$

gives $I = I_0\,P(b, c, f_p)$ with the closed form $P$ of the two-stage model (see the sheet of
{ref}`ff_polymer_under_shearflow2`):

$$
P(b,c,f) = 2f\big[E_1(bf) - fE_2(bf)\big] + 2e^{-bf}(1-f)^2\big[E_1(c(1-f)) - E_2(c(1-f))\big].
$$

$|f_p|$ is used. All slopes 1 give the Debye function.

**Average over the flow direction** ($\vartheta = \psi = 0$):

$$
I = \frac{I_0}{\Delta\varphi}\int_{\varphi_0-\Delta\varphi/2}^{\varphi_0+\Delta\varphi/2}P\big(b(\varphi), c(\varphi), f_p\big)\,\mathrm d\varphi ,
$$

$\Delta\varphi = 0$: no average.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g at rest (only R_g² enters) | nm | 10 | (-∞, ∞) |
| 1 | `fp` | contour fraction f_p of the slope change (|f_p| is used) | – | 0.5 | [−1, 1] |
| 2 | `alpha` | α: first slope along the flow | – | 1 | (-∞, ∞) |
| 3 | `beta` | β: first slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 4 | `gamma` | γ: first slope along the velocity gradient | – | 1 | (-∞, ∞) |
| 5 | `A` | A: second slope along the flow | – | 1 | (-∞, ∞) |
| 6 | `B` | B: second slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 7 | `C` | C: second slope along the velocity gradient | – | 0 | (-∞, ∞) |
| 8 | `-` | not used | – |  | unused |
| 9 | `-` | not used | – |  | unused |
| 10 | `-` | not used | – |  | unused |
| 11 | `varphi` | varphi: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 12 | `phi_0` | φ₀: mean flow direction | deg | 0 | (-∞, ∞) |
| 13 | `Delta_phi` | Δφ: full width of the flow directions | deg | 0 | [0, ∞) |
| 14 | `-` | not used | – |  | unused |
| 15 | `I0` | forward scattering I(0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_shearflow_lin_g1_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_shearflow_lin_g1_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.200e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_shearflow_lin_g1")
p = f.defaults()[:16]  # [Rg, fp, alpha, beta, gamma, A, B, C, -, -, -, varphi, phi_0, Delta_phi, -, I0] = [10, 0.5, 1, 0.5, 1, 1, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 1]
p[11] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- Δφ = 360° (or 180°, the model is symmetric) gives an isotropic pattern.
- No amplitude and no volume function.
- Port notes: 64-point Gauss-Legendre over phi

## History

- 2026-11-17: Δφ = 0 gave 0/0.
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented. |f_p| > 1 and I₀ < 0 are rejected.

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_shearflow_lin`, {ref}`ff_shearflow_lin_g2`
