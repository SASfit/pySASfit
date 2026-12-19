```{raw} latex
\clearpage
```

(ff_shearflow_lin_g2)=
# Linear polymer in shear flow, Legendre distribution of the frame

`ff_shearflow_lin_g2` · form factor · plugin `shearflow_polymers_lin`

| | |
|---|---|
| **Function** | `sasfit_ff_shearflow_lin_g2` |
| **Type** | form factor |
| **Plugin** | `shearflow_polymers_lin` |
| **SASfit menu** | shearflow_lin_g2 (group `ff_devel`, header `sasfit_shearflow_polymers_lin.h`) |
| **C source** | `src/plugins/shearflow_polymers_lin/sasfit_ff_shearflow_lin_g2.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[11], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Three-axis two-stage model {ref}`ff_shearflow_lin` with the shear frame rotated about its gradient axis by an angle
$\psi$ that follows a distribution expanded in Legendre polynomials $P_2$, $P_4$ about $\psi_0$, the frame tilted
by $\theta_0$.

## Sketch

:::{image} fig/ff_shearflow_lin_g2_sketch.svg
:alt: sketch of Linear polymer in shear flow, Legendre distribution of the frame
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

**Distribution of the Euler angle ψ** ($\varphi = 0$, $\vartheta = \theta_0$):

$$
I = \frac{I_0}{\pi}\int_0^\pi P\big(b(\psi), c(\psi), f_p\big)\,w(\psi-\psi_0)\,\mathrm d\psi,\qquad
w(t) = 1 + \tfrac52 P_2\,P_2(\cos t) + \tfrac92 P_4\,P_4(\cos t).
$$

The factors $(2l+1)/2$ are the normalisation of a distribution in $\cos t$ (measure $\sin t\,\mathrm dt$), but the
average is taken with $\mathrm dt$, where $\langle P_2(\cos t)\rangle = 1/4$ and $\langle P_4(\cos t)\rangle = 9/64$.
The integral is therefore divided by the mean of the weight,

$$
\frac1\pi\int_0^\pi w\,\mathrm dt = 1 + \tfrac58P_2 + \tfrac{81}{128}P_4 \;(>0\ \text{required}),
$$

so that $I(0) = I_0$. $w$ becomes negative for large $|P_2|$, $|P_4|$ (not checked).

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
| 8 | `psi_0` | ψ₀: centre of the distribution of the Euler angle ψ | deg | 0 | (-∞, ∞) |
| 9 | `P2` | P2: coefficient of P₂(cos(ψ − ψ₀)) | – | 0 | (-∞, ∞) |
| 10 | `P4` | P4: coefficient of P₄(cos(ψ − ψ₀)) | – | 0 | (-∞, ∞) |
| 11 | `varphi` | varphi: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 12 | `-` | not used | – |  | unused |
| 13 | `-` | not used | – |  | unused |
| 14 | `theta_0` | θ₀: Euler angle θ | deg | 0 | (-∞, ∞) |
| 15 | `I0` | forward scattering I(0) | [I] | 1 | [0, ∞) |

The plots and numbers below use the defaults with `P2` = 0.4.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_shearflow_lin_g2_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_shearflow_lin_g2_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_shearflow_lin_g2_weight.svg
:alt: Weight w(ψ − ψ₀) of the Euler angle ψ for some coefficients P2, P4.
:width: 560px

Weight w(ψ − ψ₀) of the Euler angle ψ for some coefficients P2, P4.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.200e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_shearflow_lin_g2")
p = f.defaults()[:16]  # [Rg, fp, alpha, beta, gamma, A, B, C, psi_0, P2, P4, varphi, -, -, theta_0, I0] = [10, 0.5, 1, 0.5, 1, 1, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 1]
p[9] = 0.4  # P2, as in the plots
p[11] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- Since 2026-12-19 I(0) = I₀; fits made before with P2, P4 ≠ 0 had I₀ scaled by 1 + 5P2/8 + 81P4/128.
- No amplitude and no volume function.
- Port notes: 128-point Gauss-Legendre over psi

## History

- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented. |f_p| > 1 and I₀ < 0 are rejected. The Legendre weight is divided by its mean 1 + 5P2/8 + 81P4/128 (before, I(0) = I₀ times this factor).

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_shearflow_lin`, {ref}`ff_shearflow_lin_g1`
