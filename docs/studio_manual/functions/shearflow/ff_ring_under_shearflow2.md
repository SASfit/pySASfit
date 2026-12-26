```{raw} latex
\clearpage
```

(ff_ring_under_shearflow2)=
# Ring polymer under shear flow (two-stage mean-square distance)

`ff_ring_under_shearflow2` · form factor · plugin `shearflow`

| | |
|---|---|
| **Function** | `sasfit_ff_ring_under_shearflow2` |
| **Type** | form factor |
| **Plugin** | `shearflow` |
| **SASfit menu** | Ring under ShearFlow2 (group `ff_devel`, header `sasfit_shearflow.h`) |
| **C source** | `src/plugins/shearflow/sasfit_ff_ring_under_shearflow2.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[8], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Ring version of the two-stage model {ref}`ff_polymer_under_shearflow2`: the contour of the ring is mapped onto a
piecewise linear path with one slope near the reference segment and another one in between.

## Sketch

:::{image} fig/ff_ring_under_shearflow2_sketch.svg
:alt: sketch of Ring polymer under shear flow (two-stage mean-square distance)
:width: 360px
:::

## Mathematics

**Geometry.** The rheo-SANS geometry of these functions is the flow–vorticity plane (the beam along the velocity
gradient, a Couette cell in the radial position): $\mathbf q = q(\cos\psi, \sin\psi)$ on the detector, the flow
direction at the angle $\theta_0$. $q_\parallel = q\cos(\psi-\theta_0)$ is the component along the flow,
$q_\perp = q\sin(\psi-\theta_0)$ the one along the vorticity axis. With $\Delta\theta_0 > 0$ the intensity is averaged
uniformly over flow directions $\theta_0 \pm \Delta\theta_0/2$ (a sector average, or a distribution of the local flow
direction).

**Form factor of a Gaussian chain** with $N$ segments, written with the mean-square distance of two segments
$n, m$ (Gaussian statistics, $\mu = |n-m|/N$):

$$
P(\mathbf q) = 2\int_0^1 (1-\mu)\,\exp\!\Big[-\tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle\Big]\,
\mathrm d\mu,\qquad \tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle = (qR_g)^2\,g(\mu,\psi).
$$

At rest $g = \mu$ and $P$ is the Debye function $D(x) = 2(e^{-x} - 1 + x)/x^2$, $x = (qR_g)^2$. The models below differ
in $g$.

**Ring version.** The position along the ring is mapped onto a piecewise linear path $t(x)$ with the slope $b$ on the
first and last fraction $f$ of the contour and $c$ in between,

$$
t(x) = s\begin{cases} b\,x & x \le f\\ b f + c(x-f) & f < x < 1-f\\ t_1 - b(1-x) & x \ge 1-f\end{cases},\qquad
s = \sqrt{\frac{b}{c + 2bf - 2cf}},\ t_1 = t(1),
$$

($b, c$ the reduced slopes $\alpha^2\cos^2 + \beta^2\sin^2$, $\gamma^2\cos^2 + \delta^2\sin^2$), and the ring exponent
$x(1-x)$ is replaced by $t(x)(t_1 - t(x))$:

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\exp\!\big[-2(qR_g)^2\,t(x)\big(t_1 - t(x)\big)\big]\mathrm dx .
$$

Without deformation $t(x) = x$ and the result is the Casassa ring with the radius of gyration $R_g$ (of the ring).
The path has kinks at $f$ and $1-f$, so $f \le 1/2$ is required.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the RING at rest | nm | 10 | [0, ∞) |
| 1 | `f` | contour fraction f with the first slope, at both ends of the path | – | 0.5 | [0, 1/2] |
| 2 | `alpha` | α: first slope along the flow | – | 1 | (-∞, ∞) |
| 3 | `beta` | β: first slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 4 | `gamma` | γ: second slope along the flow | – | 1 | (-∞, ∞) |
| 5 | `delta` | δ: second slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 6 | `I0` | forward scattering I(0) | [I] | 1 | (-∞, ∞) |
| 7 | `theta_0` | θ₀: flow direction on the detector, from the horizontal | deg | 0 | (-∞, ∞) |
| 8 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 9 | `Delta_theta_0` | Δθ₀: full opening angle of the average over flow directions (0: none) | deg | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `f not in [0, 1/2]`

The plots and numbers below use the defaults with `f` = 0.3.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ring_under_shearflow2_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_ring_under_shearflow2_cuts.svg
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

f = ports.get("ff_ring_under_shearflow2")
p = f.defaults()[:10]  # [Rg, f, alpha, beta, gamma, delta, I0, theta_0, psi, Delta_theta_0] = [10, 0.5, 1, 0.5, 1, 0.5, 1, 0, 0, 0]
p[1] = 0.3  # f, as in the plots
p[8] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- The default f = 0.5 makes the middle stage vanish (only α, β act); the plots use f = 0.3.
- No amplitude and no volume function.
- Port notes: C: sector integral not divided by its width, 1/0 for Δθ0=0 (c_compat)

## History

- 2026-11-17: the sector integral was not divided by its width; Δθ₀ = 0 divided by 0.
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented. f outside [0, 1/2] is rejected (the path was not defined).

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
3. Stephanou, P. S. (2019). Static structure factor of ring polymers under shear flow based on the Rouse model. Private communication.
4. Tsolou, G., Stratikis, N., Baig, C., Stephanou, P. S. & Mavrantzas, V. G. (2010). Melt Structure and Dynamics of Unentangled Polyethylene Rings: Rouse Theory, Atomistic Molecular Dynamics Simulation, and Comparison with the Linear Analogues. Macromolecules 43, 10692–10713. [doi:10.1021/ma1017555](https://doi.org/10.1021/ma1017555)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_polymer_under_shearflow2`, {ref}`ff_ring_under_shearflow`, {ref}`ff_ringpolymerCasassa`
