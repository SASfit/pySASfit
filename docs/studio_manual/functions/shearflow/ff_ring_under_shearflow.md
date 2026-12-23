```{raw} latex
\clearpage
```

(ff_ring_under_shearflow)=
# Ring polymer under shear flow (Rouse, Weissenberg number)

`ff_ring_under_shearflow` · form factor · plugin `shearflow`

| | |
|---|---|
| **Function** | `sasfit_ff_ring_under_shearflow` |
| **Type** | form factor |
| **Plugin** | `shearflow` |
| **SASfit menu** | Ring under ShearFlow (group `ff_devel`, header `sasfit_shearflow.h`) |
| **C source** | `src/plugins/shearflow/sasfit_ff_ring_under_shearflow.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[5], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Ring polymer in steady shear flow (flow–vorticity plane): the ring version of the Rouse model in
{ref}`ff_polymer_under_shearflow`, with the Rouse modes of a closed chain and excluded volume after Bensafi et al.

## Sketch

:::{image} fig/ff_ring_under_shearflow_sketch.svg
:alt: sketch of Ring polymer under shear flow (Rouse, Weissenberg number)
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

**Rouse ring in steady shear.** For a ring the distance of two segments depends only on their separation $x$ along
the contour. At rest, $\langle r^2\rangle \propto x(1-x)$ (Casassa 1965), with excluded volume
$\langle r^2\rangle \propto (x(1-x))^{2\nu}$ (Bensafi et al. 2000). The shear term of the Rouse modes of a ring
(periodic modes $\cos 2\pi p n/N$, $\tau_p \propto p^{-2}$) is the sum
$\sum_p (1-\cos 2\pi p x)/p^6$, a polynomial (Bernoulli polynomial $B_6$) that can be written with
$m = x(1-x)$ as $m^2 + 2m^3$ up to a factor. With $\mu = (x(1-x))^{2\nu}$:

$$
\frac{I}{I_0} = 2\int_0^{1/2}\exp\!\Big[-\frac{(qR_g)^2}{6K_\varepsilon}\Big(\mu
+ \frac{\pi^4}{1440}\big(\mathrm{Wi}\cos(\psi-\theta_0)\big)^2(\mu^2 + 2\mu^3)\Big)\Big]\mathrm dx,\qquad
K_\varepsilon = \frac{\Gamma(2+\varepsilon)\Gamma(3+\varepsilon)}{\Gamma(5+2\varepsilon)},\ \varepsilon = 2\nu - 1,
$$

averaged over the sector as above. $R_g$ is the radius of gyration of the **ring**; $\nu = 1/2$, $\mathrm{Wi} = 0$ give
the Casassa ring (exponent $2(qR_g)^2\,x(1-x)$, $K_0 = 1/12$).

For the ring the polynomial $m^2 + 2m^3$ with $m = x(1-x)$ equals $2(x^2/2 - 5x^4/2 + 3x^5 - x^6)$, which is the
$x$-dependent part of $B_6(x)$: the form follows from the mode sum without the positional average needed for the
linear chain (checked for this sheet). The prefactor $\pi^4/1440$ fixes the definition of Wi for the ring.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the RING at rest | nm | 10 | [0, ∞) |
| 1 | `Wi` | Weissenberg number Wi = shear rate × longest Rouse time τ₁ | – | 1 | [0, ∞) |
| 2 | `nu` | Flory exponent ν (1/2 θ solvent, 0.588 good solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(0) | [I] | 1 | (-∞, ∞) |
| 4 | `theta_0` | θ₀: flow direction on the detector, from the horizontal | deg | 0 | (-∞, ∞) |
| 5 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 6 | `Delta_theta_0` | Δθ₀: full opening angle of the average over flow directions (0: none) | deg | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ring_under_shearflow_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_ring_under_shearflow_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_ring_under_shearflow_kratky_wi.svg
:alt: Kratky plot along the flow (solid) and the vorticity (dashed) for several Weissenberg numbers (ν = 1/2)
:width: 560px

Kratky plot along the flow (solid) and the vorticity (dashed) for several Weissenberg numbers (ν = 1/2): the vorticity curves coincide with the one at rest.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.200e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ring_under_shearflow")
p = f.defaults()[:7]  # [Rg, Wi, nu, I0, theta_0, psi, Delta_theta_0] = [10, 1, 0.5, 1, 0, 0, 0]
p[5] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- The ring is stretched much less than the linear chain at the same Wi (π⁴/1440 instead of π⁴/180; Wi refers to the longest Rouse time of the ring).
- No amplitude and no volume function.
- Port notes: C: sector ±Δθ0/4 (c_compat)

## History

- 2026-11-17: the sector average was halved and taken over θ₀ ± Δθ₀/4 instead of ± Δθ₀/2, Δθ₀ = 0 divided by 0; the two-stage formula lost digits for small q (10⁻⁵ at qR_g = 0.005) and was 0/0 at q = 0 (closed form with E₁, E₂ now).
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented.

## References

1. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
2. Bensafi, A., Maschke, U. & Benmouna, M. (2000). Cyclic polymers in good solvents. Polym. Int. 49, 175–183. [doi:10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M](https://doi.org/10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M)
3. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
4. Rouse, P. E. (1953). A theory of the linear viscoelastic properties of dilute solutions of coiling polymers. J. Chem. Phys. 21, 1272–1280. [doi:10.1063/1.1699180](https://doi.org/10.1063/1.1699180)
5. Stephanou, P. S. (2019). Static structure factor of ring polymers under shear flow based on the Rouse model. Private communication.
6. Tsolou, G., Stratikis, N., Baig, C., Stephanou, P. S. & Mavrantzas, V. G. (2010). Melt Structure and Dynamics of Unentangled Polyethylene Rings: Rouse Theory, Atomistic Molecular Dynamics Simulation, and Comparison with the Linear Analogues. Macromolecules 43, 10692–10713. [doi:10.1021/ma1017555](https://doi.org/10.1021/ma1017555)
7. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_polymer_under_shearflow`, {ref}`ff_ring_under_shearflow1`, {ref}`ff_ring_under_shearflow2`, {ref}`ff_ringpolymerBMB`, {ref}`ff_ringpolymerCasassa`
