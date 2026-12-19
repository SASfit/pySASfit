```{raw} latex
\clearpage
```

(ff_polymer_under_shearflow2)=
# Polymer under shear flow (two-stage mean-square distance)

`ff_polymer_under_shearflow2` · form factor · plugin `shearflow`

| | |
|---|---|
| **Function** | `sasfit_ff_polymer_under_shearflow2` |
| **Type** | form factor |
| **Plugin** | `shearflow` |
| **SASfit menu** | Polymer under ShearFlow2 (group `ff_devel`, header `sasfit_shearflow.h`) |
| **C source** | `src/plugins/shearflow/sasfit_ff_polymer_under_shearflow2.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[8], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Chain in shear flow whose mean-square segment distance is approximated by two straight lines (Korolkovas et al.
2019): one pair of deformation slopes for the small sub-coils, another for the large ones, each with a component along
the flow and along the vorticity. Closed form; sector average built in.

## Sketch

:::{image} fig/ff_polymer_under_shearflow2_sketch.svg
:alt: sketch of Polymer under shear flow (two-stage mean-square distance)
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

**Two-stage mean-square distance** (Korolkovas et al. 2019, eqs. 17–20). The unknown $g(\mu)$ is approximated by two
straight lines with a kink at the contour fraction $f$:

$$
\tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle =
\begin{cases} b\,\mu & \mu < f\\ b f + c\,(\mu - f) & \mu > f\end{cases},\qquad
\begin{aligned} b &= (qR_g)^2\big[\alpha^2\cos^2(\psi-\theta_0) + \beta^2\sin^2(\psi-\theta_0)\big]\\
c &= (qR_g)^2\big[\gamma^2\cos^2(\psi-\theta_0) + \delta^2\sin^2(\psi-\theta_0)\big]\end{aligned}
$$

$\alpha, \beta$ describe the deformation of the small sub-coils (high $q$), $\gamma, \delta$ that of the large ones (low
$q$); Korolkovas et al. found $\gamma/\delta \approx 1.86$ and $\alpha/\beta \approx 1.03$ at Wi = 30. The integral is
elementary:

$$
P(b,c,f) = 2f\big[E_1(bf) - f\,E_2(bf)\big] + 2e^{-bf}(1-f)^2\big[E_1(cL) - E_2(cL)\big],\qquad L = 1-f,
$$

$$
E_1(z) = \frac{1-e^{-z}}{z},\qquad E_2(z) = \int_0^1 t\,e^{-zt}\,\mathrm dt = \frac{1 - e^{-z}(1+z)}{z^2}
$$

(power series for $|z| < 0.1$), and $I = I_0\,P$ averaged over the sector. $\alpha=\beta=\gamma=\delta=1$ gives the
Debye function for every $f$; $f = 1$ uses only $\alpha, \beta$ (an affinely deformed coil).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g at rest | nm | 10 | [0, ∞) |
| 1 | `f` | contour fraction f of the slope change | – | 0.5 | [0, 1] |
| 2 | `alpha` | α: first slope along the flow | – | 1 | (-∞, ∞) |
| 3 | `beta` | β: first slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 4 | `gamma` | γ: second slope along the flow | – | 1 | (-∞, ∞) |
| 5 | `delta` | δ: second slope along the vorticity | – | 0.5 | (-∞, ∞) |
| 6 | `I0` | forward scattering I(0) | [I] | 1 | (-∞, ∞) |
| 7 | `theta_0` | θ₀: flow direction on the detector, from the horizontal | deg | 0 | (-∞, ∞) |
| 8 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 9 | `Delta_theta_0` | Δθ₀: full opening angle of the average over flow directions (0: none) | deg | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polymer_under_shearflow2_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_polymer_under_shearflow2_cuts.svg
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

f = ports.get("ff_polymer_under_shearflow2")
p = f.defaults()[:10]  # [Rg, f, alpha, beta, gamma, delta, I0, theta_0, psi, Delta_theta_0] = [10, 0.5, 1, 0.5, 1, 0.5, 1, 0, 0, 0]
p[8] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- f is the contour fraction (ν in the notation of Korolkovas et al., N₁/N).
- No amplitude and no volume function.
- Port notes: exact two-stage formula; C loses digits for small q

## History

- 2026-11-17: the sector average was halved and taken over θ₀ ± Δθ₀/4 instead of ± Δθ₀/2, Δθ₀ = 0 divided by 0; the two-stage formula lost digits for small q (10⁻⁵ at qR_g = 0.005) and was 0/0 at q = 0 (closed form with E₁, E₂ now).
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented.

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ring_under_shearflow2`, {ref}`ff_shearflow_lin`, {ref}`ff_polymer_under_shearflow`
