```{raw} latex
\clearpage
```

(ff_polymer_under_shearflow1)=
# Polymer under shear flow (power-law deformation)

`ff_polymer_under_shearflow1` · form factor · plugin `shearflow`

| | |
|---|---|
| **Function** | `sasfit_ff_polymer_under_shearflow1` |
| **Type** | form factor |
| **Plugin** | `shearflow` |
| **SASfit menu** | Polymer under ShearFlow1 (group `ff_devel`, header `sasfit_shearflow.h`) |
| **C source** | `src/plugins/shearflow/sasfit_ff_polymer_under_shearflow1.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[2], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Chain in shear flow with an empirical power-law deformation $\mu^\xi$ of the mean-square segment distances, with
separate amplitudes along the flow and the vorticity (Korolkovas et al. 2019). $\xi$ interpolates between affine
($\xi = 1$) and Rouse-like ($\xi = 2$) deformation.

## Sketch

:::{image} fig/ff_polymer_under_shearflow1_sketch.svg
:alt: sketch of Polymer under shear flow (power-law deformation)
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

**Empirical power-law deformation** (Korolkovas et al. 2019, sect. 4). The deformation of the mean-square distance is
written as a power of the contour separation,

$$
g(\mu,\psi) = \mu + \mu^{\xi}\,k(\psi),\qquad
k(\psi) = \operatorname{sgn}(B_x)\,B_x^2\cos^2\psi + \operatorname{sgn}(B_z)\,B_z^2\sin^2\psi ,
$$

$\psi$ measured from the flow direction. $\xi = 1$ is an affine deformation (a rubber: the coil and all its sub-coils
are stretched by the same factor), $\xi = 2$ the Rouse result for $\mu \ll 1$ (the local structure is not deformed);
Korolkovas et al. found $\xi \approx 1.19$ for an entangled melt at Wi = 30. $B_x > 0$ stretches along the flow,
$B_z < 0$ compresses along the vorticity; $B \ge -1$ keeps $g \ge 0$ for $\xi = 1$.

$$
\frac{I}{I_0} = 2\int_0^1 (1-\mu)\,\exp\!\big[-(qR_g)^2\big(\mu + \mu^\xi k(\psi)\big)\big]\,\mathrm d\mu .
$$

**Limits.** $I(0) = I_0$; for $\xi = 1$ the result is the Debye function of $(qR_g)^2(1+k)$, i.e. an affinely stretched
coil with $R_{g,\parallel}^2 = R_g^2(1 + \operatorname{sgn}(B_x)B_x^2)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g (see the mathematics for the ring) | nm | 10 | [0, ∞) |
| 1 | `I0` | forward scattering I(0) | [I] | 1 | (-∞, ∞) |
| 2 | `psi` | ψ: direction of q on the detector, from the flow direction (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 3 | `xi` | deformation exponent ξ (1 affine, 2 Rouse) | – | 1.5 | [1, 2] |
| 4 | `Bx` | B_x: deformation amplitude along the flow | – | 0.5 | [−1, ∞) |
| 5 | `Bz` | B_z: deformation amplitude along the vorticity | – | 0 | [−1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polymer_under_shearflow1_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_polymer_under_shearflow1_cuts.svg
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

f = ports.get("ff_polymer_under_shearflow1")
p = f.defaults()[:6]  # [Rg, I0, psi, xi, Bx, Bz] = [10, 1, 0, 1.5, 0.5, 0]
p[2] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- ψ is measured from the flow direction (no separate θ₀) and there is no sector average.
- No amplitude and no volume function.
- Port notes: old C: psi from p[7], no I0 (c_compat)

## History

- 2026-11-17: ψ was read from p[7] (the parameter list has it at p[2]), so the function was isotropic; I₀ was not applied.
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented.

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ring_under_shearflow1`, {ref}`ff_polymer_under_shearflow`, {ref}`ff_polymer_under_shearflow2`
