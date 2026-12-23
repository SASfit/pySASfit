```{raw} latex
\clearpage
```

(ff_cylinder_opo_random)=
(ff_cylinder_opo_azimuthal_avg)=
(ff_cylinder_opo)=
# Cylinder (oriented primitive object)

`ff_cylinder_opo` · form factor · plugin `oriented_primitive_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_cylinder_opo`, `sasfit_ff_cylinder_opo_random`, `sasfit_ff_cylinder_opo_azimuthal_avg`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `oriented_primitive_objects` |
| **SASfit menu** | cylinder (OPO) (group `ff_plugins_oriented_primitive_objects`, header `sasfit_oriented_primitive_objects.h`) |
| **C source** | `src/plugins/oriented_primitive_objects/sasfit_ff_cylinder_opo.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[17], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Cylinder with elliptical cross-section (semi-axes $a$ and $b = \mu a$) and half length $c = \nu a$, with a fixed
orientation in the lab frame. The intensity depends on the direction of $\mathbf q$ on the detector, so this is a
2D model for aligned samples (flow, magnetic or electric field, stretched films). The companion function
`ff_cylinder_opo_random` averages $|F|^2$ over all orientations.

## Sketch

:::{image} fig/ff_cylinder_opo_sketch.svg
:alt: sketch of Cylinder (oriented primitive object)
:width: 360px
:::

:::{figure} fig/ff_cylinder_opo_euler.svg
:alt: Euler angles
:width: 600px

Euler angles: T = R_z(α) R_y(β) R_x(γ) turns the object first by the roll γ about the lab x axis, then by the pitch β about the lab y axis, then by the yaw α about the lab z axis (beam), shown for γ = 40°, β = 60°, α = 45° and an elliptical cylinder with b = a/2, c = 2a. The grey outline is the orientation before each step; the arrows show positive angles (right-hand rule).
:::

## Mathematics

**Geometry.** Every object of the plugin is a *unit shape* $\Omega_1$ that is stretched along three axis vectors and
rotated. The axis vectors $\mathbf e_a, \mathbf e_b, \mathbf e_c$ (normalised internally) and the semi-axes
$a$, $b = \mu a$, $c = \nu a$ form the matrix

$$
D^{-1} = \left[\,a\,\mathbf e_a,\; b\,\mathbf e_b,\; c\,\mathbf e_c\,\right] \quad\text{(columns)},
$$

which is then rotated by the yaw–pitch–roll matrix $T = R_z(\alpha)\,R_y(\beta)\,R_x(\gamma)$ (angles in
degrees, convention Z1-Y2-X3), with the rotations about the lab axes

$$
R_x(\gamma) = \begin{pmatrix} 1 & 0 & 0\\ 0 & \cos\gamma & -\sin\gamma\\ 0 & \sin\gamma & \cos\gamma \end{pmatrix},\qquad
R_y(\beta) = \begin{pmatrix} \cos\beta & 0 & \sin\beta\\ 0 & 1 & 0\\ -\sin\beta & 0 & \cos\beta \end{pmatrix},
$$

$$
R_z(\alpha) = \begin{pmatrix} \cos\alpha & -\sin\alpha & 0\\ \sin\alpha & \cos\alpha & 0\\ 0 & 0 & 1 \end{pmatrix}.
$$

$T$ acts on the axis vectors ($\mathbf e_i \to T\mathbf e_i$): first the **roll** $\gamma$ about the lab $x$ axis, then the
**pitch** $\beta$ about the lab $y$ axis, then the **yaw** $\alpha$ about the lab $z$ axis (the beam). All three turn
about the fixed lab axes, and a positive angle turns counter-clockwise seen from the tip of the axis (right-hand
rule). The same orientation is obtained with the intrinsic sequence yaw $\alpha$ about $z$, pitch $\beta$ about the
new $y'$, roll $\gamma$ about the new $x''$. The figure below the sketch shows the three steps. In the lab frame of pySASfit the beam is along $z$ and the scattering vector on the detector is
$\mathbf Q = q\,(\cos\psi, \sin\psi, 0)$. The unit shape is evaluated at

$$
\hat Q_i = s_i\, (T\mathbf e_i)\cdot\mathbf Q, \qquad s = (a, b, c),
$$

and the amplitude and intensity are

$$
F(\mathbf Q) = (\eta_p - \eta_m)\, \det D^{-1}\; F_1(\hat{\mathbf Q}), \qquad I(\mathbf Q) = |F(\mathbf Q)|^2 ,
$$

with $F_1(\hat{\mathbf Q}) = \int_{\Omega_1} e^{i\hat{\mathbf Q}\cdot\mathbf r}\,\mathrm d^3r$ the Fourier transform of
the unit shape. The volume is $V = |\det D^{-1}|\, V_1$ ($= abc\,V_1$ for orthonormal axis vectors).

**Unit shape.** For the cylinder, $\Omega_1$ is the cylinder of radius 1 and half length 1 along the third axis,
$V_1 = 2\pi$:

$$
F_1(\hat{\mathbf Q}) = 4\pi\, \frac{\sin \hat Q_3}{\hat Q_3}\, \frac{J_1(\hat Q_\perp)}{\hat Q_\perp},
\qquad \hat Q_\perp = \sqrt{\hat Q_1^2 + \hat Q_2^2}.
$$

So $V = 2\pi a b c = 2\pi\mu\nu\, a^3$ (cylinder length $2c$) and $I(0) = (\eta_p-\eta_m)^2 V^2$.

With the default axis vectors ($\mathbf e_a, \mathbf e_b, \mathbf e_c$ = $x, y, z$) and zero angles the cylinder
axis is along the beam: the pattern is isotropic and shows the $J_1$ oscillations of the cross-section only. A
pitch of $\beta = 90°$ turns the axis into $x$; the intensity is then elongated along $q_y$, perpendicular to the
cylinder axis.
**Companion functions.** `ff_cylinder_opo_random` (same parameters, Euler angles and ψ unused) averages $|F|^2$ over
all directions of $\mathbf Q$ (octant of the sphere, Gauss–Legendre). `ff_cylinder_opo_azimuthal_avg` keeps the
orientation and averages the oriented intensity over the detector azimuth,
$I(q) = \frac1\pi\int_{-\pi/2}^{\pi/2} I(q, \psi)\,\mathrm d\psi$ (the radial average of the 2D pattern; p[17]
is not used). Both are shown below the 2D maps.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | semi-axis a: radius of the cross-section along e_a | nm | 10 | (0, ∞) |
| 1 | `ea_x` | x component of the axis vector e_a | – | 1 | (-∞, ∞) |
| 2 | `ea_y` | y component of e_a | – | 0 | (-∞, ∞) |
| 3 | `ea_z` | z component of e_a | – | 0 | (-∞, ∞) |
| 4 | `mu=b/a` | ratio b/a of the cross-section semi-axes | – | 1 | (0, ∞) |
| 5 | `eb_x` | x component of the axis vector e_b | – | 0 | (-∞, ∞) |
| 6 | `eb_y` | y component of e_b | – | 1 | (-∞, ∞) |
| 7 | `eb_z` | z component of e_b | – | 0 | (-∞, ∞) |
| 8 | `nu=c/a` | ratio c/a: half length of the cylinder in units of a | – | 1 | (0, ∞) |
| 9 | `ec_x` | x component of the cylinder axis e_c | – | 0 | (-∞, ∞) |
| 10 | `ec_y` | y component of e_c | – | 0 | (-∞, ∞) |
| 11 | `ec_z` | z component of e_c | – | 1 | (-∞, ∞) |
| 12 | `eta_p` | scattering length density of the particle | [η] | 1 | (-∞, ∞) |
| 13 | `eta_m` | scattering length density of the matrix | [η] | 0 | (-∞, ∞) |
| 14 | `alpha` | yaw: rotation about z (applied last) | deg | 0 | (-∞, ∞) |
| 15 | `beta` | pitch: rotation about y | deg | 0 | (-∞, ∞) |
| 16 | `gamma` | roll: rotation about x (applied first) | deg | 0 | (-∞, ∞) |
| 17 | `psi` | ψ: direction of q on the detector, from q_x towards q_y | deg | 0 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- vectors e_a, e_b, e_c must not vanish and must be linearly independent

The plots and numbers below use the defaults with `nu=c/a` = 4.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_cylinder_opo_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_cylinder_opo_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_cylinder_opo_random.svg
:alt: `ff_cylinder_opo_random` (black) and `ff_cylinder_opo_azimuthal_avg` for β = 90° (axis ⊥ beam, blue), c/a = 4.
:width: 560px

`ff_cylinder_opo_random` (black) and `ff_cylinder_opo_azimuthal_avg` for β = 90° (axis ⊥ beam, blue), c/a = 4.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.317e+08 | evaluated at q = 1.000e-04, ψ = 0 |
| V (volume function `_v`) | 2.513e+04 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_cylinder_opo")
p = f.defaults()[:18]  # [a, ea_x, ea_y, ea_z, mu=b/a, eb_x, eb_y, eb_z, nu=c/a, ec_x, ec_y, ec_z, eta_p, eta_m, alpha, beta, gamma, psi] = [10, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0]
p[8] = 4  # nu=c/a, as in the plots
p[17] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- The sketch shows the orientation α = 45°, β = 60° to make the axes visible; the maps list their angles.
- The axis vectors need not be orthogonal (sheared objects), but they must be linearly independent.
- ψ is the detector azimuth of the pySASfit frame (docs/conventions.md); the 2D map of pySASstudio sets it for every pixel.

## History

- 2026-12-10: b and c are given as ratios μ = b/a and ν = c/a for all objects of the plugin.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_parallelepiped_opo`, {ref}`ff_ellipsoid_opo`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cylinder_opo_random` is {ref}`ff_cylinder` with R = a, L = 2νa.
