```{raw} latex
\clearpage
```

(ff_tetrahedra__opo_random_)=
(ff_tetrahedra__opo_)=
# Triangular pyramid / frustum (tetrahedron) (oriented primitive object)

`ff_tetrahedra__opo_` · form factor · plugin `oriented_primitive_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_tetrahedra__opo_`, `sasfit_ff_tetrahedra__opo_random_`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `oriented_primitive_objects` |
| **SASfit menu** | Tetrahedron (OPO) (group `ff_plugins_oriented_primitive_objects`, header `sasfit_oriented_primitive_objects.h`) |
| **C source** | `src/plugins/oriented_primitive_objects/sasfit_ff_tetrahedra__opo_.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[17], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Triangular pyramid / frustum (tetrahedron) with the equilateral triangle of side 2 as base (scaled by a and b = μa), height H/R·νa, side faces inclined by the tilt angle; fixed orientation. The companion function `ff_tetrahedra__opo_random_` averages over all orientations.

## Sketch

:::{figure} fig/sasfit_oriented_primitive_opbjects_tetrahedron.png
:alt: Triangular frustum
:width: 520px

Triangular frustum: height H, base 2R, tilt α. (Figure from the SASfit manual.)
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

**Frustum.** The unit shape is a frustum of height $H$ over the base $S$ in the plane $z = 0$:

$$
F_1(\hat{\mathbf Q}) = \int_0^H r(z)^2\, \hat S\big(r(z)\,\hat Q_1, r(z)\,\hat Q_2\big)\, e^{i\hat Q_3 z}\,\mathrm dz,\qquad
r(z) = 1 - k\,z\cot(\text{tilt}),
$$

with the 2D Fourier transform $\hat S$ of the base (polygons by the edge formula of the divergence theorem) and
$k = 1$ ($k = \sqrt3$ for the triangle). The apex is reached for $H = \tan(\text{tilt})/k$, which is the largest
allowed height; tilt = 90° gives a prism. The amplitude is complex (no centre of symmetry); the intensity uses
$|F|^2$. The base is centred at the origin, so the centre of mass is not at the origin (this only changes the phase).

Here the base $S$ is the equilateral triangle of side 2. A regular tetrahedron is obtained for tilt = atan(2√2) = 70.53° and H/R = tan(tilt)/√3 = 1.633 (apex).

**Random orientation.** The companion function `ff_tetrahedra__opo_random_` (same parameters; the Euler angles and ψ are not used)
averages the intensity over all directions of $\mathbf Q$,

$$
I(q) = \big\langle |F(q\,\hat{\mathbf n})|^2 \big\rangle_{{\hat{\mathbf n}\in S^2}},
$$

with Gauss–Legendre nodes in $\cos\theta$ and equidistant nodes in $\varphi$ (on a hemisphere, $|F(-\mathbf Q)| =
|F(\mathbf Q)|$; on an octant for objects with three mirror planes); the number of nodes grows with $q$ times the
object size. Its curve for the default parameters is shown below the 2D maps.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | semi-axis / size a (see the unit shape) | nm | 10 | (0, ∞) |
| 1 | `ea_x` | x component of the axis vector e_a | – | 1 | (-∞, ∞) |
| 2 | `ea_y` | y component of e_a | – | 0 | (-∞, ∞) |
| 3 | `ea_z` | z component of e_a | – | 0 | (-∞, ∞) |
| 4 | `mu=b/a` | μ = b/a: scale along e_b relative to a | – | 1 | (0, ∞) |
| 5 | `eb_x` | x component of the axis vector e_b | – | 0 | (-∞, ∞) |
| 6 | `eb_y` | y component of e_b | – | 1 | (-∞, ∞) |
| 7 | `eb_z` | z component of e_b | – | 0 | (-∞, ∞) |
| 8 | `nu=c/a` | ν = c/a: scale along e_c relative to a | – | 1 | (0, ∞) |
| 9 | `ec_x` | x component of the axis vector e_c | – | 0 | (-∞, ∞) |
| 10 | `ec_y` | y component of e_c | – | 0 | (-∞, ∞) |
| 11 | `ec_z` | z component of e_c | – | 1 | (-∞, ∞) |
| 12 | `eta_p` | scattering length density of the particle | [η] | 1 | (-∞, ∞) |
| 13 | `eta_m` | scattering length density of the matrix | [η] | 0 | (-∞, ∞) |
| 14 | `alpha` | yaw α: rotation about z (applied last) | deg | 0 | (-∞, ∞) |
| 15 | `beta` | pitch β: rotation about y | deg | 0 | (-∞, ∞) |
| 16 | `gamma` | roll γ: rotation about x (applied first) | deg | 0 | (-∞, ∞) |
| 17 | `psi` | ψ: direction of q on the detector, from q_x towards q_y | deg | 0 | (-∞, ∞) |
| 18 | `tilt` | tilt: angle between the base and the side faces (90°: prism) | deg | 60 | (0°, 180°) |
| 19 | `H_R` | H/R: height of the frustum in units of the base 'radius' (scaled by c = ν a) | – | 0.5 | [0, tan(tilt)] |

Conditions between parameters (checked before evaluation):

- vectors e_a, e_b, e_c must not vanish and must be linearly independent
- error if `H/R > tan(TILT)/sqrt(3)`

The plots and numbers below use the defaults with `tilt` = 70.53, `H_R` = 1.633.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_tetrahedra__opo__map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_tetrahedra__opo__cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_tetrahedra__opo__random.svg
:alt: `ff_tetrahedra__opo_random_`
:width: 560px

`ff_tetrahedra__opo_random_`: orientation average of the same object (default parameters, with the plot parameters of the maps).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 8.889e+05 | evaluated at q = 1.000e-04, ψ = 0 |
| V (volume function `_v`) | 942.8 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_tetrahedra__opo_")
p = f.defaults()[:20]  # [a, ea_x, ea_y, ea_z, mu=b/a, eb_x, eb_y, eb_z, nu=c/a, ec_x, ec_y, ec_z, eta_p, eta_m, alpha, beta, gamma, psi, tilt, H_R] = [10, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 60, 0.5]
p[18] = 70.53  # tilt, as in the plots
p[19] = 1.633  # H_R, as in the plots
p[17] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Error if H/R > tan(tilt) (beyond the apex, /√3 for the triangle).

## History

- 2026-11-28: polygon transforms by the edge formula instead of the case distinctions of the C code.

## References

1. Wuttke, J. (2017/2021). Numerically stable form factor of any polygon and polyhedron. arXiv:1703.00255; J. Appl. Cryst. 54, 580–587. [doi:10.1107/S1600576721001461](https://doi.org/10.1107/S1600576721001461)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder_opo`, `ff_ba_plat_tetrahedron`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_tetrahedra__opo_random_` with a = E/2, tilt = atan(2√2), $H/R = 2\sqrt2/\sqrt3$ is the regular tetrahedron `ff_ba_plat_tetrahedron` of edge E.

The same model in other packages:

- SasView `tetrahedron` (for `ff_tetrahedra__opo_random_`): regular tetrahedron, edge = √(8/3) × circumradius; sasmodels' quadrature is 2·10⁻⁴ off at high q
