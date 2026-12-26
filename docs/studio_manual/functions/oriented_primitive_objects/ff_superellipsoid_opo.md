```{raw} latex
\clearpage
```

(ff_superellipsoid_opo_random)=
(ff_superellipsoid_opo)=
# Superellipsoid (oriented primitive object)

`ff_superellipsoid_opo` · form factor · plugin `oriented_primitive_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_superellipsoid_opo`, `sasfit_ff_superellipsoid_opo_random`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `oriented_primitive_objects` |
| **SASfit menu** | super ellipsoid (OPO) (group `ff_plugins_oriented_primitive_objects`, header `sasfit_oriented_primitive_objects.h`) |
| **C source** | `src/plugins/oriented_primitive_objects/sasfit_ff_superellipsoid_opo.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[17], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07 (the C code integrates numerically with SASfit's precision setting). |

## Description

Superellipsoid (Barr): an ellipsoid with adjustable squareness of the cross-section (ε₂) and of the profile (ε₁), fixed orientation. The companion function `ff_superellipsoid_opo_random` averages over all orientations.

## Sketch

:::{figure} fig/sasfit_supershapes_superquadric111_01_01.png
:alt: Superellipsoid with small exponents (cube-like)
:width: 240px

Superellipsoid with small exponents (cube-like). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_supershapes_superquadric321_1_4.png
:alt: Superellipsoid with a 
:width: 300px

Superellipsoid with a : b : c = 3 : 2 : 1 and a large second exponent. (Figure from the SASfit manual.)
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

**Unit shape.** Barr's superellipsoid

$$
\big(|x|^{2/ε₂} + |y|^{2/ε₂}\big)^{ε₂/ε₁} + |z|^{2/ε₁} \le 1,
$$

$$
F_1(\hat{\mathbf Q}) = \iint 2\cos(\hat Q_1 x + \hat Q_2 y)\; w\,\frac{\sin(\hat Q_3 w)}{\hat Q_3 w}\,\mathrm dx\,\mathrm dy,
\qquad w = \Big(1 - \big(|x|^{2/ε₂} + |y|^{2/ε₂}\big)^{ε₂/ε₁}\Big)^{ε₁/2},
$$

over the superellipse cross-section, by tanh-sinh quadrature. ε₂ = ε₁ = 1 is the ellipsoid,
small exponents approach a box.

**Random orientation.** The companion function `ff_superellipsoid_opo_random` (same parameters; the Euler angles and ψ are not used)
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
| 18 | `eps_2` | ε₂: squareness of the cross-section (1 ellipse, → 0 square, 2 rhombus) | – | 1 | (0, ∞) |
| 19 | `eps_1` | ε₁: squareness along e_c (1 ellipse, → 0 square) | – | 1 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- vectors e_a, e_b, e_c must not vanish and must be linearly independent

The plots and numbers below use the defaults with `eps_2` = 0.3, `eps_1` = 0.3.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_superellipsoid_opo_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_superellipsoid_opo_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_superellipsoid_opo_random.svg
:alt: `ff_superellipsoid_opo_random`
:width: 560px

`ff_superellipsoid_opo_random`: orientation average of the same object (default parameters, with the plot parameters of the maps).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.383e+07 | evaluated at q = 1.000e-04, ψ = 0 |
| V (volume function `_v`) | 7337 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_superellipsoid_opo")
p = f.defaults()[:20]  # [a, ea_x, ea_y, ea_z, mu=b/a, eb_x, eb_y, eb_z, nu=c/a, ec_x, ec_y, ec_z, eta_p, eta_m, alpha, beta, gamma, psi, eps_2, eps_1] = [10, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 1]
p[18] = 0.3  # eps_2, as in the plots
p[19] = 0.3  # eps_1, as in the plots
p[17] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- ff_superellipsoid_opo and ff_superquadrics_opo compute the same shape (two parameter names for the same exponents).

## References

1. Barr, A. H. (1981). Superquadrics and angle-preserving transformations. IEEE Comput. Graph. Appl. 1, 11–23. [doi:10.1109/MCG.1981.1673799](https://doi.org/10.1109/MCG.1981.1673799)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder_opo`, {ref}`ff_ellipsoid_opo_random`, {ref}`ff_superquadrics_opo_random`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_superellipsoid_opo_random` with ε₁ = ε₂ = 1 is {ref}`ff_ellipsoid_opo_random`.
- {ref}`ff_superquadrics_opo_random` is {ref}`ff_superellipsoid_opo_random` with p = ε₂, q = ε₁.

The same model in other packages:

- SasView `superball` (for `ff_superellipsoid_opo_random`): ε₁ = ε₂ = 1/p, a = L/2; sasmodels' fixed orientation quadrature is 2–7·10⁻³ off at qL ≈ 20 (also for p = 1, the sphere)
- pySCAtter `Superball` (for `ff_superellipsoid_opo_random`): ε₁ = ε₂ = 2/p (pySCAtter's p = 2 is the sphere); the default tables are 4·10⁻³ off in the minima at qR ≈ 14
- pySCAtter `SuperEllipsoid` (for `ff_superellipsoid_opo_random`): k = 2/ε₁, ε₂ = 1, α = 0
- pySCAtter `LensDumbbell` (for `ff_superellipsoid_opo_random`): α = 0, k = 2/ε₁, ε₂ = 1
- Jscatter `ff.superball` (for `ff_superellipsoid_opo_random`): converges with nGrid to sasmodels' superball (7·10⁻³ at nGrid = 48); the default nGrid = 12 is up to 320 % off at qR ≈ 15
