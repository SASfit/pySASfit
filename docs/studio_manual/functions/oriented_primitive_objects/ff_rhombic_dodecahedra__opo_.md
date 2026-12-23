```{raw} latex
\clearpage
```

(ff_rhombic_dodecahedra__opo_random_)=
(ff_rhombic_dodecahedra__opo_)=
# Rhombic dodecahedron (oriented primitive object)

`ff_rhombic_dodecahedra__opo_` · form factor · plugin `oriented_primitive_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_rhombic_dodecahedra__opo_`, `sasfit_ff_rhombic_dodecahedra__opo_random_`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `oriented_primitive_objects` |
| **SASfit menu** | rhombic Dodecahedron (OPO) (group `ff_plugins_oriented_primitive_objects`, header `sasfit_oriented_primitive_objects.h`) |
| **C source** | `src/plugins/oriented_primitive_objects/sasfit_ff_rhombic_dodecahedra__opo_.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[17], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Rhombic dodecahedron (a cube with a square pyramid on every face), fixed orientation. The companion function `ff_rhombic_dodecahedra__opo_random_` averages over all orientations.

## Sketch

:::{figure} fig/sasfit_oriented_primitive_opbjects_Rhombic_dodecahedron_4color.png
:alt: Rhombic dodecahedron
:width: 260px

Rhombic dodecahedron. (Figure from the SASfit manual.)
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

**Unit shape.** The cube $[-1, 1]^3$ with six square pyramids of height 1 (side faces at 45°) on its faces,
$V_1 = 8 + 6\cdot\tfrac43 = 16$, so $V = 16a^3\mu\nu$ ($a$ = half edge of the inner cube). The amplitude is the cube
term $8\prod\sin\hat Q_i/\hat Q_i$ plus the six pyramids (frustum integral, see `ff_pyramid4_opo`) shifted to the
faces.

**Random orientation.** The companion function `ff_rhombic_dodecahedra__opo_random_` (same parameters; the Euler angles and ψ are not used)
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

Conditions between parameters (checked before evaluation):

- vectors e_a, e_b, e_c must not vanish and must be linearly independent

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rhombic_dodecahedra__opo__map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_rhombic_dodecahedra__opo__cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_rhombic_dodecahedra__opo__random.svg
:alt: `ff_rhombic_dodecahedra__opo_random_`
:width: 560px

`ff_rhombic_dodecahedra__opo_random_`: orientation average of the same object (default parameters).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.560e+08 | evaluated at q = 1.000e-04, ψ = 0 |
| V (volume function `_v`) | 1.6e+04 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rhombic_dodecahedra__opo_")
p = f.defaults()[:18]  # [a, ea_x, ea_y, ea_z, mu=b/a, eb_x, eb_y, eb_z, nu=c/a, ec_x, ec_y, ec_z, eta_p, eta_m, alpha, beta, gamma, psi] = [10, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0]
p[17] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Jones, M. R., Macfarlane, R. J., Lee, B., Zhang, J., Young, K. L., Senesi, A. J. et al. (2010). DNA-nanoparticle superlattices formed from anisotropic building blocks. Nature Materials 9, 913–917. [doi:10.1038/nmat2870](https://doi.org/10.1038/nmat2870)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder_opo`
