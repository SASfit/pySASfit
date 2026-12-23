```{raw} latex
\clearpage
```

(ff_supertoroid_helix_opo_random)=
(ff_supertoroid_helix_opo)=
# Supertoroid helix (oriented primitive object)

`ff_supertoroid_helix_opo` · form factor · plugin `oriented_primitive_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_supertoroid_helix_opo`, `sasfit_ff_supertoroid_helix_opo_random`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `oriented_primitive_objects` |
| **SASfit menu** | super shaped toroid/helix (OPO) (group `ff_plugins_oriented_primitive_objects`, header `sasfit_oriented_primitive_objects.h`) |
| **C source** | `src/plugins/oriented_primitive_objects/sasfit_ff_supertoroid_helix_opo.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | ψ-dependent (2D): ψ = p[17], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Helical (or closed) toroid whose path and cross-section are Gielis superformulas, fixed orientation. The companion function `ff_supertoroid_helix_opo_random` averages over all orientations.

## Sketch

:::{figure} fig/sasfit_supershapes_twisted_helix_super_shapes_1a.png
:alt: Twisted supertoroid helix
:width: 300px

Twisted supertoroid helix. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_supershapes_toroid_super_shapes_3a.png
:alt: Supertoroid
:width: 260px

Supertoroid. (Figure from the SASfit manual.)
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

**Unit shape.** The tube follows the path $\theta \mapsto r_1(\theta)\,R$ in the direction $\theta$ with the rise
$P\theta/2\pi$ ($\theta \in [-T\pi, T\pi]$); its cross-section is the superformula $r_2$, twisted by $\gamma_{tw}\theta$:

$$
\mathbf x = \Big(r_1(\theta)\big(R + \rho\, r_2(\psi)\cos\phi\big)\cos\theta,\;
r_1(\theta)\big(R + \rho\, r_2(\psi)\cos\phi\big)\sin\theta,\; \frac{P\theta}{2\pi} + \rho\, r_2(\psi)\sin\phi\Big),
\qquad \phi = \psi + \gamma_{tw}\theta,
$$

$0 \le \rho \le 1$. The amplitude $\iint r_1^2 r_2^2\, e^{iA}\big(R\,J_1(B) + r_2\cos\phi\,J_2(B)\big)\,\mathrm d\theta\,
\mathrm d\psi$ uses the closed radial integrals $J_k(B) = \int_0^1 \rho^k e^{iB\rho}\mathrm d\rho$. $P = 0$, $T = 1$,
$r_1 = r_2 = 1$ is a torus of volume $2\pi^2 R$ (in units of $abc$).

**Random orientation.** The companion function `ff_supertoroid_helix_opo_random` (same parameters; the Euler angles and ψ are not used)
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
| 0 | `a` | semi-axis / size a (see the unit shape) | nm | 2 | (0, ∞) |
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
| 18 | `m` | m: symmetry of the longitude superformula r₁(θ) | – | 4 | (-∞, ∞) |
| 19 | `theta0` | θ₀: offset angle of r₁ | rad | 0 | (-∞, ∞) |
| 20 | `n1` | n₁ of r₁ | – | 2 | (0, ∞) |
| 21 | `n2` | n₂ of r₁ | – | 2 | (0, ∞) |
| 22 | `n3` | n₃ of r₁ | – | 2 | (0, ∞) |
| 23 | `a_th` | a of r₁ | – | 1 | (0, ∞) |
| 24 | `b_th` | b of r₁ | – | 1 | (0, ∞) |
| 25 | `sm` | m: symmetry of the latitude superformula r₂(φ) | – | 4 | (-∞, ∞) |
| 26 | `phi0` | φ₀: offset angle of r₂ | rad | 0 | (-∞, ∞) |
| 27 | `N1` | n₁ of r₂ | – | 2 | (0, ∞) |
| 28 | `N2` | n₂ of r₂ | – | 2 | (0, ∞) |
| 29 | `N3` | n₃ of r₂ | – | 2 | (0, ∞) |
| 30 | `A` | a of r₂ | – | 1 | (0, ∞) |
| 31 | `B` | b of r₂ | – | 1 | (0, ∞) |
| 32 | `R` | R: major radius of the toroid (in units of the cross-section) | – | 3 | [0, ∞) |
| 33 | `P` | P: pitch: rise per turn (0: closed toroid) | – | 0 | (-∞, ∞) |
| 34 | `gamma_tw` | γ_tw: twist of the cross-section per radian of θ | – | 0 | (-∞, ∞) |
| 35 | `T` | T: number of turns (θ ∈ [−Tπ, Tπ]) | – | 1 | (0, ∞) |

Conditions between parameters (checked before evaluation):

- vectors e_a, e_b, e_c must not vanish and must be linearly independent

The plots and numbers below use the defaults with `P` = 4.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_supertoroid_helix_opo_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_supertoroid_helix_opo_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_supertoroid_helix_opo_random.svg
:alt: `ff_supertoroid_helix_opo_random`
:width: 560px

`ff_supertoroid_helix_opo_random`: orientation average of the same object (default parameters, with the plot parameters of the maps).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.244e+05 | evaluated at q = 1.500e-04, ψ = 0 |
| V (volume function `_v`) | 473.7 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_supertoroid_helix_opo")
p = f.defaults()[:36]  # [a, ea_x, ea_y, ea_z, mu=b/a, eb_x, eb_y, eb_z, nu=c/a, ec_x, ec_y, ec_z, eta_p, eta_m, alpha, beta, gamma, psi, m, theta0, n1, n2, n3, a_th, b_th, sm, phi0, N1, N2, N3, A, B, R, P, gamma_tw, T] = [2, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 4, 0, 2, 2, 2, 1, 1, 4, 0, 2, 2, 2, 1, 1, 3, 0, 0, 1]
p[33] = 4  # P, as in the plots
p[17] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.5, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## References

1. Gielis, J. (2003). A generic geometric transformation that unifies a wide range of natural and abstract shapes. Am. J. Bot. 90, 333–338. [doi:10.3732/ajb.90.3.333](https://doi.org/10.3732/ajb.90.3.333)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder_opo`
