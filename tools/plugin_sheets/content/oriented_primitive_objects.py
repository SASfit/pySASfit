"""Sheets of the plugin oriented_primitive_objects (pilot: oriented cylinder)."""

from .. import sketches
from ..model import P, Plot, Sheet
from .common import PEDERSEN, SASFIT

_AX = "–"

OPO_FRAME = r"""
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
"""

EULER_CAPTION = (
    "Euler angles: T = R_z(α) R_y(β) R_x(γ) turns the object first by the roll γ about the lab x axis, then by the "
    "pitch β about the lab y axis, then by the yaw α about the lab z axis (beam), shown for γ = 40°, β = 60°, α = 45° "
    "and an elliptical cylinder with b = a/2, c = 2a. The grey outline is the orientation before each step; the "
    "arrows show positive angles (right-hand rule)."
)

SHEETS = [
    Sheet(
        name="ff_cylinder_opo",
        title="Cylinder (oriented primitive object)",
        summary="""
Cylinder with elliptical cross-section (semi-axes $a$ and $b = \\mu a$) and half length $c = \\nu a$, with a fixed
orientation in the lab frame. The intensity depends on the direction of $\\mathbf q$ on the detector, so this is a
2D model for aligned samples (flow, magnetic or electric field, stretched films). The companion function
`ff_cylinder_opo_random` averages $|F|^2$ over all orientations.
""",
        params={
            0: P("semi-axis a: radius of the cross-section along e_a", "nm", "(0, ∞)"),
            1: P("x component of the axis vector e_a", _AX), 2: P("y component of e_a", _AX),
            3: P("z component of e_a", _AX),
            4: P("ratio b/a of the cross-section semi-axes", "–", "(0, ∞)"),
            5: P("x component of the axis vector e_b", _AX), 6: P("y component of e_b", _AX),
            7: P("z component of e_b", _AX),
            8: P("ratio c/a: half length of the cylinder in units of a", "–", "(0, ∞)"),
            9: P("x component of the cylinder axis e_c", _AX), 10: P("y component of e_c", _AX),
            11: P("z component of e_c", _AX),
            12: P("scattering length density of the particle", "[η]"),
            13: P("scattering length density of the matrix", "[η]"),
            14: P("yaw: rotation about z (applied last)", "deg"),
            15: P("pitch: rotation about y", "deg"),
            16: P("roll: rotation about x (applied first)", "deg"),
            17: P("ψ: direction of q on the detector, from q_x towards q_y", "deg"),
        },
        math=OPO_FRAME + r"""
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
""",
        plot=Plot(kind="2d", qmax=1.0, params={8: 4.0},
                  maps=[("axis ∥ beam (β = 0°)", {}),
                        ("axis ∥ x (β = 90°)", {15: 90.0}),
                        ("axis at 45° (α = 45°, β = 90°)", {14: 45.0, 15: 90.0})]),
        sketch=lambda fig, p: sketches.opo_cylinder(fig, [*p[:14], 45.0, 60.0, 0.0, 0.0]),
        extra_sketches=[("euler", EULER_CAPTION, lambda fig, p: sketches.euler_sequence(fig), (6.4, 5.6))],
        references=[PEDERSEN, SASFIT],
        notes=[
            ("The sketch shows the orientation α = 45°, β = 60° to make the axes visible; the maps list their "
            "angles."),
            "The axis vectors need not be orthogonal (sheared objects), but they must be linearly independent.",
            ("ψ is the detector azimuth of the pySASfit frame (docs/conventions.md); the 2D map of pySASstudio sets "
            "it for every pixel."),
        ],
        history=["2026-12-10: b and c are given as ratios μ = b/a and ν = c/a for all objects of the plugin."],
        see_also=["ff_cylinder_opo_random", "ff_cylinder", "ff_parallelepiped_opo", "ff_ellipsoid_opo"],
        keywords=["oriented", "anisotropic", "2D", "cylinder"],
    ),
]
