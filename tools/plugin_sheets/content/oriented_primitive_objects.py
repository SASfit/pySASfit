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

def _cyl_companions(fig, p):
    import numpy as np
    from pysasfit.studio import ports

    from .. import figures

    q = np.logspace(-2, np.log10(3.0), 240)
    pr = np.array(p, float).copy()
    pr[8] = 4.0
    ax = fig.add_subplot(111)
    ax.loglog(q, ports.get("ff_cylinder_opo_random").intensity(q, pr[:14]), color=figures.INK, lw=1.5, label="random")
    pa = pr[:18].copy()
    pa[15] = 90.0
    ax.loglog(q, ports.get("ff_cylinder_opo_azimuthal_avg").intensity(q, pa), color=figures.SERIES[0], lw=1.2,
              label="azimuthal average, β = 90°")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$")
    ax.legend(fontsize=8)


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
**Companion functions.** `ff_cylinder_opo_random` (same parameters, Euler angles and ψ unused) averages $|F|^2$ over
all directions of $\mathbf Q$ (octant of the sphere, Gauss–Legendre). `ff_cylinder_opo_azimuthal_avg` keeps the
orientation and averages the oriented intensity over the detector azimuth,
$I(q) = \frac1\pi\int_{-\pi/2}^{\pi/2} I(q, \psi)\,\mathrm d\psi$ (the radial average of the 2D pattern; p[17]
is not used). Both are shown below the 2D maps.
""",
        plot=Plot(kind="2d", qmax=1.0, params={8: 4.0},
                  maps=[("axis ∥ beam (β = 0°)", {}),
                        ("axis ∥ x (β = 90°)", {15: 90.0}),
                        ("axis at 45° (α = 45°, β = 90°)", {14: 45.0, 15: 90.0})]),
        sketch=lambda fig, p: sketches.opo_cylinder(fig, [*p[:14], 45.0, 60.0, 0.0, 0.0]),
        extra_sketches=[("euler", EULER_CAPTION, lambda fig, p: sketches.euler_sequence(fig), (6.4, 5.6))],
        extra_plots=[("random", "`ff_cylinder_opo_random` (black) and `ff_cylinder_opo_azimuthal_avg` for β = 90° (axis "
                      "⊥ beam, blue), c/a = 4.", lambda fig, spec, p: _cyl_companions(fig, p), (5.2, 3.6))],
        references=[PEDERSEN, SASFIT],
        notes=[
            ("The sketch shows the orientation α = 45°, β = 60° to make the axes visible; the maps list their "
            "angles."),
            "The axis vectors need not be orthogonal (sheared objects), but they must be linearly independent.",
            ("ψ is the detector azimuth of the pySASfit frame (docs/conventions.md); the 2D map of pySASstudio sets "
            "it for every pixel."),
        ],
        history=["2026-12-10: b and c are given as ratios μ = b/a and ν = c/a for all objects of the plugin."],
        variants={"ff_cylinder_opo_random": "Cylinder (oriented primitive object), randomly oriented",
                  "ff_cylinder_opo_azimuthal_avg": "Cylinder (oriented primitive object), averaged over the detector azimuth ψ"},
        see_also=["ff_cylinder", "ff_parallelepiped_opo", "ff_ellipsoid_opo"],
        keywords=["oriented", "anisotropic", "2D", "cylinder"],
    ),
]


# ================================================================================================ all other objects
import math  # noqa: E402

import numpy as np  # noqa: E402

from ..model import Ref  # noqa: E402

GIELIS = Ref("Gielis, J. (2003). A generic geometric transformation that unifies a wide range of natural and abstract "
             "shapes. Am. J. Bot. 90, 333–338.", doi="10.3732/ajb.90.3.333")
BARR = Ref("Barr, A. H. (1981). Superquadrics and angle-preserving transformations. IEEE Comput. Graph. Appl. 1, "
           "11–23.", doi="10.1109/MCG.1981.1673799")
WUTTKE = Ref("Wuttke, J. (2017/2021). Numerically stable form factor of any polygon and polyhedron. "
             "arXiv:1703.00255; J. Appl. Cryst. 54, 580–587.", doi="10.1107/S1600576721001461")

RANDOM_TEXT = r"""
**Random orientation.** The companion function `{rnd}` (same parameters; the Euler angles and ψ are not used)
averages the intensity over all directions of $\mathbf Q$,

$$
I(q) = \big\langle |F(q\,\hat{\mathbf n})|^2 \big\rangle_{{\hat{\mathbf n}\in S^2}},
$$

with Gauss–Legendre nodes in $\cos\theta$ and equidistant nodes in $\varphi$ (on a hemisphere, $|F(-\mathbf Q)| =
|F(\mathbf Q)|$; on an octant for objects with three mirror planes); the number of nodes grows with $q$ times the
object size. Its curve for the default parameters is shown below the 2D maps.
"""

_BASE = {0: P("semi-axis / size a (see the unit shape)", "nm", "(0, ∞)"),
         1: P("x component of the axis vector e_a", _AX), 2: P("y component of e_a", _AX),
         3: P("z component of e_a", _AX), 4: P("μ = b/a: scale along e_b relative to a", "–", "(0, ∞)"),
         5: P("x component of the axis vector e_b", _AX), 6: P("y component of e_b", _AX),
         7: P("z component of e_b", _AX), 8: P("ν = c/a: scale along e_c relative to a", "–", "(0, ∞)"),
         9: P("x component of the axis vector e_c", _AX), 10: P("y component of e_c", _AX),
         11: P("z component of e_c", _AX), 12: P("scattering length density of the particle", "[η]"),
         13: P("scattering length density of the matrix", "[η]"), 14: P("yaw α: rotation about z (applied last)", "deg"),
         15: P("pitch β: rotation about y", "deg"), 16: P("roll γ: rotation about x (applied first)", "deg"),
         17: P("ψ: direction of q on the detector, from q_x towards q_y", "deg")}
_FRUST = {18: P("tilt: angle between the base and the side faces (90°: prism)", "deg", "(0°, 180°)"),
          19: P("H/R: height of the frustum in units of the base 'radius' (scaled by c = ν a)", "–", "[0, tan(tilt)]")}
_SS = {18: P("m: symmetry of the longitude superformula r₁(θ)", "–"), 19: P("θ₀: offset angle of r₁", "rad"),
       20: P("n₁ of r₁", "–"), 21: P("n₂ of r₁", "–"), 22: P("n₃ of r₁", "–"), 23: P("a of r₁", "–", "(0, ∞)"),
       24: P("b of r₁", "–", "(0, ∞)"), 25: P("m: symmetry of the latitude superformula r₂(φ)", "–"),
       26: P("φ₀: offset angle of r₂", "rad"), 27: P("n₁ of r₂", "–"), 28: P("n₂ of r₂", "–"), 29: P("n₃ of r₂", "–"),
       30: P("a of r₂", "–", "(0, ∞)"), 31: P("b of r₂", "–", "(0, ∞)")}
_HEL = {32: P("R: major radius of the toroid (in units of the cross-section)", "–"),
        33: P("P: pitch: rise per turn (0: closed toroid)", "–"), 34: P("γ_tw: twist of the cross-section per radian of θ", "–"),
        35: P("T: number of turns (θ ∈ [−Tπ, Tπ])", "–", "(0, ∞)")}

_MAPS = [("default orientation", {}), ("β = 45°", {15: 45.0}), ("α = β = γ = 30°", {14: 30.0, 15: 30.0, 16: 30.0})]
_MAPS_AX = [("axis ∥ beam", {}), ("axis ∥ x (β = 90°)", {15: 90.0}), ("α = 30°, β = 60°", {14: 30.0, 15: 60.0})]

FRUSTUM = r"""
**Frustum.** The unit shape is a frustum of height $H$ over the base $S$ in the plane $z = 0$:

$$
F_1(\hat{\mathbf Q}) = \int_0^H r(z)^2\, \hat S\big(r(z)\,\hat Q_1, r(z)\,\hat Q_2\big)\, e^{i\hat Q_3 z}\,\mathrm dz,\qquad
r(z) = 1 - k\,z\cot(\text{tilt}),
$$

with the 2D Fourier transform $\hat S$ of the base (polygons by the edge formula of the divergence theorem) and
$k = 1$ ($k = \sqrt3$ for the triangle). The apex is reached for $H = \tan(\text{tilt})/k$, which is the largest
allowed height; tilt = 90° gives a prism. The amplitude is complex (no centre of symmetry); the intensity uses
$|F|^2$. The base is centred at the origin, so the centre of mass is not at the origin (this only changes the phase).
"""


def _rand_plot(rnd, qmax, nq=60, params=None, qfac=3.0):
    def draw(fig, spec, p):
        from pysasfit.studio import ports

        from .. import figures

        r = ports.get(rnd)
        pr = np.array(r.defaults(), float)
        for i, v in (params or {}).items():
            if i < pr.size and i not in (14, 15, 16, 17):
                pr[i] = v
        q = np.logspace(math.log10(qmax * 0.01), math.log10(qmax * qfac), nq)
        ax = fig.add_subplot(111)
        ax.loglog(q, r.intensity(q, pr), color=figures.INK, lw=1.5)
        ax.set_xlabel(r"$q$ [nm$^{-1}$]")
        ax.set_ylabel(r"$I(q)$, random orientation")
    return draw


def _opo(name, rnd, title, summary, extra_params, unit, maps=_MAPS, qmax=1.0, npix=301, nq=160, params=None,
         notes=(), refs=(), kw=(), history=(), qfac=3.0):
    pr = dict(_BASE)
    pr.update(extra_params)
    return Sheet(
        name=name, title=title + " (oriented primitive object)",
        summary=summary + " The companion function `" + rnd + "` averages over all orientations.",
        params=pr, math=OPO_FRAME + unit + RANDOM_TEXT.replace("{rnd}", rnd),
        plot=Plot(kind="2d", qmax=qmax, params=params or {}, maps=maps, npix=npix),
        extra_plots=[("random", f"`{rnd}`: orientation average of the same object (default parameters"
                      + (", with the plot parameters of the maps" if params else "") + ").",
                      _rand_plot(rnd, qmax, nq, params, qfac), (5.2, 3.6))],
        variants={rnd: title + ", randomly oriented"},
        references=[*refs, PEDERSEN, SASFIT], notes=list(notes), history=list(history),
        see_also=["ff_cylinder_opo"], keywords=["oriented", "anisotropic", "2D", *kw])


SHEETS.append(_opo(
    "ff_ellipsoid_opo", "ff_ellipsoid_opo_random", "Ellipsoid",
    "Triaxial ellipsoid with semi-axes a, b = μa, c = νa and a fixed orientation in the lab frame.", {},
    r"""
**Unit shape.** The unit sphere, $V_1 = 4\pi/3$:

$$
F_1(\hat{\mathbf Q}) = 4\pi\,\frac{\sin x - x\cos x}{x^3},\qquad x = |\hat{\mathbf Q}|,
$$

so $V = \tfrac{4\pi}{3}abc$. For $\mu = \nu = 1$ the object is a sphere and all maps are isotropic.
""", params={4: 0.6, 8: 2.0}, kw=["ellipsoid"]))
SHEETS.append(_opo(
    "ff_parallelepiped_opo", "ff_parallelepiped_opo_random", "Parallelepiped",
    "Rectangular box with half edges a, b = μa, c = νa (edges 2a, 2b, 2c), or a general parallelepiped for "
    "non-orthogonal axis vectors, with a fixed orientation.", {},
    r"""
**Unit shape.** The cube $[-1, 1]^3$, $V_1 = 8$:

$$
F_1(\hat{\mathbf Q}) = 8\,\frac{\sin\hat Q_1}{\hat Q_1}\,\frac{\sin\hat Q_2}{\hat Q_2}\,\frac{\sin\hat Q_3}{\hat Q_3},
$$

so $V = 8abc$ for orthonormal axis vectors (edges $2a, 2b, 2c$). Note that $a$ is a *half* edge here, while
`ff_hexahedra__opo_` uses the full edge.
""", params={4: 0.6, 8: 2.0}, kw=["box", "parallelepiped"]))
SHEETS.append(_opo(
    "ff_hexahedra__opo_", "ff_hexahedra__opo_random_", "Hexahedron (cube)",
    "Cube of edge length a (cuboid with edges a, μa, νa), fixed orientation.", {},
    r"""
**Unit shape.** The cube $[-1, 1]^3$ scaled by $a/2$, so that $a$ is the **edge length**:

$$
F_1(\hat{\mathbf Q}) = 8\,\frac{\sin\hat Q_1}{\hat Q_1}\,\frac{\sin\hat Q_2}{\hat Q_2}\,\frac{\sin\hat Q_3}{\hat Q_3},
\qquad \hat Q_i = \tfrac{s_i}{2}\,(T\mathbf e_i)\cdot\mathbf Q,
$$

$V = a^3\mu\nu$. The pattern of a cube with a face towards the beam has fourfold symmetry with streaks along the
edge directions.
""", kw=["cube", "polyhedron"]))
SHEETS.append(_opo(
    "ff_octahedra__opo_", "ff_octahedra__opo_random_", "Octahedron",
    "Regular octahedron of edge length a (stretched by μ, ν along e_b, e_c), fixed orientation.", {},
    r"""
**Unit shape.** The octahedron $|x| + |y| + |z| \le 1$ scaled by $a/\sqrt2$ (so that $a$ is the edge length),
$V = \tfrac{\sqrt2}{3}a^3\mu\nu$. Its amplitude is the second divided difference of $G(s) = \sqrt s\,\sin\sqrt s$,

$$
F_1(\hat{\mathbf Q}) = -8\, G[\hat Q_1^2, \hat Q_2^2, \hat Q_3^2],
$$

evaluated without the cancellations of the closed form (confluent arguments by Hermite–Genocchi quadrature).
""", refs=[WUTTKE], kw=["octahedron", "polyhedron"],
    history=["2026-11-28: the C closed form switched to a series at |Q̂_i − Q̂_j| < 1e-4 with visible jumps; the port "
             "uses divided differences."]))
SHEETS.append(_opo(
    "ff_icosahedra__opo_", "ff_icosahedra__opo_random_", "Icosahedron",
    "Regular icosahedron of edge length a, fixed orientation.", {},
    r"""
**Unit shape.** The icosahedron with the vertices $(0, \pm1, \pm\varphi)$ and their cyclic permutations
($\varphi$ the golden ratio, edge 2), scaled by $a/2$: $V = \tfrac{5}{12}(3+\sqrt5)\,a^3\mu\nu$. It is split into 20
tetrahedra (centre and one face); each contributes

$$
\int_T e^{i\hat{\mathbf Q}\cdot\mathbf r}\,\mathrm d^3r = 6V_T\, i\, f[0, \hat{\mathbf Q}\cdot\mathbf v_1,
\hat{\mathbf Q}\cdot\mathbf v_2, \hat{\mathbf Q}\cdot\mathbf v_3],\qquad f(z) = e^{iz},
$$

a third divided difference (Hermite–Genocchi). The sum is real because the icosahedron is centrosymmetric.
""", refs=[WUTTKE], kw=["icosahedron", "polyhedron"]))
SHEETS.append(_opo(
    "ff_rhombic_dodecahedra__opo_", "ff_rhombic_dodecahedra__opo_random_", "Rhombic dodecahedron",
    "Rhombic dodecahedron (a cube with a square pyramid on every face), fixed orientation.", {},
    r"""
**Unit shape.** The cube $[-1, 1]^3$ with six square pyramids of height 1 (side faces at 45°) on its faces,
$V_1 = 8 + 6\cdot\tfrac43 = 16$, so $V = 16a^3\mu\nu$ ($a$ = half edge of the inner cube). The amplitude is the cube
term $8\prod\sin\hat Q_i/\hat Q_i$ plus the six pyramids (frustum integral, see `ff_pyramid4_opo`) shifted to the
faces.
""", kw=["dodecahedron", "polyhedron"]))
for kind, nm, rnd, title, base, extra in (
    ("cone", "ff_cone_opo", "ff_cone_opo_random", "Cone / truncated cone", "the unit circle", ""),
    ("cone6", "ff_cone6_opo", "ff_cone6_opo_random", "Hexagonal pyramid / frustum",
     "the regular hexagon with apothem 1", ""),
    ("pyramid4", "ff_pyramid4_opo", "ff_pyramid4_opo_random", "Square pyramid / frustum", "the square $[-1,1]^2$", ""),
    ("tetrahedra", "ff_tetrahedra__opo_", "ff_tetrahedra__opo_random_", "Triangular pyramid / frustum (tetrahedron)",
     "the equilateral triangle of side 2", " A regular tetrahedron is obtained for tilt = atan(2√2) = 70.53° and "
     "H/R = tan(tilt)/√3 = 1.633 (apex)."),
):
    SHEETS.append(_opo(
        nm, rnd, title,
        f"{title} with {base.replace('$', '')} as base (scaled by a and b = μa), height H/R·νa, side faces inclined by "
        "the tilt angle; fixed orientation.", _FRUST,
        FRUSTUM + f"\nHere the base $S$ is {base}." + extra + "\n", maps=_MAPS_AX,
        params={18: 70.5288, 19: 1.6329} if kind == "tetrahedra" else {8: 1.0},
        notes=["Error if H/R > tan(tilt) (beyond the apex" + (", /√3 for the triangle" if kind == "tetrahedra" else "")
               + ")."], refs=[WUTTKE], kw=["pyramid", "frustum", kind],
        history=["2026-11-28: polygon transforms by the edge formula instead of the case distinctions of the C code."]))
SHEETS.append(_opo(
    "ff_superegg_opo", "ff_superegg_opo_random", "Superegg",
    "Superegg: a superellipse rotated about its axis (between cylinder and sphere/ellipsoid), fixed orientation.",
    {18: P("ε: shape exponent (1 ellipsoid, → 0 cylinder, 2 double cone)", "–", "(0, ∞)")},
    r"""
**Unit shape.** $r^{2/\varepsilon} + |z|^{2/\varepsilon} \le 1$ with $r = \sqrt{x^2+y^2}$:

$$
F_1(\hat{\mathbf Q}) = 4\pi\int_0^1 r\,w(r)\,\frac{\sin(\hat Q_3 w)}{\hat Q_3 w}\,J_0(\hat Q_\perp r)\,\mathrm dr,\qquad
w(r) = (1 - r^{2/\varepsilon})^{\varepsilon/2},
$$

evaluated by tanh-sinh quadrature (end-point singularity of $w$ at $r = 1$).
""", maps=_MAPS_AX, params={18: 0.4, 8: 1.5}, kw=["superegg", "superellipsoid"]))
for nm, rnd, title, pnames in (
    ("ff_superellipsoid_opo", "ff_superellipsoid_opo_random", "Superellipsoid", ("ε₂", "ε₁")),
    ("ff_superquadrics_opo", "ff_superquadrics_opo_random", "Superquadric", ("p", "q")),
):
    SHEETS.append(_opo(
        nm, rnd, title,
        f"{title} (Barr): an ellipsoid with adjustable squareness of the cross-section ({pnames[0]}) and of the "
        f"profile ({pnames[1]}), fixed orientation.",
        {18: P(f"{pnames[0]}: squareness of the cross-section (1 ellipse, → 0 square, 2 rhombus)", "–", "(0, ∞)"),
         19: P(f"{pnames[1]}: squareness along e_c (1 ellipse, → 0 square)", "–", "(0, ∞)")},
        rf"""
**Unit shape.** Barr's superellipsoid

$$
\big(|x|^{{2/{pnames[0]}}} + |y|^{{2/{pnames[0]}}}\big)^{{{pnames[0]}/{pnames[1]}}} + |z|^{{2/{pnames[1]}}} \le 1,
$$

$$
F_1(\hat{{\mathbf Q}}) = \iint 2\cos(\hat Q_1 x + \hat Q_2 y)\; w\,\frac{{\sin(\hat Q_3 w)}}{{\hat Q_3 w}}\,\mathrm dx\,\mathrm dy,
\qquad w = \Big(1 - \big(|x|^{{2/{pnames[0]}}} + |y|^{{2/{pnames[0]}}}\big)^{{{pnames[0]}/{pnames[1]}}}\Big)^{{{pnames[1]}/2}},
$$

over the superellipse cross-section, by tanh-sinh quadrature. {pnames[0]} = {pnames[1]} = 1 is the ellipsoid,
small exponents approach a box.
""", params={18: 0.3, 19: 0.3}, refs=[BARR], kw=["superquadric", "superellipsoid"],
        notes=["ff_superellipsoid_opo and ff_superquadrics_opo compute the same shape (two parameter names for the same "
               "exponents)."]))
SS_TEXT = r"""
**Unit shape.** Gielis' superformula

$$
r(\vartheta) = \Big(\Big|\frac{\cos(m(\vartheta-\vartheta_0)/4)}{a}\Big|^{n_2}
+ \Big|\frac{\sin(m(\vartheta-\vartheta_0)/4)}{b}\Big|^{n_3}\Big)^{-1/n_1}
$$

is used twice, $r_1(\theta)$ for the longitude ($\theta\in[-\pi,\pi]$) and $r_2(\phi)$ for the latitude
($\phi\in[-\pi/2,\pi/2]$), and the surface is
$\mathbf x = \big(r_1\cos\theta\; r_2\cos\phi,\; r_1\sin\theta\; r_2\cos\phi,\; r_2\sin\phi\big)$. The amplitude is
$$
F_1(\hat{\mathbf Q}) = \iint \cos\phi\; r_1^2 r_2^3 \int_0^1 \rho^2 e^{i\rho\,\hat{\mathbf Q}\cdot\mathbf x}\,\mathrm d\rho\,
\mathrm d\theta\,\mathrm d\phi,
$$
with the radial integral in closed form and tanh-sinh panels between the cusps $\vartheta_0 + 2\pi k/m$. With
$m = 4$, $n_1 = n_2 = n_3 = 2$, $a = b = 1$ both $r_i = 1$ (sphere); large equal $n_i$ give rounded cubes.
"""
SHEETS.append(_opo(
    "ff_supershape_opo", "ff_supershape_opo_random", "Supershape (Gielis)",
    "3D supershape built from two Gielis superformulas (longitude and latitude), fixed orientation.", _SS,
    SS_TEXT, params={20: 10.0, 21: 10.0, 22: 10.0, 27: 10.0, 28: 10.0, 29: 10.0}, npix=81, nq=30, refs=[GIELIS],
    kw=["supershape", "superformula"],
    history=["2026-11-28: a and b divided the argument of cos and sin in the C superformula (fixed)."]))
SHEETS.append(_opo(
    "ff_rationalsupershape_opo", "ff_rationalsupershape_opo_random", "Rational supershape",
    "3D supershape with the rational form of the superformula (no powers), fixed orientation.", _SS,
    SS_TEXT.replace("Gielis' superformula", "The rational superformula of the plugin, with $U = |\\cos(m(\\vartheta-"
                    "\\vartheta_0)/4)/a|$, $V = |\\sin(\\dots)/b|$,\n\n$$\nr(\\vartheta) = 2^{-1/n_1}\\Big(\\frac{1}{n_1 W}"
                    " + 1 - \\frac1{n_1}\\Big),\\qquad W = \\frac{U}{n_2 + (1-n_2)U} + \\frac{V}{n_3 + (1-n_3)V},\n$$\n\nreplaces "
                    "Gielis' superformula").split("$m = 4$, $n_1")[0] + "rational shapes avoid the large exponents of "
    "the power form.\n", npix=81, nq=24, qfac=1.2, refs=[GIELIS], kw=["supershape", "rational"]))
SHEETS.append(_opo(
    "ff_supertoroid_helix_opo", "ff_supertoroid_helix_opo_random", "Supertoroid helix",
    "Helical (or closed) toroid whose path and cross-section are Gielis superformulas, fixed orientation.",
    {**_SS, **_HEL},
    r"""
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
""", maps=_MAPS_AX, qmax=1.5, params={33: 4.0}, npix=61, nq=20, qfac=1.0, refs=[GIELIS], kw=["helix", "torus", "supershape"]))
