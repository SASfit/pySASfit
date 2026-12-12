"""Sheets of the plugin sphericalshells (pilot: sphere, spherical shell i)."""

from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Plot, Sheet
from .common import GUINIER_FOURNET, PEDERSEN, RAYLEIGH, SASFIT, SPHERE_AMPLITUDE


def _sphere_profile(p):
    R, eta = p[0], p[3]
    r = np.array([0.0, R, R, 1.4 * R])
    return r, np.array([eta, eta, 0.0, 0.0]) / eta, r"$r$ [nm]", r"$\eta(r)/\eta$"


def _shell_profile(p):
    R1, R2, mu = p[0], p[1], p[2]
    r = np.array([0.0, R2, R2, R1, R1, 1.3 * max(R1, R2)])
    return r, np.array([mu, mu, 1.0, 1.0, 0.0, 0.0]), r"$r$ [nm]", r"$\eta(r)/\eta$"


SHEETS = [
    Sheet(
        name="ff_sphere",
        title="Sphere",
        summary="""
Homogeneous sphere of radius $R$ with a scattering length density that differs by $\\eta$ from the surrounding
medium. It is the basic building block of most particle models in SASfit: combine it with a size distribution for
polydisperse spheres and with a structure factor for concentrated systems.
""",
        params={0: P("radius", "nm"), 3: P("scattering length density contrast to the solvent", "[η]")},
        math=r"""
The scattering amplitude and the intensity of one sphere are

$$
F(q) = \eta\, V(R)\, \Phi(qR), \qquad I(q) = F(q)^2 ,
$$
""" + SPHERE_AMPLITUDE + r"""
Limits: $I(0) = \eta^2 V^2$, Guinier region $I(q) \simeq \eta^2V^2 \exp(-q^2R_g^2/3)$ with $R_g^2 = \tfrac35 R^2$,
Porod region $\langle I(q)\rangle \simeq 2\pi\eta^2 S\, q^{-4}$ with $S = 4\pi R^2$. The minima of $I(q)$ are at
the roots of $\tan(qR) = qR$, i.e. $qR = 4.493, 7.725, 10.904, \dots$

The amplitude function `sasfit_ff_sphere_f` returns $F(q)$ (used by the decoupling and local monodisperse
approximations); the volume function `sasfit_ff_sphere_v` returns $V(x)$ for the distributed radius $x$.
""",
        plot=Plot(kind="ff", q=(1e-2, 5.0), vary=(0, [5.0, 20.0])),
        sketch=sketches.sphere,
        profile=_sphere_profile,
        references=[RAYLEIGH, GUINIER_FOURNET, PEDERSEN, SASFIT],
        notes=[
            ("The intensity is per particle. For a volume fraction φ of spheres, multiply by φ/V (or let SASfit's "
            "size distribution N carry the number density)."),
            ("Below qR = 0.05 the Python port uses the Taylor series of Φ (to x⁸) to avoid the cancellation in "
            "sin x − x cos x."),
        ],
        see_also=["ff_spherical_shell_i", "ff_spherical_shell_iii", "ff_fuzzysphere", "sd_std_lognorm",
                  "sq_hard_sphere__py_"],
        keywords=["sphere", "homogeneous"],
    ),
    Sheet(
        name="ff_spherical_shell_i",
        title="Spherical shell i",
        summary="""
Sphere of outer radius $R_1$ with a concentric core of radius $R_2$. The shell has the contrast $\\eta$ to the
solvent, the core the contrast $\\mu\\eta$. With $\\mu = 0$ the core is filled with solvent (hollow sphere, vesicle),
with $\\mu = 1$ the particle is a homogeneous sphere of radius $R_1$, and $\\mu < 0$ describes a core whose
scattering length density lies on the other side of the solvent value than the shell (contrast matching series).
""",
        params={0: P("outer radius of the shell", "nm", "[R2, ∞)"),
                1: P("radius of the core (inner radius of the shell)", "nm", "[0, R1]"),
                2: P("contrast of the core relative to the shell: η_core = μ η", "–"),
                3: P("scattering length density contrast of the shell to the solvent", "[η]")},
        math=r"""
The contrast profile is $\eta(r) = \mu\eta$ for $r < R_2$, $\eta$ for $R_2 \le r < R_1$ and 0 outside. Writing the
particle as a sphere of radius $R_1$ (contrast $\eta$) minus a sphere of radius $R_2$ (contrast
$(1-\mu)\eta$) gives

$$
F(q) = \eta\left[V(R_1)\,\Phi(qR_1) - (1-\mu)\, V(R_2)\,\Phi(qR_2)\right], \qquad I(q) = F(q)^2 ,
$$
""" + SPHERE_AMPLITUDE + r"""
Forward scattering: $I(0) = \eta^2\left[V(R_1) - (1-\mu)V(R_2)\right]^2$. It vanishes when
$\mu = 1 - (R_1/R_2)^3$, where the average contrast of the particle is zero; the curve then starts with $q^4$
($I \propto q^4$ for $q \to 0$) and has its maximum at finite $q$.

The volume function `_v` returns the volume $V(R_1)$ of the whole particle.
""",
        plot=Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [0.0, 1.0])),
        sketch=partial(sketches.core_shell, r_out=10.0, r_in=8.0, out_label="R1", in_label="R2",
                       core_text="μη", shell_text="η"),
        profile=_shell_profile,
        references=[GUINIER_FOURNET, PEDERSEN, SASFIT],
        notes=[
            ("R2 > R1 is rejected (C check added 2026-11-24); R2 = R1 gives a sphere of radius R1 with contrast "
            "μη, R2 = 0 a homogeneous sphere with contrast η."),
            ("The default μ = −2 is a strongly contrasted core (sign opposite to the shell), which shows the shift "
            "of the minima; μ = 0 is the empty shell."),
        ],
        see_also=["ff_sphere", "ff_spherical_shell_ii", "ff_spherical_shell_iii", "ff_hollow_sphere",
                  "ff_sphere_with_3_shells"],
        keywords=["core-shell", "vesicle", "hollow sphere"],
    ),
]
