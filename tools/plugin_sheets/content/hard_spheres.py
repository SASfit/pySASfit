"""Sheets of the plugin hard_spheres (pilot: Percus-Yevick)."""

import math

import numpy as np

from .. import sketches
from ..model import P, Pair, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT

PY = Ref("Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective "
         "coordinates. Phys. Rev. 110, 1–13.", doi="10.1103/PhysRev.110.1")
WERTHEIM = Ref("Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. "
               "Phys. Rev. Lett. 10, 321–323.", doi="10.1103/PhysRevLett.10.321")
THIELE = Ref("Thiele, E. (1963). Equation of state for hard spheres. J. Chem. Phys. 39, 474–479.",
             doi="10.1063/1.1734272")
KINNING = Ref("Kinning, D. J. & Thomas, E. L. (1984). Hard-sphere interactions between spherical domains in diblock "
              "copolymers. Macromolecules 17, 1712–1718.", doi="10.1021/ma00139a013")



def _hs_potential(r, p):
    return np.where(np.asarray(r) < 2.0 * p[0], np.inf, 0.0)


HS_PAIR = Pair(
    potential=_hs_potential,
    rmax=lambda p: 4.0 * 2.0 * p[0],
    density=lambda p: p[1] / (4.0 / 3.0 * math.pi * p[0] ** 3),
    contact=lambda p: (2.0 * p[0], (1.0 + p[1] / 2.0) / (1.0 - p[1]) ** 2),
    core=lambda p: 2.0 * p[0],
    contact_label="PY contact value",
)

SHEETS = [
    Sheet(
        name="sq_hard_sphere__py_",
        title="Hard spheres, Percus–Yevick",
        summary="""
Structure factor of a fluid of hard spheres of radius $R$ at volume fraction $\\eta$, from the analytic solution of
the Ornstein–Zernike equation with the Percus–Yevick closure. It is the standard model for excluded-volume
interactions of compact particles and the reference for the other hard-sphere approximations of the plugin.
Note that here $\\eta$ is a volume fraction, not a scattering length density.
""",
        params={0: P("hard-sphere (interaction) radius; contact distance 2R", "nm"),
                1: P("volume fraction of the hard spheres", "–", "[0, 1)")},
        math=r"""
With $A = 2qR$ and the volume fraction $\eta$,

$$
S(q) = \frac{1}{1 + 24\,\eta\, G(A)/A},
$$

$$
\begin{aligned}
G(A) ={}& \alpha\,\frac{\sin A - A\cos A}{A^2} + \beta\,\frac{2A\sin A + (2-A^2)\cos A - 2}{A^3} \\
&+ \gamma\,\frac{-A^4\cos A + 4\left[(3A^2-6)\cos A + (A^3-6A)\sin A + 6\right]}{A^5},
\end{aligned}
$$

$$
\alpha = \frac{(1+2\eta)^2}{(1-\eta)^4}, \qquad
\beta = -\frac{6\eta\,(1+\eta/2)^2}{(1-\eta)^4}, \qquad
\gamma = \frac{\eta\,\alpha}{2}.
$$

The forward value is the reduced isothermal compressibility of the PY fluid,

$$
S(0) = \frac{(1-\eta)^4}{(1+2\eta)^2},
$$

and the main peak lies near $q^* \approx 2\pi/(2R)$, moving to larger $q$ and growing with $\eta$.

**Interaction.** The pair potential and its Mayer function are, with the contact distance $\sigma = 2R$,

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ 0, & r \ge \sigma \end{cases}, \qquad
f(r) = e^{-U(r)/k_BT} - 1 = \begin{cases} -1, & r < \sigma \\ 0, & r \ge \sigma \end{cases},
$$

so the second virial coefficient is $B_2 = -2\pi\int_0^\infty f(r)\,r^2\,\mathrm dr = \tfrac{2\pi}{3}\sigma^3 = 4V_{\mathrm{HS}}$.
The pair distribution function $g(r)$ is 0 inside the core and jumps at contact to the PY value

$$
g(\sigma^+) = \frac{1 + \eta/2}{(1-\eta)^2}
$$

(the virial route gives the PY pressure $\beta P/n = 1 + 4\eta\, g(\sigma^+)$).
""",
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(1, [0.1, 0.4]), logy=False),
        sketch=sketches.hs_liquid,
        pair=HS_PAIR,
        references=[PY, WERTHEIM, THIELE, KINNING, PEDERSEN, SASFIT],
        notes=[
            ("Use the interaction radius, which may be larger than the particle radius of the form factor "
            "(stabiliser layer, electrostatic double layer). For polydisperse or anisotropic particles use the "
            "decoupling or local monodisperse approximation in SASfit."),
            ("The PY solution is accurate up to η ≈ 0.4; close to freezing (η ≈ 0.49) it underestimates the "
            "peak height. Compare with the Carnahan–Starling-based variants of the plugin."),
            "For A = 2qR ≤ 10⁻⁶ the port uses the Taylor series of S(q) to order A⁴.",
        ],
        see_also=["sq_hard_sphere__cs_", "sq_hard_sphere__mv_", "sq_hard_sphere__gh_", "sq_sticky_hard_sphere",
                  "ff_sphere"],
        keywords=["hard spheres", "Percus-Yevick", "structure factor"],
    ),
]
