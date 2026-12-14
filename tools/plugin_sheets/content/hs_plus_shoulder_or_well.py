"""Sheets of the plugin hs_plus_shoulder_or_well: hard spheres with an attractive well, an adhesive (sticky) surface
or piecewise-constant shoulders and wells."""

import math
from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Pair, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT

BAXTER68 = Ref("Baxter, R. J. (1968). Percus–Yevick equation for hard spheres with surface adhesion. J. Chem. Phys. "
               "49, 2770–2774.", doi="10.1063/1.1670482")
MENON91 = Ref("Menon, S. V. G., Manohar, C. & Rao, K. S. (1991). A new interpretation of the sticky hard sphere "
              "model. J. Chem. Phys. 95, 9186–9190.", doi="10.1063/1.461199")
SHARMA77 = Ref("Sharma, R. V. & Sharma, K. C. (1977). The structure factor and the transport properties of dense "
               "fluids having molecules with square well potential, a possible generalization. Physica A 89, "
               "213–218.", doi="10.1016/0378-4371(77)90151-0")
ZEPEDA19 = Ref("Zepeda-López, J. B., Torres-Carbajal, A., Ramírez-González, P. E. & Medina-Noyola, M. (2019). "
               "Analytical treatment of the structure and thermodynamics of the square-well fluid. arXiv:1906.09894.",
               url="https://arxiv.org/abs/1906.09894")
VW72 = Ref("Verlet, L. & Weis, J.-J. (1972). Equilibrium theory of simple liquids. Phys. Rev. A 5, 939–952.",
           doi="10.1103/PhysRevA.5.939")
PPR02 = Ref("Pini, D., Parola, A. & Reatto, L. (2002). A simple approximation for fluids with narrow attractive "
            "potentials. Mol. Phys. 100, 1507. arXiv:cond-mat/0109311.", doi="10.1080/00268970110109736")
SASTRE18 = Ref("Sastre, F. (2019). Critical temperature determination on a square-well fluid using an adaptation of "
               "the microcanonical-ensemble computer simulation method. Mol. Phys. arXiv:1810.09816.",
               doi="10.1080/00268976.2019.1593534")
SYH12 = Ref("Santos, A., Yuste, S. B. & López de Haro, M. (2012). Rational-function approximation for fluids "
            "interacting via piece-wise constant potentials. Condens. Matter Phys. 15, 23602.",
            doi="10.5488/CMP.15.23602")
SYHBO13 = Ref("Santos, A., Yuste, S. B., López de Haro, M., Bárcenas, M. & Orea, P. (2013). Structural properties of "
              "fluids interacting via piece-wise constant potentials with a hard core. J. Chem. Phys. 139, 074505.",
              doi="10.1063/1.4818601")
LRYS18 = Ref("López de Haro, M., Rodríguez-Rivas, Á., Yuste, S. B. & Santos, A. (2018). Structural properties of the "
             "Jagla fluid. Phys. Rev. E 98, 012138.", doi="10.1103/PhysRevE.98.012138")
REGNAUT89 = Ref("Regnaut, C. & Ravey, J. C. (1989). Application of the adhesive sphere model to the structure of "
                "colloidal suspensions. J. Chem. Phys. 91, 1211–1221.", doi="10.1063/1.457194")

KERNELS = r"""
The Fourier transforms of the polynomial pieces of $c(r)$ inside the core are written with the kernels

$$
f_1(k) = \frac{1-\cos k}{k^2}, \quad f_2(k) = \frac{\sin k - k\cos k}{k^3}, \quad
f_3(k) = \frac{2k\sin k - (k^2-2)\cos k - 2}{k^4},
$$

$$
f_5(k) = \frac{(4k^3 - 24k)\sin k - (k^4 - 12k^2 + 24)\cos k + 24}{k^6},
$$

with $f_1(0) = \tfrac12$, $f_2(0) = \tfrac13$, $f_3(0) = \tfrac14$, $f_5(0) = \tfrac16$ (evaluated from their Taylor
series for $k < 1$).
"""


def _n(p, i_phi=1):
    return p[i_phi] / (4.0 / 3.0 * math.pi * p[0] ** 3)


def _well(r, sigma, r_out, depth):
    """U/kT: hard core below sigma, -depth on sigma <= r < r_out."""
    r = np.asarray(r, float)
    return np.where(r < sigma, np.inf, np.where(r < r_out, -depth, 0.0))


def _baxter_lambda(phi, tau):
    eps = tau + phi / (1.0 - phi)
    gam = phi * (1.0 + phi / 2.0) / (3.0 * (1.0 - phi) ** 2)
    d = eps * eps - gam
    return 6.0 / phi * (eps - math.sqrt(d)) if d >= 0 else float("nan")


def _sticky_pair():
    return Pair(
        potential=lambda r, p: np.where(np.asarray(r) < 2.0 * p[0], np.inf, 0.0),
        rmax=lambda p: 8.0 * p[0],
        density=_n,
        contact=lambda p: (2.0 * p[0], _baxter_lambda(p[1], p[2]) * p[2]),
        core=lambda p: 2.0 * p[0],
        contact_label="Baxter contact value λτ",
        adhesion=lambda p: (2.0 * p[0], 2.0 * p[0] / (12.0 * p[2])),
        adhesion_label=r"$\frac{\sigma}{12\tau}\,\delta(r-\sigma)$",
    )


def _sticky2_depth(p):
    sigma = 2.0 * p[0] + p[3]
    return math.log(sigma / (12.0 * p[2] * p[3])) if p[3] > 0 else 0.0


def _sticky2_phi(p):
    return p[1] * ((2.0 * p[0] + p[3]) / (2.0 * p[0])) ** 3


def _sticky2_pair():
    return Pair(
        potential=lambda r, p: _well(r, 2.0 * p[0], 2.0 * p[0] + p[3], _sticky2_depth(p)),
        rmax=lambda p: 8.0 * p[0],
        density=_n,
        contact=lambda p: (2.0 * p[0] + p[3], _baxter_lambda(_sticky2_phi(p), p[2]) * p[2]),
        core=lambda p: 2.0 * p[0],
        contact_label="Baxter contact value λτ at σ",
    )


def _sw_pair(depth_index=2, lam_index=3):
    return Pair(
        potential=lambda r, p: _well(r, 2.0 * p[0], 2.0 * p[0] * p[lam_index], p[depth_index]),
        rmax=lambda p: max(6.0, 2.0 * p[lam_index] + 2.0) * p[0],
        density=_n,
        core=lambda p: 2.0 * p[0],
    )


def _two_step(r, p):
    r = np.asarray(r, float)
    s = 2.0 * p[0]
    return np.where(r < s, np.inf, np.where(r < s + p[3], p[4], np.where(r < s + p[3] + p[5], p[6], 0.0)))


def _kind(e):
    return "well" if e < 0 else "shoulder"


_HS_PARAMS = {0: P("hard-sphere radius; contact distance σ = 2·RHS", "nm"),
              1: P("volume fraction of the hard spheres", "–", "[0, 1)")}


def _sw_sketch():
    return partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[1],
                   halos=lambda p: [(p[0] * p[3], "well")],
                   labels=lambda p: [(p[0], "RHS"), (p[0] * p[3], "λ·RHS")],
                   note="attraction while the dashed ranges overlap")  # fmt: skip


SHEETS = [
    Sheet(
        name="sq_sticky_hard_sphere",
        title="Sticky hard spheres (Baxter)",
        summary="""
Structure factor of adhesive hard spheres in Baxter's model: hard spheres of diameter $\\sigma = 2R_{HS}$ with an
infinitely deep and infinitely narrow attractive well at contact, whose strength is described by the stickiness
parameter $\\tau$ (small $\\tau$ = strong adhesion, $\\tau \\to \\infty$ = hard spheres). Solved analytically in the
Percus–Yevick approximation. Standard model for weakly attractive colloids, microemulsion droplets and proteins
near their cloud point.
""",
        params={**_HS_PARAMS,
                2: P("stickiness parameter τ (∝ inverse adhesion strength); a solution exists only above "
                     "τ_min(η) ≈ 0.09", "–", "τ ≥ τ_min(η)")},
        math=r"""
With $k = q\sigma = 2qR_{HS}$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[\alpha f_2(k) + \beta f_3(k) + \tfrac12\phi\alpha f_5(k)\right]
- 2(\phi\lambda)^2 f_1(k) + 2\phi\lambda\,\frac{\sin k}{k},
$$

$$
\alpha = \frac{(1 + 2\phi - \mu)^2}{(1-\phi)^4}, \qquad
\beta = -\frac{3\phi(2+\phi)^2 - 2\mu(1 + 7\phi + \phi^2) + \mu^2(2+\phi)}{2(1-\phi)^4}, \qquad
\mu = \lambda\phi(1-\phi),
$$

where $\lambda$ is the smaller root of Baxter's quadratic,

$$
\frac{\phi}{12}\lambda^2 - \Big(\tau + \frac{\phi}{1-\phi}\Big)\lambda + \frac{1 + \phi/2}{(1-\phi)^2} = 0
\;\Rightarrow\;
\lambda = \frac{6}{\phi}\left(\varepsilon - \sqrt{\varepsilon^2 - \gamma}\right),\quad
\varepsilon = \tau + \frac{\phi}{1-\phi},\quad \gamma = \frac{\phi(1+\phi/2)}{3(1-\phi)^2}.
$$

A real root requires $\varepsilon^2 \ge \gamma$, i.e. $\tau \ge \tau_{\min}(\phi)$ (about 0.09 at $\phi = 0.2$). The
forward value is

$$
S(0) = \frac{(1-\phi)^4}{(1 + 2\phi - \mu)^2},
$$

which grows without bound towards the spinodal; for $\lambda = 0$ ($\tau \to \infty$) everything reduces to the PY
hard-sphere result.
""" + KERNELS + r"""
**Interaction.** Baxter's adhesive limit of a square well of width $\Delta \to 0$ and depth $\varepsilon \to \infty$ with
$e^{\varepsilon/k_BT}\,\Delta/\sigma \to 1/(12\tau)$. The Mayer function is

$$
f(r) = -\Theta(\sigma - r) + \frac{\sigma}{12\tau}\,\delta(r - \sigma),
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left(1 - \frac{1}{4\tau}\right),
$$

so the second virial coefficient changes sign at $\tau = 1/4$. $g(r)$ contains the contact peak
$\tfrac{\lambda\sigma}{12}\,\delta(r-\sigma)$ (smeared by the finite $q$ range in the $g(r)$ panel) and the regular
contact value $g(\sigma^+) = \lambda\tau$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.2, 5.0]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[1],
                       halos=lambda p: [(p[0] * 1.03, "sticky")], labels=lambda p: [(p[0], "RHS")],
                       note="adhesive contact (green): sticky on touching"),  # fmt: skip
        pair=_sticky_pair(),
        references=[BAXTER68, MENON91, REGNAUT89, PEDERSEN, SASFIT],
        notes=[
            "τ below τ_min(η) has no PY solution: the C function reports \"tau is too small\", the port raises an "
            "error. Near τ_min the fluid approaches its spinodal (S(0) → ∞) and the PY solution becomes unreliable.",
            "The g(r) panel is the Fourier transform of S(q); the δ peak at contact appears as a high, narrow maximum.",
            "For a well of finite width use sq_sticky_hard_sphere_2 (contact at 2RHS + Δ) or the square-well "
            "structure factors.",
        ],
        history=[
            "2026-12-12 (C and port): the small-k branch (2qR ≤ 0.01) used a wrong series (S(0) = 0.714 instead of "
            "0.296 at η = 0.2, τ = 1) and the closed form cancelled as 1/k⁶ above it. Now one expression with the "
            "kernels f₁…f₅ (Taylor series for k < 1) for all q.",
        ],
        see_also=["sq_sticky_hard_sphere_2", "sq_thin_square_well_potential", "sq_hard_sphere__py_",
                  "sq_square_well_potential"],
        keywords=["sticky hard spheres", "adhesive spheres", "Baxter", "Percus-Yevick", "structure factor"],
    ),
    Sheet(
        name="sq_sticky_hard_sphere_2",
        title="Sticky hard spheres with a well of width Δ",
        summary="""
Baxter's adhesive hard spheres for particles with a hard core of radius $R_{HS}$ and an attractive layer of width
$\\Delta$: the adhesive contact sits at $\\sigma = 2R_{HS} + \\Delta$ and the Percus–Yevick solution is evaluated for
spheres of diameter $\\sigma$ at the corresponding volume fraction $\\phi_\\sigma = \\phi\\,(\\sigma/2R_{HS})^3$. Written in
Baxter's factorised form.
""",
        params={**_HS_PARAMS,
                2: P("stickiness parameter τ (∝ inverse adhesion strength); a solution exists only above "
                     "τ_min(φ_σ)", "–", "τ ≥ τ_min(φ_σ)"),
                3: P("width of the attractive layer; contact distance σ = 2RHS + Δ", "nm", "[0, ∞)")},
        math=r"""
With $\sigma = 2R_{HS} + \Delta$, $k = q\sigma$ and $\phi_\sigma = \phi(\sigma/2R_{HS})^3$,

$$
S(q) = \frac{1}{a(k)^2 + b(k)^2},
$$

$$
a(k) = 1 - 12\phi_\sigma\left[\frac{C}{\sigma^2} I_0 + \frac{B}{\sigma} I_1 + A I_2\right], \qquad
b(k) = 12\phi_\sigma\left[\frac{C}{\sigma^2} J_0 + \frac{B}{\sigma} J_1 + A J_2\right],
$$

$$
I_0 = \frac{\sin k}{k}, \quad I_1 = I_0 - f_1(k), \quad I_2 = I_0 - 2f_2(k), \qquad
J_0 = k f_1(k), \quad J_1 = k f_2(k), \quad J_2 = k f_3(k),
$$

with Baxter's coefficients of $Q(r)$

$$
A = \frac{1 + 2\phi_\sigma - \mu}{2(1-\phi_\sigma)^2}, \qquad
B = \frac{\sigma(\mu - 3\phi_\sigma)}{2(1-\phi_\sigma)^2}, \qquad
C = -A\sigma^2 - B\sigma + \frac{\lambda\sigma^2}{12}, \qquad \mu = \lambda\phi_\sigma(1-\phi_\sigma),
$$

and $\lambda$ the root of smaller modulus of
$\tfrac{\phi_\sigma}{12}\lambda^2 - (\tau + \tfrac{\phi_\sigma}{1-\phi_\sigma})\lambda + (1+\phi_\sigma/2)/(1-\phi_\sigma)^2 = 0$.
The result equals [sq_sticky_hard_sphere](sq_sticky_hard_sphere.md) with radius $\sigma/2$ and volume fraction
$\phi_\sigma$; $\Delta = 0$ is the original Baxter model.
""" + KERNELS + r"""
**Interaction.** In Baxter's construction the adhesion is the limit of a square well on $2R_{HS} < r < \sigma$ with
$e^{\varepsilon/k_BT} = \sigma/(12\tau\Delta)$. The $U(r)$ panel shows this well for the actual $\Delta$; its $B_2$
approaches $\tfrac{2\pi\sigma^3}{3}(1 - \tfrac{1}{4\tau})$ for $\Delta \ll \sigma$. The regular contact value is
$g(\sigma^+) = \lambda\tau$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.2, 5.0]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[1],
                       halos=lambda p: [(p[0] + p[3] / 2.0, "well"), (p[0] + p[3] / 2.0, "sticky")],
                       labels=lambda p: [(p[0], "RHS"), (p[0] + p[3] / 2.0, "RHS+Δ/2")],
                       note="adhesive layer of width Δ around the hard core"),  # fmt: skip
        pair=_sticky2_pair(),
        references=[BAXTER68, MENON91, REGNAUT89, PEDERSEN, SASFIT],
        notes=[
            "The volume fraction parameter refers to the hard cores (radius RHS); the model internally uses φ_σ of "
            "the spheres of diameter 2RHS + Δ, which must stay below 1.",
            "τ below τ_min(φ_σ) has no solution (\"tau is too small\").",
        ],
        history=[
            "2026-12-12 (C and port): I_j and J_j via the kernels f₁…f₃ (the closed forms cancelled at small k and "
            "were undefined at q = 0).",
        ],
        see_also=["sq_sticky_hard_sphere", "sq_thin_square_well_potential", "sq_hard_sphere_hard_shell_py"],
        keywords=["sticky hard spheres", "adhesive spheres", "Baxter", "structure factor"],
    ),
    Sheet(
        name="sq_square_well_potential",
        title="Square-well potential (Sharma & Sharma)",
        summary="""
Structure factor of hard spheres with an attractive square well of depth $\\varepsilon$ and range $\\lambda\\sigma$,
in the closure of Sharma and Sharma: a hard-sphere direct correlation function inside the core and
$c(r) = \\varepsilon/k_BT$ (random-phase / mean-spherical tail) in the well. Analytic and fast; adequate for weak
attraction ($\\varepsilon \\lesssim k_BT$).
""",
        params={**_HS_PARAMS,
                2: P("well depth ε/k_BT (> 0 attractive well, < 0 repulsive shoulder)", "–"),
                3: P("relative range of the well, λ > 1; well width Δ = 2·RHS·(λ − 1)", "–", "(1, ∞)")},
        math=r"""
With $\sigma = 2R_{HS}$, $k = q\sigma$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[\alpha f_2(k) + \beta f_3(k) + \gamma f_5(k)
- \frac{\varepsilon}{k_BT}\left(\lambda^3 f_2(\lambda k) - f_2(k)\right)\right],
$$

$$
\alpha = \frac{(1+2\phi)^2 + \phi^3(\phi - 4)}{(1-\phi)^4}, \qquad
\beta = -\frac{\phi}{3}\,\frac{18 + 20\phi - 12\phi^2 + \phi^4}{(1-\phi)^4}, \qquad \gamma = \frac{\phi\alpha}{2}.
$$

$C(k) = n\hat c(q)$ is the transform of

$$
c(r) = \begin{cases} -\left[\alpha + \beta\,\dfrac{r}{\sigma} + \gamma\left(\dfrac{r}{\sigma}\right)^3\right], & r < \sigma \\[6pt]
\varepsilon/k_BT, & \sigma < r < \lambda\sigma \\ 0, & r > \lambda\sigma . \end{cases}
$$

The hard-sphere coefficients differ from the PY ones; for $\varepsilon = 0$ they give exactly the Carnahan–Starling
compressibility, $S(0) = (1-\phi)^4/(1 + 4\phi + 4\phi^2 - 4\phi^3 + \phi^4)$. In general

$$
\frac{1}{S(0)} = 1 + 24\phi\left[\frac{\alpha}{3} + \frac{\beta}{4} + \frac{\gamma}{6}
- \frac{\varepsilon}{k_BT}\,\frac{\lambda^3 - 1}{3}\right],
$$

and $S(0)$ diverges at the spinodal of the model.
""" + KERNELS + r"""
**Interaction.**

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ -\varepsilon, & \sigma < r < \lambda\sigma \\ 0, & r > \lambda\sigma, \end{cases}
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left[1 - \left(e^{\varepsilon/k_BT} - 1\right)(\lambda^3 - 1)\right].
$$

The closure linearises the Mayer function of the well ($e^{\varepsilon/k_BT} - 1 \approx \varepsilon/k_BT$); the
[Zepeda-López](sq_square_well_zepeda_lopez.md) variant keeps the full Mayer function.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.0, 1.0]), logy=False),
        sketch=_sw_sketch(),
        pair=_sw_pair(),
        references=[SHARMA77, ZEPEDA19, PEDERSEN, SASFIT],
        notes=[
            "Negative ε/k_BT gives a repulsive square shoulder.",
            "Near the spinodal (1 − C(0) → 0) S(q) diverges at small q; beyond it the model is unphysical "
            "(negative S(0)).",
            "The closure fixes c(r) inside the core to the hard-sphere form, so g(r) is not zero inside the core "
            "(g(r) panel); the error grows with the well depth.",
        ],
        history=[
            "2026-12-12 (C and port): written with the kernels f₂, f₃, f₅ (the closed form cancelled as 1/k⁶: S(q) "
            "was wrong for qσ ≲ 0.1 and undefined at q = 0).",
        ],
        see_also=["sq_square_well_zepeda_lopez", "sq_square_well_nonlin_orpa", "sq_square_well_potential_2",
                  "sq_thin_square_well_potential", "sq_two_piecewise_constant"],
        keywords=["square well", "attraction", "mean spherical approximation", "structure factor"],
    ),
    Sheet(
        name="sq_square_well_zepeda_lopez",
        title="Square-well potential (Zepeda-López et al.)",
        summary="""
Square-well fluid in the analytic approximation of Zepeda-López et al.: the direct correlation function is the
Percus–Yevick hard-sphere one with the Verlet–Weis correction inside the core plus the full Mayer function
$e^{\\varepsilon/k_BT} - 1$ in the well. It contains the [Sharma–Sharma](sq_square_well_potential.md) model as its
linearisation and is more accurate at low temperature and low density.
""",
        params={**_HS_PARAMS,
                2: P("well depth ε/k_BT (> 0 attractive well, < 0 repulsive shoulder)", "–"),
                3: P("relative range of the well, λ > 1", "–", "(1, ∞)")},
        math=r"""
With $\sigma = 2R_{HS}$, $k = q\sigma$ and the number density $n = 6\phi/(\pi\sigma^3)$,

$$
S(q) = \frac{1}{1 - \rho^*_{\mathrm{VW}}\,\hat c_0(k\,\sigma_{\mathrm{VW}}/\sigma;\ \phi_{\mathrm{VW}})
- \rho^*\,\hat c_1(k)},
\qquad \rho^* = n\sigma^3 = \frac{6\phi}{\pi}, \quad
\rho^*_{\mathrm{VW}} = n\sigma_{\mathrm{VW}}^3 = \frac{6\phi_{\mathrm{VW}}}{\pi},
$$

with the Verlet–Weis shifted hard-sphere reference, which keeps the number density
($\phi_{\mathrm{VW}}/\sigma_{\mathrm{VW}}^3 = \phi/\sigma^3$, Verlet & Weis Eq. 2.5),

$$
\phi_{\mathrm{VW}} = \phi\left(1 - \frac{\phi}{16}\right), \qquad
\sigma_{\mathrm{VW}} = \sigma\left(\frac{\phi_{\mathrm{VW}}}{\phi}\right)^{1/3},
$$

so that the hard-sphere term is the Percus–Yevick $1 - 1/S_{\mathrm{PY}}$ of spheres of diameter $\sigma_{\mathrm{VW}}$ at
$\phi_{\mathrm{VW}}$. Here $\hat c_0(k;\phi)$ is the transform (in units of its own diameter) of the PY direct
correlation function $c_0(r) = -\alpha - \beta r - \tfrac{\phi\alpha}{2}r^3$
($r < 1$; PY $\alpha$, $\beta$ as in [sq_hard_sphere__py_](../hard_spheres/sq_hard_sphere__py_.md)), and the transform of the Mayer
function of the well

$$
\hat c_1(k) = 4\pi\left(e^{\varepsilon/k_BT} - 1\right)\int_1^{\lambda} r^2\,\frac{\sin kr}{kr}\,\mathrm dr
= 4\pi\left(e^{\varepsilon/k_BT} - 1\right)\frac{k(\cos k - \lambda\cos\lambda k) + \sin\lambda k - \sin k}{k^3}.
$$

Expanding $e^{\varepsilon/k_BT} - 1 \approx \varepsilon/k_BT$ gives a Sharma–Sharma-type result.

**Interaction.** Square well, $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \lambda\sigma$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3}[1 - (e^{\varepsilon/k_BT} - 1)(\lambda^3 - 1)]$, which the model reproduces at low density.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.0, 0.7]), logy=False),
        sketch=_sw_sketch(),
        pair=_sw_pair(),
        references=[ZEPEDA19, VW72, SHARMA77, PEDERSEN, SASFIT],
        notes=[
            "Both transforms use Taylor series at small k (C and port).",
            "The paper (Eqs. 3.3, 3.9) writes S(k) = [1 − ρ*ĉ₀(k) − ρ*ĉ₁(k)]⁻¹ in units of σ and only states that the "
            "Verlet–Weis correction replaces φ by φ_VW = φ(1 − φ/16) with σ_VW = σ(φ_VW/φ)^{1/3}; how σ_VW enters ĉ₀ "
            "is not spelled out (nor in the follow-up J. Chem. Phys. 154, 174901 (2021), which uses the same "
            "S = 1/(nE), E = 1/n − c_HS^{PY/VW} − f_A). The density factor 6φ_VW/π used here follows from the "
            "conservation of the number density in Verlet & Weis' construction; for ε = 0 it gives S(0) = 0.2131 at "
            "φ = 0.2 (Carnahan–Starling 0.2123, PY 0.2090).",
            "The spinodal lies at ε/k_BT ≈ 0.80 for φ = 0.2, λ = 1.5 (S(0) → ∞); beyond it S(q) has a pole and "
            "negative values, which is why the plot stops at 0.7.",
            "Like the Sharma–Sharma closure, the model does not enforce g(r) = 0 inside the core (see the g(r) "
            "panel); the nonlinear ORPA does.",
        ],
        history=[
            "2026-12-13 (C and port): the hard-sphere term is multiplied by 6φ_VW/π (was 6φ/π, too large by "
            "1/(1 − φ/16)); S(0) at ε = 0, φ = 0.2 changes from 0.2110 to 0.2131. φ = 0 returns S = 1 (was NaN).",
        ],
        see_also=["sq_square_well_potential", "sq_square_well_nonlin_orpa", "sq_hard_sphere__gh_"],
        keywords=["square well", "Mayer function", "Verlet-Weis", "structure factor"],
    ),
    Sheet(
        name="sq_square_well_nonlin_orpa",
        title="Square-well potential, nonlinear ORPA",
        summary="""
Square-well fluid in the nonlinear optimised random-phase approximation (ORPA) of Pini, Parola and Reatto: the
direct correlation function is the PY hard-sphere one plus the Mayer function of the well, plus a cubic polynomial
inside the core whose four coefficients are fitted numerically so that $g(r)$ vanishes inside the core. More
accurate than the analytic closures for narrow, deep wells, at the cost of a small nonlinear solve per parameter
set.
""",
        params={**_HS_PARAMS,
                2: P("well depth ε/k_BT (> 0 attractive)", "–"),
                3: P("relative range of the well, λ > 1", "–", "(1, ∞)")},
        math=r"""
In reduced units ($\sigma = 2R_{HS} = 1$, $k = q\sigma$, $\rho^* = 6\phi/\pi$)

$$
S(q) = \frac{1}{1 - \rho^*\,\hat c(k)}, \qquad
\hat c(k) = \hat c_{\mathrm{PY}}(k;\phi) + \hat c_1(k) + \sum_{j=0}^{3} u_j\,\hat P_j(k),
$$

with $\hat c_1$ the transform of the Mayer function $e^{\varepsilon/k_BT} - 1$ on $1 < r < \lambda$ (as in the
[Zepeda-López](sq_square_well_zepeda_lopez.md) model) and $\hat P_j$ the transforms of $r^j$ on $r < 1$,

$$
\hat P_j(k) = 4\pi\int_0^1 r^{j+2}\,\frac{\sin kr}{kr}\,\mathrm dr .
$$

The coefficients $u_j$ enforce the core condition $h(r) = g(r) - 1 = -1$ for $r < 1$ in the projected form

$$
\frac{1}{2\pi^2}\int_0^\infty k^2\,\hat P_j(k)\,\frac{\hat c(k)}{1 - \rho^*\hat c(k)}\,\mathrm dk = -\hat P_j(0),
\qquad j = 0,\dots,3,
$$

solved by Newton–Powell iteration on a $k$ grid ($k \le 60$, 6000 points) with a continuation in the well depth
from $\varepsilon/k_BT = 0.05$ in 15 steps.

**Interaction.** Square well, $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \lambda\sigma$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3}[1 - (e^{\varepsilon/k_BT} - 1)(\lambda^3 - 1)]$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.2, 0.65]), logy=False),
        sketch=_sw_sketch(),
        pair=_sw_pair(),
        references=[PPR02, SASTRE18, ZEPEDA19, PEDERSEN, SASFIT],
        notes=[
            "If the continuation fails (close to the spinodal or for very deep wells) the C function reports \"did not "
            "converge\" and the port raises an error.",
            "The solution is cached per (φ, λ, ε): a fit varying only RHS does not repeat the solve.",
            "The C cache of the last solution is thread-local (since 2026-12-13; before a plain static shared between "
            "threads), the port's cache is protected by a lock; both may be evaluated in parallel.",
            "The spinodal lies at ε/k_BT ≈ 0.72 for φ = 0.2, λ = 1.5; beyond it the solver may still converge but "
            "S(q) has a pole and negative values. As Pini, Parola & Reatto state, the theory has no solution inside "
            "the liquid–vapour coexistence region: a converged solve is not necessarily physical, check S(q) ≥ 0.",
            "Validation noted in the SASfit header and in pyOZsolver (pysasfit.oz.orpaWrapper): for λ = 1.5 the "
            "breakdown into negative S(q) at low density (η = 0.08) lies close to the simulated critical "
            "temperature T*_c = 1.218, i.e. ε/k_BT_c = 0.821 (Sastre 2019). Against pyOZsolver's numerical "
            "square-well + PY solution (φ = 0.15, ε/k_BT = 0.5, well width 0.3σ) ORPA deviates by 0.057 at most "
            "(mean 0.013), the Sharma–Sharma formula by 0.33 (mean 0.10).",
            "pyOZsolver offers the same model as an analytic reference (pysasfit.oz.orpaWrapper.orpa_compute, Python "
            "port or the stand-alone C library liborpa built from extern/oz/orpa_c_source).",
            "The core condition is imposed on four moments (r⁰…r³) only, so g(r) inside the core is small but not "
            "exactly zero (g(r) panel); compare the much larger violations of the analytic closures.",
        ],
        see_also=["sq_square_well_zepeda_lopez", "sq_square_well_potential", "sq_two_piecewise_constant"],
        keywords=["square well", "ORPA", "optimized random phase approximation", "structure factor"],
    ),
    Sheet(
        name="sq_square_well_potential_2",
        title="Narrow square well, first order in density",
        summary="""
Structure factor of hard spheres with a narrow attractive square well of width $\\Delta$ at contact, to first order
in the density: $S(q) = 1 + n\\,\\hat f(q)$ with the Mayer function of the potential. It is the low-density (second
virial) limit and is only meaningful for dilute systems ($\\phi \\lesssim 0.05$); at larger $\\phi$ it becomes
negative at small $q$.
""",
        params={**_HS_PARAMS,
                2: P("well depth ε/k_BT (≥ 0, attractive)", "–", "[0, ∞)"),
                3: P("width of the well (absolute, Δ ≪ 2RHS)", "nm", "[0, ∞)")},
        math=r"""
With $\sigma = 2R_{HS}$, $k = q\sigma$ and $n = 6\phi/(\pi\sigma^3)$,

$$
S(q) = 1 + n\,\hat f(q) = 1 - 4\pi n\sigma^3\,\frac{\sin k - k\cos k}{k^3}
+ 4\pi n\sigma^2\left(e^{\varepsilon/k_BT} - 1\right)\Delta\,\frac{\sin k}{k},
$$

the transform of the Mayer function $f = -1$ ($r < \sigma$), $e^{\varepsilon/k_BT} - 1$ ($\sigma < r < \sigma + \Delta$,
evaluated for $\Delta \ll \sigma$). At $q = 0$

$$
S(0) = 1 - 2nB_2 = 1 - 8\phi + 24\phi\left(e^{\varepsilon/k_BT} - 1\right)\frac{\Delta}{\sigma} .
$$

**Interaction.** $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \sigma + \Delta$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3} - 2\pi\sigma^2\Delta\,(e^{\varepsilon/k_BT} - 1)$ (thin-well limit).
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(2, [0.0, 2.0]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[1],
                       halos=lambda p: [(p[0] + p[3] / 2.0, "well")],
                       labels=lambda p: [(p[0], "RHS"), (p[0] + p[3] / 2.0, "RHS+Δ/2")],
                       note="dilute: first order in the density"),  # fmt: skip
        pair=Pair(potential=lambda r, p: _well(r, 2.0 * p[0], 2.0 * p[0] + p[3], p[2]),
                  rmax=lambda p: 6.0 * p[0], density=_n, core=lambda p: 2.0 * p[0]),
        references=[PEDERSEN, SASFIT],
        notes=[
            "Default volume fraction 0.02 (since 2026-12-13; the former default 0.2 lies far outside the validity of "
            "a first-order expansion and gives S(0) < 0).",
            "For concentrated systems use the sticky hard sphere or the square-well closures of this plugin.",
            "C fix 2026-11-27: the small-x series of (sin x − x cos x)/x³ used the integer 1/3 (= 0).",
        ],
        see_also=["sq_sticky_hard_sphere_2", "sq_square_well_potential", "sq_thin_square_well_potential"],
        keywords=["square well", "second virial", "dilute", "structure factor"],
    ),
    Sheet(
        name="sq_thin_square_well_potential",
        title="Thin square well (Menon, Manohar & Rao)",
        summary="""
Hard spheres with a thin attractive square well of finite depth $U$ and relative width $\\epsilon$, in the Percus–Yevick
treatment of Menon, Manohar and Rao. The well is mapped on Baxter's stickiness $\\tau = e^{-U/k_BT}/(12\\epsilon)$ and
the finite width is kept to first order. Describes short-range attraction with physically interpretable depth and
range.
""",
        params={0: P("hard-sphere radius; the well spans 2RHS < r < σ = 2RHS/(1 − ε)", "nm"),
                1: P("well depth U/k_BT (> 0 attractive)", "–"),
                2: P("volume fraction of the hard spheres", "–", "[0, 1)"),
                3: P("relative width of the well ε = Δ/σ (Δ = σ − 2RHS); values up to about 0.05", "–", "(0, 0.1]")},
        math=r"""
With $\sigma = 2R_{HS}/(1-\epsilon)$ (outer edge of the well), $k = q\sigma$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 + C(k)},
$$

$$
\begin{aligned}
C(k) ={}& 24\phi\left[\alpha f_2(k) + \beta f_3(k) + \tfrac12\phi\alpha f_5(k)\right]
+ (2\phi\lambda\epsilon)^2\left[f_2(\epsilon k) - \tfrac12 f_3(\epsilon k)\right] \\
&+ 2(\phi\lambda)^2\left[f_1(k) - \epsilon^2 f_1(\epsilon k)\right]
- \frac{2\phi\lambda}{\epsilon}\left[f_1(k) - (1-\epsilon)^2 f_1\big((1-\epsilon)k\big)\right] \\
&- 24\phi\left[f_2(k) - (1-\epsilon)^3 f_2\big((1-\epsilon)k\big)\right],
\end{aligned}
$$

$$
\tau = \frac{e^{-U/k_BT}}{12\,\epsilon}, \quad \Delta_\tau = \tau + \frac{\phi}{1-\phi}, \quad
\Gamma = \frac{\phi(1+\phi/2)}{3(1-\phi)^2}, \quad
\lambda = \frac{6}{\phi}\left(\Delta_\tau - \sqrt{\Delta_\tau^2 - \Gamma}\right),
$$

$\mu = \lambda\phi(1-\phi)$ and $\alpha$, $\beta$ as for [sticky hard spheres](sq_sticky_hard_sphere.md). For
$\epsilon \to 0$ at fixed $\tau$ the result tends to Baxter's sticky hard spheres. A real $\lambda$ requires
$\Delta_\tau^2 \ge \Gamma$ (not too deep a well).
""" + KERNELS + r"""
**Interaction.** $U(r) = \infty$ for $r < 2R_{HS}$, $-U$ for $2R_{HS} < r < \sigma$, 0 beyond;
$B_2 = \tfrac{2\pi}{3}\left[(2R_{HS})^3 - (e^{U/k_BT} - 1)(\sigma^3 - (2R_{HS})^3)\right]$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(1, [0.0, 1.5]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[2],
                       halos=lambda p: [(p[0] / (1.0 - p[3]), "well")],
                       labels=lambda p: [(p[0], "RHS"), (p[0] / (1.0 - p[3]), "σ/2")],
                       note="thin attractive layer"),  # fmt: skip
        pair=Pair(potential=lambda r, p: _well(r, 2.0 * p[0], 2.0 * p[0] / (1.0 - p[3]), p[1]),
                  rmax=lambda p: 6.0 * p[0], density=lambda p: _n(p, 2), core=lambda p: 2.0 * p[0]),
        references=[MENON91, BAXTER68, PEDERSEN, SASFIT],
        notes=[
            "Parameter order: RHS, U/kT, fp, epsilon (the volume fraction is the third parameter).",
            "Too deep wells (Δ_τ² < Γ) have no solution; C and port then return NaN.",
            "τ = e^{−U/kT}/(12ε) is Eq. (21) of Menon, Manohar & Rao (1991), obtained by expanding in the "
            "perturbation parameter ε = Δ/(2RHS + Δ). The conventional mapping from the second virial coefficient, "
            "1/τ = 4(e^{U/kT} − 1)[(σ/2RHS)³ − 1] (their Eq. 6), agrees with it for e^{U/kT} ≫ 1 and ε → 0.",
        ],
        history=[
            "2026-12-12 (C and port): the kernels f₁…f₅ use their Taylor series for k < 1 (the closed forms "
            "cancelled: S(q) was wrong for qσ ≲ 0.1, e.g. at εqσ, and undefined at q = 0).",
        ],
        see_also=["sq_sticky_hard_sphere", "sq_sticky_hard_sphere_2", "sq_square_well_potential"],
        keywords=["square well", "thin well", "sticky hard spheres", "structure factor"],
    ),
    Sheet(
        name="sq_two_piecewise_constant",
        title="Hard spheres with two square steps (RFA)",
        summary="""
Structure factor of hard spheres with a two-step piecewise-constant potential beyond contact (any combination of
square shoulders and wells), in the rational-function approximation (RFA) of Santos, Yuste and López de Haro.
Useful for soft-shell colloids, star polymers and micelles with a repulsive corona, or shoulder-plus-well
interactions.
""",
        params={0: P("hard-sphere radius; contact distance σ = 2·RHS", "nm"),
                1: P("not used", "–"),
                2: P("volume fraction of the hard spheres", "–", "[0, 1)"),
                3: P("width of the first step (σ < r < σ + Δ₁)", "nm", "(0, ∞)"),
                4: P("height of the first step E₁/k_BT (> 0 shoulder, < 0 well)", "–"),
                5: P("width of the second step (σ + Δ₁ < r < σ + Δ₁ + Δ₂)", "nm", "(0, ∞)"),
                6: P("height of the second step E₂/k_BT (> 0 shoulder, < 0 well)", "–")},
        math=r"""
With $\sigma = 2R_{HS}$, the step positions $\lambda_1 = 1 + \Delta_1/\sigma$, $\lambda_2 = 1 + (\Delta_1 + \Delta_2)/\sigma$
and the Laplace variable $s$ (units $1/\sigma$), the RFA writes

$$
F(s) = -\frac{1}{12\eta}\,
\frac{\sum_{j=0}^{2}(A_j + B_j s)\,e^{-(\lambda_j - 1)s}}{1 + S_1 s + S_2 s^2 + S_3 s^3},
\qquad
G(s) = \frac{s F(s)\,e^{-s}}{1 + 12\eta F(s)\,e^{-s}},
$$

($\lambda_0 = 1$) and

$$
S(q) = 1 - 12\eta\,\frac{G(s) - G(-s)}{s}\bigg|_{s = \mathrm i q\sigma} .
$$

$A_0 = 1 - A_1 - A_2$; with $C_k = \sum_{j=1}^{2}\left[A_j(\lambda_j-1)^k - kB_j(\lambda_j-1)^{k-1}\right]$ the exact
small-$s$ behaviour fixes

$$
B_0 = C_1 + \frac{\eta\,(6C_2 + 4C_3 + C_4)}{2(1+2\eta)} + \frac{1 + \eta/2}{1 + 2\eta}, \quad
S_1 = B_0 - C_1 - 1, \quad S_2 = \tfrac12 - B_0 + C_1 + \tfrac12 C_2,
$$

$$
S_3 = \tfrac12(B_0 - C_1 - C_2) - \tfrac16 C_3 - \frac{1+2\eta}{12\eta}.
$$

The remaining coefficients follow from the continuity of the cavity function $y(r) = g(r)\,e^{U(r)/k_BT}$ at the
steps: in **RFA1** $A_1 = e^{-E_2/k_BT} - e^{-E_1/k_BT}$ and $A_2 = 1 - e^{-E_2/k_BT}$ (the jumps of $g$) and
$B_1$, $B_2$ are solved numerically; in **RFA2** $A_j$ and $B_j$ are all solved. SASfit's setting `robertus_p`
selects RFA1 (1), RFA2 (2) or, by default, the mean of both.

**Interaction.**

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ E_1, & \sigma < r < \lambda_1\sigma \\ E_2, & \lambda_1\sigma < r < \lambda_2\sigma
\\ 0, & r > \lambda_2\sigma, \end{cases}
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left[1 - \sum_{j=1}^{2}\left(e^{-E_j/k_BT} - 1\right)(\lambda_j^3 - \lambda_{j-1}^3)\right].
$$
""",
        plot=Plot(kind="sq", q=(0.0, 1.0), vary=(6, [-1.0, 0.0]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[2],
                       halos=lambda p: [(p[0] + p[3] / 2.0, _kind(p[4])),
                                        (p[0] + (p[3] + p[5]) / 2.0, _kind(p[6]))],
                       labels=lambda p: [(p[0], "RHS"), (p[0] + (p[3] + p[5]) / 2.0, "RHS+(Δ₁+Δ₂)/2")],
                       note="orange: shoulder, blue: well"),  # fmt: skip
        pair=Pair(potential=_two_step, rmax=lambda p: max(6.0 * p[0], 2.0 * p[0] + 2.0 * (p[3] + p[5])),
                  density=lambda p: _n(p, 2), core=lambda p: 2.0 * p[0]),
        references=[SYH12, SYHBO13, LRYS18, PEDERSEN, SASFIT],
        notes=[
            "The second parameter is a placeholder (dummy).",
            "The B_j (and A_j) are found with a Newton–Powell solver; the port starts from (10, 0, 0, 0) like C and "
            "falls back to a continuation in the step heights; C warm-starts from the previous call of the same "
            "thread (thread-local since 2026-12-13), so results can differ by ~10⁻¹⁰ depending on the call order.",
            "For qσ < 0.25 S is evaluated with Cauchy's integral formula on |qσ| = 0.5 (the RFA expression cancels "
            "to third order at q = 0).",
        ],
        history=[
            "2026-12-12 (C): small-q evaluation by Cauchy's integral formula as in the port; before, S(q) was wrong "
            "below qσ ≈ 0.03 (≈ 10⁹ at qσ = 10⁻⁴) and undefined at q = 0.",
        ],
        see_also=["sq_square_well_potential", "sq_square_well_zepeda_lopez", "sq_hard_sphere__cs_"],
        keywords=["square shoulder", "square well", "piecewise constant potential", "rational function approximation",
                  "structure factor"],
    ),
]
