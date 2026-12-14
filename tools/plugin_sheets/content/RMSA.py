"""Sheet of the plugin RMSA: rescaled mean spherical approximation for charged colloids (Hayter–Penfold,
Hansen–Hayter)."""

import math
from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Pair, Plot, Ref, Sheet
from .common import SASFIT
from .twoyukawa import HOYE77, HP81

HH82 = Ref("Hansen, J.-P. & Hayter, J. B. (1982). A rescaled MSA structure factor for dilute charged colloidal "
           "dispersions. Mol. Phys. 46, 651–656.", doi="10.1080/00268978200101471")
KC83 = Ref("Kotlarchyk, M. & Chen, S.-H. (1983). Analysis of small angle neutron scattering spectra from polydisperse "
           "interacting colloids. J. Chem. Phys. 79, 2461–2469.")
SASVIEW_HP = Ref("SasView model hayter_msa (Hayter's routines SQHPA/SQCOEF/SQFUN).",
                 url="https://www.sasview.org/docs/user/models/hayter_msa.html")


def _phys(p):
    """(n [Å⁻³], Debye length [Å], k = κσ, contact potential βU(σ⁺)) as in rmsa_physical.c."""
    from pysasfit.studio.ports.sqliquid import _rmsa_phys

    R, Z, phi, T, cs, eps = p[:6]
    gamma, lscr = _rmsa_phys(R, Z, phi, T, cs, eps)
    k = 2 * R / lscr
    return phi / (4.0 / 3.0 * math.pi * R**3), lscr, k, gamma * math.exp(-min(k, 200.0))


def _u(r, p):
    _, lscr, _, contact = _phys(p)
    s = 2 * p[0]
    r = np.asarray(r, float)
    rs = np.where(r < s, s, r)
    return np.where(r < s, np.inf, contact * s / rs * np.exp(-(rs - s) / lscr))


SHEETS = [
    Sheet(
        name="sq_RMSA",
        title="Charged spheres, rescaled MSA (Hayter–Penfold / Hansen–Hayter)",
        summary="""
Structure factor of charged colloidal spheres (micelles, proteins, latex) with a screened Coulomb (DLVO) repulsion,
in the mean spherical approximation of Hayter & Penfold with the rescaling of Hansen & Hayter for dilute,
weakly screened systems. Input are the physical quantities – radius, effective charge, volume fraction, temperature,
1:1 salt concentration and dielectric constant – from which the Debye screening length and the contact potential
follow. **Lengths in Å, q in Å⁻¹.**
""",
        params={0: P("hard-sphere radius R of the macroion; σ = 2R", "Å", "(0, ∞)"),
                1: P("effective charge Z of the macroion in elementary charges (its sign does not matter)", "e"),
                2: P("volume fraction η of the macroions", "–", "(0, 1)"),
                3: P("temperature", "K", "(0, ∞)"),
                4: P("concentration of added 1:1 salt", "mol/l", "[0, ∞)"),
                5: P("relative permittivity ε of the solvent (78.4 for water at 25 °C)", "–", "(0, ∞)")},
        math=r"""
**Interaction.** Hard spheres of diameter $\sigma = 2R$ with the screened Coulomb repulsion of linearised
Poisson–Boltzmann (DLVO) theory, with $x = r/\sigma$ and $k = \kappa\sigma$,

$$
\frac{U(r)}{k_BT} = \gamma\,\frac{e^{-kx}}{x} \quad (x \ge 1), \qquad
\gamma e^{-k} = \frac{U(\sigma^+)}{k_BT} = \frac{Z^2 e^2}{\pi\varepsilon\varepsilon_0\,\sigma\,(2+k)^2\,k_BT}
= \frac{Z^2\,\ell_B}{\sigma\,(1+\kappa R)^2},
$$

with the Bjerrum length $\ell_B = e^2/(4\pi\varepsilon\varepsilon_0 k_BT)$ (0.71 nm in water at 25 °C). The inverse Debye
length counts the counterions of the macroions ($|Z|$ per particle) and the added salt (concentration $c_s$):

$$
\kappa^2 = \frac{e^2}{\varepsilon\varepsilon_0 k_BT}\,\big(|Z|\,n + 2 N_A c_s\big), \qquad n = \frac{\eta}{\tfrac{4\pi}{3}R^3}.
$$

**MSA.** With the closure $g(r) = 0$ for $r < \sigma$ and $c(r) = -U(r)/k_BT$ for $r > \sigma$ the Ornstein–Zernike
equation is solved analytically (Hayter & Penfold 1981): the coefficients follow from a quartic, and the root is the one
that gives $g(r) \approx 0$ near contact. This is the one-Yukawa MSA of `sq_one_yukawa` with $K = -\gamma e^{-k}$ and
$Z = k$.

**Rescaling.** For dilute, weakly screened systems the MSA gives an unphysical $g(\sigma^+) < 0$. Hansen & Hayter
then increase the hard-sphere diameter to $\sigma' > \sigma$ (volume fraction $\eta' = \eta(\sigma'/\sigma)^3$) while
keeping the potential for $r \ge \sigma'$, i.e. $k' = \kappa\sigma'$ and contact potential $U(\sigma')/k_BT$, and choose
$\sigma'$ such that $g(\sigma'^+) = 0$ (Gillan's condition). This is done automatically when the unrescaled solution
has $g(\sigma^+) < 0$; $S(q)$ is then evaluated at $q\sigma'$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(4, [0.001, 0.1]), unit="Å"),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[2],
                       halos=lambda p: [(p[0] + _phys(p)[1], "shoulder")],
                       labels=lambda p: [(p[0], "R"), (p[0] + _phys(p)[1], "R + 1/κ")],
                       note="orange: Debye screening length around each particle"),  # fmt: skip
        pair=Pair(potential=_u, rmax=lambda p: 2 * p[0] + 6 * _phys(p)[1], density=lambda p: _phys(p)[0],
                  core=lambda p: 2 * p[0]),
        references=[HP81, HH82, HOYE77, KC83, SASVIEW_HP, SASFIT],
        notes=[
            "At the default parameters 1/κ ≈ 23 Å, κσ ≈ 2.6 and U(σ⁺) ≈ 9.0 k_BT.",
            "The charge Z is an effective (renormalised) charge; for strongly charged particles it is much smaller "
            "than the structural charge. Only Z² and |Z| enter, so the sign of the charge does not matter.",
            "The C code keeps the solution of the last parameter set per thread and starts a new solution from the "
            "previous one for small parameter changes (fits); the port solves from scratch (same root within 1e-10).",
            "For κσ > 15 a large-screening branch is used; κσ is capped at 200 (the potential is then negligible).",
        ],
        history=[
            "2026-11-27 (C and port): large-screening branch w56 = m5 l6 − l5 m6 (the jscatter-derived code had "
            "l5 l6, a jump of S(q) by up to 3 % at κσ = 15).",
            "2026-12-13 (C and port): the conversion of the physical parameters lacked the factor e^{κσ} in γ, so the "
            "contact potential was e^{−κσ} too small (0.074 × at the default parameters: S(0) was 0.51 instead of "
            "0.14). Now identical to SasView's hayter_msa. In the menu the function moved from \"user plugins\" to "
            "\"Yukawa like\".",
        ],
        see_also=["sq_one_yukawa", "sq_two_yukawa", "sq_hard_sphere__py_"],
        keywords=["charged colloids", "Hayter-Penfold", "RMSA", "MSA", "DLVO", "screened Coulomb", "structure factor"],
    ),
]
