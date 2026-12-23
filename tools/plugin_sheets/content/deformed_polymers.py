"""Sheets of the form factors in the menu group "deformed and partly oriented obj." that describe polymers: affinely
deformed chains and rings (plugin deformed_polymers), labelled chains in a uniaxially stretched network (tube models of
Warner-Edwards and Heinrich-Straube-Helmis, plugin deformed_polymer_network) and the reptating chain after a stretching
step (Hong & Noolandi, plugin reptating_chain). All are 2D functions of the direction ψ of q on the detector."""

import math

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT
from .polymer_rings import BENSAFI00

WE78 = Ref("Warner, M. & Edwards, S. F. (1978). Neutron scattering from strained polymer networks. J. Phys. A: Math. "
           "Gen. 11, 1649–1655.", doi="10.1088/0305-4470/11/8/024")
HS87 = Ref("Heinrich, G. & Straube, E. (1987). Theoretical investigation of SANS from elastomeric networks with "
           "topological constraints. Polym. Bull. 17, 255–261.", doi="10.1007/BF00285358")
HSH88 = Ref("Heinrich, G., Straube, E. & Helmis, G. (1988). Rubber elasticity of polymer networks: theories. Adv. Polym. "
            "Sci. 85, 33–87.", doi="10.1007/BFb0024050")
STRAUBE94 = Ref("Straube, E., Urban, V., Pyckhout-Hintzen, W. & Richter, D. (1994). SANS investigations of topological "
                "constraints and microscopic deformations in rubberelastic networks. Macromolecules 27, 7681–7688.",
                doi="10.1021/ma00104a025")
STRAUBE95 = Ref("Straube, E., Urban, V., Pyckhout-Hintzen, W., Richter, D. & Glinka, C. J. (1995). Small-angle neutron "
                "scattering investigation of topological constraints and tube deformation in networks. Phys. Rev. "
                "Lett. 74, 4464–4467.", doi="10.1103/PhysRevLett.74.4464")
BLANCHARD04 = Ref("Blanchard, A. (2004). SANS study of the non-linear relaxation mechanisms in a step-strain elongated "
                  "linear polymer melt. PhD thesis, Universität Münster.")
HONG83 = Ref("Hong, K. M. & Noolandi, J. (1983). Non-equilibrium static form factor of a reptating chain. Makromol. "
             "Chem., Rapid Commun. 4, 617–621.", doi="10.1002/marc.1983.030040907")
NOOLANDI84 = Ref("Noolandi, J. & Hong, K. M. (1984). Non-equilibrium correlation function of a reptating chain. "
                 "J. Physique Lett. 45, 149–157.", doi="10.1051/jphyslet:01984004503014900")
BOUE82 = Ref("Boué, F., Nierlich, M., Jannink, G. & Ball, R. (1982). Polymer coil relaxation in uniaxially strained "
             "polystyrene observed by small angle neutron scattering. J. Physique 43, 137–148.")
HAMMOUDA93 = Ref("Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. "
                 "106, 87–133.", doi="10.1007/BFb0025862")

_DEG = "deg"


def _debye(x):
    from pysasfit.studio.ports import reptation

    return reptation.debye(np.asarray(x, float))


def _kratky_psi(curves, psis=(0.0, 90.0), xmax=8.0, ylabel=r"$(qR_g)^2\, I/I_0$"):
    """Kratky plot (q R_g)² I/I_0 against q R_g for curves [(label, callable(x, psi_deg) -> I/I0)] at the directions
    psis (solid ψ = first, dashed second)."""

    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        x = np.linspace(1e-3, xmax, 300)
        cols = (figures.INK, *figures.SERIES, "#9b59b6", "#7f8c8d")
        for (lab, fn), col in zip(curves, cols):
            for ps, ls in zip(psis, ("-", (0, (4, 2)))):
                ax.plot(x, x**2 * fn(x, ps), color=col, lw=1.3, ls=ls,
                        label=f"{lab}" if ps == psis[0] else None)  # fmt: skip
        ax.set_xlabel(r"$q R_g$")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, xmax)
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=7.5, title=f"solid ψ = {psis[0]:g}°, dashed ψ = {psis[1]:g}°", title_fontsize=7.5)

    return draw


def _port(name, p, psi_index, rg=1.0):
    """callable(x = q R_g, psi_deg) -> I/I0 of the port with parameters p (I0 = 1), lengths scaled by rg."""
    from pysasfit.studio import ports

    spec = ports.get(name)

    def f(x, psi):
        pv = np.zeros(50)
        pv[: len(p)] = p
        pv[psi_index] = psi
        return np.asarray(spec.intensity(np.asarray(x, float) / rg, pv), float)

    return f


# ============================================================================================ deformed_polymers
AFFINE_MATH = r"""
**Affine deformation.** If every segment-segment vector of the coil is transformed by the same deformation tensor
(affine deformation), a Gaussian chain stays Gaussian and its form factor is the isotropic one with the squared radius
of gyration replaced by its projection on the direction of $\mathbf q$. With the main axis of the deformation at the
angle $\theta_0$ in the detector plane and $\mathbf q = q(\cos\psi, \sin\psi, 0)$,

$$
\beta(q,\psi) = q^2\left[R_{g,\parallel}^2\cos^2(\psi-\theta_0) + R_{g,\perp}^2\sin^2(\psi-\theta_0)\right],
$$

and the intensity is the isotropic form factor evaluated at $(qR_g)^2 = \beta$. For a uniaxial stretch by $\lambda$ at
constant volume, $R_{g,\parallel} = \lambda R_g$ and $R_{g,\perp} = R_g/\sqrt\lambda$. The iso-intensity lines on the
detector are ellipses with the long axis **perpendicular** to the stretching direction (the coil is longer along
$\theta_0$, so it scatters to smaller $q$ there). For $\nu \ne 1/2$ the substitution is a model assumption (the scaling
of a swollen chain is not affine).
"""

_DEF_PARAMS = {0: P("radius of gyration R_g,∥ along the main deformation axis", "nm", "[0, ∞)"),
               1: P("radius of gyration R_g,⊥ perpendicular to it", "nm", "[0, ∞)"),
               2: P("Flory exponent ν (1/2 Gaussian, 0.588 good solvent)", "–", "(0, ∞)"),
               3: P("forward scattering I(q = 0)", "[I]", "[0, ∞)"),
               4: P("θ₀: direction of the main deformation axis on the detector", _DEG),
               5: P("ψ: direction of q on the detector (set per pixel by the 2D map)", _DEG)}
_DEF_MAPS = [("θ₀ = 0°", {}), ("θ₀ = 45°", {4: 45.0}), ("R_g,∥ = R_g,⊥ = 10 nm", {0: 10.0, 1: 10.0})]
_DEF_HISTORY = ["2026-11-17: the deformed rings checked ψ < 0 on the scratch value of the previous call and lost the "
                "errors of the ring function (uninitialised sub-parameters); the generalized Gaussian chain used the "
                "Guinier approximation for √β < 0.1 (error up to 4·10⁻⁶).",
                "2026-12-18: ψ is a local variable (was stored in p[MAXPAR−1] of the caller's parameters)."]
_DEF_NOTES = ["Only ψ − θ₀ matters; θ₀ and ψ may have any value.",
              "With R_g,∥ = R_g,⊥ the function is the isotropic one for every ψ.",
              "No amplitude and no volume function (`_f`, `_v` return 0)."]


def _sk_def(kind):
    return lambda fig, p: sketches.deformed_chain(
        fig, p, lam=(float(p[0]) / max(float(p[1]), 1e-9)) ** (2.0 / 3.0), theta=float(p[4]), kind=kind,
        note="R_g,∥/R_g,⊥ = λ^(3/2)")


# ============================================================================================ networks
NETW_MATH = r"""
**Tube model.** A labelled chain of radius of gyration $R_g$ (of the free chain) is cross-linked into a network that
is stretched uniaxially by $\lambda$ along the direction $\delta$ in the detector plane, at constant volume:
$\lambda_\parallel = \lambda$, $\lambda_\perp = \lambda^{-1/2}$. The chain is confined to a tube (harmonic potential)
whose mean path deforms affinely, while the fluctuations inside the tube relax. Following Warner & Edwards (1978) in
the form of Straube et al. (1994, eq. 11), with the reduced components $Q_\parallel = qR_g\cos(\psi-\delta)$,
$Q_\perp = qR_g\sin(\psi-\delta)$:

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\,K(x)\,\mathrm dx ,\qquad
\ln K(x) = \sum_{\mu=\parallel,\perp}\Big[-Q_\mu^2\lambda_\mu^2\,x - Q_\mu^2(1-\lambda_\mu^2)\,\xi_\mu
\big(1 - e^{-x/\xi_\mu}\big)\Big] ,
$$

$x$ being the contour distance of two segments in units of the chain length. $\xi_\mu = d_\mu^2/(2\sqrt6\,R_g^2)$ is
the tube diameter in units of $R_g$; the tube itself deforms as $d_\mu = d_0\lambda_\mu^{\nu}$ (Heinrich & Straube
1987: $\nu = 1/2$ for networks; $\nu = 1$ affine tube, $\nu = 0$ undeformed tube). For segments close on the
chain ($x \ll \xi$) $\ln K \to -Q^2x$: the local structure is that of the undeformed coil; for $x \gg \xi$ the chain
follows the affinely deformed tube, $\ln K \to -\sum_\mu Q_\mu^2\lambda_\mu^2 x$. Limits: $d_0 \to 0$ is the affine
(phantom-free) deformation, $I/I_0 = D\big(q^2R_g^2[\lambda^2\cos^2(\psi-\delta) + \lambda^{-1}\sin^2(\psi-\delta)]\big)$
with the Debye function $D$; $d_0 \to \infty$ or $\lambda = 1$ the isotropic Debye function $D(q^2R_g^2)$.
"""

HSH_MATH = r"""
**HSH variant.** Heinrich, Straube & Helmis use one tube diameter for the direction of $\mathbf q$,
$d_\psi = d_0\big[\lambda_\parallel^2\cos^2(\psi-\delta) + \lambda_\perp^2\sin^2(\psi-\delta)\big]^{\nu}$,
$\xi_\psi = d_\psi^2/(2\sqrt6 R_g^2)$, and SASfit adds a retraction coefficient $\gamma \ge 1$ of the chain inside the
deformed tube (Blanchard 2004):

$$
\ln K(x) = \sum_{\mu}\Big[-Q_\mu^2\lambda_\mu^2\Big(\frac{x}{\gamma} - \xi_\psi\big(1 - e^{-x/(\gamma\xi_\psi)}\big)\Big)
 - Q_\mu^2\,\xi_\psi\big(1 - e^{-x/\xi_\psi}\big)\Big] .
$$

A chain section $x$ retracted by $\gamma$ occupies the tube length $x/\gamma$, so the large-scale distances are
$\lambda_\mu^2x/\gamma$; locally ($x \ll \xi_\psi$) $\ln K \to -Q^2x$ as in the WE model. $\gamma = 1$ is the WE
expression with $\xi_\psi$ instead of $\xi_\mu$. (The formula in the SASfit manual puts $\gamma$ into the other
exponential; that form does not reduce to the undeformed coil at small $x$ for $\gamma \ne 1$. The code, documented
here, does.)
"""

RING_NETW = r"""
**Rings.** For a ring the contour distance $x$ is replaced by $x(1-x)$ (Gaussian loop) and

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\,K\big(x(1-x)\big)\,\mathrm dx = 2\int_0^{1/2} K\big(x(1-x)\big)\,\mathrm dx .
$$

$R_g$ is the radius of gyration of the **linear** chain of the same length; the ring has $R_{g,\rm ring}^2 = R_g^2/2$
(the undeformed limit is the Casassa ring with that radius, checked to 10⁻¹⁵).
"""

NUM_NETW = r"""
**Numerics.** $\ln K$ is evaluated without the cancellation of $-ax + a\xi(1 - e^{-x/\xi})$ (as
$-a\xi(u - 1 + e^{-u})$, $u = x/\xi$, with `expm1`; port, and C since 2026-12-23). The integrand is concentrated at small $x$ for large $qR_g$: the
port splits the integral where $\ln K < -45$ and integrates both parts with tanh–sinh quadrature; C uses
`sasfit_integrate`.
"""

_NETW_COMMON = {0: P("forward scattering I(q = 0)", "[I]"),
                1: P("radius of gyration R_g of the undeformed (linear) chain", "nm", "[0, ∞)"),
                2: P("tube diameter d₀ of the undeformed network", "nm", "[0, ∞)"),
                4: P("uniaxial stretch ratio λ along δ (λ_⊥ = λ^{−1/2})", "–", "[0, ∞)"),
                6: P("ψ: direction of q on the detector (set per pixel by the 2D map)", _DEG),
                7: P("δ: stretching direction on the detector", _DEG)}
_WE_PARAMS = {**_NETW_COMMON, 3: P("exponent ν of the tube deformation d_μ = d₀ λ_μ^ν (1/2 networks, 1 affine)", "–",
                                   "(0, ∞)"),
              5: P("not used", "–")}
_HSH_PARAMS = {**_NETW_COMMON, 3: P("exponent ν of the tube deformation (1/2 networks, 1 affine)", "–", "[0, ∞)"),
               5: P("retraction coefficient γ of the chain inside the tube (1: no retraction)", "–", "[1, ∞)")}
_NETW_MAPS = [("λ = 1", {4: 1.0}), ("λ = 1.5", {}), ("λ = 3", {4: 3.0})]
_NETW_HISTORY = ["2026-11-17: the WE functions checked ψ < 0 on the scratch value of the previous call.",
                 "2026-12-18: q and ψ are kept in a local copy of the parameters (were written into p[MAXPAR−2..−1] "
                 "of the caller); integration errors are passed on.",
                 "2026-12-23: ln K without cancellation (expm1) also in C; C and port agree to 10⁻¹⁵."]
_NETW_NOTES = ["Heinrich & Straube (1987) allow −1 ≤ ν ≤ 1 (ν < 0 for trapped entanglements); the code rejects "
               "ν ≤ 0 (WE) and ν < 0 (HSH).",
               "Only ψ − δ matters. The function is the form factor of one labelled chain (I₀ = contrast² × volume "
               "fraction × chain volume for a dilute label in an unlabelled network); interchain terms are not "
               "included.",
               "No amplitude and no volume function."]


def _netw_kratky(name, ring=False, gamma=None):
    rg = 10.0
    curves = []
    for lab, d0 in (("d₀ = 0 (affine)", 1e-6), ("d₀ = 5 nm", 5.0), ("d₀ = 20 nm", 20.0), ("d₀ → ∞ (undeformed)", 1e6)):
        p = [1.0, rg, d0, 0.5, 2.0, gamma if gamma else 1.0, 0.0, 0.0]
        curves.append((lab, _port(name, p, 6, rg)))
    cap = ("Kratky plot (qR_g)²I/I₀ parallel (ψ = δ) and perpendicular to the stretching direction for λ = 2, ν = 1/2"
           + (f", γ = {gamma:g}" if gamma else "") + " and several tube diameters: the tube interpolates between the "
           "affine deformation (d₀ = 0) and the undeformed coil (d₀ → ∞). Compare Straube et al. (1994), Fig. 1.")
    return ("kratky", cap, _kratky_psi(curves, xmax=10.0 if not ring else 14.0), (5.4, 3.3))


def _netw_sheet(name, title, ring, model):
    params = _WE_PARAMS if model == "we" else _HSH_PARAMS
    math_ = NETW_MATH + (HSH_MATH if model == "hsh" else "") + (RING_NETW if ring else "") + NUM_NETW
    summ = (f"Form factor of a labelled {'ring' if ring else 'linear chain'} in a uniaxially stretched polymer network, "
            + ("in the tube model of Warner & Edwards (1978): the tube follows the macroscopic deformation with a "
               "deformation-dependent diameter d_μ = d₀λ_μ^ν along each axis."
               if model == "we" else
               "in the tube model of Heinrich, Straube & Helmis (one tube diameter for the direction of q), with an "
               "additional retraction coefficient γ of the chain inside the deformed tube.")
            + " The 2D pattern is elongated perpendicular to the stretching direction.")
    extras = [_netw_kratky(name, ring)]
    if model == "hsh":
        curves = [(f"γ = {g:g}", _port(name, [1.0, 10.0, 5.0, 0.5, 2.0, g, 0.0, 0.0], 6, 10.0)) for g in (1.0, 1.5, 3.0)]
        extras.append(("gamma", "Kratky plot for γ = 1, 1.5 and 3 (λ = 2, d₀ = 5 nm, R_g = 10 nm): the retraction "
                       "reduces the anisotropy at large scales.", _kratky_psi(curves, xmax=10.0), (5.4, 3.3)))
    return Sheet(
        name=name, title=title, summary=summ.replace("d_μ = d₀λ_μ^ν", "$d_\\mu = d_0\\lambda_\\mu^\\nu$"),
        params=params, math=math_,
        plot=Plot(kind="2d", qmax=1.5, maps=_NETW_MAPS),
        sketch=lambda fig, p: sketches.deformed_chain(fig, p, lam=float(p[4]), theta=float(p[7]),
                                                      kind="ring" if ring else "chain", tube=True,
                                                      note="labelled chain in its tube (orange) in the network"),
        extra_plots=extras,
        references=[WE78, HS87, HSH88, STRAUBE94, STRAUBE95] + ([BLANCHARD04] if model == "hsh" else []) + [SASFIT],
        notes=_NETW_NOTES, history=_NETW_HISTORY,
        see_also=[n for n in ("ff_we__deformed_polym__netw_", "ff_hsh__deformed_polym__netw_",
                              "ff_we__deformed_ringpolym__netw_", "ff_hsh__deformed_ringpolym__netw_",
                              "ff_deformed_generalized_gaussian_chain", "ff_reptating_chain") if n != name],
        keywords=["network", "rubber", "tube model", "uniaxial stretching", "anisotropic", "2D", "SANS"]
        + (["ring"] if ring else []),
    )


# ============================================================================================ reptating chain
REPT_MATH = r"""
**Model** (Hong & Noolandi 1983). A melt is stretched uniaxially by $\lambda$ at time 0 along $\theta_0$ (detector
plane). After a fast Rouse retraction inside the affinely deformed tube, the labelled chain leaves its deformed tube by
reptation (tube renewal from the ends, reptation time $\tau$). The continuum limit of the earthworm model gives

$$
\frac{I}{I_0} = D(\alpha) + \frac{\alpha-\beta}{6}\big(1+e^{-\alpha}\big)H\Big(\alpha,\frac t\tau\Big)
 + \frac{(\alpha-\beta)^2}{6}\,e^{-\beta}\int_0^1 y^3e^{\beta y}\big(1+e^{-\alpha y}\big)
 H\Big(\alpha y,\frac{t}{\tau y^2}\Big)\mathrm dy ,
$$

$$
H(x, t/\tau) = \frac{96}{\pi^2}\sum_{n\ \rm odd}\frac{e^{-n^2t/\tau}}{n^2(n^2\pi^2 + x^2)},\qquad
D(x) = \frac{2(x - 1 + e^{-x})}{x^2},
$$

with $\alpha = q^2R_g^2$ (undeformed chain) and

$$
\beta = \big(\lambda^2q_\parallel^2 + q_\perp^2/\lambda\big)\frac{R_g^2}{E},\qquad
E = \frac12\Big[\lambda + \frac{\operatorname{asinh}\sqrt{\lambda^3-1}}{\sqrt{\lambda(\lambda^3-1)}}\Big] ,
$$

$q_\parallel = q\cos(\psi-\theta_0)$, $q_\perp = q\sin(\psi-\theta_0)$. $E$ is the retraction factor of the contour
length in the deformed tube (Doi–Edwards). **Limits** (checked numerically to 10⁻¹⁴):
$t = 0$: $I/I_0 = D(\beta)$, the Debye function of the affinely deformed, retracted chain ($R_{g,\parallel}^2 =
\lambda^2R_g^2/E$); $t \gg \tau$: $I/I_0 = D(\alpha)$, the isotropic equilibrium coil; $\lambda = 1$: $D(\alpha)$ for all
$t$.

**Numerics.** At $t = 0$ the series for $H$ decays only like $n^{-4}$. The code sums $n \le 99$ and adds the exact tail
of the undamped series, $H(x, 0) = 12/x^2 - 24\tanh(x/2)/x^3$ (from $\sum_{\rm odd}1/(n^2\pi^2+x^2) = \tanh(x/2)/(4x)$),
damped like the first omitted term. The $y$ integral has a layer of width $1/\beta$ at $y = 1$ and is split there.
"""


def _rept_curves():
    rg, lam = 10.0, 3.0
    out = []
    for lab, t in (("t/τ = 0", 0.0), ("0.01", 0.01), ("0.1", 0.1), ("0.3", 0.3), ("t/τ = 3", 3.0)):
        out.append((lab, _port("ff_reptating_chain", [1.0, rg, lam, t, 0.0, 0.0], 5, rg)))
    return out


SHEETS = [
    Sheet(
        name="ff_deformed_generalized_gaussian_chain",
        title="Affinely deformed generalized Gaussian chain",
        summary="""
Form factor of a flexible chain (Flory exponent $\\nu$) that is deformed affinely: different radii of gyration along
and perpendicular to the main axis of the deformation, which lies at the angle $\\theta_0$ on the detector. For
$\\nu = 1/2$ this is the exact form factor of an affinely stretched Gaussian chain (rubber in the affine limit, chains
in an elongational flow before relaxation).
""",
        params=_DEF_PARAMS,
        math=AFFINE_MATH + r"""
**Isotropic form factor** (generalized Gaussian coil, Hammouda 1993), with $u = (2\nu+1)(2\nu+2)\beta/6$:

$$
\frac{I}{I_0} = \frac{1}{\nu}\left[u^{-\frac{1}{2\nu}}\gamma\Big(\frac{1}{2\nu}, u\Big)
- u^{-\frac{1}{\nu}}\gamma\Big(\frac{1}{\nu}, u\Big)\right],
$$

$\gamma$ the lower incomplete gamma function; $\nu = 1/2$ gives the Debye function $D(\beta)$. For $u < 1$ the
convergent series $\frac1\nu\sum_k\frac{(-u)^k}{k!}\big[\frac{1}{1/2\nu+k} - \frac{1}{1/\nu+k}\big]$ is used.
""",
        plot=Plot(kind="2d", qmax=1.0, maps=_DEF_MAPS),
        sketch=_sk_def("chain"),
        references=[HAMMOUDA93, BOUE82, SASFIT],
        notes=_DEF_NOTES, history=_DEF_HISTORY,
        see_also=["ff_generalized_gaussian_coil", "ff_deformed_ring_polymer__bmb_", "ff_deformed_ring_polymer__bz_",
                  "ff_we__deformed_polym__netw_", "ff_reptating_chain"],
        keywords=["deformed", "stretched", "affine", "polymer", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_deformed_ring_polymer__bmb_",
        title="Affinely deformed ring polymer (Bensafi–Maschke–Benmouna)",
        summary="""
Ring polymer with excluded volume (Bensafi, Maschke & Benmouna 2000) that is deformed affinely, with the radii of
gyration $R_{g,\\parallel}$ and $R_{g,\\perp}$ along and perpendicular to the deformation axis at $\\theta_0$.
""",
        params=_DEF_PARAMS,
        math=AFFINE_MATH + r"""
**Isotropic form factor** (`ff_ringpolymerBMB`), with $\epsilon = 2\nu - 1$:

$$
\frac{I}{I_0} = 2\int_0^1(1-x)\exp\big(-\mu\,[x(1-x)]^{1+\epsilon}\big)\mathrm dx,\qquad
\mu = \frac{\beta}{6K_\epsilon},\qquad K_\epsilon = \frac{\Gamma(2+\epsilon)\Gamma(3+\epsilon)}{\Gamma(5+2\epsilon)} ,
$$

so that $I \simeq I_0(1 - \beta/3)$ and $R_g$ is the radius of gyration of the ring. $\nu = 1/2$ is the Casassa ring.
The integrand is symmetric about $x = 1/2$; the port integrates $2\int_0^{X}$ with tanh–sinh nodes, $X$ where
$\mu s(x) > 45$ (end-point layer at large $\beta$).
""",
        plot=Plot(kind="2d", qmax=1.0, maps=_DEF_MAPS),
        sketch=_sk_def("ring"),
        references=[BENSAFI00, SASFIT],
        notes=_DEF_NOTES, history=_DEF_HISTORY,
        see_also=["ff_ringpolymerBMB", "ff_deformed_ring_polymer__bz_", "ff_deformed_generalized_gaussian_chain",
                  "ff_we__deformed_ringpolym__netw_"],
        keywords=["deformed", "ring polymer", "affine", "excluded volume", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_deformed_ring_polymer__bz_",
        title="Affinely deformed ring polymer (Bloomfield–Zimm distances)",
        summary="""
Ring polymer with excluded volume, using the Bloomfield–Zimm form of the segment distances, deformed affinely with
the radii of gyration $R_{g,\\parallel}$ and $R_{g,\\perp}$ along and perpendicular to the deformation axis at
$\\theta_0$.
""",
        params=_DEF_PARAMS,
        math=AFFINE_MATH + r"""
**Isotropic form factor** (`ff_ringpolymerBZ`), with $\epsilon = 2\nu - 1$ and $a = 1+\epsilon$:

$$
\frac{I}{I_0} = 2\int_0^1(1-x)\exp\Big(-\mu\,\frac{[x(1-x)]^{a}}{(1-x)^{a}+x^{a}}\Big)\mathrm dx,\qquad
\mu = \frac{\beta}{6K_\epsilon},\qquad K_\epsilon = \int_0^1\frac{(1-x)^{a+1}x^{a}}{(1-x)^{a}+x^{a}}\mathrm dx .
$$

For $\nu = 1/2$ it coincides with the BMB ring and the Casassa ring; for $\nu \ne 1/2$ it differs from the BMB form
by 5–20 %.
""",
        plot=Plot(kind="2d", qmax=1.0, maps=_DEF_MAPS),
        sketch=_sk_def("ring"),
        references=[BENSAFI00, SASFIT],
        notes=_DEF_NOTES, history=_DEF_HISTORY,
        see_also=["ff_ringpolymerBZ", "ff_deformed_ring_polymer__bmb_", "ff_deformed_generalized_gaussian_chain"],
        keywords=["deformed", "ring polymer", "affine", "excluded volume", "Bloomfield-Zimm", "anisotropic", "2D"],
    ),
    _netw_sheet("ff_we__deformed_polym__netw_", "Labelled chain in a stretched network (Warner–Edwards tube model)",
                False, "we"),
    _netw_sheet("ff_hsh__deformed_polym__netw_",
                "Labelled chain in a stretched network (Heinrich–Straube–Helmis tube model)", False, "hsh"),
    _netw_sheet("ff_we__deformed_ringpolym__netw_", "Labelled ring in a stretched network (Warner–Edwards tube model)",
                True, "we"),
    _netw_sheet("ff_hsh__deformed_ringpolym__netw_",
                "Labelled ring in a stretched network (Heinrich–Straube–Helmis tube model)", True, "hsh"),
    Sheet(
        name="ff_reptating_chain",
        title="Reptating chain after a stretching step (Hong–Noolandi)",
        summary="""
Non-equilibrium form factor of a labelled chain in a polymer melt that was stretched uniaxially by $\\lambda$ (along
$\\theta_0$ on the detector) and then relaxes by reptation: at $t = 0$ the affinely deformed and retracted coil, for
$t \\gg \\tau$ the isotropic coil again. For SANS on step-strain or elongated melts (Boué et al. 1982).
""",
        params={0: P("forward scattering I(q = 0)", "[I]", "[0, ∞)"),
                1: P("radius of gyration R_g of the undeformed chain", "nm", "[0, ∞)"),
                2: P("stretch ratio λ (λ ≥ 1)", "–", "[1, ∞)"),
                3: P("time t after the stretching step in units of the reptation time τ", "–", "[0, ∞)"),
                4: P("θ₀: stretching direction on the detector", _DEG),
                5: P("ψ: direction of q on the detector (set per pixel by the 2D map)", _DEG)},
        math=REPT_MATH,
        plot=Plot(kind="2d", qmax=1.5, params={2: 3.0},
                  maps=[("t/τ = 0", {3: 0.0}), ("t/τ = 0.1", {3: 0.1}), ("t/τ = 1", {3: 1.0})]),
        sketch=lambda fig, p: sketches.deformed_chain(fig, p, lam=float(p[2]), theta=float(p[4]), tube=True,
                                                      note="chain in its deformed tube right after the step"),
        extra_plots=[("relax", "Kratky plot (qR_g)²I/I₀ parallel (ψ = θ₀, solid) and perpendicular (dashed) to the "
                      "stretching direction for λ = 3 at t/τ = 0 … 3: relaxation from the affinely deformed chain "
                      "D(β) to the isotropic coil D(α). Compare Hong & Noolandi (1983), Fig. 2.",
                      _kratky_psi(_rept_curves(), xmax=8.0), (5.4, 3.3))],
        references=[HONG83, NOOLANDI84, BOUE82, SASFIT],
        notes=["The model describes the reptation regime only: it neglects the fast Rouse relaxation inside the tube "
               "(t of the order of the Rouse time) and is valid for q a ≪ 1 (a: tube diameter).",
               "λ < 1 (compression) is rejected (the retraction factor E is defined for λ ≥ 1).",
               "No amplitude and no volume function."],
        history=["2026-11-17: the C code did not multiply with I₀; D(x) lost all digits for small x; ψ < 0 was checked "
                 "on the scratch value of the previous call.",
                 "2026-12-18: H(x, t/τ) includes the tail of the series beyond n = 99 (at t = 0 the truncation made "
                 "I deviate from D(β) by up to 2 % at qR_g = 60); the y integral is split at the end-point layer; "
                 "ψ, α and β are kept in a local copy of the parameters (were written into p[MAXPAR−3..−1] of the "
                 "caller)."],
        see_also=["ff_deformed_generalized_gaussian_chain", "ff_we__deformed_polym__netw_", "ff_gauss"],
        keywords=["reptation", "step strain", "polymer melt", "relaxation", "Doi-Edwards", "anisotropic", "2D"],
    ),
]
