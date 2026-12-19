"""Sheets of the block copolymer micelles with Gaussian chains (plugin spherical_ellipsoidal_micelles, menu group
"spherical & ellipsoidal micelles"): sphere+chains(RW) and ell+chains(RW), each parametrised by R_core and n_agg, by
R_core and V_core (_Rc) or by N_agg and V_core (_Nagg). The model of Pedersen & Gerstenberg (1996) and Pedersen
(2000); the spherical one is compared with the exact scattering equations of pySEBpolymers."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT
from .polymer_stars import SVANEBORG12

PG96 = Ref("Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. "
           "Macromolecules 29, 1363–1365.", doi="10.1021/ma9512115")
PED00 = Ref("Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and "
            "cylindrical cores. J. Appl. Cryst. 33, 637–640.", doi="10.1107/S0021889899012248")
_VOL = "nm³"

BRUSH = r"""
**Model** (Pedersen & Gerstenberg 1996). A micelle of $N$ diblock copolymers consists of a homogeneous core and a
corona of $N$ Gaussian chains, one per molecule, grafted to the core surface. With the excess scattering lengths of
the blocks, $\beta_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$ per core block and
$\beta_b = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm solv})$ per corona block, the four terms are the core, the
chains themselves, the chain–chain and the core–chain interference:

$$
I(q) = N^2\beta_c^2\,\Phi^2(qR) + N\beta_b^2\,P_{\rm D}(q) + N(N-1)\,\beta_b^2\,\psi^2(q)\,S_{cc}(q)
+ 2N^2\beta_c\beta_b\,\Phi(qR)\,\psi(q)\,S_{sc}(q),
$$

$$
\Phi(x) = \frac{3(\sin x - x\cos x)}{x^3},\quad P_{\rm D} = \frac{2(e^{-u}-1+u)}{u^2},\quad
\psi = \frac{1-e^{-u}}{u},\quad u = q^2R_g^2 ,
$$

$P_{\rm D}$ the Debye function of a chain and $\psi$ the amplitude of a Gaussian chain about its end. The chains do
not penetrate the core; Pedersen and Gerstenberg mimic this by placing the starting points at the distance
$R + dR_g$ from the centre (instead of on the surface, $d = 0$), $d \approx 1$:
"""

SPH_TERMS = r"""
$$
S_{cc} = \left[\frac{\sin q(R+dR_g)}{q(R+dR_g)}\right]^2 ,\qquad S_{sc} = \frac{\sin q(R+dR_g)}{q(R+dR_g)} .
$$

For $N < 1$ the chain–chain term is dropped (step function in the C code). Interactions between the chains (excluded
volume in a dense corona) are not included; for those use sphere+chains(SAW).

**Forward scattering and limits.** $I(0) = N^2(\beta_c + \beta_b)^2$, the square of the excess scattering length of
the whole micelle. With $\beta_b = 0$ it is a homogeneous sphere, with $\beta_c = 0$ (core matched) a hollow brush.
At large $q$ the chain term dominates, $I \to 2N\beta_b^2/(qR_g)^2$.

**Check against the scattering equations** (pySEBpolymers). For $d = 0$ the formula is exact: the scattering
equation formalism with $N$ Gaussian polymers attached by one end at independent random points of the surface of a
solid sphere gives the same four terms (agreement to $10^{-12}$). $d > 0$ is the empirical correction.
"""

ELL_TERMS = r"""
**Ellipsoidal core** (Pedersen 2000). The core is a spheroid with the semi-axes $R, R, \varepsilon R$. For the
orientation $\mu = \cos\alpha$ of its axis to $\mathbf q$ the equivalent radius is
$r_e(\mu) = R\sqrt{1-\mu^2+\varepsilon^2\mu^2}$, and all spherical expressions are averaged over $\mu$:

$$
\Phi^2 \to \int_0^1\Phi^2(qr_e)\,\mathrm d\mu,\quad
\psi^2S_{cc} \to \psi^2\int_0^1\left[\frac{\sin q(r_e+dR_g)}{q(r_e+dR_g)}\right]^2\mathrm d\mu,\quad
\Phi\psi S_{sc} \to \psi\int_0^1\Phi(qr_e)\frac{\sin q(r_e+dR_g)}{q(r_e+dR_g)}\,\mathrm d\mu .
$$

$I(0) = N^2(\beta_c+\beta_b)^2$.

**Check against the scattering equations** (pySEBpolymers, chains attached at points distributed uniformly over the
spheroid surface, $d = 0$). Placing the chain ends at the equivalent-sphere radius $r_e(\mu)$ of the orientation is an
approximation: for $\varepsilon = 0.5$ and 2 the curves differ by about 1 % for $qR < 1$ and by up to 10–15 % near the
first minimum (plot below). For $\varepsilon = 1$ both are exact.
"""

PARAM_SHARED = {
    2: P("V_brush: molecular volume of the corona block (nm³ for q in nm⁻¹)", _VOL, "[0, ∞)"),
    3: P("η_core: scattering length density of the core block", "[η]"),
    4: P("η_brush: scattering length density of the corona block", "[η]"),
    5: P("η_solv: scattering length density of the solvent", "[η]"),
    6: P("xsolv_core: volume fraction of solvent in the core", "–", "[0, 1)"),
    7: P("R_g: radius of gyration of a corona chain", "nm", "[0, ∞)"),
    8: P("d: distance of the chain starting points from the surface in units of R_g (≈ 1)", "–", "[0, ∞)"),
}

VARIANT = {
    "": r"""
**Parametrisation R_core, n_agg.** $n_{\rm agg}$ is the number of chains per core surface area,
$N = 4\pi R^2 n_{\rm agg}$, and the core block of one molecule has the volume $V = \frac43\pi R^3/N$ with the solvent
fraction $x_{\rm solv}$: $N\beta_c = \frac43\pi R^3(1-x_{\rm solv})(\eta_{\rm core}-\eta_{\rm solv})$.
""",
    "rc": r"""
**Parametrisation R_core, V_core.** The aggregation number follows from the core volume:
$N = \frac43\pi R^3(1-x_{\rm solv})/V_{\rm core}$.
""",
    "nagg": r"""
**Parametrisation N_agg, V_core.** The core radius follows from the aggregation number:
$R = \big(3N V_{\rm core}/(4\pi(1-x_{\rm solv}))\big)^{1/3}$.
""",
}
ELL_VARIANT = {
    "": r"""
**Parametrisation R_core, n_agg.** $N = n_{\rm agg}\,S(R,\varepsilon)$ with the surface of the spheroid,
$S = 2\pi R^2\big(1 + \varepsilon^2\,\mathrm{artanh}(e)/e\big)$, $e = \sqrt{1-\varepsilon^2}$ (oblate) and
$S = 2\pi R^2\big(1 + \varepsilon\,\alpha/\sin\alpha\big)$, $\alpha = \arccos(1/\varepsilon)$ (prolate);
$N\beta_c = \frac43\pi R^3\varepsilon(1-x_{\rm solv})(\eta_{\rm core}-\eta_{\rm solv})$.
""",
    "rc": r"""
**Parametrisation R_core, V_core.** $N = \frac43\pi R^3\varepsilon(1-x_{\rm solv})/V_{\rm core}$.
""",
    "nagg": r"""
**Parametrisation N_agg, V_core.** $R = \big(3NV_{\rm core}/(4\pi\varepsilon(1-x_{\rm solv}))\big)^{1/3}$.
""",
}

HIST = ["2026-11-18: the series of the sphere amplitude and of the Debye function were used only below 10⁻⁴ "
        "(cancellation up to 10⁻⁸ in between); sphere+chains(RW) printed a line at every call."]
HIST_ELL = ["2026-11-18: the spheroid surface used for N (n_agg variant) had ε instead of ε² (oblate) and α/tan α "
            "instead of α/sin α (prolate); ell+chains(RW)_Nagg computed R_core with 4/3 = 1 (integer division)."]


# ------------------------------------------------------------------------------------------ SEB comparison plots
def _seb_sphere(q, n, r, rg, bc, bb):
    from pysasfit.seb import builders

    s = builders.micelle(int(n))
    return s.form_factor(q, {"R_core": r, "Rg_chain": rg, "beta_core": bc, "beta_chain": bb}, normalized=False)


def _seb_spheroid(q, n, a, c, rg, bc, bb):
    from pysasfit.seb import builders

    s = builders.micelle(int(n), core="Spheroid")
    return s.form_factor(q, {"a_core": a, "c_core": c, "Rg_chain": rg, "beta_core": bc, "beta_chain": bb},
                         normalized=False)


def _plot_seb_sphere(fig, spec, p):
    from pysasfit.studio import ports

    from .. import figures

    nagg, vc, vb, ec, eb, es, x, rg = 40, 300.0, 500.0, 2.0, 1.0, 0.3, 0.2, 3.0
    r = (3 * nagg * vc / (4 * np.pi * (1 - x))) ** (1 / 3)
    q = np.logspace(-2.5, 0.5, 200)
    pv = np.zeros(50)
    pv[:10] = [nagg, vc, vb, ec, eb, es, x, rg, 0.0, 0.0]
    f = ports.get("ff_sphere_chains_rw__nagg").intensity
    i0 = f(q, pv)
    pv[8] = 1.0
    i1 = f(q, pv)
    qs = np.logspace(-2.5, 0.5, 31)
    sb = _seb_sphere(qs, nagg, r, rg, nagg * vc * (ec - es), vb * (eb - es))
    ax = fig.add_subplot(111)
    ax.loglog(q, i0, color=figures.INK, lw=1.3, label="SASfit, d = 0")
    ax.loglog(q, i1, color=figures.SERIES[0], lw=1.3, label="SASfit, d = 1")
    ax.loglog(qs, sb, "o", ms=4, mfc="none", color=figures.SERIES[1], label="pySEB: chains grafted on the surface")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$")
    ax.legend(fontsize=7.5, title=f"N = {nagg}, R = {r:.2f} nm, R_g = {rg:g} nm", title_fontsize=7.5)


def _plot_seb_ell(fig, spec, p):
    from pysasfit.studio import ports

    from .. import figures

    nagg, vc, vb, ec, eb, es, x, rg = 40, 300.0, 500.0, 2.0, 1.0, 0.3, 0.2, 3.0
    q = np.logspace(-2.5, 0.5, 160)
    qs = np.logspace(-2.5, 0.5, 31)
    f = ports.get("ff_ell_chains_rw__nagg").intensity
    ax = fig.add_subplot(121)
    ax2 = fig.add_subplot(122)
    for eps, col in zip((0.5, 2.0), (figures.SERIES[0], figures.SERIES[1])):
        pv = np.zeros(50)
        pv[:10] = [nagg, vc, vb, ec, eb, es, x, rg, 0.0, eps]
        r = abs(nagg * vc / (1 - x) / (4 / 3 * np.pi * eps)) ** (1 / 3)
        ip = f(q, pv)
        sb = _seb_spheroid(qs, nagg, r, eps * r, rg, nagg * vc * (ec - es), vb * (eb - es))
        ax.loglog(q, ip, color=col, lw=1.3, label=f"SASfit, ε = {eps:g}")
        ax.loglog(qs, sb, "o", ms=3.5, mfc="none", color=col, label=f"pySEB, ε = {eps:g}")
        ax2.semilogx(qs, sb / f(qs, pv), "o-", ms=3, lw=0.9, color=col, label=f"ε = {eps:g}")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$")
    ax.legend(fontsize=7)
    ax2.axhline(1.0, color="#999", lw=0.6)
    ax2.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax2.set_ylabel(r"$I_{\rm SEB}/I_{\rm SASfit}$")
    ax2.legend(fontsize=7)


def _sk(eps=1.0):
    def draw(fig, p):
        r = float(p[0]) if float(p[0]) > 0 else 5.0
        return sketches.micelle_brush(fig, p, r=r, rg=float(p[7]), d=float(p[8]) if eps == 1.0 else 0.0, eps=eps,
                                      note="core + Gaussian chains (corona)")
    return draw


def _sk_nagg(eps_index=None):
    def draw(fig, p):
        eps = float(p[eps_index]) if eps_index is not None else 1.0
        x = float(p[6]) if float(p[6]) < 1 else 0.0
        r = abs(float(p[0]) * float(p[1]) / (1 - x) * 3 / (4 * np.pi * eps)) ** (1 / 3)
        return sketches.micelle_brush(fig, p, r=r, rg=float(p[7]), d=float(p[8]) if eps == 1.0 else 0.0, eps=eps,
                                      note="core radius from N_agg and V_core")
    return draw


def _sheet(name, title, kind, ell):
    first = {"": {0: P("R_core: core radius (equatorial for the spheroid)", "nm", "[0, ∞)"),
                  1: P("n_agg: number of chains per core surface area", "nm⁻²", "(0, ∞)")},
             "rc": {0: P("R_core: core radius (equatorial for the spheroid)", "nm", "[0, ∞)"),
                    1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")},
             "nagg": {0: P("N_agg: aggregation number (molecules per micelle)", "–", "[0, ∞)"),
                      1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")}}[kind]
    last = {9: P("ε: ratio of the polar to the equatorial semi-axis of the core", "–", "(0, ∞)")} if ell else \
        {9: P("not used", "–")}
    if not ell and kind == "rc":
        last = {}
    params = {**first, **PARAM_SHARED, **last}
    vary = (7, [1.0, 2.0, 4.0]) if not ell else (9, [0.5, 1.0, 1.5, 3.0])
    math_ = BRUSH + (ELL_TERMS + ELL_VARIANT[kind] if ell else SPH_TERMS + VARIANT[kind])
    extras = [("seb", "Comparison with the scattering equations (pySEBpolymers): N = 40 chains, V_core = 300 nm³, "
               "V_brush = 500 nm³, η = 2, 1, 0.3, x_solv = 0.2, R_g = 3 nm. "
               + ("SASfit with d = 0 and the exact result agree to 10⁻¹²; d = 1 moves the chain–chain and core–chain "
                  "terms outward." if not ell else "The equivalent-sphere approximation of the chain positions "
                  "differs from the exact spheroid surface (ratio on the right)."),
               _plot_seb_ell if ell else _plot_seb_sphere, (8.6, 3.4) if ell else (6.4, 3.6))]
    sk = _sk_nagg(9 if ell else None) if kind == "nagg" else _sk(1.5 if ell else 1.0)
    if ell and kind != "nagg":
        sk = (lambda fig, p: sketches.micelle_brush(fig, p, r=float(p[0]), rg=float(p[7]), d=0.0, eps=float(p[9]),
                                                    note="spheroidal core + Gaussian chains"))
    others = [n for n in ("ff_sphere_chains_rw_", "ff_sphere_chains_rw__rc", "ff_sphere_chains_rw__nagg",
                          "ff_ell_chains_rw_", "ff_ell_chains_rw__rc", "ff_ell_chains_rw__nagg") if n != name]
    return Sheet(
        name=name, title=title,
        summary=("Block copolymer micelle with a " + ("spheroidal" if ell else "spherical") + " homogeneous core and "
                 "a corona of Gaussian chains (Pedersen & Gerstenberg 1996" + (", Pedersen 2000" if ell else "") +
                 "), parametrised by " + {"": "the core radius and the number of chains per surface area.",
                                          "rc": "the core radius and the molecular volume of the core block (the "
                                                "aggregation number follows).",
                                          "nagg": "the aggregation number and the molecular volume of the core block "
                                                  "(the core radius follows)."}[kind]
                 + " Absolute scale: I(0) is the squared excess scattering length of the micelle."),
        params=params, math=math_,
        plot=Plot(kind="ff", q=(1e-2, 5.0), vary=vary),
        sketch=sk,
        extra_plots=extras,
        references=[PG96] + ([PED00] if ell else []) + [PEDERSEN, SVANEBORG12, SASFIT],
        notes=["The intensity is that of one micelle; multiply by the number density for a dispersion (or use it "
               "with a size distribution of N(R) = number density).",
               "Gaussian chains do not interact: for dense coronas use the SAW variant or add a structure factor."],
        history=HIST_ELL if ell else HIST,
        see_also=others + ["ff_sphere_chains_saw_", "ff_sphere_r__a"],
        keywords=["micelle", "block copolymer", "brush", "corona", "Gaussian chain", "Pedersen"]
        + (["ellipsoid", "spheroid"] if ell else ["sphere"]),
    )


SHEETS = [
    _sheet("ff_sphere_chains_rw_", "Spherical micelle with Gaussian chains (R_core, n_agg)", "", False),
    _sheet("ff_sphere_chains_rw__rc", "Spherical micelle with Gaussian chains (R_core, V_core)", "rc", False),
    _sheet("ff_sphere_chains_rw__nagg", "Spherical micelle with Gaussian chains (N_agg, V_core)", "nagg", False),
    _sheet("ff_ell_chains_rw_", "Ellipsoidal micelle with Gaussian chains (R_core, n_agg)", "", True),
    _sheet("ff_ell_chains_rw__rc", "Ellipsoidal micelle with Gaussian chains (R_core, V_core)", "rc", True),
    _sheet("ff_ell_chains_rw__nagg", "Ellipsoidal micelle with Gaussian chains (N_agg, V_core)", "nagg", True),
]
