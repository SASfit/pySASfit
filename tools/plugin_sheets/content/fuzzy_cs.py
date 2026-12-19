"""Sheets of the cross-section terms P_cs(q) of cylinders and planar objects with radial (or normal) density
profiles (plugins pcs_fuzzy_cyl, pcs_bottle_brush, pcs_fuzzy_planar, dab_1d_2d; menu groups "Pcs(Q) for cylindrical
obj.", "Pcs(Q) for planar obj.", "Fuzzy Cylinders" and "Fuzzy SLD cross-section profiles"). The profile functions
(argument r instead of q) are documented on the page of their scattering function."""

import math

import numpy as np

from ..model import P, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT

BOUCHER83 = Ref("Boucher, B., Chieux, P., Convert, P. & Tournarie, M. (1983). Small-angle neutron scattering "
                "determination of the structure of amorphous Ni63Nb37 and Cu60Ti40 alloys. J. Phys. F: Met. Phys. 13, "
                "1339–1355.", doi="10.1088/0305-4608/13/7/007")
BB05 = Ref("Bottle-brush polymers, J. Chem. Phys. 122 (2005); the reference given in the SASfit header.",
           doi="10.1063/1.1860531")
RC11 = Ref("Cylindrical brush with exponential shell profile, Macromolecules (2011); the reference given in the "
           "SASfit source.", doi="10.1021/ma102624b")
DAB57 = Ref("Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The "
            "correlation function and its application. J. Appl. Phys. 28, 679–683.", doi="10.1063/1.1722830")

PCS = r"""
**Cross-section term.** For a long cylinder (or a large flat object) the form factor factorises into a term of the
long dimension(s) and the cross-section term $P_{cs}(q)$ (Pedersen 1997). For a cylinder with the radial
scattering length density profile $\Delta\eta(r)$,

$$
F_{cs}(q) = 2\pi\int_0^\infty\Delta\eta(r)\,r\,J_0(qr)\,\mathrm dr,\qquad P_{cs}(q) = F_{cs}^2(q),
$$

so that $I(q) \approx P_{\rm rod}(q)\,P_{cs}(q)$ (e.g. as $P_{cs}$ in the *local cylindrical* combinations of
pySASstudio, or multiplied by $\pi/(qL)$ for long rods). $F_{cs}(0) = 2\pi\int\Delta\eta\,r\,\mathrm dr$ is the excess
scattering length per unit length.
"""

LOGNORM = r"""
**Polydispersity.** With $\sigma_{R} > 0$ the radius is log-normally distributed (median $R_0$, width $\sigma_R$), and
$\langle P_{cs}\rangle$ is averaged with the weight $R^4$, $\langle F_{cs}\rangle$ (amplitude, `_f`) with $R^2$
(Gauss–Legendre in $\ln R$ in the port; the C code truncates the range at $\pm 3.7\sigma$ around the peak).
"""

BOUCHER = r"""
**Boucher profile.** $\Delta\eta(r) = \Delta\eta\,(1 - r^2/R^2)^{\alpha/2-2}$ for $r < R$ (Boucher et al. 1983 for
spheres, here for the cross section of a cylinder). $\alpha = 4$ is a homogeneous cylinder; $2 < \alpha < 4$ a
profile that diverges (integrably) at $r = R$, $\alpha > 4$ a smooth decay to zero at $R$. The Hankel transform is
closed:

$$
F_{cs}(q) = \Delta\eta\,\frac{2\pi R^2}{\alpha-2}\;{}_0F_1\!\Big(\frac\alpha2;\,-\frac{q^2R^2}{4}\Big)
$$

(${}_0F_1$ the confluent hypergeometric limit function; $\alpha = 4$: $\pi R^2\,2J_1(qR)/(qR)$). At large $q$,
$P_{cs} \propto q^{1-\alpha}$ (the long rod adds a factor $1/q$, so the full $I(q) \propto q^{-\alpha}$; $\alpha = 4$:
Porod).
"""

BOUCHER2 = r"""
**Boucher profile, normalised.** As the Boucher cylinder, with the profile multiplied by $(\alpha/2 - 1)$, so that
$F_{cs}(0) = \Delta\eta\,\pi R^2$ for every $\alpha$:

$$
\Delta\eta(r) = \Delta\eta\,\Big(\frac\alpha2-1\Big)(1-r^2/R^2)^{\alpha/2-2},\qquad
F_{cs}(q) = \Delta\eta\,\pi R^2\;{}_0F_1\!\Big(\frac\alpha2;\,-\frac{q^2R^2}{4}\Big),\qquad \alpha > 0 .
$$

For $\alpha < 2$ the profile is negative (the integral still converges): use $\alpha > 2$ for a physical profile.
"""

FUZZY = r"""
**Fuzzy cylinder.** A homogeneous cross section of radius $R$ smeared by a two-dimensional Gaussian of width $\sigma$
(the analogue of the fuzzy sphere of Stieger et al.):

$$
F_{cs}(q) = (\eta_{\rm cyl}-\eta_{\rm sol})\,\pi R^2\,\frac{2J_1(qR)}{qR}\,e^{-q^2\sigma^2/2} .
$$

The profile is the exact convolution of the disc with the Gaussian,
$\eta(r) = \eta_{\rm sol} + (\eta_{\rm cyl}-\eta_{\rm sol})\int_0^R\frac{s}{\sigma^2}e^{-(r-s)^2/2\sigma^2}
\,\tilde I_0(rs/\sigma^2)\,\mathrm ds$ ($\tilde I_0$ the exponentially scaled Bessel function); it is 1/2 of the step at
$r \approx R$ only for $\sigma \ll R$.
"""

LINSH = r"""
**Core with a linear shell.** A core of radius $R$ ($\eta_c$) and a shell of thickness $t$ whose scattering length
density changes linearly from $\eta_{sh,i}$ at $R$ to $\eta_{sh,o}$ at $R + t$:

$$
F_{cs}(q) = (\eta_c-\eta_{\rm sol})\,\pi R^2\frac{2J_1(qR)}{qR}
+ 2\pi\int_R^{R+t}\Big[\eta_{sh,i} + (\eta_{sh,o}-\eta_{sh,i})\frac{r-R}{t} - \eta_{\rm sol}\Big]rJ_0(qr)\,\mathrm dr
$$

(the C code uses the closed form with Struve functions, the port Gauss–Legendre on panels of at most 2 rad). The
volume function returns the cross-section area $\pi(R+t)^2$.
"""

RCEXP = r"""
**Core with an exponential shell.** Core of radius $R_c$ ($\eta_c$) and a shell of thickness $t$ with, for
$x = (r-R_c)/t \in [0, 1]$,

$$
\eta(r) = \eta_{out} + (\eta_{in}-\eta_{out})(1-x)\,e^{-\alpha x}\quad(\alpha \ge 0),\qquad
\eta(r) = \eta_{in} + (\eta_{out}-\eta_{in})\,x\,e^{(1-x)\alpha}\quad(\alpha < 0),
$$

multiplied by the Fermi cut-off $1/(1+e^{(r-R_c-t)/\sigma_s})$ and truncated at $R_c + t$. $F_{cs}$ is the closed core
term plus the Hankel integral over the shell (panels of at most $\sigma_s$ over the cut-off). The volume function is
$\pi(R_c+t)^2$.
"""

DAB2 = r"""
**Generalized DAB correlation in two dimensions.** For a random two-phase structure in the cross section with the
correlation function of the Matérn class (exponential for $H = 1/2$, Debye–Anderson–Brumberger), the two-dimensional
Fourier transform is

$$
P_{cs}(q) = \frac{\eta^2}{(1+q^2\xi^2)^{1+H}} ,
$$

$\xi$ the correlation length and $H$ the smoothness (Hurst) exponent; at large $q$, $P_{cs} \propto q^{-2-2H}$
($q^{-3}$ for the DAB case). The normalisation is $P_{cs}(0) = \eta^2$.
"""

DAB1 = r"""
**Generalized DAB correlation in one dimension.** As above along the normal of a planar object:

$$
P_{cs}(q) = \frac{\eta^2}{(1+q^2\xi^2)^{1/2+H}} ,
$$

a Lorentzian for $H = 1/2$ (exponential correlation), $P_{cs} \propto q^{-1-2H}$ at large $q$.
"""

BB_EMP = r"""
**Bottle brush, empirical profile.** The cross section of a cylindrical bottle-brush polymer: a dense core of radius
$R_c$ and a corona decaying as a power law with a soft outer edge,

$$
\eta(r) = \eta\quad(r \le R_c),\qquad \eta(r) = \eta\,\alpha\,r^{-k}\,\frac{1}{1+e^{(r-R_s)/\sigma_s}}\quad(r > R_c),
\qquad \alpha = \big(1 + e^{(R_c-R_s)/\sigma_s}\big)R_c^k ,
$$

continuous at $R_c$. $F_{cs} = 2\pi\int\eta(r)\,r\,J_0(qr)\,\mathrm dr$ by Gauss–Legendre on panels up to
$R_s + 60\sigma_s$.
"""

BB_SIM = r"""
**Bottle brush, profile fitted to simulations.**

$$
\eta(r) = \frac{\sigma_\eta}{1 + (r/r_1)^{x_1}}\;e^{-(r/r_2)^{x_2}},
$$

a plateau of height $\sigma_\eta$ up to $r_1$, a power-law decay $r^{-x_1}$ and a stretched-exponential cut-off at
$r_2$. $F_{cs}$ by Gauss–Legendre up to $r_2\,45^{1/x_2}$.
"""

BPLANAR = r"""
**Boucher profile of a planar layer.** Across a layer of thickness $T$:
$\Delta\eta(x) = \Delta\eta\,(1-(2x/T)^2)^{\alpha/2-1}$ for $|x| \le T/2$ ($\alpha = 2$: homogeneous layer). Its
one-dimensional Fourier transform is

$$
F(q) = \Delta\eta\,\sqrt\pi\,\frac{\Gamma(\alpha/2)}{\Gamma((\alpha+1)/2)}\,\frac T2\;
{}_0F_1\!\Big(\frac{\alpha+1}{2};\,-\frac{q^2T^2}{16}\Big),\qquad P(q) = F^2 ,
$$

with $F(0) = \Delta\eta\int\!(1-(2x/T)^2)^{\alpha/2-1}\mathrm dx$; at large $q$, $P \propto q^{-\alpha}$. With
$\sigma_t > 0$ the half thickness is log-normally distributed (median $T/2$). The volume function returns $T$.
"""


def _sheet(name, title, summary, params, math_, *, variants=None, profile=None, vary=None, q=(1e-3, 5.0),
           notes=(), history=(), refs=(), see=(), kw=()):
    return Sheet(name=name, title=title, summary=summary, params=params, math=math_,
                 plot=Plot(kind="ff", q=q, vary=vary), profile=profile, variants=variants or {},
                 references=list(refs) + [PEDERSEN, SASFIT], notes=list(notes), history=list(history),
                 see_also=list(see), keywords=["cross section", "Pcs", *kw])


def _prof(fname, rmax, xlabel=r"$r$ [nm]"):
    def prof(p):
        from pysasfit.studio import ports

        r = np.linspace(0.0, rmax(p), 600)
        return r, np.asarray(ports.get(fname).intensity(r, np.asarray(p, float)), float), xlabel, r"$\eta(r)$"

    return prof


def _lnp(i0, i1, unit="nm"):
    return {i0: P("R₀: median radius of the cross section", unit, "[0, ∞)"),
            i1: P("σ_R: width of the log-normal radius distribution (0: monodisperse)", "–", "[0, ∞)")}


_D = P("not used", "–")
H_PCS = ("2026-11-24: boucher_cyl_f used a stale q; the Boucher profiles truncated r to an integer (abs); "
         "profile_fuzzy_cyl read σ from p[2], dropped η_sol, multiplied by Δη twice and overwrote r; "
         "profile_linsh_cyl used the SLD indices p[3..6] instead of p[5..8]; linsh_cyl_v was 0; rc_exp_sh_cyl_v "
         "replaced the wrong parameter; rc_exp_sh_cyl_f integrated over the SLD step at R_c (10⁻⁵ error).")

SHEETS = [
    _sheet("ff_boucher_cyl", "Boucher cross section of a cylinder",
           "Cross-section term of a cylinder with the Boucher density profile (1 − r²/R²)^(α/2−2): homogeneous "
           "for α = 4, with a diffuse boundary otherwise; the rod scatters as q^−α at large q.",
           {**_lnp(0, 1), 2: _D, 3: P("α: profile exponent (> 2)", "–", "(2, ∞)"), 4: _D, 5: _D, 6: _D,
            7: P("Δη: scattering length density contrast at the centre", "[η]")},
           PCS + BOUCHER + LOGNORM, variants={"ff_profile_boucher_cyl": "radial profile of the Boucher cylinder"},
           profile=_prof("ff_profile_boucher_cyl", lambda p: 1.3 * p[0]), vary=(3, [3.0, 4.0, 6.0, 10.0]),
           notes=["`ff_profile_boucher_cyl` returns the profile Δη(r) (argument r; the parameters σ_R and the "
                  "dummies are not used)."], history=[H_PCS], refs=[BOUCHER83],
           see=["ff_boucher2_cyl", "ff_fuzzy_cyl", "ff_boucher_planar"], kw=["cylinder", "diffuse", "Boucher"]),
    _sheet("ff_boucher2_cyl", "Boucher cross section of a cylinder (normalised)",
           "Cross-section term of a cylinder with the Boucher profile scaled by (α/2 − 1), so that the forward "
           "scattering does not depend on α.",
           {**_lnp(0, 1), 2: _D, 3: P("α: profile exponent (> 0; > 2 for a positive profile)", "–", "(0, ∞)"),
            4: _D, 5: _D, 6: _D, 7: P("Δη: contrast scale", "[η]")},
           PCS + BOUCHER2 + LOGNORM, variants={"ff_profile_boucher2_cyl": "radial profile of the normalised Boucher "
                                                                             "cylinder"},
           profile=_prof("ff_profile_boucher2_cyl", lambda p: 1.3 * p[0]), vary=(3, [3.0, 4.0, 6.0, 10.0]),
           history=[H_PCS], refs=[BOUCHER83], see=["ff_boucher_cyl", "ff_fuzzy_cyl"],
           kw=["cylinder", "diffuse", "Boucher"]),
    _sheet("ff_fuzzy_cyl", "Fuzzy cylinder (cross section)",
           "Cross-section term of a homogeneous cylinder whose surface is smeared by a Gaussian of width σ.",
           {**_lnp(0, 1), 2: _D, 3: P("σ: width of the Gaussian smearing of the surface", "nm", "[0, ∞)"),
            4: _D, 5: _D, 6: _D, 7: P("η_cyl: scattering length density of the cylinder", "[η]"),
            8: P("η_sol: scattering length density of the solvent", "[η]")},
           PCS + FUZZY + LOGNORM, variants={"ff_profile_fuzzy_cyl": "radial profile of the fuzzy cylinder"},
           profile=_prof("ff_profile_fuzzy_cyl", lambda p: p[0] + 5 * max(p[3], 0.1)), vary=(3, [0.0, 0.5, 1.0, 2.0]),
           history=[H_PCS], see=["ff_boucher_cyl", "ff_linsh_cyl", "ff_rc_exp_sh_cyl"], kw=["cylinder", "fuzzy"]),
    _sheet("ff_linsh_cyl", "Cylinder cross section with a linear shell profile",
           "Cross-section term of a cylinder with a homogeneous core and a shell whose scattering length density "
           "changes linearly from the inner to the outer edge.",
           {**_lnp(0, 1), 2: P("t: shell thickness", "nm", "[0, ∞)"), 3: _D, 4: _D,
            5: P("η_c: scattering length density of the core", "[η]"),
            6: P("η_sh,i: scattering length density of the shell at R", "[η]"),
            7: P("η_sh,o: scattering length density of the shell at R + t", "[η]"),
            8: P("η_sol: scattering length density of the solvent", "[η]")},
           PCS + LINSH + LOGNORM, variants={"ff_profile_linsh_cyl": "radial profile of the linear-shell cylinder"},
           profile=_prof("ff_profile_linsh_cyl", lambda p: 1.3 * (p[0] + p[2])), vary=(2, [0.0, 2.0, 5.0, 10.0]),
           history=[H_PCS], see=["ff_rc_exp_sh_cyl", "ff_fuzzy_cyl"], kw=["cylinder", "core-shell", "linear"]),
    _sheet("ff_rc_exp_sh_cyl", "Cylinder cross section with an exponential shell",
           "Cross-section term of a cylinder with a homogeneous core and an exponentially varying shell with a soft "
           "(Fermi) outer edge, e.g. a cylindrical polymer brush.",
           {0: P("R_c: core radius", "nm", "[0, ∞)"), 1: P("t: shell thickness", "nm", "[0, ∞)"),
            2: P("α: decay parameter of the shell profile (sign selects the form)", "–"),
            3: P("σ_s: width of the Fermi cut-off at R_c + t", "nm", "[0, ∞)"),
            4: P("η_c: scattering length density of the core", "[η]"),
            5: P("η_sh,in: scattering length density at the inner edge of the shell", "[η]"),
            6: P("η_sh,out: scattering length density at the outer edge", "[η]"),
            7: P("η_solv: scattering length density of the solvent", "[η]")},
           PCS + RCEXP, variants={"ff_rc_exp_sh_cyl_profile": "radial profile of the exponential-shell cylinder"},
           profile=_prof("ff_rc_exp_sh_cyl_profile", lambda p: 1.25 * (p[0] + p[1])),
           vary=(2, [-2.0, 0.0, 1.0, 4.0]), history=[H_PCS], refs=[RC11],
           see=["ff_linsh_cyl", "ff_bottlebrush_emp", "ff_rod_exp"], kw=["cylinder", "core-shell", "brush"]),
    _sheet("ff_bottlebrush_emp", "Bottle-brush cross section (empirical profile)",
           "Cross-section term of a cylindrical bottle-brush polymer with a homogeneous core, a power-law corona and "
           "a soft outer edge.",
           {0: P("η: scattering length density contrast of the core", "[η]"), 1: P("R_c: core radius", "nm", "(0, ∞)"),
            2: P("k: exponent of the power-law decay of the corona (|k| is used)", "–", "(0, ∞)"),
            3: P("R_s: outer radius (> R_c)", "nm", "(0, ∞)"),
            4: P("σ_s: width of the outer edge", "nm", "(0, ∞)")},
           PCS + BB_EMP, variants={"ff_bottlebrush_profile_emp": "radial profile of the empirical bottle brush"},
           profile=_prof("ff_bottlebrush_profile_emp", lambda p: p[3] + 6 * p[4]), vary=(2, [0.5, 1.0, 2.0]),
           history=["2026-11-28: ported (no change of the C code)."], refs=[BB05],
           see=["ff_bottlebrush_sim", "ff_rc_exp_sh_cyl"], kw=["bottle brush", "polymer brush", "cylinder"]),
    _sheet("ff_bottlebrush_sim", "Bottle-brush cross section (profile from simulations)",
           "Cross-section term of a cylindrical bottle-brush polymer with a radial density fitted to simulations: "
           "plateau, power-law decay and stretched-exponential cut-off.",
           {0: P("σ_η: scattering length density contrast at the axis", "[η]"),
            1: P("r₁: extent of the plateau", "nm", "(0, ∞)"), 2: P("x₁: exponent of the power-law decay", "–", "[0, ∞)"),
            3: P("r₂: radius of the cut-off", "nm", "(0, ∞)"), 4: P("x₂: exponent of the cut-off", "–", "(0, ∞)")},
           PCS + BB_SIM, variants={"ff_bottlebrush_profile_sim": "radial profile of the simulated bottle brush"},
           profile=_prof("ff_bottlebrush_profile_sim", lambda p: 2.0 * p[3]), vary=(2, [1.0, 2.0, 4.0]),
           history=["2026-11-28: ported (no change of the C code)."], refs=[BB05],
           see=["ff_bottlebrush_emp"], kw=["bottle brush", "polymer brush", "cylinder"]),
    _sheet("ff_dab_2d", "Generalized DAB cross section (2D)",
           "Cross-section term of a random two-phase structure in the cross section of a long object, with a "
           "generalized Debye–Anderson–Brumberger (Matérn) correlation function.",
           {0: P("ξ: correlation length", "nm", "[0, ∞)"), 1: P("H: smoothness (Hurst) exponent (1/2: DAB)", "–"),
            2: P("η: amplitude (P_cs(0) = η²)", "[η]")},
           DAB2, vary=(1, [0.0, 0.5, 1.0]), refs=[DAB57], see=["ff_dab_1d", "ff_dab_epsilon"],
           kw=["DAB", "random", "correlation length"]),
    _sheet("ff_boucher_planar", "Boucher profile of a planar layer",
           "Cross-section term of a planar layer with a Boucher density profile across its thickness (homogeneous "
           "for α = 2).",
           {0: P("T: layer thickness (median for σ_t > 0)", "nm", "[0, ∞)"),
            1: P("σ_t: width of the log-normal thickness distribution", "–", "[0, ∞)"), 2: _D,
            3: P("α: profile exponent (> 0)", "–", "(0, ∞)"), 4: _D, 5: _D, 6: _D,
            7: P("Δη: scattering length density contrast at the centre", "[η]")},
           BPLANAR.replace(r"\Delta\eta\,(1-(2x/T)^2)", r"\Delta\eta\,(1-(2x/T)^2)"),
           variants={"ff_profile_boucher_planar": "profile of the Boucher layer (normalised to 1 at the centre)"},
           profile=_prof("ff_profile_boucher_planar", lambda p: 0.75 * p[0], xlabel=r"$x$ [nm]"),
           vary=(3, [1.5, 2.0, 4.0, 8.0]),
           notes=["The profile function returns the shape (1 − (2x/T)²)^(α/2−1) without Δη."],
           history=["2026-11-28: boucher_planar_f used T instead of T/2 for σ_t = 0."], refs=[BOUCHER83],
           see=["ff_boucher_cyl", "ff_dab_1d"], kw=["planar", "layer", "Boucher", "diffuse"]),
    _sheet("ff_dab_1d", "Generalized DAB cross section (1D)",
           "Cross-section term of a planar object with a random structure along its normal, generalized "
           "Debye–Anderson–Brumberger correlation in one dimension.",
           {0: P("ξ: correlation length", "nm", "[0, ∞)"), 1: P("H: smoothness (Hurst) exponent (1/2: exponential)", "–"),
            2: P("η: amplitude (P_cs(0) = η²)", "[η]")},
           DAB1, vary=(1, [0.0, 0.5, 1.0]), refs=[DAB57], see=["ff_dab_2d", "ff_boucher_planar"],
           kw=["DAB", "planar", "random"]),
]
