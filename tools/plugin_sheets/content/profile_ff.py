"""Sheets of form factors defined by radial profiles: fuzzysphere (10 functions), boucherprofile (4), gen_exp_sphere
(4), powerlaw (2), guwelop (4), metalog (15) and t_r_y (20).
Ports: pysasfit.studio.ports.fuzzy, spheres, genexp, fractals, guwelop and profiles."""

import numpy as np

from ..model import Plot, Ref
from .common import PEDERSEN, mk
from .fuzzy_cs import BOUCHER83
from .sdists import D_EGUWL, D_FGLD, D_LIND, KEELIN, LINDLEY, TX

STIEGER04 = Ref("Stieger, M., Richtering, W., Pedersen, J. S. & Lindner, P. (2004). Small-angle neutron scattering "
                "study of structural changes in temperature sensitive microgel colloids. J. Chem. Phys. 120, "
                "6197–6206.", doi="10.1063/1.1665752")
BERNDT06 = Ref("Berndt, I., Pedersen, J. S. & Richtering, W. (2006). Temperature-sensitive core-shell microgel "
               "particles with dense shell. Angew. Chem. Int. Ed. 45, 1737–1741.", doi="10.1002/anie.200503888")

SHEETS = []


def _prof(name, rmax, ylabel=r"$\eta(r)$", n=600, pmap=None):
    """Sheet.profile from a port profile function (abscissa r), rmax(p) the plotted range."""

    def f(p):
        from pysasfit.studio import ports

        s = ports.get(name)
        pv = np.array(p, float)
        if pmap is not None:
            pv = pmap(pv)
        r = np.linspace(0.0, rmax(pv), n)
        return r, np.asarray(s.intensity(r, pv[:len(s.params)]), float), r"$r$ [nm]", ylabel

    return f


# ------------------------------------------------------------------------------------------- fuzzysphere
SHEETS.append(mk(
    "ff_fuzzysphere", "Fuzzy sphere",
    "Sphere with a smeared surface: a homogeneous sphere convolved with a Gaussian of width σ, as used for microgels. "
    "ff_radial_profile_of_fuzzysphere returns the radial SLD profile.",
    {0: ("R: radius of the homogeneous sphere (half-height radius of the profile)", "nm", "[0, ∞)"),
     1: ("σ: width of the smeared surface", "nm", "[0, ∞)"),
     2: ("η_sph: scattering length density of the sphere", "nm⁻²", "ℝ"),
     3: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \Big[(\eta_{\rm sph}-\eta_{\rm sol})\,\frac{4\pi}{3}R^3\,\Phi(qR)\,e^{-q^2\sigma^2/2}\Big]^2,\qquad
\Phi(x) = \frac{3(\sin x - x\cos x)}{x^3}.
$$

The amplitude is the Fourier transform of the box profile convolved with a 3D Gaussian of width σ; the profile is

$$
\eta(r) = \eta_{\rm sol} + \Delta\eta\Big[\tfrac12\,\mathrm{erf}\tfrac{r+R}{\sqrt2\sigma} - \tfrac12\,\mathrm{erf}\tfrac{r-R}{\sqrt2\sigma}
 + \frac{\sigma}{\sqrt{2\pi}\,r}\big(e^{-(r+R)^2/2\sigma^2} - e^{-(r-R)^2/2\sigma^2}\big)\Big].
$$

Stieger et al. used a parabolic surface profile of total width 2σ instead; the Gaussian smearing gives practically
the same intensity at the q values where the sphere oscillations are visible.
""",
    Plot(kind="ff", q=(1e-2, 2.0), vary=(1, [0.0, 4.0])),
    variants={"ff_radial_profile_of_fuzzysphere": "Radial SLD profile of the fuzzy sphere"},
    profile=_prof("ff_radial_profile_of_fuzzysphere", lambda p: 1.6 * p[0] + 4 * p[1]),
    history=["2026-11-23: stable small-q forms in the C code (it had lost all digits at q R = 1e-6)."],
    refs=[STIEGER04, PEDERSEN], kw=["form factor", "sphere", "microgel", "smooth interface"],
    see=["ff_coreshellmicrogel", "ff_linshell", "ff_sphere"]))

_SH7P = {0: ("R_core: core radius (linshell2: total radius R_tot)", "nm", "[0, ∞)"),
         1: ("ΔR: shell thickness", "nm", "[0, ∞)"),
         2: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
         3: ("η_sh: scattering length density of the dry shell material", "nm⁻²", "ℝ"),
         4: ("x_in: solvent fraction in the shell at its inner surface", "–", "[0, 1]"),
         5: ("x_out: solvent fraction in the shell at its outer surface", "–", "[0, 1]"),
         6: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")}
SHEETS.append(mk(
    "ff_linshell", "Core with a linear shell profile",
    "Homogeneous core with a shell whose solvent fraction changes linearly from x_in to x_out, e.g. swollen polymer "
    "shells. ff_linshell2 is parametrised by the total radius; the radial_profile functions return η(r).",
    _SH7P,
    r"""
In the shell, $\eta_{\rm in} = (1-x_{\rm in})\eta_{\rm sh} + x_{\rm in}\eta_{\rm solv}$ at $R_c$ and the same with
$x_{\rm out}$ at $R_o = R_c + \Delta R$, linear in between: $\eta(r) - \eta_{\rm solv} = mr + b$ with
$m = (\eta_{\rm out}-\eta_{\rm in})/\Delta R$, $b = \eta_{\rm in} - \eta_{\rm solv} - mR_c$. Then

$$
F(q) = (\eta_{\rm core}-\eta_{\rm solv})V(R_c)\Phi(qR_c) + b\big[V(R_o)\Phi(qR_o) - V(R_c)\Phi(qR_c)\big]
 + 4\pi m\big[R_o^4\chi(qR_o) - R_c^4\chi(qR_c)\big],
$$

$$
\chi(x) = \int_0^1 t^3\,\frac{\sin xt}{xt}\,\mathrm dt = \frac{2x\sin x - (x^2-2)\cos x - 2}{x^4},
$$

$I = F^2$. `ff_linshell2` has $R_{\rm tot}$ as first parameter ($R_c = R_{\rm tot} - \Delta R$).
""",
    Plot(kind="ff", q=(1e-2, 2.0), vary=(5, [0.5, 1.0])),
    variants={"ff_linshell2": "Linear shell profile, total radius", "ff_radial_profile_of_linshell": "Radial "
              "profile of the linear shell", "ff_radial_profile_of_linshell2": "Radial profile of the linear shell "
              "(total radius)"},
    profile=_prof("ff_radial_profile_of_linshell", lambda p: 1.3 * (p[0] + p[1])),
    notes=["The volume function returns the sphere of radius R_core + ΔR (linshell2: R_tot)."],
    history=["2026-11-23: LinShell2 had an unparenthesised macro (q·R_tot − ΔR); the closed forms lost digits at small "
             "q; the LinShell volumes were 0 (C fixed)."],
    kw=["form factor", "core-shell", "graded shell"], see=["ff_expshell", "ff_fuzzysphere"]))

SHEETS.append(mk(
    "ff_expshell", "Core with an exponential shell profile",
    "Homogeneous core with a shell whose solvent fraction changes exponentially between x_in and x_out; α sets the "
    "curvature of the transition.",
    {**_SH7P, 6: ("α: shape of the profile (0: linear, > 0 steep near the core, < 0 steep at the outside)", "–", "ℝ"),
     7: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
With $x = (r - R_c)/\Delta R \in [0, 1]$ and $\eta_{\rm in}$, $\eta_{\rm out}$ as for {ref}`ff_linshell`:

$$
\eta(x) = \begin{cases} \eta_{\rm in} + (\eta_{\rm out}-\eta_{\rm in})\,x\,e^{(1-x)\alpha}, & \alpha < 0,\\
\eta_{\rm out} + (\eta_{\rm in}-\eta_{\rm out})(1-x)\,e^{-x\alpha}, & \alpha \ge 0, \end{cases}
$$

$F = (\eta_{\rm core}-\eta_{\rm solv})V(R_c)\Phi(qR_c) + 4\pi\int_{R_c}^{R_c+\Delta R}(\eta(r)-\eta_{\rm solv})\,r^2\,
\frac{\sin qr}{qr}\,\mathrm dr$ (Gauss–Legendre), $I = F^2$.
""",
    Plot(kind="ff", q=(1e-2, 2.0), vary=(6, [-3.0, 3.0])),
    variants={"ff_radial_profile_of_expshell": "Radial profile of the exponential shell"},
    profile=_prof("ff_radial_profile_of_expshell", lambda p: 1.3 * (p[0] + p[1])),
    notes=["The volume function counts the core, the shell and the dry shell material from the integrated solvent "
           "profile, as the C code."],
    history=["2026-11-23: the closed form of the C code lost digits at small q (now Gauss–Legendre)."],
    kw=["form factor", "core-shell", "graded shell"], see=["ff_linshell"]))

SHEETS.append(mk(
    "ff_coreshellmicrogel", "Core-shell microgel",
    "Core-shell microgel with parabolic (smooth) transitions at the core surface, the inner and the outer shell "
    "surface (Berndt, Pedersen & Richtering). The radial profile function returns η(r).",
    {0: ("W_core: radius of the homogeneous part of the core", "nm", "[0, ∞)"),
     1: ("σ_core: half width of the core surface", "nm", "[0, ∞)"),
     2: ("W_sh: thickness of the homogeneous part of the shell", "nm", "[0, ∞)"),
     3: ("σ_sh,in: half width of the inner shell surface", "nm", "[0, ∞)"),
     4: ("D: gap between core surface and inner shell surface", "nm", "ℝ"),
     5: ("σ_out: half width of the outer surface", "nm", "[0, ∞)"),
     6: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
     7: ("η_shell: scattering length density of the shell", "nm⁻²", "ℝ"),
     8: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
Each surface at radius $R$ with half width σ has the profile $h(r) = 1$ for $r \le R-\sigma$,
$1 - \frac12\big(\frac{r-R+\sigma}{\sigma}\big)^2$ for $R-\sigma < r \le R$, $\frac12\big(\frac{R-r+\sigma}{\sigma}\big)^2$
for $R < r \le R+\sigma$ and 0 beyond. With $R_c = W_c + \sigma_c$, $R_{\rm in} = R_c + D$ and
$R_{\rm out} = R_{\rm in} + \sigma_{\rm sh,in} + W_{\rm sh} + \sigma_{\rm out}$,

$$
\eta(r) - \eta_{\rm sol} = (\eta_{\rm sh}-\eta_{\rm sol})\big[h_{\rm out}(r) - h_{\rm in}(r)\big] + (\eta_{\rm core}-\eta_{\rm sol})\,h_c(r),
$$

and $F(q)$ is its 3D Fourier transform (homogeneous parts in closed form, the transitions by Gauss–Legendre),
$I = F^2$.
""",
    Plot(kind="ff", q=(1e-2, 2.0), vary=(4, [0.0, 10.0])),
    variants={"ff_radial_profile_of_coreshellmicrogel": "Radial profile of the core-shell microgel"},
    profile=_prof("ff_radial_profile_of_coreshellmicrogel",
                  lambda p: 1.3 * (p[0] + p[1] + p[4] + p[3] + p[2] + 2 * p[5])),
    history=["2026-11-23: stable small-q evaluation in the C code."],
    refs=[BERNDT06, STIEGER04], kw=["form factor", "microgel", "core-shell", "smooth interface"],
    see=["ff_fuzzysphere"]))

# ------------------------------------------------------------------------------------------- Boucher
SHEETS.append(mk(
    "ff_boucher_sphere", "Boucher sphere",
    "Sphere with the radial profile Δη (1 − r²/R²)^(α/2 − 2) of Boucher et al., which interpolates between a "
    "homogeneous sphere (α = 4) and smooth, diffuse particles; its amplitude is a Bessel function.",
    {0: ("R: outer radius", "nm", "[0, ∞)"),
     1: ("α: exponent; α = 4 homogeneous sphere, α > 4 smooth decay to zero at R, 2 < α < 4 rising towards R", "–",
         "(2, ∞)"),
     2: ("Δη: contrast at the centre (Sphere2 / Profiles2: forward amplitude Δη 4π/3 R³)", "nm⁻²", "ℝ")},
    r"""
For the profile $\Delta\eta\,(1 - r^2/R^2)^{\alpha/2-2}$ ($r \le R$) the amplitude is

$$
F(q) = \Delta\eta\,(\sqrt\pi R)^3\,\frac{\Gamma(\alpha/2 - 1)}{\Gamma(\alpha/2 + 1/2)}\;
{}_0F_1\Big(;\frac{\alpha+1}{2}; -\frac{q^2R^2}{4}\Big),
$$

with ${}_0F_1(;b;-x^2/4) = \Gamma(b)(x/2)^{1-b}J_{b-1}(x)$, and $I = F^2$. At high q, $I \propto q^{-\alpha}$
(Porod for α = 4). `ff_boucher_sphere2` normalises the amplitude to $F(0) = \Delta\eta\,\frac{4\pi}{3}R^3$
(constant forward scattering when α changes); `ff_boucher_profiles` and `ff_boucher_profiles2` return the
corresponding profiles (abscissa r).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [3.0, 8.0])),
    variants={"ff_boucher_sphere2": "Boucher sphere, normalised forward amplitude",
              "ff_boucher_profiles": "Boucher profile", "ff_boucher_profiles2": "Boucher profile (normalised)"},
    profile=_prof("ff_boucher_profiles", lambda p: 1.3 * p[0]),
    notes=["α ≤ 2 is refused (the profile is not integrable); the volume function returns 4π/3 R³."],
    refs=[BOUCHER83], kw=["form factor", "sphere", "diffuse profile"], see=["ff_gen__exp__sphere", "ff_power_law"]))

SHEETS.append(mk(
    "ff_gen__exp__sphere", "Generalised exponential and Gaussian spheres",
    "Diffuse spherical particles with the radial profiles r^α e^{−√β r/R_g} (generalised exponential) or "
    "r^α e^{−β r²/2R_g²} (generalised Gaussian), parametrised by their radius of gyration; e.g. for star-like or "
    "dendritic particles and soft colloids.",
    {0: ("R_g: radius of gyration of the profile", "nm", "[0, ∞)"),
     1: ("α: exponent of the power-law prefactor r^α", "–", "(−3, ∞)"),
     2: ("Δη: contrast (∫Δη(r) dV = Δη·4πR_g³)", "nm⁻²", "ℝ")},
    r"""
Both profiles are normalised to $\int\rho\,\mathrm dV = \Delta\eta\,V$ with $V = 4\pi R_g^3$, and β is fixed by the
condition that $R_g$ is the radius of gyration. With $u = qR_g$:

**Generalised exponential** ($\beta = (3+\alpha)(4+\alpha)$):

$$
F(q) = \Delta\eta V\,\beta^{(3+\alpha)/2}\,(\beta+u^2)^{-(1+\alpha/2)}\,\frac{\sin\big((2+\alpha)\theta\big)}{(2+\alpha)\,u},
\qquad \theta = \arctan\frac{u}{\sqrt\beta}
$$

(α = 0 is the exponential sphere $e^{-\sqrt{12}\,r/R_g}$ with $F \propto (1+u^2/12)^{-2}$).

**Generalised Gaussian** ($\beta = 3+\alpha$): $F(q) = \Delta\eta V\,{}_1F_1\big(\beta/2; 3/2; -u^2/(2\beta)\big)$
(α = 0: Gaussian $e^{-q^2R_g^2/6}$).

$I = F^2$; the `ff_profile__*` functions return the profiles (abscissa r).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [-2.0, 4.0])),
    variants={"ff_gen__gauss__sphere": "Generalised Gaussian sphere",
              "ff_profile__gen__exp__sphere": "Profile of the generalised exponential sphere",
              "ff_profile__gen__gauss__sphere": "Profile of the generalised Gaussian sphere"},
    profile=_prof("ff_profile__gen__exp__sphere", lambda p: 3.0 * p[0]),
    notes=["The C code replaced failed GSL hypergeometric calls by an incorrect expression; the port uses scipy's "
           "hyp1f1 (agrees with mpmath to 6e-15 for α in [−2.5, 8])."],
    kw=["form factor", "sphere", "diffuse profile"], see=["ff_boucher_sphere", "ff_power_law"]))

SHEETS.append(mk(
    "ff_power_law", "Sphere with a power-law profile",
    "Sphere whose scattering length density decreases from the centre as Δη (1 − (r/R)^α); α → ∞ is the homogeneous "
    "sphere, small α a strongly graded particle. ff_profile__power_law returns the profile.",
    {0: ("R: radius", "nm", "[0, ∞)"), 1: ("α: exponent of the profile", "–", "(−3, ∞)"),
     2: ("Δη: contrast at the centre", "nm⁻²", "ℝ")},
    r"""
$$
F(q) = \Delta\eta\Big[\frac{4\pi}{3}R^3\Phi(qR) - 4\pi R^3\int_0^1 t^{\alpha+2}\,\frac{\sin qRt}{qRt}\,\mathrm dt\Big],
\qquad I = F^2,
$$

(Gauss–Jacobi quadrature for the weight $t^{\alpha+2}$). The volume function returns
$\int(1-(r/R)^\alpha)\,\mathrm dV = 4\pi R^3\alpha/(9+3\alpha)$.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [1.0, 10.0])),
    variants={"ff_profile__power_law": "Power-law profile"},
    profile=_prof("ff_profile__power_law", lambda p: 1.3 * p[0]),
    kw=["form factor", "sphere", "graded profile"], see=["ff_boucher_sphere"]))

# ------------------------------------------------------------------------------------------- GUWELOP
_DIST_PAR = {
    1: ("unused (lower bound; the profile starts at 0)", "–", ""),
    2: ("b_u: the profile is cut at r = b_u", "nm", "(0, ∞)"),
}
SHEETS.append(mk(
    "ff_guwelop_sphere", "GUWELOP radial profile: sphere, cylinder and planar cross sections",
    "Scattering of a radial density profile η(x) = η (1 − F(x)) given by the complementary cumulative GUWELOP "
    "distribution, for a sphere, the cross section of a long cylinder and a planar layer. Useful for smoothly "
    "decaying shells or diffuse interfaces with a flexible shape.",
    {0: ("η: scattering length density at the centre", "nm⁻²", "ℝ"), **_DIST_PAR,
     3: ("unused", "–", ""),
     4: ("θ: Poisson parameter (≠ 0)", "–", "ℝ∖{0}"), 5: ("α: Weibull exponent", "–", "(0, ∞)"),
     6: ("β: scale of the inner term", "–", "(0, ∞)"), 7: ("γ: exponent of the inner term", "–", "(0, ∞)"),
     8: ("λ: length scale", "nm", "(0, ∞)")},
    r"""
With the GUWELOP distribution of {ref}`sd_p_guwelop`,

$$
F(x) = 1 - \frac{\exp\big(\theta(1 - e^{-b(x)})\big) - 1}{e^\theta - 1},\qquad
b(x) = \frac{\beta}{\big(e^{(x/\lambda)^\alpha} - 1\big)^{1/\gamma}},
$$

the profile is $\eta(x) = \eta\,(1 - F(x))$ for $0 \le x \le b_u$ (and up to the quantile $1 - 10^{-14}$), 0 beyond.
The amplitudes are

| function | amplitude |
|---|---|
| `ff_guwelop_sphere` | $F(q) = \int_0^{b_u} 4\pi x^2\,\eta(x)\,\frac{\sin qx}{qx}\,\mathrm dx$ |
| `ff_guwelop_cyl_Pcs` | $F(q) = \int_0^{b_u} 2\pi x\,\eta(x)\,J_0(qx)\,\mathrm dx$ (cross section of a long cylinder) |
| `ff_guwelop_planar_Pcs` | $F(q) = \int_0^{b_u} 2\,\eta(x)\cos(qx)\,\mathrm dx$ (symmetric planar layer) |

and $I = F^2$. The cylinder and planar versions are cross-section factors $P_{cs}(q)$ for the local
cylinder/planar approximation. `ff_guwelop_profile` returns η(x).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(5, [1.5, 3.0])),
    variants={"ff_guwelop_cyl_Pcs": "GUWELOP profile, cylinder cross section",
              "ff_guwelop_planar_Pcs": "GUWELOP profile, planar cross section",
              "ff_guwelop_profile": "GUWELOP radial profile"},
    profile=_prof("ff_guwelop_profile", lambda p: 3.0 * p[8]),
    notes=["The Fourier integrals use Gauss–Legendre panels at quantiles of F, graded towards 0, fine enough for the "
           "kernel oscillations (C and port)."],
    history=[("2026-12-23 (C): the four functions computed N (1 − N F) instead of N (1 − F) since 2026-11-24, when "
              "sasfit_sd_p_guwelop_f began to return N F (wrong for N ≠ 1); fixed. The Fourier integrals now use "
              "the quantile panels of the port (sasfit_integrate up to the quantile 1 − nriq lost accuracy for "
              "qλ > 15).")],
    kw=["form factor", "profile", "GUWELOP", "cross section"], see=["sd_p_guwelop", "ff_metalog_clipped_profile_sphere"]))

# ------------------------------------------------------------------------------------------- metalog
_SPH_MATH = r"""
**Size-distributed spheres.** The radius is distributed with the quantile function $R(y) = Q(y)$, and each sphere is
weighted with $R^{-\alpha}$:

$$
I(q) = N\int_{y_0}^{y_1} R(y)^{6-\alpha}\Big(\frac{4\pi}{3}\Phi\big(qR(y)\big)\Big)^2\mathrm dy,\qquad y_0 = F(b_l),\ y_1 = F(b_u),
$$

i.e. the size average in the probability variable $y$, which needs no density. The integrals run on panels
equidistant in $R$ (half a period π/q of the kernel) with tanh-sinh nodes in y (end-point singularities of Q').
"""
_PROF_MATH = r"""
**Radial profiles.** The profile is the complementary distribution function,
$\rho(x) = N\,(1 - F(x))$ for $x < b_u$ and 0 beyond. The transforms return $|A(q)|^2$ with

$$
A(q) = r^d\int\rho(x)\,K(q\,r\,x)\,\mathrm dx,\qquad
K = 4\pi x^2\frac{\sin qx}{qx}\ (\text{sphere}),\quad 2\pi x J_0(qx)\ (\text{PcsCyl}),\quad 2\cos qx\ (\text{PcsPlanar}),
$$

($d$ = 3, 2, 1), computed in the quantile variable, $\mathrm dx = Q'(y)\,\mathrm dy$.
"""
_MLP = {0: ("N: scale (density at the centre)", "–", "ℝ"), 1: ("b_l: lower bound of the radius", "nm", "[0, ∞)"),
        2: ("b_u: upper bound of the radius", "nm", "(0, ∞)"),
        3: ("α: exponent of the weight R^(−α)", "–", "ℝ"),
        **{i: (f"a{i - 3}: metalog coefficient {i - 3}", "–", "ℝ") for i in range(4, 14)}}
SHEETS.append(mk(
    "ff_metalog_sphere", "Spheres with metalog-distributed radii",
    "Polydisperse spheres whose radius follows Keelin's metalog distribution (unbounded, log or logit form), defined "
    "by its quantile function, with an additional weight R^(−α).",
    _MLP,
    r"""
**Metalog quantile.** With $L = \ln\frac{y}{1-y}$ and $c = y - \frac12$,
$M(y) = a_1 + a_2L + a_3cL + a_4c + a_5c^2 + a_6c^2L + a_7c^3 + a_8c^3L + a_9c^4 + a_{10}c^4L$, and
$Q = M$ (`metalog`, clipped to $[b_l, b_u]$), $Q = b_l + e^{M}$ (`metaloglog`) or
$Q = (b_l + b_ue^M)/(1+e^M)$ (`metaloglogit`), see {ref}`sd_metalog_clipped`.
""" + _SPH_MATH,
    Plot(kind="ff", q=(1e-2, 3.0), vary=(5, [0.5, 2.0])),
    variants={"ff_metaloglog_sphere": "Spheres with log-metalog distributed radii",
              "ff_metaloglogit_sphere": "Spheres with logit-metalog distributed radii"},
    notes=["Q must increase for the coefficients chosen (see the metalog size distribution).",
           "metaloglog_sphere has no upper bound (p[2] unused); metaloglogit_sphere integrates over all y."],
    history=["2026-11-28: metaloglog_sphere never stored q (stale q) (C fixed)."],
    refs=[KEELIN], kw=["form factor", "sphere", "polydisperse", "metalog"],
    see=["sd_metalog_clipped", "ff_metalog_clipped_profile_sphere"]))

_mlv = {}
for _t, _tl in (("clipped", "metalog"), ("log", "log-metalog"), ("logit", "logit-metalog")):
    for _s, _sl in (("", "profile"), ("_sphere", "sphere"), ("_PcsCyl", "cylinder cross section"),
                    ("_PcsPlanar", "planar cross section")):
        n = f"ff_metalog_{_t}_profile{_s}"
        if n != "ff_metalog_clipped_profile_sphere":
            _mlv[n] = f"Radial {_tl} profile, {_sl}"
SHEETS.append(mk(
    "ff_metalog_clipped_profile_sphere", "Radial metalog profiles: sphere, cylinder and planar cross sections",
    "Scattering of radial density profiles N (1 − F(x)) whose shape is given by a metalog distribution "
    "(clipped, log or logit form), for spheres and the cross sections of cylinders and planar layers.",
    {0: ("N: density at the centre", "–", "ℝ"), 1: ("unused (lower bound: 0)", "–", ""),
     2: ("b_u: the profile is cut at x = b_u", "nm", "(0, ∞)"), 3: ("unused", "–", ""),
     **{i: (f"a{i - 3}: metalog coefficient {i - 3}", "–", "ℝ") for i in range(4, 14)}},
    r"""
The distribution is the metalog distribution of {ref}`sd_metalog_clipped` with $b_l = 0$ (C sets p[1] = 0):
`clipped` $Q = M$, `log` $Q = e^M$, `logit` $Q = b_ue^M/(1+e^M)$. For the log and logit forms the profile is $N$
below $x = 0$.
""" + _PROF_MATH + r"""
with $r = 1$. `ff_metalog_*_profile` return ρ(x).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(5, [0.5, 2.0])),
    variants=_mlv,
    profile=_prof("ff_metalog_clipped_profile", lambda p: 1.1 * p[2], ylabel=r"$\rho(x)$"),
    history=["2026-11-28: the metalog profile transforms multiplied by the density 1/Q' instead of the Jacobian Q'; "
             "the log/logit profiles used F = CDF instead of CDF/N (C fixed)."],
    refs=[KEELIN], kw=["form factor", "profile", "metalog", "cross section"],
    see=["ff_metalog_sphere", "ff_guwelop_sphere", "ff_fgld_profile_sphere"]))

# ------------------------------------------------------------------------------------------- T-R{Y}
_TRY_DISTS = r"""
| distribution | parameters p[4..8] | see |
|---|---|---|
| `fgld` | κ, α, β, –, δ' | {ref}`sd_fgld_` |
| `egu_w_l` | k, α, β, c, λ | {ref}`sd_egu_w_l` |
| `w_l_e` | θ, α, β | {ref}`sd_w_l_e_` |
| `n_l_c` | θ, –, –, μ, σ | {ref}`sd_n_l_c_` |
"""
_TRYP = {0: ("N: scale", "–", "ℝ"), 1: ("b_l: lower bound (egu_w_l: unused)", "nm", "[0, ∞)"),
         2: ("b_u: upper bound", "nm", "(0, ∞)"), 3: ("dim: exponent of the weight R^(−dim) (fgld, egu_w_l; "
                                                       "unused for w_l_e and n_l_c)", "–", "ℝ"),
         4: ("first distribution parameter (see the table)", "–", "ℝ"),
         5: ("second distribution parameter", "–", "ℝ"), 6: ("third distribution parameter", "–", "ℝ"),
         7: ("fourth distribution parameter", "–", "ℝ"), 8: ("fifth distribution parameter", "–", "ℝ")}
SHEETS.append(mk(
    "ff_fgld_sphere", "Spheres with T-R{Y}-distributed radii",
    "Polydisperse spheres whose radius follows one of the T-R{Y} type distributions of SASfit (FGLD, EGu-W{L}, "
    "W-L{E}, N-L{C}), clipped to [b_l, b_u].",
    _TRYP, _TRY_DISTS + _SPH_MATH,
    Plot(kind="ff", q=(1e-2, 3.0), vary=(8, [-2.0, 2.0])),
    variants={"ff_egu_w_l_sphere": "Spheres with EGu-W{L} distributed radii",
              "ff_w_l_e_sphere": "Spheres with W-L{E} distributed radii",
              "ff_n_l_c_sphere": "Spheres with N-L{C} distributed radii"},
    history=["2026-11-28: egu_w_l_sphere used the upper limit CDF(b_u) instead of CDF(b_u)/N; w_l_e_sphere took its "
             "upper limit from the n_l_c quantile (C fixed)."],
    refs=[TX, D_FGLD, D_EGUWL, D_LIND, LINDLEY], kw=["form factor", "sphere", "polydisperse", "T-R{Y}"],
    see=["ff_fgld_profile_sphere", "sd_fgld_"]))

_tryv = {}
for _b, _bl in (("fgld", "FGLD"), ("egu_w_l", "EGu-W{L}"), ("w_l_e", "W-L{E}"), ("n_l_c", "N-L{C}")):
    for _s, _sl in (("", "profile"), ("_sphere", "sphere"), ("_PcsCyl", "cylinder cross section"),
                    ("_PcsPlanar", "planar cross section")):
        n = f"ff_{_b}_profile{_s}"
        if n != "ff_fgld_profile_sphere":
            _tryv[n] = f"Radial {_bl} profile, {_sl}"
SHEETS.append(mk(
    "ff_fgld_profile_sphere", "Radial T-R{Y} profiles: sphere, cylinder and planar cross sections",
    "Scattering of radial density profiles N (1 − F(x)) with F one of the T-R{Y} type distributions (FGLD, "
    "EGu-W{L}, W-L{E}, N-L{C}), for spheres and the cross sections of cylinders and planar layers; the lengths are "
    "scaled by r.",
    {**_TRYP, 3: ("r: scale factor of the profile lengths, x → r x", "–", "(0, ∞)")},
    _TRY_DISTS + _PROF_MATH + r"""
with the scale factor $r$ = p[3]. Below $b_l$ the profile is the constant $N(1 - F(b_l))$ (FGLD: added as a
homogeneous plateau of radius $b_l r$); the PcsPlanar functions start at 0. `ff_*_profile` return ρ(x).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(8, [-2.0, 2.0]), params={2: 13.0}),
    variants=_tryv,
    profile=_prof("ff_fgld_profile", lambda p: 15.0, ylabel=r"$\rho(x)$", pmap=lambda p: np.r_[p[:2], 13.0, p[3:]]),
    notes=["The main plot uses b_u = 13 nm; with b_u deep in the tail of the FGLD (F(b_u) < 1 by rounding) the C "
           "code evaluates (1 − y) Q'(y) at y = 1."],
    history=["2026-11-28: egu_w_l / w_l_e / n_l_c transforms used N − CDF instead of N (1 − CDF); w_l_e / n_l_c "
             "PcsPlanar lacked the factor r; the fgld sphere plateau used (b_l r)² instead of 4π/3 (b_l r)³; "
             "w_l_e_profile_PcsCyl returned the pdf (C fixed)."],
    refs=[TX, D_FGLD, D_EGUWL, D_LIND, LINDLEY], kw=["form factor", "profile", "T-R{Y}", "cross section"],
    see=["ff_fgld_sphere", "ff_metalog_clipped_profile_sphere", "ff_guwelop_sphere"]))
