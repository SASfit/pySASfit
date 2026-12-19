"""Sheets of the functions of the menu group "devel plugins" that describe polymers under flow or deformation:
chains and rings in steady shear flow (plugins shearflow and shearflow_polymers_lin, after Korolkovas et al. 2019) and
the randomly oriented stretched generalized Gaussian coil (plugin def_rnd_oriented_gGc)."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT
from .deformed_polymers import HAMMOUDA93, _kratky_psi, _port
from .polymer_rings import BENSAFI00, CASASSA65

KOR19 = Ref("Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. "
            "(2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, "
            "371–380.", doi="10.1039/c8sm02255k")
ROUSE53 = Ref("Rouse, P. E. (1953). A theory of the linear viscoelastic properties of dilute solutions of coiling "
              "polymers. J. Chem. Phys. 21, 1272–1280.", doi="10.1063/1.1699180")
DOI86 = Ref("Doi, M. & Edwards, S. F. (1986). The Theory of Polymer Dynamics. Oxford: Clarendon Press.")

_DEG = "deg"
_DEVEL = ("The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of "
          "rheo-SANS data and may still change.")
_HIST_1117 = ("2026-11-17: the sector average was halved and taken over θ₀ ± Δθ₀/4 instead of ± Δθ₀/2, Δθ₀ = 0 "
              "divided by 0; the two-stage formula lost digits for small q (10⁻⁵ at qR_g = 0.005) and was 0/0 at "
              "q = 0 (closed form with E₁, E₂ now).")
_HIST_1219 = ("2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written "
              "into p[MAXPAR−k] of the caller: not reentrant); header documented.")

FRAME = r"""
**Geometry.** The rheo-SANS geometry of these functions is the flow–vorticity plane (the beam along the velocity
gradient, a Couette cell in the radial position): $\mathbf q = q(\cos\psi, \sin\psi)$ on the detector, the flow
direction at the angle $\theta_0$. $q_\parallel = q\cos(\psi-\theta_0)$ is the component along the flow,
$q_\perp = q\sin(\psi-\theta_0)$ the one along the vorticity axis. With $\Delta\theta_0 > 0$ the intensity is averaged
uniformly over flow directions $\theta_0 \pm \Delta\theta_0/2$ (a sector average, or a distribution of the local flow
direction).

**Form factor of a Gaussian chain** with $N$ segments, written with the mean-square distance of two segments
$n, m$ (Gaussian statistics, $\mu = |n-m|/N$):

$$
P(\mathbf q) = 2\int_0^1 (1-\mu)\,\exp\!\Big[-\tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle\Big]\,
\mathrm d\mu,\qquad \tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle = (qR_g)^2\,g(\mu,\psi).
$$

At rest $g = \mu$ and $P$ is the Debye function $D(x) = 2(e^{-x} - 1 + x)/x^2$, $x = (qR_g)^2$. The models below differ
in $g$.
"""

_SECTOR = {4: P("θ₀: flow direction on the detector, from the horizontal", _DEG),
           5: P("ψ: direction of q on the detector (set per pixel by the 2D map)", _DEG),
           6: P("Δθ₀: full opening angle of the average over flow directions (0: none)", _DEG, "[0, ∞)")}


def _sk(kind, sx, sz, note=""):
    return lambda fig, p: sketches.sheared_chain(fig, p, sx=sx, sz=sz, kind=kind, note=note)


# ============================================================================================ Wi models
WI_MATH = FRAME + r"""
**Rouse chain in steady shear** (Korolkovas et al. 2019, eq. 27). For a Rouse chain the shear rate $\dot\gamma$
stretches every mode $p$ along the flow in proportion to $(\dot\gamma\tau_p)^2$, $\tau_p = \tau_1/p^2$. Averaged over
the position of the pair along the chain, the flow component of the mean-square distance gets the additional term

$$
g(\mu,\psi) = \mu + \frac{\pi^4}{180}\big(\mathrm{Wi}\,\mu\cos(\psi-\theta_0)\big)^2
\big(1 + \mu - \tfrac{\mu^2}{4} - 2\mu^3 + \mu^4\big),\qquad \mathrm{Wi} = \dot\gamma\tau_1 ,
$$

which grows like $\mu^2$: the local structure (large $q$) is hardly deformed, the whole coil is stretched along the
flow. The vorticity direction is not affected. For a chain with excluded volume the function uses the generalized
Gaussian coil (Hammouda 1993): $\mu \to \mu^{2\nu}$ in both terms and $(qR_g)^2 \to (qR_g)^2(2\nu+1)(2\nu+2)/6$, so that
$\mathrm{Wi} = 0$ gives the generalized Gaussian coil (a model assumption for $\nu \ne 1/2$).

$$
\frac{I}{I_0} = \frac{1}{\Delta\theta_0}\int_{-\Delta\theta_0/2}^{\Delta\theta_0/2}
2\int_0^1 (1-x)\,e^{-A\,g(x,\psi-t)}\,\mathrm dx\,\mathrm dt,\qquad A = (qR_g)^2\frac{(2\nu+1)(2\nu+2)}{6}.
$$

**Limits.** $I(0) = I_0$; Guinier region $I \approx I_0\exp(-q^2R_{g,\rm eff}^2/3)$ with an effective $R_g$ that is
larger along the flow; along the vorticity ($\psi - \theta_0 = 90°$) the curve is the one at rest for every Wi; at
large $q$, $I \propto (qR_g)^{-1/\nu}$ in all directions.
"""

RING_WI_MATH = FRAME + r"""
**Rouse ring in steady shear.** For a ring the distance of two segments depends only on their separation $x$ along
the contour. At rest, $\langle r^2\rangle \propto x(1-x)$ (Casassa 1965), with excluded volume
$\langle r^2\rangle \propto (x(1-x))^{2\nu}$ (Bensafi et al. 2000). The shear term of the Rouse modes of a ring
(periodic modes $\cos 2\pi p n/N$, $\tau_p \propto p^{-2}$) is the sum
$\sum_p (1-\cos 2\pi p x)/p^6$, a polynomial (Bernoulli polynomial $B_6$) that can be written with
$m = x(1-x)$ as $m^2 + 2m^3$ up to a factor. With $\mu = (x(1-x))^{2\nu}$:

$$
\frac{I}{I_0} = 2\int_0^{1/2}\exp\!\Big[-\frac{(qR_g)^2}{6K_\varepsilon}\Big(\mu
+ \frac{\pi^4}{1440}\big(\mathrm{Wi}\cos(\psi-\theta_0)\big)^2(\mu^2 + 2\mu^3)\Big)\Big]\mathrm dx,\qquad
K_\varepsilon = \frac{\Gamma(2+\varepsilon)\Gamma(3+\varepsilon)}{\Gamma(5+2\varepsilon)},\ \varepsilon = 2\nu - 1,
$$

averaged over the sector as above. $R_g$ is the radius of gyration of the **ring**; $\nu = 1/2$, $\mathrm{Wi} = 0$ give
the Casassa ring (exponent $2(qR_g)^2\,x(1-x)$, $K_0 = 1/12$).

For the ring the polynomial $m^2 + 2m^3$ with $m = x(1-x)$ equals $2(x^2/2 - 5x^4/2 + 3x^5 - x^6)$, which is the
$x$-dependent part of $B_6(x)$: the form follows from the mode sum without the positional average needed for the
linear chain (checked for this sheet). The prefactor $\pi^4/1440$ fixes the definition of Wi for the ring.
"""

_WI_PARAMS = {0: P("radius of gyration R_g of the chain at rest", "nm", "[0, ∞)"),
              1: P("Weissenberg number Wi = shear rate × longest Rouse time τ₁", "–", "[0, ∞)"),
              2: P("Flory exponent ν (1/2 θ solvent, 0.588 good solvent)", "–", "(0, ∞)"),
              3: P("forward scattering I(0)", "[I]"), **_SECTOR}
_WI_MAPS = [("Wi = 1", {}), ("Wi = 5", {1: 5.0}), ("Wi = 5, θ₀ = 45°", {1: 5.0, 4: 45.0}),
            ("Wi = 5, Δθ₀ = 60°", {1: 5.0, 6: 60.0})]


def _wi_extra(name, ring):
    curves = [(f"Wi = {w:g}", _port(name, [1.0, w, 0.5, 1.0, 0.0, 0.0, 0.0], 5)) for w in (0, 2, 5, 10)]
    return [("kratky_wi", "Kratky plot along the flow (solid) and the vorticity (dashed) for several Weissenberg "
             "numbers (ν = 1/2): the vorticity curves coincide with the one at rest.",
             _kratky_psi(curves, xmax=6.0), (6.4, 3.6))]


# ============================================================================================ *1 models
ONE_MATH = FRAME + r"""
**Empirical power-law deformation** (Korolkovas et al. 2019, sect. 4). The deformation of the mean-square distance is
written as a power of the contour separation,

$$
g(\mu,\psi) = \mu + \mu^{\xi}\,k(\psi),\qquad
k(\psi) = \operatorname{sgn}(B_x)\,B_x^2\cos^2\psi + \operatorname{sgn}(B_z)\,B_z^2\sin^2\psi ,
$$

$\psi$ measured from the flow direction. $\xi = 1$ is an affine deformation (a rubber: the coil and all its sub-coils
are stretched by the same factor), $\xi = 2$ the Rouse result for $\mu \ll 1$ (the local structure is not deformed);
Korolkovas et al. found $\xi \approx 1.19$ for an entangled melt at Wi = 30. $B_x > 0$ stretches along the flow,
$B_z < 0$ compresses along the vorticity; $B \ge -1$ keeps $g \ge 0$ for $\xi = 1$.

$$
\frac{I}{I_0} = 2\int_0^1 (1-\mu)\,\exp\!\big[-(qR_g)^2\big(\mu + \mu^\xi k(\psi)\big)\big]\,\mathrm d\mu .
$$

**Limits.** $I(0) = I_0$; for $\xi = 1$ the result is the Debye function of $(qR_g)^2(1+k)$, i.e. an affinely stretched
coil with $R_{g,\parallel}^2 = R_g^2(1 + \operatorname{sgn}(B_x)B_x^2)$.
"""

RING_ONE_MATH = FRAME + r"""
**Ring version.** For a ring the distance of two segments at the contour separation $x$ is $\propto x(1-x)$ at rest.
The function deforms both factors with the same power law,

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\,\exp\!\big[-(qR_g)^2\,r(x)\,r(1-x)\big]\,\mathrm dx,\qquad
r(\mu) = \mu + \mu^\xi\big(B_x^2\cos^2\psi - B_z^2\sin^2\psi\big),
$$

($\psi$ from the flow direction; here $B_x$ always stretches and $B_z$ always compresses). Without deformation the
exponent is $(qR_g)^2x(1-x)$: the Casassa ring with the radius of gyration $R_g/\sqrt2$, i.e. **$R_g$ is that of the
linear chain of the same length** (unlike ring under ShearFlow and ShearFlow2, where $R_g$ is the ring's).
"""

_ONE_PARAMS = {0: P("radius of gyration R_g (see the mathematics for the ring)", "nm", "[0, ∞)"),
               1: P("forward scattering I(0)", "[I]"),
               2: P("ψ: direction of q on the detector, from the flow direction (set per pixel by the 2D map)", _DEG),
               3: P("deformation exponent ξ (1 affine, 2 Rouse)", "–", "[1, 2]"),
               4: P("B_x: deformation amplitude along the flow", "–", "[−1, ∞)"),
               5: P("B_z: deformation amplitude along the vorticity", "–", "[−1, ∞)")}
_ONE_MAPS = [("default", {}), ("B_x = 1.5, B_z = −0.85", {4: 1.5, 5: -0.85}), ("ξ = 1", {3: 1.0, 4: 1.5, 5: -0.85})]


# ============================================================================================ *2 models
TWO_MATH = FRAME + r"""
**Two-stage mean-square distance** (Korolkovas et al. 2019, eqs. 17–20). The unknown $g(\mu)$ is approximated by two
straight lines with a kink at the contour fraction $f$:

$$
\tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle =
\begin{cases} b\,\mu & \mu < f\\ b f + c\,(\mu - f) & \mu > f\end{cases},\qquad
\begin{aligned} b &= (qR_g)^2\big[\alpha^2\cos^2(\psi-\theta_0) + \beta^2\sin^2(\psi-\theta_0)\big]\\
c &= (qR_g)^2\big[\gamma^2\cos^2(\psi-\theta_0) + \delta^2\sin^2(\psi-\theta_0)\big]\end{aligned}
$$

$\alpha, \beta$ describe the deformation of the small sub-coils (high $q$), $\gamma, \delta$ that of the large ones (low
$q$); Korolkovas et al. found $\gamma/\delta \approx 1.86$ and $\alpha/\beta \approx 1.03$ at Wi = 30. The integral is
elementary:

$$
P(b,c,f) = 2f\big[E_1(bf) - f\,E_2(bf)\big] + 2e^{-bf}(1-f)^2\big[E_1(cL) - E_2(cL)\big],\qquad L = 1-f,
$$

$$
E_1(z) = \frac{1-e^{-z}}{z},\qquad E_2(z) = \int_0^1 t\,e^{-zt}\,\mathrm dt = \frac{1 - e^{-z}(1+z)}{z^2}
$$

(power series for $|z| < 0.1$), and $I = I_0\,P$ averaged over the sector. $\alpha=\beta=\gamma=\delta=1$ gives the
Debye function for every $f$; $f = 1$ uses only $\alpha, \beta$ (an affinely deformed coil).
"""

RING_TWO_MATH = FRAME + r"""
**Ring version.** The position along the ring is mapped onto a piecewise linear path $t(x)$ with the slope $b$ on the
first and last fraction $f$ of the contour and $c$ in between,

$$
t(x) = s\begin{cases} b\,x & x \le f\\ b f + c(x-f) & f < x < 1-f\\ t_1 - b(1-x) & x \ge 1-f\end{cases},\qquad
s = \sqrt{\frac{b}{c + 2bf - 2cf}},\ t_1 = t(1),
$$

($b, c$ the reduced slopes $\alpha^2\cos^2 + \beta^2\sin^2$, $\gamma^2\cos^2 + \delta^2\sin^2$), and the ring exponent
$x(1-x)$ is replaced by $t(x)(t_1 - t(x))$:

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\exp\!\big[-2(qR_g)^2\,t(x)\big(t_1 - t(x)\big)\big]\mathrm dx .
$$

Without deformation $t(x) = x$ and the result is the Casassa ring with the radius of gyration $R_g$ (of the ring).
The path has kinks at $f$ and $1-f$, so $f \le 1/2$ is required.
"""

_TWO_PARAMS = {0: P("radius of gyration R_g at rest", "nm", "[0, ∞)"),
               1: P("contour fraction f of the slope change", "–", "[0, 1]"),
               2: P("α: first slope along the flow", "–"), 3: P("β: first slope along the vorticity", "–"),
               4: P("γ: second slope along the flow", "–"), 5: P("δ: second slope along the vorticity", "–"),
               6: P("forward scattering I(0)", "[I]"),
               7: P("θ₀: flow direction on the detector, from the horizontal", _DEG),
               8: P("ψ: direction of q on the detector (set per pixel by the 2D map)", _DEG),
               9: P("Δθ₀: full opening angle of the average over flow directions (0: none)", _DEG, "[0, ∞)")}
_TWO_MAPS = [("default", {}), ("γ = 1.86, δ = 1 (Korolkovas)", {2: 1.03, 3: 1.0, 4: 1.86, 5: 1.0}),
             ("θ₀ = 45°", {4: 1.86, 7: 45.0})]

# ============================================================================================ shearflow_lin
LIN_MATH = r"""
**Two-stage model in three dimensions.** The flow (f), vorticity (v) and velocity-gradient (g) axes of the shear
frame are rotated against the laboratory frame (detector x, y; beam z) by the Euler angles $\varphi, \vartheta, \psi$
(z–y–z convention, $M = R_z(\varphi)R_y(\vartheta)R_z(\psi)$; the columns of $M$ are the unit vectors of the flow,
vorticity and gradient axes). $\mathbf q = q(\cos\phi_q, \sin\phi_q, 0)$ on the detector ($\phi_q$ = varphi) has the
components $q_f, q_v, q_g$. With all angles 0 the flow is along x, the vorticity along y and the gradient along the
beam (flow–vorticity plane, as in the *under ShearFlow* functions); $\vartheta = 90°$ turns the gradient axis into
the detector plane (tangential Couette geometry, flow–gradient plane).

The two-stage mean-square distance of Korolkovas et al. (2019) with three slopes per stage,

$$
b = R_g^2\big(\alpha^2q_f^2 + \beta^2q_v^2 + \gamma^2q_g^2\big),\qquad
c = R_g^2\big(A^2q_f^2 + B^2q_v^2 + C^2q_g^2\big),
$$

gives $I = I_0\,P(b, c, f_p)$ with the closed form $P$ of the two-stage model (see the sheet of
{ref}`ff_polymer_under_shearflow2`):

$$
P(b,c,f) = 2f\big[E_1(bf) - fE_2(bf)\big] + 2e^{-bf}(1-f)^2\big[E_1(c(1-f)) - E_2(c(1-f))\big].
$$

$|f_p|$ is used. All slopes 1 give the Debye function.
"""

_LIN_PARAMS = {0: P("radius of gyration R_g at rest (only R_g² enters)", "nm"),
               1: P("contour fraction f_p of the slope change (|f_p| is used)", "–", "[−1, 1]"),
               2: P("α: first slope along the flow", "–"), 3: P("β: first slope along the vorticity", "–"),
               4: P("γ: first slope along the velocity gradient", "–"),
               5: P("A: second slope along the flow", "–"), 6: P("B: second slope along the vorticity", "–"),
               7: P("C: second slope along the velocity gradient", "–")}
_I0 = {15: P("forward scattering I(0)", "[I]", "[0, ∞)")}
_UNUSED = "not used"


def _lin_sketch(fig, p):
    return sketches.sheared_chain(fig, p, sx=1.6, sz=0.8, theta=0.0, note="flow → x, vorticity ↑ y, gradient ∥ beam")


def _g2_weight(fig, spec, p):
    ax = fig.add_subplot(111)
    from .. import figures

    psi = np.linspace(0, 180, 361)
    c = np.cos(np.radians(psi))
    for (p2, p4), col in zip([(0.0, 0.0), (0.4, 0.0), (0.4, 0.2), (-0.3, 0.1)],
                             (figures.INK, *figures.SERIES)):
        w = 1 + 2.5 * p2 * 0.5 * (3 * c**2 - 1) + 4.5 * p4 * (35 * c**4 - 30 * c**2 + 3) / 8
        ax.plot(psi, w, color=col, lw=1.3, label=f"P2 = {p2:g}, P4 = {p4:g}")
    ax.axhline(0, color="#999", lw=0.6)
    ax.set_xlabel(r"$\psi - \psi_0$ (deg)")
    ax.set_ylabel(r"weight $w(\psi)$")
    ax.set_xlim(0, 180)
    ax.legend(fontsize=7.5)


def _gGc_extra():
    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        x = np.logspace(-1.5, 1.5, 300)
        for (rp, re_), col in zip([(1.0, 1.0), (2.0, 1.0 / np.sqrt(2.0)), (4.0, 0.5)],
                                  (figures.INK, *figures.SERIES)):
            pv = np.array([rp, re_, 0.5, 1.0])
            y = np.asarray(spec.intensity(x, pv), float)
            rg2 = (rp**2 + 2 * re_**2) / 3
            lam = rp
            ax.loglog(x * np.sqrt(rg2), y, color=col, lw=1.3,
                      label=rf"$\lambda$ = {lam:.2g} ($R_{{g,p}} = \lambda$, $R_{{g,e}} = \lambda^{{-1/2}}$)")
        ax.set_xlabel(r"$q R_{g,\rm eff}$,  $R_{g,\rm eff}^2 = (R_{g,p}^2 + 2R_{g,e}^2)/3$")
        ax.set_ylabel(r"$I/I_0$")
        ax.legend(fontsize=7.5)

    return [("scaled", "Scaled with the Guinier radius, the curves of stretched coils agree at small q and differ "
             "in the crossover region: the orientation average of stretched coils is broader than a Debye "
             "function (ν = 1/2).", draw, (6.4, 3.6))]


SHEETS = [
    Sheet(
        name="ff_polymer_under_shearflow",
        title="Polymer under shear flow (Rouse, Weissenberg number)",
        summary="""
Form factor of a flexible chain in steady shear flow, as measured in the flow–vorticity plane (rheo-SANS, radial
geometry). The flow stretches the chain through its Rouse modes in proportion to the squared Weissenberg number; the
model of Korolkovas et al. (2019, eq. 27), extended to excluded volume with the generalized Gaussian coil. An average
over a sector of flow directions is built in.
""",
        params=_WI_PARAMS, math=WI_MATH,
        plot=Plot(kind="2d", qmax=1.2, maps=_WI_MAPS),
        sketch=_sk("chain", 1.6, 1.0, "Wi > 0: stretched along the flow only"),
        extra_plots=_wi_extra("ff_polymer_under_shearflow", False),
        references=[KOR19, ROUSE53, DOI86, HAMMOUDA93, SASFIT],
        notes=[_DEVEL, "The Rouse result is for dilute chains (no entanglements, no hydrodynamic interaction); "
               "it ignores the tilt of the coil towards the flow, which is not visible in the flow–vorticity plane.",
               "The integral along the chain is cut where the exponent exceeds 45 (end-point layer of width "
               "(qR_g)^(−1/ν)).", "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=[_HIST_1117, _HIST_1219 + " ν ≤ 0 is rejected (was not checked)."],
        see_also=["ff_ring_under_shearflow", "ff_polymer_under_shearflow1", "ff_polymer_under_shearflow2",
                  "ff_shearflow_lin", "ff_generalized_gaussian_coil"],
        keywords=["shear", "rheo-SANS", "Weissenberg", "Rouse", "polymer", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_ring_under_shearflow",
        title="Ring polymer under shear flow (Rouse, Weissenberg number)",
        summary="""
Ring polymer in steady shear flow (flow–vorticity plane): the ring version of the Rouse model in
{ref}`ff_polymer_under_shearflow`, with the Rouse modes of a closed chain and excluded volume after Bensafi et al.
""",
        params={**_WI_PARAMS, 0: P("radius of gyration R_g of the RING at rest", "nm", "[0, ∞)")},
        math=RING_WI_MATH,
        plot=Plot(kind="2d", qmax=1.2, maps=_WI_MAPS),
        sketch=_sk("ring", 1.5, 1.0, "Wi > 0: stretched along the flow only"),
        extra_plots=_wi_extra("ff_ring_under_shearflow", True),
        references=[CASASSA65, BENSAFI00, KOR19, ROUSE53, SASFIT],
        notes=[_DEVEL, "The ring is stretched much less than the linear chain at the same Wi (π⁴/1440 instead of "
               "π⁴/180; Wi refers to the longest Rouse time of the ring).",
               "No amplitude and no volume function."],
        history=[_HIST_1117, _HIST_1219],
        see_also=["ff_polymer_under_shearflow", "ff_ring_under_shearflow1", "ff_ring_under_shearflow2",
                  "ff_ringpolymerBMB", "ff_ringpolymerCasassa"],
        keywords=["shear", "rheo-SANS", "ring", "Rouse", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_polymer_under_shearflow1",
        title="Polymer under shear flow (power-law deformation)",
        summary="""
Chain in shear flow with an empirical power-law deformation $\\mu^\\xi$ of the mean-square segment distances, with
separate amplitudes along the flow and the vorticity (Korolkovas et al. 2019). $\\xi$ interpolates between affine
($\\xi = 1$) and Rouse-like ($\\xi = 2$) deformation.
""",
        params=_ONE_PARAMS, math=ONE_MATH,
        plot=Plot(kind="2d", qmax=1.2, maps=_ONE_MAPS),
        sketch=_sk("chain", 1.5, 0.75),
        references=[KOR19, SASFIT],
        notes=[_DEVEL, "ψ is measured from the flow direction (no separate θ₀) and there is no sector average.",
               "No amplitude and no volume function."],
        history=["2026-11-17: ψ was read from p[7] (the parameter list has it at p[2]), so the function was "
                 "isotropic; I₀ was not applied.", _HIST_1219],
        see_also=["ff_ring_under_shearflow1", "ff_polymer_under_shearflow", "ff_polymer_under_shearflow2"],
        keywords=["shear", "rheo-SANS", "affine", "polymer", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_ring_under_shearflow1",
        title="Ring polymer under shear flow (power-law deformation)",
        summary="""
Ring polymer in shear flow with the power-law deformation of {ref}`ff_polymer_under_shearflow1` applied to both
halves of the ring. **Note:** the parameter $R_g$ is the radius of gyration of the *linear* chain of the same
contour length; the ring itself has $R_g/\\sqrt2$ (unlike {ref}`ff_ring_under_shearflow` and
{ref}`ff_ring_under_shearflow2`, where $R_g$ is the ring's).
""",
        params={**_ONE_PARAMS, 0: P("R_g of the LINEAR chain of the same length (the ring has R_g/√2)",
                                    "nm", "[0, ∞)"),
                4: P("B_x: deformation amplitude along the flow (stretching)", "–"),
                5: P("B_z: deformation amplitude along the vorticity (compression)", "–")},
        math=RING_ONE_MATH,
        plot=Plot(kind="2d", qmax=1.2, maps=[("default", {}), ("B_x = 1.5, B_z = 0.5", {4: 1.5, 5: 0.5})]),
        sketch=_sk("ring", 1.4, 0.8),
        references=[KOR19, CASASSA65, SASFIT],
        notes=[_DEVEL, "B_z is not checked: for B_z² > 1 the factor r(μ) becomes negative near the vorticity direction "
               "(ξ = 1) and the exponent changes sign.", "No amplitude and no volume function."],
        history=["2026-11-17: the weight was (1−x), so P(0) = 1/2; I₀ was not applied.", _HIST_1219],
        see_also=["ff_polymer_under_shearflow1", "ff_ring_under_shearflow", "ff_ringpolymerCasassa"],
        keywords=["shear", "rheo-SANS", "ring", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_polymer_under_shearflow2",
        title="Polymer under shear flow (two-stage mean-square distance)",
        summary="""
Chain in shear flow whose mean-square segment distance is approximated by two straight lines (Korolkovas et al.
2019): one pair of deformation slopes for the small sub-coils, another for the large ones, each with a component along
the flow and along the vorticity. Closed form; sector average built in.
""",
        params=_TWO_PARAMS, math=TWO_MATH,
        plot=Plot(kind="2d", qmax=1.2, maps=_TWO_MAPS),
        sketch=_sk("chain", 1.6, 0.85),
        references=[KOR19, SASFIT],
        notes=[_DEVEL, "f is the contour fraction (ν in the notation of Korolkovas et al., N₁/N).",
               "No amplitude and no volume function."],
        history=[_HIST_1117, _HIST_1219],
        see_also=["ff_ring_under_shearflow2", "ff_shearflow_lin", "ff_polymer_under_shearflow"],
        keywords=["shear", "rheo-SANS", "two-stage", "polymer", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_ring_under_shearflow2",
        title="Ring polymer under shear flow (two-stage mean-square distance)",
        summary="""
Ring version of the two-stage model {ref}`ff_polymer_under_shearflow2`: the contour of the ring is mapped onto a
piecewise linear path with one slope near the reference segment and another one in between.
""",
        params={**_TWO_PARAMS, 0: P("radius of gyration R_g of the RING at rest", "nm", "[0, ∞)"),
                1: P("contour fraction f with the first slope, at both ends of the path", "–", "[0, 1/2]")},
        math=RING_TWO_MATH,
        plot=Plot(kind="2d", qmax=1.2, params={1: 0.3}, maps=_TWO_MAPS),
        sketch=_sk("ring", 1.5, 0.85),
        references=[KOR19, CASASSA65, SASFIT],
        notes=[_DEVEL, "The default f = 0.5 makes the middle stage vanish (only α, β act); the plots use f = 0.3.",
               "No amplitude and no volume function."],
        history=["2026-11-17: the sector integral was not divided by its width; Δθ₀ = 0 divided by 0.",
                 _HIST_1219 + " f outside [0, 1/2] is rejected (the path was not defined)."],
        see_also=["ff_polymer_under_shearflow2", "ff_ring_under_shearflow", "ff_ringpolymerCasassa"],
        keywords=["shear", "rheo-SANS", "ring", "two-stage", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_shearflow_lin",
        title="Linear polymer in shear flow, three-axis two-stage model",
        summary="""
Two-stage model of a chain in shear flow (Korolkovas et al. 2019) with separate slopes along the flow, vorticity and
velocity-gradient axes, and an arbitrary orientation of the shear frame given by three Euler angles: covers the
radial (flow–vorticity) and tangential (flow–gradient) rheo-SANS geometries.
""",
        params={**_LIN_PARAMS, 8: P("Euler angle φ", _DEG), 9: P("Euler angle θ", _DEG),
                10: P("Euler angle ψ", _DEG),
                11: P("varphi: direction of q on the detector (set per pixel by the 2D map)", _DEG),
                12: P(_UNUSED, "–"), 13: P(_UNUSED, "–"), 14: P(_UNUSED, "–"), **_I0},
        math=LIN_MATH,
        plot=Plot(kind="2d", qmax=1.2, params={7: 1.0},
                  maps=[("flow–vorticity plane", {}), ("flow–gradient plane, θ = 90°", {9: 90.0}),
                        ("φ = 30°", {8: 30.0})]),
        sketch=_lin_sketch,
        references=[KOR19, SASFIT],
        notes=[_DEVEL, "The default C = 0 means no deformation-dependent growth along the gradient in the second "
               "stage; the maps use C = 1.", "No amplitude and no volume function."],
        history=["2026-11-17: closed two-stage formula (cancellation for small q, 0/0 at q = 0).",
                 _HIST_1219 + " |f_p| > 1 and I₀ < 0 are rejected."],
        see_also=["ff_shearflow_lin_g1", "ff_shearflow_lin_g2", "ff_polymer_under_shearflow2"],
        keywords=["shear", "rheo-SANS", "two-stage", "Euler angles", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_shearflow_lin_g1",
        title="Linear polymer in shear flow, averaged over the flow direction",
        summary="""
Three-axis two-stage model {ref}`ff_shearflow_lin` in the flow–vorticity plane, averaged uniformly over a range of
flow directions $\\varphi_0 \\pm \\Delta\\varphi/2$ (misalignment of the flow, finite sector of a Couette cell).
""",
        params={**_LIN_PARAMS, 8: P(_UNUSED, "–"), 9: P(_UNUSED, "–"), 10: P(_UNUSED, "–"),
                11: P("varphi: direction of q on the detector (set per pixel by the 2D map)", _DEG),
                12: P("φ₀: mean flow direction", _DEG), 13: P("Δφ: full width of the flow directions", _DEG, "[0, ∞)"),
                14: P(_UNUSED, "–"), **_I0},
        math=LIN_MATH + r"""
**Average over the flow direction** ($\vartheta = \psi = 0$):

$$
I = \frac{I_0}{\Delta\varphi}\int_{\varphi_0-\Delta\varphi/2}^{\varphi_0+\Delta\varphi/2}P\big(b(\varphi), c(\varphi), f_p\big)\,\mathrm d\varphi ,
$$

$\Delta\varphi = 0$: no average.
""",
        plot=Plot(kind="2d", qmax=1.2, maps=[("Δφ = 0", {}), ("Δφ = 60°", {13: 60.0}), ("Δφ = 180°", {13: 180.0})]),
        sketch=_lin_sketch,
        references=[KOR19, SASFIT],
        notes=[_DEVEL, "Δφ = 360° (or 180°, the model is symmetric) gives an isotropic pattern.",
               "No amplitude and no volume function."],
        history=["2026-11-17: Δφ = 0 gave 0/0.", _HIST_1219 + " |f_p| > 1 and I₀ < 0 are rejected."],
        see_also=["ff_shearflow_lin", "ff_shearflow_lin_g2"],
        keywords=["shear", "rheo-SANS", "two-stage", "orientation distribution", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_shearflow_lin_g2",
        title="Linear polymer in shear flow, Legendre distribution of the frame",
        summary="""
Three-axis two-stage model {ref}`ff_shearflow_lin` with the shear frame rotated about its gradient axis by an angle
$\\psi$ that follows a distribution expanded in Legendre polynomials $P_2$, $P_4$ about $\\psi_0$, the frame tilted
by $\\theta_0$.
""",
        params={**_LIN_PARAMS, 8: P("ψ₀: centre of the distribution of the Euler angle ψ", _DEG),
                9: P("P2: coefficient of P₂(cos(ψ − ψ₀))", "–"), 10: P("P4: coefficient of P₄(cos(ψ − ψ₀))", "–"),
                11: P("varphi: direction of q on the detector (set per pixel by the 2D map)", _DEG),
                12: P(_UNUSED, "–"), 13: P(_UNUSED, "–"), 14: P("θ₀: Euler angle θ", _DEG), **_I0},
        math=LIN_MATH + r"""
**Distribution of the Euler angle ψ** ($\varphi = 0$, $\vartheta = \theta_0$):

$$
I = \frac{I_0}{\pi}\int_0^\pi P\big(b(\psi), c(\psi), f_p\big)\,w(\psi-\psi_0)\,\mathrm d\psi,\qquad
w(t) = 1 + \tfrac52 P_2\,P_2(\cos t) + \tfrac92 P_4\,P_4(\cos t).
$$

The factors $(2l+1)/2$ are the normalisation of a distribution in $\cos t$ (measure $\sin t\,\mathrm dt$), but the
average is taken with $\mathrm dt$, where $\langle P_2(\cos t)\rangle = 1/4$ and $\langle P_4(\cos t)\rangle = 9/64$.
The integral is therefore divided by the mean of the weight,

$$
\frac1\pi\int_0^\pi w\,\mathrm dt = 1 + \tfrac58P_2 + \tfrac{81}{128}P_4 \;(>0\ \text{required}),
$$

so that $I(0) = I_0$. $w$ becomes negative for large $|P_2|$, $|P_4|$ (not checked).
""",
        plot=Plot(kind="2d", qmax=1.2, params={9: 0.4},
                  maps=[("P2 = 0.4", {}), ("P2 = 0.4, θ₀ = 90°", {14: 90.0}), ("P2 = 0.4, ψ₀ = 45°", {8: 45.0})]),
        sketch=_lin_sketch,
        extra_plots=[("weight", "Weight w(ψ − ψ₀) of the Euler angle ψ for some coefficients P2, P4.", _g2_weight,
                      (6.4, 3.2))],
        references=[KOR19, SASFIT],
        notes=[_DEVEL, "Since 2026-12-19 I(0) = I₀; fits made before with P2, P4 ≠ 0 had I₀ scaled by "
               "1 + 5P2/8 + 81P4/128.", "No amplitude and no volume function."],
        history=[_HIST_1219 + " |f_p| > 1 and I₀ < 0 are rejected. The Legendre weight is divided by its mean "
                 "1 + 5P2/8 + 81P4/128 (before, I(0) = I₀ times this factor)."],
        see_also=["ff_shearflow_lin", "ff_shearflow_lin_g1"],
        keywords=["shear", "rheo-SANS", "two-stage", "orientation distribution", "Legendre", "anisotropic", "2D"],
    ),
    Sheet(
        name="ff_def_rnd_oriented_gGc",
        title="Randomly oriented stretched generalized Gaussian coil",
        summary="""
Isotropic form factor of coils that are stretched uniaxially (affinely) but whose stretching axes are randomly
oriented, e.g. a stretched polydomain sample or the isotropic part of a deformed sample: the generalized Gaussian coil
with a direction-dependent radius of gyration, averaged over all orientations.
""",
        params={0: P("R_g,p: radius of gyration along the stretching axis", "nm", "[0, ∞)"),
                1: P("R_g,e: radius of gyration perpendicular to it", "nm", "[0, ∞)"),
                2: P("Flory exponent ν (1/2 θ solvent)", "–", "(0, ∞)"),
                3: P("forward scattering I(0)", "[I]", "[0, ∞)")},
        math=r"""
**Affinely deformed coil.** For a Gaussian coil deformed affinely along an axis that makes the angle $\arccos\mu$
with $\mathbf q$, the form factor is the one at rest with the projected radius of gyration

$$
R_g(\mu)^2 = R_{g,p}^2\mu^2 + R_{g,e}^2(1-\mu^2).
$$

Averaged over random orientations of the axis ($\mu$ uniform in $[0, 1]$):

$$
\frac{I}{I_0} = \int_0^1 P_{\rm gGc}\big(q;\,R_g(\mu),\,\nu\big)\,\mathrm d\mu,\qquad
P_{\rm gGc} = \frac1\nu\Big[u^{-\frac1{2\nu}}\gamma\big(\tfrac1{2\nu},u\big) - u^{-\frac1\nu}\gamma\big(\tfrac1\nu,u\big)\Big],
\quad u = \frac{(2\nu+1)(2\nu+2)}{6}q^2R_g(\mu)^2,
$$

the generalized Gaussian coil (Hammouda 1993; $\nu = 1/2$: the Debye function).

**Limits.** $I(0) = I_0$; Guinier radius $R_{g,\rm eff}^2 = \langle R_g(\mu)^2\rangle = (R_{g,p}^2 + 2R_{g,e}^2)/3$; at
large $q$, $I \propto q^{-1/\nu}\,\langle R_g(\mu)^{-1/\nu}\rangle$. For $\nu \ne 1/2$ the affine substitution is a model
assumption.
""",
        plot=Plot(kind="ff", q=(1e-3, 2.0), vary=(0, [10.0, 20.0, 40.0])),
        sketch=lambda fig, p: sketches.deformed_chain(
            fig, p, lam=(float(p[0]) / max(float(p[1]), 1e-9)) ** (2.0 / 3.0), theta=30.0,
            note="axes of the stretched coils: random"),
        extra_plots=_gGc_extra(),
        references=[HAMMOUDA93, SASFIT],
        notes=["Equal R_g,p and R_g,e give the generalized Gaussian coil.",
               "For a uniaxial stretch by λ at constant volume, R_g,p = λR_g and R_g,e = R_g/√λ.",
               "No amplitude and no volume function."],
        history=["2026-12-19: the parameters of the inner gGc call were uninitialised (its error flag undefined), "
                 "q was a scratch value in p[MAXPAR−1] of the caller; ν = 0 is rejected; header documented."],
        see_also=["ff_generalized_gaussian_coil", "ff_deformed_generalized_gaussian_chain"],
        keywords=["stretched", "deformed", "affine", "orientation average", "polymer", "isotropic"],
    ),
]
