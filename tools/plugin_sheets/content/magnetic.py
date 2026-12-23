"""Sheets of the magnetic plugins and of the related SESANS / MSANS / Mie plugins: ferrofluid (31 functions),
langevin_polaris (18), magnetic_correlation (2), mie (2), msans (4) and sesans (4).
Port: pysasfit.studio.ports.magnetic_b10."""

import numpy as np

from ..model import Plot, Ref
from .common import curves, mk

PG96 = Ref("Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. "
           "Macromolecules 29, 1363–1365.", doi="10.1021/ma9512115")
PED00 = Ref("Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and "
            "cylindrical cores. J. Appl. Cryst. 33, 637–640.", doi="10.1107/S0021889899012248")
SVANEBORG01 = Ref("Svaneborg, C. & Pedersen, J. S. (2001). Form factors of block copolymer micelles with "
                  "excluded-volume interactions of the corona chains determined by Monte Carlo simulations. "
                  "Macromolecules 35, 1028–1037.")
MWC88 = Ref("Milner, S. T., Witten, T. A. & Cates, M. E. (1988). Theory of the grafted polymer brush. "
            "Macromolecules 21, 2610–2619.", doi="10.1021/ma00186a051")
ZHULINA91 = Ref("Zhulina, E. B., Borisov, O. V., Pryamitsyn, V. A. & Birshtein, T. M. (1991). Coil-globule type "
                "transitions in polymers. 1. Collapse of layers of grafted polymer chains. Macromolecules 24, "
                "140–149.")
WIEDENMANN00 = Ref("Wiedenmann, A. (2000). Small-angle neutron scattering investigations of magnetic nanostructures "
                   "using polarized neutrons. J. Appl. Cryst. 33, 428–432.")
WIEDENMANN06 = Ref("Wiedenmann, A., Keiderling, U., Habicht, K., Russina, M. & Gähler, R. (2006). Dynamics of "
                   "field-induced ordering in magnetic colloids studied by new time-resolved small-angle neutron-"
                   "scattering techniques. Phys. Rev. Lett. 97, 057202.", doi="10.1103/PhysRevLett.97.057202")
MRK69 = Ref("Moon, R. M., Riste, T. & Koehler, W. C. (1969). Polarization analysis of thermal-neutron scattering. "
            "Phys. Rev. 181, 920–931.", doi="10.1103/PhysRev.181.920")
MICHELS08 = Ref("Michels, A. & Weissmüller, J. (2008). Magnetic-field-dependent small-angle neutron scattering on "
                "random anisotropic ferromagnets. Rep. Prog. Phys. 71, 066501.", doi="10.1088/0034-4885/71/6/066501")
METTUS15 = Ref("Mettus, D. & Michels, A. (2015). Small-angle neutron scattering correlation functions of bulk "
               "magnetic materials. J. Appl. Cryst. 48, 1437–1450.", doi="10.1107/S1600576715013187")
BH83 = Ref("Bohren, C. F. & Huffman, D. R. (1983). Absorption and Scattering of Light by Small Particles. New York: "
           "Wiley.")
WISCOMBE80 = Ref("Wiscombe, W. J. (1980). Improved Mie scattering algorithms. Appl. Opt. 19, 1505–1509.",
                 doi="10.1364/AO.19.001505")
TOON81 = Ref("Toon, O. B. & Ackerman, T. P. (1981). Algorithms for the calculation of scattering by stratified "
             "spheres. Appl. Opt. 20, 3657–3660.", doi="10.1364/AO.20.003657")
SCHELTEN80 = Ref("Schelten, J. & Schmatz, W. (1980). Multiple-scattering treatment for small-angle scattering "
                 "problems. J. Appl. Cryst. 13, 385–390.", doi="10.1107/S0021889880012356")
ANDERSSON08 = Ref("Andersson, R., van Heijkamp, L. F., de Schepper, I. M. & Bouwman, W. G. (2008). Analysis of "
                  "spin-echo small-angle neutron scattering measurements. J. Appl. Cryst. 41, 868–885.",
                  doi="10.1107/S0021889808026770")
KROUGLOV03 = Ref("Krouglov, T., de Schepper, I. M., Bouwman, W. G. & Rekveldt, M. T. (2003). Real-space "
                 "interpretation of spin-echo small-angle neutron scattering. J. Appl. Cryst. 36, 117–124.",
                 doi="10.1107/S0021889802020368")
DAB57 = Ref("Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The "
            "correlation function and its application. J. Appl. Phys. 28, 679–683.", doi="10.1063/1.1722830")

SHEETS = []

# =========================================================================================== ferrofluid
_FFPAR = {
    0: ("R_core: radius of the magnetic core (without the shell)", "nm", "[0, ∞)"),
    1: ("t_shell: thickness of the solid (e.g. oxide or surfactant) shell", "nm", "[0, ∞)"),
    2: ("nagg: grafting density, chains per unit area of the grafting surface at R_core + t_shell", "nm⁻²", "[0, ∞)"),
    3: ("Vbrush: volume of one chain", "nm³", "(0, ∞)"),
    4: ("η_core: nuclear scattering length density of the core", "nm⁻²", "ℝ"),
    5: ("η_sh: nuclear scattering length density of the shell", "nm⁻²", "ℝ"),
    6: ("η_brush: scattering length density of the chain material", "nm⁻²", "ℝ"),
    7: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ"),
    8: ("η_mag,core: magnetic scattering length density of the core", "nm⁻²", "ℝ"),
    9: ("η_mag,shell: magnetic scattering length density of the shell", "nm⁻²", "ℝ"),
    10: ("R_av: reference radius at which the Langevin parameter equals α", "nm", "(0, ∞)"),
    11: ("α: Langevin parameter μB/k_BT of a particle with core radius R_av (0: no field)", "–", "ℝ"),
    12: ("R_g: radius of gyration of one chain", "nm", "[0, ∞)"),
    13: ("ψ: angle between q and the field on the detector (unused in the radial versions)", "deg", "ℝ"),
    14: ("pol: polarisation of the incoming beam, +1 / −1 for the two flipper states, 0 unpolarised "
         "(unused in the fixed-channel versions)", "–", "[−1, 1]"),
}
_SAWPAR = {15: ("t_brush,const: thickness of the layer of constant chain density", "nm", "[0, ∞)"),
           16: ("σ: width of the Gaussian decay of the chain density beyond the constant layer", "nm", "(0, ∞)"),
           17: ("L/b: contour length of a chain over its Kuhn length (excluded-volume chain statistics)", "–",
                "(0, ∞)")}
_PARPAR = {15: ("p: stretching constant of the strong-stretching theory", "–", "(0, ∞)"),
           16: ("a: segment size; the number of segments is N = V_brush / a³", "nm", "(0, ∞)"),
           17: ("τ: reduced second virial coefficient (solvent quality); τ = 0 θ solvent, τ < 0 poor solvent",
                "–", "ℝ")}

_FF_COMMON = r"""
**Particle.** A magnetic core of radius $R_c$ is covered by a solid shell up to $R_s = R_c + t_{\rm shell}$, at which
$N_{\rm agg} = n_{\rm agg}\,4\pi R_s^2$ chains are grafted. The nuclear and magnetic amplitudes of the core-shell
particle are

$$
F_N(q) = (\eta_{\rm core}-\eta_{\rm sh})\,V(R_c)\,\Phi(qR_c) + (\eta_{\rm sh}-\eta_{\rm solv})\,V(R_s)\,\Phi(qR_s),
$$

$$
F_M(q) = (\eta_{\rm mag,core}-\eta_{\rm mag,shell})\,V(R_c)\,\Phi(qR_c) + \eta_{\rm mag,shell}\,V(R_s)\,\Phi(qR_s),
$$

with $\Phi(x) = 3(\sin x - x\cos x)/x^3$ and $V(R) = 4\pi R^3/3$. A chain contributes the excess scattering length
$\beta = (\eta_{\rm brush}-\eta_{\rm solv})\,V_{\rm brush}$. With the normalised amplitude $A(q)$ of the chain
density in the brush and the chain form factor $P_{\rm ch}(q)$, the nuclear intensity is (Pedersen & Gerstenberg)

$$
I_{NN} = F_N^2 + N_{\rm agg}(N_{\rm agg}-1)\,\beta^2A^2 + 2N_{\rm agg}\beta A F_N + N_{\rm agg}\beta^2P_{\rm ch}
$$

(the term $N_{\rm agg}(N_{\rm agg}-1)$ is dropped for $N_{\rm agg} < 1$), and the total nuclear amplitude is
$F = F_N + N_{\rm agg}\beta A$.

**Magnetic moments.** The moments $\mu \propto V(R_c)$ are distributed by the Langevin statistics in the field, with
$\xi = \alpha\,V(R_c)/V(R_{\rm av})$, $S_1 = L(\xi) = \coth\xi - 1/\xi$ and $S_2 = 1 - 3L(\xi)/\xi$. For the angle
$\psi$ between $\mathbf q$ and the field the basis terms are

$$
I_{NM} = F_MF\,S_1\sin^2\psi,\qquad I_{MH} = F_M^2\Big(S_2\sin^4\psi + \tfrac{1-S_2}{3}\sin^2\psi\Big),
$$

$$
I_{MSF} = F_M^2\Big(\tfrac23(1-S_2) - S_2\sin^4\psi + \tfrac{4S_2-1}{3}\sin^2\psi\Big),
$$

and the cross sections, labelled by the neutron moment as in SASfit, are

$$
I_{++} = I_{NN} - 2I_{NM} + I_{MH},\qquad I_{--} = I_{NN} + 2I_{NM} + I_{MH},\qquad I_{+-} = I_{-+} = I_{MSF}.
$$

**Versions** (the suffix of the function name):

| suffix | intensity |
|---|---|
| `_psi` | $\frac{1+{\rm pol}}{2}(I_{++}+I_{+-}) + \frac{1-{\rm pol}}{2}(I_{--}+I_{-+})$ at the angle ψ |
| `_radial` | the same with the azimuthal averages $\langle\sin^2\psi\rangle = 1/2$, $\langle\sin^4\psi\rangle = 3/8$ |
| `_psi_pp`, `_psi_mm`, `_psi_pm`, `_psi_mp` | one cross section $I_{++}$, $I_{--}$, $I_{+-}$, $I_{-+}$ (pol unused) |
| `_magnetic` | the magnetic part $I_{MH} + I_{MSF} - 2\,{\rm pol}\,I_{NM}$ |
| `_cross_term` | ${\rm pol}\,(I_{++} - I_{--}) = -4\,{\rm pol}\,I_{NM}$ |
| `_cross_term_radial` | the same, azimuthally averaged |
| `_psi_POLARIS` | with analyser transmissions $T_\pm$: $\frac{1+{\rm pol}}{2}(T_+I_{++} + T_-I_{+-}) + \frac{1-{\rm pol}}{2}(T_-I_{--} + T_+I_{-+})$ |

In the POLARIS version a negative ψ means that the abscissa is the detector angle ψ (deg) at the fixed $q = -\psi$.

**Labels in pySASstudio.** The `_psi` and `_radial` ports follow an active polarisation setting of pySASstudio
(Moon–Riste–Koehler labels, + = neutron spin parallel to the field, so SASfit's $I_{++}$ is $I^{--}$ there);
without one they use pol as above. The fixed-channel, magnetic, cross-term and POLARIS versions always compute the
C channel.
"""

_FF_NOTES = ["The volume function `_v` returns V(R_core + t_shell + 2√(5/3) R_g) (sphere including the brush); the "
             "self-avoiding versions use the core-shell volume plus the volume of the Gaussian brush layer.",
             "nagg is a grafting density, not an aggregation number: N_agg = nagg · 4π(R_core + t_shell)².",
             "The Langevin parameter scales with the core volume: particles larger than R_av are aligned more "
             "strongly, which matters when R_core is distributed."]
_FF_HIST = ["2026-11-28: FFphi uses a series below |x| = 0.01 (cancellation); the cube version of POLARIS uses the "
            "right radius for every shell.",
            "2026-12-10: R_core is the core radius without the shell (the C code had taken it as R_core + t_shell); "
            "random-walk chains start at the grafting surface R_core + t_shell."]
_FF_REFS = [PG96, WIEDENMANN00, MRK69]
# main plots of the saw / parabolic sheets: the brush alone (core and shell matched, no magnetic contrast)
_BRUSH_ONLY = {2: 1.0, 3: 5.0, 4: 6.3, 5: 6.3, 8: 0.0}
_BRUSH_NOTE = ("The main plot shows the brush alone: η_core = η_sh = η_solv, η_mag,core = 0, nagg = 1 nm⁻², "
               "Vbrush = 5 nm³; the cross-section plot uses the default parameters.")
_FF_MAPS = [("pol = +1", {14: 1.0}), ("pol = −1", {14: -1.0})]


def _ffvariants(model, label):
    b = f"ff_ff_chain_{model}"
    v = {b + "_radial": f"Ferrofluid, {label}, azimuthal average"}
    for ch, s in (("pp", "++"), ("mm", "−−"), ("pm", "+−"), ("mp", "−+")):
        v[b + f"_psi_{ch}"] = f"Ferrofluid, {label}, cross section {s}"
    v[b + "_magnetic"] = f"Ferrofluid, {label}, magnetic part"
    v[b + "_cross_term"] = f"Ferrofluid, {label}, nuclear-magnetic cross term"
    v[b + "_cross_term_radial"] = f"Ferrofluid, {label}, cross term, azimuthal average"
    v[b + "_psi_POLARIS"] = f"Ferrofluid, {label}, polarisation analysis (POLARIS)"
    return v


def _channels(model):
    b = f"ff_ff_chain_{model}"

    def pch(p):
        return np.r_[p[:14], 0.0, p[15:18]] if len(p) > 15 else np.r_[p[:14], 0.0]

    return curves([(b + "_psi_pp", "I₊₊", pch), (b + "_psi_mm", "I₋₋", pch), (b + "_psi_pm", "I₊₋ = I₋₊", pch),
                   (b + "_radial", "azimuthal average, pol = +1", None)],
                  np.logspace(-2, 1, 300), r"$q$ [nm$^{-1}$]", r"$I(q)$")


SHEETS.append(mk(
    "ff_ff_chain_rw_psi", "Ferrofluid: magnetic core-shell particle with random-walk chains",
    "Sterically stabilised magnetic nanoparticle in a field: magnetic core, solid shell and a brush of grafted "
    "Gaussian chains, with the moments distributed by the Langevin statistics. Gives the polarised (SANSPOL), "
    "spin-resolved (POLARIS) and unpolarised cross sections as a function of the angle ψ between q and the field.",
    _FFPAR,
    _FF_COMMON + r"""
**Random-walk chains.** The chains are Gaussian coils whose centres sit at $R_s + R_g$; with $u = q^2R_g^2$

$$
A(q) = \frac{1-e^{-u}}{u}\;\frac{\sin q(R_s+R_g)}{q(R_s+R_g)},\qquad
P_{\rm ch}(q) = \frac{2\,(e^{-u} - 1 + u)}{u^2}.
$$

**POLARIS extras.** `_psi_POLARIS` of this model has five more parameters: pep (0 sphere, 1 cube of edge $2R$),
the yaw angle of the cubes (deg) and the width σ (deg) of its Gaussian distribution, and the analyser
transmissions $T_+$, $T_-$. For cubes, $\Phi$ is replaced by
$\mathrm{sinc}(qR\sin\delta)\,\mathrm{sinc}(qR\cos\delta)$ with δ the angle between q and a cube edge.
""",
    Plot(kind="2d", qmax=1.5, maps=_FF_MAPS),
    variants=_ffvariants("rw", "random-walk chains"),
    notes=_FF_NOTES, history=_FF_HIST, refs=_FF_REFS,
    kw=["form factor", "magnetic", "SANSPOL", "ferrofluid", "brush", "Langevin"],
    extra_plots=[("channels", "Cross sections at ψ = 90° and the azimuthal average.", _channels("rw"), (5.2, 3.4))],
    see=["ff_ff_chain_saw_psi", "ff_ff_chain_parabolic_psi", "ff_langevin", "ff_superparamagnetic_ff_psi"]))

SHEETS.append(mk(
    "ff_ff_chain_saw_psi", "Ferrofluid: magnetic core-shell particle with self-avoiding chains",
    "The ferrofluid particle of ff_ff_chain_rw_psi with a brush of excluded-volume chains: a layer of constant density "
    "followed by a Gaussian decay, and the chain form factor of self-avoiding chains with the RPA correction for "
    "chain-chain interactions (Pedersen 2000).",
    {**_FFPAR, **_SAWPAR},
    _FF_COMMON + r"""
**Self-avoiding chains.** The radial chain density is constant up to $R_{\rm ch} = R_s + t_{\rm brush,const}$ and
decays as a Gaussian of width σ beyond. Its normalised amplitude is

$$
A(q) = \frac{V_g\,S_g(q) + V(R_{\rm ch})\Phi(qR_{\rm ch}) - V(R_s)\Phi(qR_s)}{V_g + V(R_{\rm ch}) - V(R_s)},\qquad
V_g = 2\pi\sigma\big(4R_{\rm ch}\sigma + \sqrt{2\pi}(R_{\rm ch}^2+\sigma^2)\big),
$$

with the amplitude $S_g$ of the Gaussian tail (closed form with Dawson's integral). The chain term uses the form
factor of an excluded-volume chain $P_{\rm EV}(q^2R_g^2/E, L/b)$ and the RPA-type correction of Pedersen (2000),

$$
P_{\rm ch}(q) = \frac{P_{\rm EV}}{1 + \nu(\sigma_s)\,P_{\rm Debye}(q^2R_g^2)},\qquad
\sigma_s = \frac{N_{\rm agg}R_g^2}{4(R_s+R_g)^2},
$$

where $\nu(\sigma_s)$ grows with the surface coverage of the chains.
""",
    Plot(kind="ff", q=(1e-2, 10.0), vary=(16, [0.25, 1.5]), params=_BRUSH_ONLY),
    variants=_ffvariants("saw", "self-avoiding chains"),
    notes=[*_FF_NOTES, _BRUSH_NOTE], history=_FF_HIST, refs=[*_FF_REFS, PED00, SVANEBORG01],
    kw=["form factor", "magnetic", "SANSPOL", "ferrofluid", "brush", "Langevin"],
    extra_plots=[("channels", "Cross sections at ψ = 90° and the azimuthal average.", _channels("saw"), (5.2, 3.4))],
    see=["ff_ff_chain_rw_psi", "ff_ff_chain_parabolic_psi"]))


def _par_profile(fig, spec, p):
    from pysasfit.studio import ports

    from .. import figures

    s = ports.get("ff_chain_parabolic_profile")
    ax = fig.add_subplot(111)
    r = np.linspace(0.0, 18.0, 600)
    for k, tau in enumerate([0.0, -0.05, 0.1, 0.3]):
        pv = np.array(s.defaults(), float)
        pv[17] = tau
        pv[2], pv[3] = 1.0, 5.0
        ax.plot(r, s.intensity(r, pv), color=figures.INK if k == 0 else figures.SERIES[(k - 1) % 3],
                lw=1.5 if k == 0 else 1.2, label=f"τ = {tau:g}")
    ax.set_xlabel(r"$r$ [nm]")
    ax.set_ylabel(r"$\phi(r)$")
    ax.legend(fontsize=8)


_parv = _ffvariants("parabolic", "brush profile")
_parv["ff_chain_parabolic_profile"] = "Ferrofluid brush: volume fraction profile φ(r)"
SHEETS.append(mk(
    "ff_ff_chain_parabolic_psi", "Ferrofluid: magnetic core-shell particle with a strongly stretched brush",
    "The ferrofluid particle of ff_ff_chain_rw_psi with the chain density of a strongly stretched spherical brush "
    "(self-consistent-field profile with second and third virial terms). The companion "
    "ff_chain_parabolic_profile returns the volume fraction profile φ(r) itself.",
    {**_FFPAR, **_PARPAR},
    _FF_COMMON + r"""
**Brush profile.** In the strong-stretching theory the volume fraction at the distance $z = r - R_s$ from the
grafting surface follows from $v\phi + w\phi^2 = \Lambda - Cz^2$ (second and third virial terms). With the reduced
second virial coefficient τ the profile is

$$
\phi(z) = -2\tau + \sqrt{2\lambda\Big(1 + \frac{2\tau^2}{\lambda} - \frac{z^2}{z_{\max}^2}\Big)},\qquad
0 \le z \le z_{\max},
$$

$C = \frac{2}{3\pi}\,\frac{1}{p\,(aN)^2}$ with $N = V_{\rm brush}/a^3$, and the brush height
$z_{\max} = \sqrt{\lambda/C}$ ($\tau \ge 0$, φ goes to zero at the edge) or
$z_{\max} = \sqrt{(2\lambda + 3\tau^2)/(2C)}$ ($\tau < 0$, the profile ends with a step). The Lagrange parameter λ
is fixed by the total chain volume, $\int 4\pi r^2\phi\,\mathrm dr = N_{\rm agg}V_{\rm brush}$ (root search in
$[10^{-6}, 10^3]$). τ = 0 (θ solvent) gives an elliptical profile, large τ (good solvent) the parabola of Milner,
Witten & Cates, τ < 0 (poor solvent) a compact layer. The amplitude is

$$
A(q) = \frac{\int 4\pi r^2\phi(r)\,\frac{\sin qr}{qr}\,\mathrm dr}{\int 4\pi r^2\phi(r)\,\mathrm dr},
$$

and the chain term is the Debye function of $R_g$ as for the random-walk chains.

**Profile function.** `ff_chain_parabolic_profile` has the parameters of the radial version and returns φ(r) for
the abscissa r (nm).
""",
    Plot(kind="ff", q=(1e-2, 10.0), vary=(17, [-0.05, 0.3]), params=_BRUSH_ONLY),
    variants=_parv,
    notes=[*_FF_NOTES, _BRUSH_NOTE, "The name says *parabolic*, but the profile is a parabola only for large τ; for τ = 0 it is "
                       "elliptical (θ solvent).",
           "If no Lagrange parameter is found in [1e-6, 1e3] the port raises an error; R_core + t_shell = 0 gives "
           "zero."],
    history=_FF_HIST, refs=[*_FF_REFS, MWC88, ZHULINA91],
    kw=["form factor", "magnetic", "SANSPOL", "ferrofluid", "brush", "Langevin"],
    extra_plots=[("profile", "Volume fraction profile φ(r) (ff_chain_parabolic_profile) for several τ (nagg = 1 nm⁻², Vbrush = 5 nm³).",
                  _par_profile, (5.2, 3.2))],
    see=["ff_ff_chain_rw_psi", "ff_ff_chain_saw_psi"]))

# =========================================================================================== langevin_polaris
_LPPAR = {
    0: ("B₀: amplitude of the oscillating field", "mT", "ℝ"),
    1: ("B₁: static offset field", "mT", "ℝ"),
    2: ("ν: frequency of the field", "Hz", "(0, ∞)"),
    3: ("ρ₀: phase of the field at t = 0", "rad", "ℝ"),
    4: ("φ_α: phase lag of the magnetisation behind the field (τ in the _tau versions: relaxation time, s)",
        "rad", "ℝ"),
    5: ("ψ: angle between q and the field", "deg", "ℝ"),
    6: ("SQ_AMPL: amplitude of the field-induced structure factor S", "–", "[0, ∞)"),
    7: ("SQ_PHASE: phase lag of the structure factor", "rad", "ℝ"),
    8: ("SQ_STATIC: field-independent part of the structure factor term", "–", "[0, 1]"),
    9: ("F_nuc/F_mag: ratio of the nuclear to the magnetic amplitude", "–", "(0, ∞)"),
    10: ("μ/k_BT: moment over thermal energy, per unit field", "1/mT", "ℝ"),
    11: ("λ_c: centre of the triangular wavelength distribution (TISANE: bottom width of the time window, s)",
         "Å", "(0, ∞)"),
    12: ("Δλ/λ: half width of the wavelength distribution (TISANE: top width of the time window, s)", "–",
         "[0, ∞)"),
    13: ("SD: sample-detector distance (TISANE: unused)", "m", "[0, ∞)"),
    14: ("P: polarisation of the beam", "–", "[−1, 1]"),
    15: ("ε: flipper efficiency", "–", "[0, 1]"),
    16: ("T₊: analyser transmission of the + state", "–", "[0, 1]"),
    17: ("T₋: analyser transmission of the − state", "–", "[0, 1]"),
    18: ("B_static: field of the static versions", "mT", "ℝ"),
}

_LP_MATH = r"""
**Field and magnetisation.** The detector records the intensity at time $t$ within the period of an oscillating
field. A neutron of wavelength λ (Å) needs $SD\,\lambda/3956.03$ s (SD in m) from the sample to the detector, so it
saw the field at the phase

$$
\phi(t,\lambda) = 2\pi\nu\Big(t - \frac{SD\,\lambda}{3956.03}\Big) + \rho_0,\qquad B = B_1 - B_0\cos\phi .
$$

The Langevin parameter follows the field with the phase lag $\varphi_\alpha$ (and the damping $d$),
$\alpha = \mu/k_BT\,\big(B_1 - d\,B_0\cos(\phi - \varphi_\alpha)\big)$. In the `_tau` versions the lag and damping come
from a Debye relaxation time τ: $\tan\varphi_\alpha = 2\pi\nu\tau$, $d = 1/\sqrt{1 + (2\pi\nu\tau)^2}$. The `_static`
versions use the constant $\alpha = \mu/k_BT\,B_{\rm static}$.

**Cross sections.** With $S_1 = L(|\alpha|)$, $S_2 = 1 - 3L(|\alpha|)/|\alpha|$, $F_N = 1$, $F_M = 1/(F_{\rm nuc}/F_{\rm mag})$
and $s = \sin\psi$, $c = \cos\psi$:

$$
f_{\pm\pm} = F_N \mp F_MS_1s^2,\quad f_{+-} = F_MS_1cs,
$$

$$
\langle f^2_{\pm\pm}\rangle = F_N^2 + F_M^2\big(S_2s^4 + \tfrac{1-S_2}{3}s^2\big) \mp 2F_NF_MS_1s^2,\quad
\langle f^2_{+-}\rangle = F_M^2\big(\tfrac23(1-S_2) - S_2s^4 + \tfrac{4S_2-1}{3}s^2\big),
$$

and $I_{xy} = \langle f^2_{xy}\rangle + f_{xy}^2\,(S-1)$ with the field-induced structure factor

$$
S = (S_A - 1)\big[(1-S_S)\,L(\alpha_S)^2 + S_S\big] + 1
$$

($\alpha_S$: Langevin parameter at the phase SQ_PHASE). When $B\,\alpha < 0$ (field reversed while the neutron spin
follows it adiabatically) $I_{++}$ and $I_{--}$ swap.

**Polarisation analysis.** With the populations $n_+ = \varepsilon\frac{1-P}{2} + (1-\varepsilon)\frac{1+P}{2}$,
$n_- = \varepsilon\frac{1+P}{2} + (1-\varepsilon)\frac{1-P}{2}$ and the analyser transmissions $T_\pm$

$$
I(t,\lambda) = n_+\big(I_{++}T_+ + I_{+-}T_-\big) + n_-\big(I_{-+}T_+ + I_{--}T_-\big),
$$

which is averaged over a triangular wavelength distribution of centre $\lambda_c$ and half width
$\lambda_c\,\Delta\lambda/\lambda$ (Δλ/λ = 0: monochromatic).

**Preset channels.** `ff_langevin_<s>` and `ff_langevin_static_<s>` with $s$ = up, down, up_up, up_down, down_up,
down_down have 15 parameters; P is replaced by $-|P|$ and (ε, T₊, T₋) are set to (1, 1, 1), (0, 1, 1), (1, 1, 0),
(1, 0, 1), (0, 1, 0), (0, 0, 1).
"""

_LP_HIST = ["2026-11-28: the polarised variants set the phase lag (it was left over from the last call), the caller's "
            "parameters are no longer overwritten, Δλ/λ = 0 means monochromatic, and a TISANE window of zero width "
            "no longer returns inf."]
_LP_NOTES = ["The abscissa is the time t (s) within the field period, not q: the function describes the intensity in "
             "one detector region as a function of time.",
             "The port integrates between the jumps of the adiabatic sign; the C code uses QAGS over them "
             "(agreement ≈ 1e-4)."]
_lpv = {"ff_langevin_static": "Stroboscopic SANSPOL, static field", "ff_langevin_tau": "Stroboscopic SANSPOL, "
        "Debye relaxation"}
for _s in ("up", "down", "up_up", "up_down", "down_up", "down_down"):
    _lpv[f"ff_langevin_{_s}"] = f"Stroboscopic SANSPOL, channel {_s}"
    _lpv[f"ff_langevin_static_{_s}"] = f"Stroboscopic SANSPOL, static field, channel {_s}"

SHEETS.append(mk(
    "ff_langevin", "Stroboscopic SANSPOL of a ferrofluid in an oscillating field",
    "Time-resolved polarised SANS of superparamagnetic particles in an oscillating magnetic field: the intensity at "
    "time t within the field period, from the Langevin statistics of the moments, a field-induced structure factor, "
    "the time of flight to the detector, the wavelength spread and the polarisation analysis.",
    _LPPAR, _LP_MATH,
    Plot(kind="xy", q=(0.0, 0.01), vary=(10, [0.5, 5.0]), params={2: 100.0, 12: 0.02},
         xlabel=r"$t$ [s]", ylabel=r"$I(t)$"),
    variants=_lpv, notes=_LP_NOTES, history=_LP_HIST, refs=[WIEDENMANN06, WIEDENMANN00, MRK69],
    kw=["form factor", "magnetic", "SANSPOL", "time-resolved", "Langevin"],
    see=["ff_tisane", "ff_ff_chain_rw_psi"]))

SHEETS.append(mk(
    "ff_tisane", "TISANE: time-resolved SANSPOL with a chopped beam",
    "TISANE (time-involved small-angle neutron experiment) version of ff_langevin: the time-of-flight term is absent "
    "(the chopper-detector timing compensates it) and the intensity is averaged over a trapezoidal time window "
    "instead of a wavelength distribution.",
    {**{k: v for k, v in _LPPAR.items() if k not in (11, 12, 13)},
     11: ("ΔT_bottom: bottom width of the trapezoidal time window", "s", "[0, ∞)"),
     12: ("ΔT_top: top width of the trapezoidal time window", "s", "[0, ∞)"),
     13: ("unused", "–", "")},
    r"""
The cross sections are those of {ref}`ff_langevin` with $\lambda = 0$ in the field phase,
$\phi = 2\pi\nu t + \rho_0$. Instead of the wavelength average, $I(t)$ is averaged over a trapezoid of bottom width
$\Delta T_b$ and top width $\Delta T_t$ centred at t (normalised to unit area; both widths zero: no averaging).
`ff_tisane_static` and `ff_tisane_tau` are the static-field and Debye-relaxation versions.
""",
    Plot(kind="xy", q=(0.0, 0.01), vary=(11, [5e-4, 2e-3]), params={2: 100.0},
         xlabel=r"$t$ [s]", ylabel=r"$I(t)$"),
    variants={"ff_tisane_static": "TISANE, static field", "ff_tisane_tau": "TISANE, Debye relaxation"},
    notes=_LP_NOTES[:1], history=_LP_HIST, refs=[WIEDENMANN06],
    kw=["form factor", "magnetic", "SANSPOL", "time-resolved", "TISANE"], see=["ff_langevin"]))

# =========================================================================================== spin misalignment
SHEETS.append(mk(
    "ff_i_q__for_spin_misalignment", "Spin-misalignment scattering of a bulk ferromagnet",
    "Spin-misalignment SANS of a bulk ferromagnet with spherical regions (radius R) of uniform magnetic anisotropy: "
    "the transversal magnetisation fluctuations are filtered by the exchange length l_H of the internal field. "
    "The companion ff_c_r__for_spin_misalignment is the corresponding correlation function C(r).",
    {0: ("K: scale (anisotropy field strength and number density)", "–", "[0, ∞)"),
     1: ("H_i: internal magnetic field", "–", "(0, ∞)"),
     2: ("l_H: exchange length of the field, √(2A/(μ₀M_sH_i))", "nm", "(0, ∞)"),
     3: ("R: radius of the regions of uniform anisotropy", "nm", "(0, ∞)")},
    r"""
For an anisotropy field whose Fourier amplitude is that of a homogeneous sphere, the micromagnetic response of the
magnetisation in the approach to saturation gives (Michels & Weissmüller 2008)

$$
I(q) = \frac{K R^6}{H_i^2}\;2\pi^2\;\frac{\big[j_1(qR)/qR\big]^2}{\big(1 + l_H^2q^2\big)^2},\qquad
j_1(x) = \frac{\sin x}{x^2} - \frac{\cos x}{x},
$$

with $[j_1(x)/x]^2 \to 1/9$ for $x \to 0$. A larger field shortens $l_H$ and suppresses the scattering at
$q \gtrsim 1/l_H$.

**Correlation function.** `ff_c_r__for_spin_misalignment` (abscissa r) is the Fourier transform of this I(q),
$C(r) \propto \frac{1}{r}\int I(q)\sin(qr)\,q\,\mathrm dq$, in closed form; the C code distinguishes $r < 2R$,
$r = 2R$, $r > 2R$ and uses a series near $r = 0$ (Mettus & Michels 2015).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [1.0, 20.0])),
    variants={"ff_c_r__for_spin_misalignment": "Spin-misalignment correlation function C(r)"},
    refs=[MICHELS08, METTUS15], kw=["form factor", "magnetic", "spin misalignment", "micromagnetics"],
    extra_plots=[("cr", "Correlation function C(r) (ff_c_r__for_spin_misalignment) with the default parameters.",
                  curves([("ff_c_r__for_spin_misalignment", "C(r)", None)], np.linspace(0.0, 30.0, 400),
                         r"$r$ [nm]", r"$C(r)$", scale="lin"), (5.2, 3.0))],
    see=["ff_magnetic_shell_psi", "ff_superparamagnetic_ff_psi"]))

# =========================================================================================== Mie
_MIE_W = r"""
**Polarisation.** With $a = (1+{\rm pol})\pi/4$ the intensity is
$I = \big(\cos a\,|S_2|^2 + \sin a\,|S_1|^2\big)/(\cos a + \sin a)$: pol = −1 gives $|S_2|^2$ (polarisation in the
scattering plane), pol = +1 $|S_1|^2$ (perpendicular), pol = 0 the unpolarised average. The scattering angle follows
from $q = \frac{4\pi}{\lambda}\sin\frac\theta2$ with the wavelength λ in the solvent, so $q \le 4\pi/\lambda$.
"""
SHEETS.append(mk(
    "ff_miesphere", "Mie scattering of a sphere",
    "Exact light-scattering intensity of a homogeneous sphere of any size and refractive index (Mie theory), as a "
    "function of q; for static light scattering when the Rayleigh–Gans–Debye approximation (the ordinary sphere "
    "form factor) fails. ff_mieshell is the coated sphere.",
    {0: ("R: radius of the sphere", "nm", "(0, ∞)"),
     1: ("λ_sol: wavelength of the light in the solvent (vacuum wavelength / n_solvent)", "nm", "(0, ∞)"),
     2: ("m_re: real part of the refractive index relative to the solvent", "–", "(0, ∞)"),
     3: ("m_im: imaginary part (absorption; its sign is ignored)", "–", "ℝ"),
     4: ("pol: polarisation, −1 parallel, +1 perpendicular to the scattering plane, 0 unpolarised", "–",
         "[−1, 1]")},
    r"""
With the size parameter $x = 2\pi R/\lambda$ and the relative index $m$, the amplitude functions are the series of
Bohren & Huffman

$$
S_1 = \sum_{n=1}^{n_{\max}} \frac{2n+1}{n(n+1)}\,(a_n\pi_n + b_n\tau_n),\qquad
S_2 = \sum_{n=1}^{n_{\max}} \frac{2n+1}{n(n+1)}\,(a_n\tau_n + b_n\pi_n),
$$

with the Mie coefficients $a_n$, $b_n$ (Riccati–Bessel functions of $x$ and $mx$), the angular functions $\pi_n$,
$\tau_n$ of $\cos\theta$ and $n_{\max} = x + 4x^{1/3} + 2$.

**Coated sphere.** `ff_mieshell` has a core (radius R, index $m_c$) and a shell (thickness ΔR, index $m_s$),
computed with the coated-sphere coefficients (BHCOAT); for R = 0 it is the homogeneous sphere of radius ΔR. Its
imaginary parts follow DMiLay's convention: negative values absorb.
""" + _MIE_W,
    Plot(kind="ff", q=(1e-4, 0.025), vary=(0, [100.0, 400.0]), params={0: 200.0, 1: 500.0}),
    variants={"ff_mieshell": "Mie scattering of a coated sphere"},
    notes=["The C code uses MIEV0 (Wiscombe) for the sphere and DMiLay (Toon & Ackerman) for the coated sphere in "
           "single precision (f2c); the port uses the Bohren–Huffman recurrences in double precision "
           "(agreement ≈ 1e-4).",
           "Units: R and λ in the same length unit, q in its inverse."],
    refs=[BH83, WISCOMBE80, TOON81], kw=["form factor", "light scattering", "Mie"],
    see=["ff_sphere", "ff_spherical_shell_i"]))

# =========================================================================================== SESANS
_GZPAR = {0: ("R, ξ, a or R_g: size parameter of the model (see the table)", "nm", "(0, ∞)"),
          1: ("H or ν: second shape parameter (gDAB: Hurst exponent H; gGC: Flory exponent ν; else unused)", "–",
              "(0, ∞)"),
          2: ("unused", "–", ""),
          3: ("η (gGC: β², the forward intensity scale)", "nm⁻²", "ℝ")}
SHEETS.append(mk(
    "ff_gz_sphere", "SESANS projected correlation functions G(z) − G(0)",
    "Spin-echo SANS measures the projected correlation function G(z). These functions return G(z) − G(0) as a "
    "function of the spin-echo length z for spheres (ff_gz_sphere), the Debye–Anderson–Brumberger model "
    "(ff_gz_dab), its generalisation with a Hurst exponent (ff_gz_generalized_dab) and the generalised Gaussian "
    "coil (ff_gz_ggc).",
    _GZPAR,
    r"""
The SESANS signal of a dilute sample is $P(z)/P(0) = \exp\{\Sigma_t t\,[G(z)/G(0) - 1]\}$, with the projection

$$
G(z) = \frac{1}{k_0^2}\int_0^\infty J_0(qz)\,\frac{\mathrm d\Sigma}{\mathrm d\Omega}(q)\,q\,\mathrm dq .
$$

The functions return the decaying part $G(z) - G(0)$ (0 at z = 0):

| function | G(z) | G(0) |
|---|---|---|
| `ff_gz_sphere` | $\pi R^4\eta^2 f(\xi)$, $\xi = z/2R$ | $2\pi R^4\eta^2$ |
| `ff_gz_dab` | $G(0)\,u\,K_1(u)$, $u = z/\xi$ | $16\pi\xi^4\eta^2$ |
| `ff_gz_generalized_dab` | $\frac{\eta^2V^2}{2\pi a^2\Gamma(3/2+H)}\big(\frac u2\big)^{H+1/2}K_{H+1/2}(u)$, $u = z/a$ | $\frac{\eta^2V^2}{2\pi a^2(1+2H)}$ |
| `ff_gz_ggc` | $\frac{4\pi\beta^2}{(2\pi)^2\nu z^2}\big[w^{1/2\nu}\Gamma(1-\tfrac{1}{2\nu},w) - w^{1/\nu}\Gamma(1-\tfrac1\nu,w)\big]$ | $\frac{3\pi\beta^2}{(2\pi)^2(1-5\nu^2+4\nu^4)R_g^2}$ |

with $f(\xi) = \sqrt{1-\xi^2}\,(2+\xi^2) + \xi^2(4-\xi^2)\ln\frac{\xi}{1+\sqrt{1-\xi^2}}$ for $\xi \le 1$ and
$f = 0$ beyond for the sphere, $V = (2a)^3\pi^{3/2}\,(H)_{3/2}$ (Pochhammer symbol) for the generalised DAB model and
$w = \frac{3z^2}{4(1+3\nu+2\nu^2)R_g^2}$ for the generalised Gaussian coil. The generalised DAB model reduces to
the DAB model for H = 1/2.
""",
    Plot(kind="xy", q=(0.0, 150.0), vary=(0, [25.0, 75.0]), xlabel=r"$z$ [nm]", ylabel=r"$G(z) - G(0)$"),
    variants={"ff_gz_dab": "SESANS G(z) − G(0) of the DAB model",
              "ff_gz_generalized_dab": "SESANS G(z) − G(0) of the generalised DAB model",
              "ff_gz_ggc": "SESANS G(z) − G(0) of the generalised Gaussian coil"},
    notes=["The abscissa is the spin-echo length z, not q.",
           "Near z = 0 the C versions of gDAB and gGC lose digits by cancellation (G(z) − G(0)); the port uses Taylor "
           "series (gDAB) and checked values (gGC, mpmath)."],
    refs=[ANDERSSON08, KROUGLOV03, DAB57],
    kw=["form factor", "SESANS", "spin echo", "correlation function"],
    extra_plots=[("models", "G(z)/G(0) − 1 of the four models for size parameter 50 nm (gDAB H = 0.6, gGC ν = 0.4).",
                  curves([("ff_gz_sphere", "sphere", lambda p: [50, 0, 0, 1 / np.sqrt(2 * np.pi * 50**4)]),
                          ("ff_gz_dab", "DAB", lambda p: [50, 0, 0, 1 / np.sqrt(16 * np.pi * 50**4)]),
                          ("ff_gz_generalized_dab", "generalised DAB, H = 0.6", lambda p: [50, 0.6, 0, _gdab_eta()]),
                          ("ff_gz_ggc", "gGC, ν = 0.4", lambda p: [50, 0.4, 0, _ggc_b2()])],
                         np.linspace(0.0, 250.0, 400), r"$z$ [nm]", r"$G(z)/G(0) - 1$", scale="lin"), (5.2, 3.2))],
    see=["ff_msas_spheres", "ff_g_dab", "ff_generalized_gaussian_coil"]))


def _gdab_eta():
    from scipy import special

    V = (2 * 50.0) ** 3 * np.pi**1.5 * special.poch(0.6, 1.5)
    return 1.0 / np.sqrt(V * V / (2 * np.pi * 50.0**2 * 2.2))


def _ggc_b2():
    nu = 0.4
    return (2 * np.pi) ** 2 * (1 - 5 * nu**2 + 4 * nu**4) * 50.0**2 / (3 * np.pi)


# =========================================================================================== MSANS
SHEETS.append(mk(
    "ff_msas_spheres", "Multiple small-angle scattering (MSANS)",
    "Small-angle scattering including multiple scattering, for samples with a large scattering probability "
    "(e.g. large particles in very small-angle or USANS experiments): the measured distribution is the Hankel "
    "transform of the exponentiated projected correlation function. Models: monodisperse spheres (ff_msas_spheres), "
    "log-normally distributed spheres, the generalised DAB model and the generalised Gaussian coil.",
    {0: ("R (μ for the log-normal, ξ for gDAB, R_g for gGC): size parameter", "nm", "(0, ∞)"),
     1: ("σ (log-normal width), H (gDAB) or ν (gGC); unused for monodisperse spheres", "–", "(0, ∞)"),
     2: ("unused", "–", ""),
     3: ("Σ_t: total scattering cross section per volume", "1/length", "[0, ∞)"),
     4: ("t: sample thickness", "length", "(0, ∞)"),
     5: ("λ: neutron wavelength", "nm", "(0, ∞)")},
    r"""
With the normalised projected correlation function $g(z) = [G(z) - G(0)]/G(0)$ of the SESANS functions
({ref}`ff_gz_sphere`), $\tau = \Sigma_t t$ and $k_0 = 2\pi/\lambda$, the C code computes

$$
I(q) = \frac{1}{2\pi t}\int_0^{z_{\max}} k_0^2\Big[\exp\Big(\frac{\tau\,g(z)}{k_0^2}\Big) - \exp\Big(-\frac{\tau}{k_0^2}\Big)\Big]
J_0(qz)\,z\,\mathrm dz,
$$

the multiple-scattering distribution of Schelten & Schmatz minus the unscattered beam. $z_{\max} = 2R$ for spheres
(2 × the upper radius of the log-normal range for polydisperse spheres); for gDAB and gGC the integral runs until
$|g(z) + 1| < 10^{-17}$. For a small exponent the result is proportional to single scattering; with increasing τ
the distribution broadens and its shape changes.

| function | g(z) from |
|---|---|
| `ff_msas_spheres` | `ff_gz_sphere` |
| `ff_msas_polydisp_spheres` | number-weighted log-normal average of the sphere G(z) (range as find_LogNorm_int_range(4, μ, σ)) |
| `ff_msas_gdab` | `ff_gz_generalized_dab` |
| `ff_msas_ggc` | `ff_gz_ggc` |
""",
    Plot(kind="ff", q=(1e-4, 0.1), vary=(3, [300.0, 3000.0])),
    variants={"ff_msas_polydisp_spheres": "MSANS of log-normally distributed spheres",
              "ff_msas_gdab": "MSANS of the generalised DAB model",
              "ff_msas_ggc": "MSANS of the generalised Gaussian coil"},
    notes=["The exponent τ g(z)/k₀² of the C code is not dimensionless (k₀² has the unit length⁻²); the textbook "
           "form is exp(τ g(z)). Σ_t must therefore be read in the units the C code implies (see "
           "sasfit_bugs.md, open decisions).",
           "The integrals are done in the port with Gauss–Legendre panels no wider than a quarter period of J₀."],
    refs=[SCHELTEN80, ANDERSSON08], kw=["form factor", "multiple scattering", "MSANS", "USANS"],
    see=["ff_gz_sphere", "ff_sphere"]))
