"""Sheets of the remaining structure-factor plugins: sq_1d (1D paracrystal), two_dim_fluid (hard disks),
hard_spheres_1d (hard rods), thin_objects (P'(q) of thin objects and worms, PRISM, gGC), simple_clusters,
solid_angle, scaling and pra. Port: pysasfit.studio.ports.sqother."""

import math

import numpy as np

from ..model import P, Plot, Ref, Sheet
from .common import GUINIER_FOURNET, PEDERSEN, SASFIT

GUINIER63 = Ref("Guinier, A. (1963). X-Ray Diffraction in Crystals, Imperfect Crystals, and Amorphous Bodies. San "
                "Francisco: Freeman.")

HOSEMANN = Ref("Hosemann, R. & Bagchi, S. N. (1962). Direct Analysis of Diffraction by Matter. Amsterdam: "
               "North-Holland. (Paracrystal theory.)")
ROSENFELD90 = Ref("Rosenfeld, Y. (1990). Free-energy model for the inhomogeneous hard-sphere fluid in D dimensions: "
                  "structure factors for the hard-disk (D = 2) mixtures in simple explicit form. Phys. Rev. A 42, "
                  "5978–5989.", doi="10.1103/PhysRevA.42.5978")
GUO06 = Ref("Guo, X. & Riebel, U. (2006). Theoretical direct correlation function for two-dimensional fluids of "
            "monodisperse hard spheres. J. Chem. Phys. 125, 144504.")
PERCUS76 = Ref("Percus, J. K. (1976). Equilibrium state of a classical fluid of hard rods in an external field. "
               "J. Stat. Phys. 15, 505–511.", doi="10.1007/BF01020803")
PS96 = Ref("Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and "
           "without excluded volume effects. Macromolecules 29, 7602–7612.", doi="10.1021/ma9607630")
PS04 = Ref("Pedersen, J. S. & Schurtenberger, P. (2004). Scattering functions of semidilute solutions of polymers "
           "in a good solvent. J. Polym. Sci. B Polym. Phys. 42, 3081–3094.", doi="10.1002/polb.20173")
HAMMOUDA93 = Ref("Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. "
                 "106, 87–133.")
BRULET07 = Ref("Brûlet, A., Lairez, D., Lapp, A. & Cotton, J.-P. (2007). Improvement of data treatment in small-angle "
               "neutron scattering. J. Appl. Cryst. 40, 165–177.", doi="10.1107/S0021889806051442")

ORIENT_ROD = r"""
**Aligned version.** The aligned function has the extra parameters θ, φ (direction of the stacking axis, deg) and
ψ (direction of $\mathbf Q$ on the detector). Only the component of $\mathbf Q$ along the axis matters,
$t = q\cos\gamma$ with

$$
\cos\gamma = \cos\psi\cos\theta + \sin\psi\sin\theta\cos\varphi
$$

(θ = 0: axis along $x$, the direction ψ = 0 of the detector). The random version averages over the axis direction,
$S(q) = \int_0^1 S_{\rm aligned}(q x)\,\mathrm dx$.
"""

SQ_SLOT = r"""
**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.
"""


def _pp(d):
    return {i: (v if isinstance(v, P) else P(*v)) for i, v in d.items()}


def S(name, title, summary, params, math_, plot, variants=None, notes=(), refs=(), history=(), kw=(), see=(),
      extra_plots=()):
    return Sheet(name=name, title=title, summary=summary, params=_pp(params), math=math_, plot=plot,
                 variants=variants or {}, references=[*refs, SASFIT], notes=list(notes), history=list(history),
                 see_also=list(see), keywords=["structure factor", *kw], extra_plots=list(extra_plots))


SHEETS = []

# --------------------------------------------------------------------------------------------- 1D paracrystal
SHEETS.append(S(
    "sq_paracrystal_1d_random", "1D paracrystal",
    "Structure factor of a finite one-dimensional stack of N particles with Gaussian distributed nearest-neighbour "
    "distances (paracrystal of the first kind), averaged over the stack orientation; the aligned version keeps the "
    "stack direction fixed.",
    {0: ("D: mean centre-to-centre distance", "nm", "[0, ∞)"),
     1: ("σ: standard deviation of the distance", "nm", "(0, ∞)"),
     2: ("N: number of particles in the stack (non-integer: interpolation)", "–", "[1, ∞)")},
    r"""
For $N$ particles on a line whose neighbour distances are independent Gaussians (mean $D$, width $\sigma$), the
distance between particles $k$ apart is Gaussian with mean $kD$ and variance $k\sigma^2$, so

$$
S_N(t) = 1 + \frac{2}{N}\sum_{k=1}^{N-1} (N-k)\,\cos(kDt)\,e^{-k t^2\sigma^2/2}.
$$

A non-integer $N$ is handled by linear interpolation between $\lfloor N\rfloor$ and $\lfloor N\rfloor + 1$.
The random orientation average has the closed form

$$
\int_0^1 \cos(a x)\,e^{-b x^2}\,\mathrm dx = \frac{\sqrt\pi}{2\sqrt b}\,\mathrm{Re}\Big[e^{-a^2/4b}
- e^{ia - b}\,w\Big(\frac{a}{2\sqrt b} + i\sqrt b\Big)\Big]
$$

($w$ the Faddeeva function), with $a = kDq$, $b = kq^2\sigma^2/2$. The Bragg-like peaks at $q \approx 2\pi m/D$
broaden with $m$ (loss of long-range order), as for a liquid-like stack.
""" + ORIENT_ROD + r"""
**Orig versions.** `sq_paracrystal_orig_1d_random` and `sq_paracrystal_orig_1d_aligned` compute the same function
(the C code sums the series directly); the only difference is that the *orig* random version accepts σ = 0.
""",
    Plot(kind="sq", q=(0.0, 0.5), vary=(1, [2.0, 5.0, 10.0])),
    variants={"sq_paracrystal_1d_aligned": "1D paracrystal, aligned stack",
              "sq_paracrystal_orig_1d_random": "1D paracrystal (orig), random orientation",
              "sq_paracrystal_orig_1d_aligned": "1D paracrystal (orig), aligned stack"},
    notes=["σ = 0 is refused by sq_paracrystal_1d_random (\"sigma != 0 required\"), allowed by the orig version."],
    refs=[HOSEMANN, GUINIER63],
    kw=["paracrystal", "stack", "1D"], see=["sq_clusteryukawa", "sq_cluster__linear_chain_"]))

# --------------------------------------------------------------------------------------------- 1D hard rods
SHEETS.append(S(
    "sq_one_d_hard_spheres_random_orient", "1D hard spheres (hard rods)",
    "Exact structure factor of a one-dimensional fluid of hard rods (hard spheres on a line, Percus), averaged over the "
    "orientation of the line; the aligned version keeps the line fixed.",
    {0: ("R: radius of the particles (rod length 2R)", "nm", "[0, ∞)"),
     1: ("η: packing fraction η = 2Rn along the line (n: number per length)", "–", "[0, 1)")},
    r"""
For hard rods of length $D = 2R$ at line density $n = \eta/D$ the direct correlation function is known exactly
(Percus); its Fourier transform is

$$
c(q) = -2\Big[\frac{D}{1-\eta}\,\frac{\sin qD}{qD} + \frac{n}{q^2(1-\eta)^2}\,(1-\cos qD)\Big],\qquad
S(q) = \frac{1}{1 - n\,c(q)},
$$

with $S(0) = (1-\eta)^2$ (1D compressibility). $R = 0$ or $\eta = 0$ give $S = 1$.
""" + ORIENT_ROD,
    Plot(kind="sq", q=(0.0, 1.5), vary=(1, [0.1, 0.3, 0.6])),
    variants={"sq_one_d_hard_spheres_aligned": "1D hard spheres, aligned line"},
    refs=[PERCUS76], kw=["hard rods", "1D", "Percus"], see=["sq_paracrystal_1d_random"]))

# --------------------------------------------------------------------------------------------- 2D hard disks
DISK_ORIENT = r"""
**Aligned and random versions.** The disks lie in a plane with normal $\hat{\mathbf n}(\theta, \varphi)$; only the
in-plane component $q\sin\gamma$ of $\mathbf Q$ enters, with
$\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\sin\theta\sin\varphi$ (ψ: direction of $\mathbf Q$ on the
detector). The random version averages over the plane orientation,
$S(q) = \int_0^1 S_{2D}\big(q\sqrt{1-x^2}\big)\,\mathrm dx$ ($x$ the cosine of the angle between $\mathbf Q$ and
the plane normal).
"""
SHEETS.append(S(
    "sq__d_hard_disks__rosenfeld_random", "2D hard disks (Rosenfeld)",
    "Structure factor of a two-dimensional fluid of hard disks from Rosenfeld's fundamental-measure theory, for disks "
    "in a plane of random orientation (e.g. particles adsorbed at interfaces); the aligned version fixes the plane.",
    {0: ("R: radius of the disks", "nm", "[0, ∞)"), 1: ("η: surface coverage (area fraction)", "–", "(0, 1)")},
    r"""
$$
S_{2D}(q) = \Big[1 + 4\eta\Big(A\,j^2 + B\,J_0(qR)\,j + 2G\,\frac{J_1(2qR)}{2qR}\Big)\Big]^{-1},\qquad j = \frac{J_1(qR)}{qR},
$$

$$
G = \frac{1}{1-\eta},\quad \chi = \frac{1+\eta}{(1-\eta)^3},\quad
A = \frac{1 + (2\eta-1)\chi + 2\eta G}{\eta},\quad B = \frac{(1-\eta)\chi - 1 - 3\eta G}{\eta}.
$$
""" + DISK_ORIENT,
    Plot(kind="sq", q=(0.0, 1.0), vary=(1, [0.1, 0.3, 0.5])),
    variants={"sq__d_hard_disks__rosenfeld_aligned": "2D hard disks (Rosenfeld), aligned plane"},
    refs=[ROSENFELD90], kw=["hard disks", "2D", "Rosenfeld"], see=["sq__d_hard_disks__guo_random"]))
SHEETS.append(S(
    "sq__d_hard_disks__guo_random", "2D hard disks (Guo)",
    "Structure factor of a two-dimensional hard-disk fluid from the analytical direct correlation function of Guo and "
    "Riebel, for a plane of random orientation; the aligned version fixes the plane.",
    {0: ("R: radius of the disks", "nm", "[0, ∞)"), 1: ("η: surface coverage (area fraction)", "–", "[0, 1)")},
    r"""
With $\sigma = 2R$, $\rho = \eta/(\pi R^2)$ and the direct correlation function ($r$ in units of $\sigma$, $r < 1$)

$$
c(r) = -\frac{1 - p\eta^2}{(1 - 2\eta + p\eta^2)^2}\Big[1 - a^2\eta + \frac{2a^2\eta}{\pi}\Big(\arccos\frac ra
- \frac ra\sqrt{1 - \frac{r^2}{a^2}}\Big)\Big],
$$

$p = (4\sqrt3\pi - 12)/\pi^2$, $a(\eta) = 0.3699\eta^4 - 1.2511\eta^3 + 2.0199\eta^2 - 2.2373\eta + 2.1$,

$$
C(Q) = \int_0^1 2\pi\sigma^2\,c(r)\,J_0(Q\sigma r)\,r\,\mathrm dr,\qquad S_{2D}(Q) = \frac{1}{1 - \rho\,C(Q)}.
$$
""" + DISK_ORIENT,
    Plot(kind="sq", q=(0.0, 1.0), vary=(1, [0.1, 0.3, 0.5])),
    variants={"sq__d_hard_disks__guo_aligned": "2D hard disks (Guo), aligned plane"},
    history=["2026-11-27: the random version used the in-plane component q x instead of q √(1 − x²)."],
    refs=[GUO06], kw=["hard disks", "2D", "Guo"], see=["sq__d_hard_disks__rosenfeld_random"]))

# --------------------------------------------------------------------------------------------- thin objects P'(q)
SHEETS.append(S(
    "sq_p__q___rod", "P'(q) of a thin rod",
    "Form factor factor P'(q) of an infinitely thin rod of length L (log-normal distribution of L), for the "
    "decoupling P'(q) P_cs(q) of long cylinders.",
    {0: ("L: rod length (median of the log-normal)", "nm", "[0, ∞)"), 1: ("not used", "–"),
     2: ("σ: width of the log-normal distribution of L", "–", "[0, ∞)")},
    r"""
$$
P'(q) = \Big\langle L^2\Big[\frac{2\,\mathrm{Si}(qL)}{qL} - \Big(\frac{\sin(qL/2)}{qL/2}\Big)^2\Big]\Big\rangle_L,
$$

$\mathrm{Si}$ the sine integral; $P'(0) = \langle L^2\rangle$, $P' \to \pi L/q$ for $qL \gg 1$.
""" + SQ_SLOT, Plot(kind="ff", q=(1e-3, 2.0), vary=(2, [0.0, 0.3, 0.6])), refs=[PEDERSEN], kw=["rod", "thin"]))
SHEETS.append(S(
    "sq_p__q___thin_disc", "P'(q) of a thin disc",
    "Form factor factor P'(q) of an infinitely thin disc of radius R (log-normal R), for the decoupling with the "
    "cross-section of a plate.",
    {0: ("R: disc radius (median)", "nm", "[0, ∞)"), 1: ("not used", "–"), 2: ("σ: width of the log-normal of R", "–", "[0, ∞)")},
    r"""
$$
P'(q) = \Big\langle (\pi R^2)^2\,\frac{2}{(qR)^2}\Big(1 - \frac{J_1(2qR)}{qR}\Big)\Big\rangle_R,
$$

$P'(0) = \langle(\pi R^2)^2\rangle$, $P' \propto q^{-2}$ for $qR \gg 1$.
""" + SQ_SLOT, Plot(kind="ff", q=(1e-3, 2.0), vary=(2, [0.0, 0.3, 0.6])), refs=[PEDERSEN], kw=["disc", "thin"]))
SHEETS.append(S(
    "sq_p__q___thin_spherical_shell", "P'(q) of a thin spherical shell",
    "Form factor factor P'(q) of an infinitely thin spherical shell (vesicle) of radius R with log-normal R.",
    {0: ("R: shell radius (median)", "nm", "[0, ∞)"), 1: ("not used", "–"), 2: ("σ: width of the log-normal of R", "–", "[0, ∞)")},
    r"""
$$
P'(q) = \Big\langle \big(4\pi R^2\,j_0(qR)\big)^2 \Big\rangle_R,\qquad j_0(x) = \frac{\sin x}{x},
$$

monodisperse for $\sigma \le 10^{-6}$; $P'(0) = \langle (4\pi R^2)^2\rangle$, $P' \propto q^{-2}$ at large $q$.
""" + SQ_SLOT, Plot(kind="ff", q=(1e-3, 1.0), vary=(2, [0.0, 0.1, 0.3])), refs=[PEDERSEN], kw=["vesicle", "shell", "thin"]))
SHEETS.append(S(
    "sq_p__q___thin_ellipsoidal_shell", "P'(q) of a thin spheroidal shell",
    "Form factor factor P'(q) of an infinitely thin spheroidal shell (semi-axes R, R, εR) with log-normal R.",
    {0: ("R: equatorial semi-axis (median)", "nm", "[0, ∞)"), 1: ("ε: axial ratio (polar/equatorial)", "–", "(0, ∞)"),
     2: ("σ_R: width of the log-normal of R", "–", "[0, ∞)")},
    r"""
$$
P'(q) = \Big\langle \int_0^{\pi/2} F(q,\alpha)^2\,\sin\alpha\,\mathrm d\alpha \Big\rangle_R,
$$

with the amplitude per thickness of the thin shell, the limit $t \to 0$ of the shell between the spheroids
$(R, R, \varepsilon R)$ and $(R+t, R+t, \varepsilon R+t)$ of {ref}`ff_ellipsoidal_shell_0`:

$$
F(q,\alpha) = \frac{\mathrm d}{\mathrm dt}\big[V(t)\,\Phi(q\,r(t))\big]
= V'\,\Phi(x) + 3V\,\frac{r'}{r}\Big(\frac{\sin x}{x} - \Phi(x)\Big),\qquad x = qR\sqrt{\sin^2\alpha + \varepsilon^2\cos^2\alpha},
$$

$V = \frac{4\pi}{3}\varepsilon R^3$, $V' = \frac{4\pi}{3}R^2(1 + 2\varepsilon)$, $r r' = R^2(\varepsilon\cos^2\alpha + \sin^2\alpha)$,
$\Phi(x) = 3(\sin x - x\cos x)/x^3$. For $\varepsilon = 1$, $F = 4\pi R^2\sin(qR)/(qR)$. $F(0) = V'$ is the volume per
thickness of that shell; it is 2.5–3.5 % smaller than the surface area of the spheroid for $\varepsilon$ = 0.5–2
(the normal thickness of the $(R+t, \varepsilon R+t)$ shell is slightly below $t$ between pole and equator). $P'(0) = \langle V'^2\rangle$.
""" + SQ_SLOT, Plot(kind="ff", q=(1e-3, 1.0), vary=(1, [0.5, 1.0, 2.0])), refs=[PEDERSEN],
    notes=[("Until 2026-12-23 the amplitude was S j0(q r(α)) (the thin limit of a scaled shell) with a wrong surface S; "
            "it now is the thin limit of ff_ellipsoidal_shell_0 (C and port).")],
    kw=["spheroid", "shell", "thin"]))
SHEETS.append(S(
    "sq_p__q___thin_hollow_cylinder", "P'(q) of a thin closed cylindrical shell",
    "Form factor factor P'(q) of an infinitely thin closed cylindrical shell (mantle plus two end discs), log-normal "
    "radius and height.",
    {0: ("R: radius (median)", "nm", "[0, ∞)"), 1: ("H: height (median)", "nm", "[0, ∞)"),
     2: ("σ_R: width of the log-normal of R", "–", "[0, ∞)"), 3: ("σ_H: width of the log-normal of H", "–", "[0, ∞)")},
    r"""
$$
P'(q) = \Big\langle \int_0^{\pi/2} \Big(2\pi R^2\,\Lambda(qR\sin\alpha)\cos\frac{qH\cos\alpha}{2}
+ 2\pi R H\,J_0(qR\sin\alpha)\,j_0\frac{qH\cos\alpha}{2}\Big)^2 \sin\alpha\,\mathrm d\alpha\Big\rangle_{R,H},
$$

$\Lambda(x) = 2J_1(x)/x$: the two end discs at $\pm H/2$ and the mantle. $P'(0) = \langle(2\pi R^2 + 2\pi RH)^2\rangle$
(the total surface squared).
""" + SQ_SLOT, Plot(kind="ff", q=(1e-3, 1.0), vary=(1, [20.0, 100.0, 300.0])), refs=[PEDERSEN],
    kw=["cylinder", "shell", "thin"]))

# --------------------------------------------------------------------------------------------- worms L² S(q)
_WP = {0: ("l_b: Kuhn length", "nm", "(0, ∞)"), 1: ("L: contour length", "nm", "(0, ∞)"),
       2: ("exvol: excluded volume switch (< 1 without, ≥ 1 with)", "–")}


def _worm_compare(fig, spec, p):
    from pysasfit.studio import ports

    from .. import figures

    q = np.logspace(-3, 0.3, 200)
    ax = fig.add_subplot(111)
    for k, (n, lab) in enumerate((("sq_p__q___worm_ps3_", "PS method 3"), ("sq_p__q___worm_ps1_", "PS method 1"),
                                  ("sq_p__q___worm_ps2_", "PS method 2"), ("sq_p__q___kholodenko_worm", "Kholodenko"),
                                  ("sq_koyama_worms", "Koyama"), ("sq_freely_joined_chain_of_rods", "freely jointed rods"))):
        s = ports.get(n)
        pr = np.array(s.defaults(), float)
        col = figures.INK if k == 0 else figures.SERIES[(k - 1) % len(figures.SERIES)]
        ax.loglog(q, s.intensity(q, pr), color=col, lw=1.5 if k == 0 else 1.0, ls="-" if k < 4 else "--", label=lab)
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$L^2 S(q)$")
    ax.legend(fontsize=7.5)


SHEETS.append(S(
    "sq_p__q___worm_ps3_", "P'(q) of a worm-like chain (L² S(q))",
    "L² S(q) of a semiflexible (worm-like) chain, for the decoupling P'(q) P_cs(q) of worm-like micelles; method 3 of "
    "Pedersen and Schurtenberger, with variants for methods 1 and 2 and the Kholodenko, Koyama and freely-jointed-rod "
    "chain models.",
    _WP,
    r"""
$$
P'(q) = L^2\,S(q),\qquad S(0) = 1,
$$

where $S(q)$ is the normalised single-chain scattering function of the chain model:

| function | $S(q)$ | parameters |
|---|---|---|
| `sq_p__q___worm_ps3_` | Pedersen–Schurtenberger method 3 (parametrised Monte-Carlo fit, Daniels/Debye at low $q$, rod-like tail) | l_b, L, exvol |
| `sq_p__q___worm_ps1_` | method 1 | l_b, L, exvol |
| `sq_p__q___worm_ps2_` | method 2 (no excluded volume) | l_b, L |
| `sq_p__q___kholodenko_worm` | Kholodenko's worm | l_b, L |
| `sq_koyama_worms` | Koyama's stiff chain | l_b, L |
| `sq_freely_joined_chain_of_rods` | $N = L/l_b$ rods of length $l_b$, freely jointed | l_b, L |

The chain functions are the same as in the form factors `ff_worms_ps3_`, `ff_worms_ps1_`, `ff_worms_ps2_`,
`ff_kholodenko_worm`, `ff_koyama_worm` and `ff_freely_joined_chain_of_rods`, whose sheets give the formulas; here they
are multiplied by $L^2$ instead of the scattering contrast and volume.
""" + SQ_SLOT,
    Plot(kind="ff", q=(1e-3, 2.0), vary=(0, [5.0, 20.0, 100.0])),
    variants={"sq_p__q___worm_ps1_": "P'(q) of a worm-like chain, Pedersen–Schurtenberger method 1",
              "sq_p__q___worm_ps2_": "P'(q) of a worm-like chain, Pedersen–Schurtenberger method 2",
              "sq_p__q___kholodenko_worm": "P'(q) of the Kholodenko worm",
              "sq_koyama_worms": "P'(q) of the Koyama worm",
              "sq_freely_joined_chain_of_rods": "P'(q) of a freely jointed chain of rods"},
    extra_plots=[("compare", "The six chain models for l_b = 20 nm, L = 1000 nm (exvol = 1 where it applies).",
                  _worm_compare, (5.6, 3.8))],
    refs=[PS96, PEDERSEN], kw=["worm", "semiflexible", "micelle"],
    see=["ff_worms_ps3_", "ff_kholodenko_worm", "ff_koyama_worm", "ff_freely_joined_chain_of_rods"]))


def _prism_compare(fig, spec, p):
    from pysasfit.studio import ports

    from .. import figures

    q = np.logspace(-3, 0.3, 120)
    ax = fig.add_subplot(111)
    base = ports.get("sq_p__q___worm_ps3_")
    ax.loglog(q, base.intensity(q, [20.0, 1000.0, 1.0]), color=figures.MUTED, lw=1.0, ls="--", label="no interaction")
    for k, n in enumerate(("sq_p__q___worm_ps3_RPA", "sq_p__q___worm_ps3_PRISM1", "sq_p__q___worm_ps3_PRISM2",
                           "sq_p__q___worm_ps3_PRISM3")):
        s = ports.get(n)
        pr = np.array(s.defaults(), float)
        pr[3] = 5.0
        ax.loglog(q, s.intensity(q, pr), color=figures.INK if k == 0 else figures.SERIES[(k - 1) % len(figures.SERIES)],
                  lw=1.3, label=n.split("_")[-1] + ", β = 5")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$ [nm$^2$]")
    ax.legend(fontsize=7.5)


SHEETS.append(S(
    "sq_p__q___worm_ps3_PRISM1", "Worm-like chains with PRISM / RPA interactions",
    "L² S(q) of worm-like chains (Pedersen–Schurtenberger method 3) with intermolecular interactions in the RPA or "
    "PRISM form, optionally averaged over an exponential length distribution.",
    {0: ("l_b: Kuhn length", "nm", "(0, ∞)"), 1: ("L: contour length (mean for CLD > 0)", "nm", "(0, ∞)"),
     2: ("exvol: excluded volume switch (< 1 without, ≥ 1 with)", "–"),
     3: ("β: interaction strength (proportional to the concentration)", "–"),
     4: ("R_c (PRISM1, PRISM3) / L_c (PRISM2): size in the direct correlation function", "nm", "[0, ∞)"),
     5: ("CLD: > 0: exponential contour length distribution with mean L; 0: monodisperse", "–")},
    r"""
$$
I(q) = \frac{S_{wc}(q)}{1 + \beta\,c(q)\,S_{wc}(q)/S_0},\qquad S_0 = 2L^2,
$$

with $S_{wc} = L^2 S_{ps3}(q)$ of the single chain (`sq_p__q___worm_ps3_`) or, for CLD > 0, its average over the
exponential distribution $e^{-x/L}/L$ of contour lengths $x$ (rod scattering for $x < l_b/3$). The functions differ in
the normalised direct correlation function $c(q)$, $c(0) = 1$:

| function | $c(q)$ |
|---|---|
| `sq_p__q___worm_ps3_RPA` | 1 (random phase approximation) |
| `sq_p__q___worm_ps3_PRISM1` | $\dfrac{\sin qR_c}{qR_c}\,e^{-q^2\sigma^2}$, $\sigma = e^{R_c/2 - 2}$ |
| `sq_p__q___worm_ps3_PRISM2` | rod of length $L_c$: $\dfrac{2\,\mathrm{Si}(qL_c)}{qL_c} - \Big(\dfrac{\sin(qL_c/2)}{qL_c/2}\Big)^2$ |
| `sq_p__q___worm_ps3_PRISM3` | sphere of radius $R_c$: $3\,j_1(2qR_c)/(2qR_c)$ |

Positive $\beta$ (repulsion) lowers the low-$q$ intensity and produces the correlation peak of semidilute worm-like
micelles; $\beta = 0$ is the single chain.
""" + SQ_SLOT,
    Plot(kind="ff", q=(1e-3, 2.0), vary=(3, [0.0, 2.0, 10.0])),
    variants={"sq_p__q___worm_ps3_RPA": "Worm-like chains, RPA interaction",
              "sq_p__q___worm_ps3_PRISM2": "Worm-like chains, PRISM with rod-like c(q)",
              "sq_p__q___worm_ps3_PRISM3": "Worm-like chains, PRISM with sphere-like c(q)"},
    extra_plots=[("compare", "The four interaction forms for β = 5 (defaults otherwise; R_c = L_c = 50 nm).",
                  _prism_compare, (5.6, 3.8))],
    notes=["PRISM1: the width σ = exp(R_c/2 − 2) is taken from the C code. It grows exponentially with R_c (σ ≈ 10¹⁰ "
           "nm for the default R_c = 50 nm), so that c(q) ≈ 0 for all q > 0 and the interaction has no visible effect "
           "(the β curves of the plot coincide). This form is not in Pedersen & Schurtenberger (2004), which uses a "
           "rod-like c(q) with a parametrised R_g and a hard-sphere c(q); listed as an open question.",
           "RPA, PRISM2 and PRISM3 behave as expected (see the comparison plot)."],
    refs=[PS04, PS96], kw=["worm", "PRISM", "RPA", "micelle"], see=["sq_p__q___worm_ps3_"]))
SHEETS.append(S(
    "sq_gGC", "Generalized Gaussian coil (as structure factor)",
    "Normalised form factor P(q) of the generalized Gaussian coil (Flory exponent ν) with P(0) = 1, for the "
    "structure-factor slot.",
    {0: ("R_g: radius of gyration", "nm", "(0, ∞)"), 1: ("ν: Flory exponent (1/3 collapsed, 1/2 θ, 3/5 good solvent)", "–", "(0, ∞)")},
    r"""
$$
P(q) = \frac1\nu\Big[U^{-1/(2\nu)}\gamma\Big(\frac{1}{2\nu}, U\Big) - U^{-1/\nu}\gamma\Big(\frac1\nu, U\Big)\Big],
\qquad U = \frac{(2\nu+1)(2\nu+2)}{6}\,q^2R_g^2,
$$

$\gamma$ the lower incomplete gamma function. $\nu = 1/2$ is the Debye function; at large $q$,
$P \propto (qR_g)^{-1/\nu}$. Same function as `ff_generalized_gaussian_coil` with $I_0 = 1$.
""",
    Plot(kind="ff", q=(1e-3, 2.0), vary=(1, [1 / 3, 0.5, 0.6])),
    refs=[HAMMOUDA93], kw=["polymer", "Gaussian coil"], see=["ff_generalized_gaussian_coil"]))

# --------------------------------------------------------------------------------------------- simple clusters
SHEETS.append(S(
    "sq_cluster__linear_chain_", "Cluster structure factors (linear chain, tetrahedron)",
    "Structure factor of a small rigid cluster of n identical particles: equidistant linear chain, or tetrahedral "
    "arrangement (up to 5 particles), averaged over orientation.",
    {0: ("L/2: half of the nearest-neighbour distance", "nm", "[0, ∞)"),
     1: ("n: number of particles (integer part)", "–", "[1, ∞) (chain), [1, 5] (tetrahedron)")},
    r"""
For $n$ particles at the distances $r_{ij}$ the orientation-averaged (Debye) structure factor is

$$
S(q) = \frac1n\sum_{i,j=1}^{n} \frac{\sin(q r_{ij})}{q r_{ij}},\qquad S(0) = n.
$$

**Linear chain** (`sq_cluster__linear_chain_`): $r_{ij} = 2(L/2)\,|i - j|$.

**Tetrahedron** (`sq_cluster__tetrahedron_`): the first $n$ of five particles; all pairs at $2(L/2)$ except
$r_{45} = \sqrt{2}\cdot 2(L/2)$ (as in the C code), i.e. 1–4 particles form a regular tetrahedron (or a part of it)
and the fifth particle is attached to a face.
""",
    Plot(kind="sq", q=(0.0, 0.6), vary=(1, [2.0, 3.0, 5.0])),
    variants={"sq_cluster__tetrahedron_": "Cluster structure factor, tetrahedral arrangement"},
    notes=["S(0) = n (not 1): the function multiplies the form factor of one particle by the cluster factor."],
    refs=[GUINIER_FOURNET], kw=["cluster", "Debye"], see=["sq_paracrystal_1d_random"]))

# --------------------------------------------------------------------------------------------- corrections
SHEETS.append(S(
    "sq_solid_angle_correction", "Solid angle and transmission correction",
    "Angle-dependent correction factor for flat 2D detectors and sample self-absorption, used as a multiplicative "
    "'structure factor' to correct data or models.",
    {0: ("λ: wavelength", "nm", "[0, ∞)"), 1: ("T₀: transmission of the sample at 2θ = 0", "–", "(0, 1]")},
    r"""
With the scattering angle $2\theta = 2\arcsin(q\lambda/4\pi)$ and $u = 1/\cos 2\theta - 1$,

$$
S(q) = \cos^3 2\theta \;\cdot\; \frac{T_0\,\ln T_0\;u}{T_0^{1+u} - T_0},
$$

the solid angle of a pixel of a flat detector ($\cos^3 2\theta$) times the self-absorption correction of a flat
sample perpendicular to the beam (longer path $d/\cos 2\theta$ of the scattered beam), normalised to 1 at
$2\theta = 0$.
""",
    Plot(kind="sq", q=(0.0, 15.0), vary=(1, [0.3, 0.6, 0.9])),
    variants={"sq_flat_panel_correction": "Flat-panel correction (ratio of sample and flat-field scatterer)"},
    extra_plots=[],
    notes=["sq_flat_panel_correction (parameters λ, T0sample, T0flat, D_sample, D_flat) is the ratio of the "
           "angle-dependent transmission factors of the sample and of a flat-field (calibration) scatterer, including "
           "a multiple-incoherent-scattering term; its C code is a Mathematica expression with exponential integrals "
           "and is ported literally."],
    refs=[BRULET07], kw=["correction", "solid angle", "transmission"]))
SHEETS.append(S(
    "sq_scaling", "Scaling factor l^(−α)",
    "Constant factor l^(−α), independent of q; combined with a size distribution over l it converts number, volume or "
    "intensity weighted distributions.",
    {0: ("l: length", "nm", "[0, ∞)"), 1: ("α: exponent (e.g. 3 or 6 to change the weighting)", "–", "[0, ∞)")},
    r"""
$$
S(q) = l^{-\alpha}\qquad (0 \text{ for } l = 0,\ \alpha > 0).
$$

Used together with a size distribution over the parameter $l$: multiplying by $l^{-3}$ or $l^{-6}$ turns a volume
or intensity weighted distribution into a number distribution (and vice versa with a negative effective
exponent of the distribution).
""",
    Plot(kind="sq", q=(0.0, 1.0), vary=(0, [0.5, 1.0, 2.0]), params={1: 1.0}), kw=["scaling", "weighting"]))
SHEETS.append(S(
    "sq_p_ra", "P-RA: randomly branched polycondensate",
    "Structure factor of randomly branched clusters (polycondensates) of f-functional units with bond length b and a "
    "weight-average of n_w units, e.g. polyelectrolyte complexes.",
    {0: ("b: bond length of the polycondensate", "nm", "[0, ∞)"), 1: ("f: functionality of the units", "–", "[0, ∞)"),
     2: ("n_w: weight-average number of units per complex", "–", "[0, ∞)")},
    r"""
With $x = 1 - \dfrac{\sin qb}{qb}$,

$$
S(q) = \frac{f n_w - (n_w - 1)\,x}{f n_w + (f-1)\,n_w(n_w - 1)\,x},
$$

$S(0) = 1$; for $qb \gg 1$ ($x \to 1$) the curve levels off at
$(f n_w - n_w + 1)/(f n_w + (f-1)n_w(n_w-1))$, roughly $1/((f-1)n_w)$ for large $n_w$. The form follows from the
Debye sum over a tree of f-functional units with random bond directions (the $q$ dependence enters only through
the bond factor $\sin(qb)/qb$).
""",
    Plot(kind="sq", q=(0.0, 1.0), vary=(1, [2.0, 3.0, 4.0])),
    notes=["The C header gives no reference for this function."], kw=["branched", "polycondensate", "polyelectrolyte"]))
