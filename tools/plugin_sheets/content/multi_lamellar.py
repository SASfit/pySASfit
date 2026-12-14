"""Sheets of the structure factors in the menu group "multi-lamellar" (plugin multi_lamellar): finite stacks of
parallel layers without disorder, with thermal (first-kind) disorder, paracrystalline (second-kind) disorder and
bending fluctuations (modified Caillé theory), each for one stack size N and for a Gaussian distribution of N
(sum over integer N, or integral over a continuous N)."""

from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import GUINIER_FOURNET, SASFIT

FRUEHWIRTH04 = Ref("Frühwirth, T., Fritz, G., Freiberger, N. & Glatter, O. (2004). Structure and order in lamellar "
                   "phases determined by small-angle scattering. J. Appl. Cryst. 37, 703–710.",
                   doi="10.1107/S0021889804012956")
ZHANG94 = Ref("Zhang, R., Suter, R. M. & Nagle, J. F. (1994). Theory of the structure factor of lipid bilayers. "
              "Phys. Rev. E 50, 5047–5060.", doi="10.1103/PhysRevE.50.5047")
PABST00 = Ref("Pabst, G., Rappolt, M., Amenitsch, H. & Laggner, P. (2000). Structural information from multilamellar "
              "liposomes at full hydration: full q-range fitting with high quality x-ray data. Phys. Rev. E 62, "
              "4000–4009.", doi="10.1103/PhysRevE.62.4000")
CAILLE72 = Ref("Caillé, A. (1972). Remarques sur la diffusion des rayons X dans les smectiques A. C. R. Acad. Sci. "
               "Paris, Sér. B 274, 891–893.")
HOSEMANN62 = Ref("Hosemann, R. & Bagchi, S. N. (1962). Direct Analysis of Diffraction by Matter. Amsterdam: "
                 "North-Holland.")

MODELS = {
    "perfect_ordered": dict(
        key="perfect", title="Perfect finite stack", kind="perfect", third=None,
        summary="""
Structure factor of a finite stack of $N$ parallel, equidistant layers (repeat distance $d$) without any disorder.
The Bragg peaks at $q = 2\\pi n/d$ all have the height $N^2$ and the width $\\approx 2\\pi/(Nd)$, with $N - 2$
subsidiary maxima between them. The reference case of the other lamellar structure factors.
""",
        ck=r"c_k(q) = \cos(kqd)",
        extra=r"""
The sum is the Fejér kernel,

$$
S_N(q) = \frac{\sin^2(Nqd/2)}{\sin^2(qd/2)} ,
$$

which the C code evaluates for $N < 0$ (the direct sum for $N > 0$; both give the same values).
""",
        vary=(0, [5.0, 20.0]), refs=[GUINIER_FOURNET],
        p3=P("not used (dummy)", "–", "[0, ∞)"),
        notes=["The third parameter is not used."],
    ),
    "thermaldisorder": dict(
        key="thermal", title="Finite stack with thermal disorder", kind="thermal", third="Delta",
        summary="""
Structure factor of a finite stack of $N$ layers that fluctuate independently about the sites of a perfect
one-dimensional lattice (disorder of the first kind). The Bragg peaks stay sharp but are damped by a Debye–Waller
factor, and the lost intensity reappears as a diffuse background $N(1 - e^{-q^2\\Delta^2/2})$.
""",
        ck=r"c_k(q) = \cos(kqd)\,e^{-q^2\Delta^2/2}",
        extra=r"""
so that

$$
S_N(q) = N\big(1 - e^{-q^2\Delta^2/2}\big) + e^{-q^2\Delta^2/2}\,\frac{\sin^2(Nqd/2)}{\sin^2(qd/2)} .
$$

For layer displacements $u_j$ with $\langle u_j^2\rangle = \sigma_u^2$,
$\langle e^{iq(u_j - u_l)}\rangle = e^{-q^2\sigma_u^2}$: $\Delta^2 = 2\sigma_u^2$ is the mean square displacement of
one layer relative to another, independent of their distance.
""",
        vary=(2, [1.0, 5.0]), refs=[FRUEHWIRTH04, GUINIER_FOURNET],
        p3=P("rms relative displacement Δ of two layers", "nm", "[0, ∞)"),
        notes=[],
    ),
    "paracrystalline": dict(
        key="para", title="Paracrystalline finite stack", kind="para", third="Delta",
        summary="""
Structure factor of a finite stack of $N$ layers whose neighbour distances fluctuate independently about $d$ with the
rms deviation $\\Delta$ (Hosemann paracrystal, disorder of the second kind). The positional correlation is lost with
distance: the Bragg peaks broaden with their order $n$ and vanish beyond $q \\approx \\sqrt{2}/\\Delta$.
""",
        ck=r"c_k(q) = \cos(kqd)\,e^{-k q^2\Delta^2/2}",
        extra=r"""
The distance between layers $j$ and $j + k$ is a sum of $k$ independent Gaussian neighbour distances with variance
$k\Delta^2$, hence the factor $e^{-kq^2\Delta^2/2}$. The C code uses the direct sum for both signs of $N$ (the closed
form of the geometric series loses precision through cancellation and overflow).
""",
        vary=(2, [1.0, 5.0]), refs=[HOSEMANN62, FRUEHWIRTH04],
        p3=P("rms fluctuation Δ of the neighbour distance", "nm", "any (Δ² is used)"),
        notes=["The sign of Δ is irrelevant; the C function does not check it."],
    ),
    "modifiedcaille": dict(
        key="caille", title="Finite stack with bending fluctuations (modified Caillé theory)", kind="caille",
        third="eta",
        summary="""
Structure factor of a finite smectic stack of $N$ flexible membranes, e.g. multilamellar lipid vesicles, in the
modified Caillé theory (Zhang, Suter & Nagle 1994). Thermal undulations make the positional correlations decay
logarithmically, so that the Bragg peaks acquire power-law tails whose strength is set by the Caillé parameter
$\\eta$.
""",
        ck=r"c_k(q) = \cos(kqd)\,\exp\!\Big[-\Big(\frac{qd}{2\pi}\Big)^{2}\eta\,\big(\gamma_E + \ln \pi k\big)\Big]",
        extra=r"""
where $\gamma_E = 0.5772$ is Euler's constant, i.e. $c_k = \cos(kqd)\,e^{-(qd/2\pi)^2\eta\gamma_E}\,(\pi k)^{-(qd/2\pi)^2\eta}$
(Pabst et al. 2000, Eq. 10). The Caillé parameter

$$
\eta = \frac{\pi k_B T}{2 d^2 \sqrt{B K}}
$$

contains the bulk compression modulus $B$ and the bending modulus $K = \kappa/d$ of the stack. Large $\eta$ (soft
stacks) suppress the higher orders: at the $n$-th Bragg peak the correlations decay like $(\pi k)^{-n^2\eta}$
with the distance $k$ in the stack.
""",
        vary=(2, [0.05, 0.3]), refs=[ZHANG94, PABST00, CAILLE72],
        p3=P("Caillé parameter η", "–", "[0, ∞)"),
        notes=["Typical values for fluid lipid bilayers are η ≈ 0.05–0.15."],
    ),
}

STACK = r"""
**Finite stack.** For $N$ layers at the positions $z_j$, $S_N(q) = \big\langle\big|\sum_j e^{iqz_j}\big|^2\big\rangle$.
With a disorder that depends only on the distance $k = |j - l|$ of two layers in the stack,

$$
S(q) = \nu + S_N(q), \qquad S_N(q) = N + 2\sum_{k=1}^{N-1}(N-k)\,c_k(q),
$$

with
"""

STACK_END = r"""
$S_N(0) = N^2$, and between the Bragg peaks $S_N$ tends to $N$. The structure factor is not normalised by $N$: the
intensity of randomly oriented stacks of layers with the (orientation-averaged) layer form factor
$P_\mathrm{layer}(q)$ is approximately $I(q) \propto P_\mathrm{layer}(q)\,S(q)/N$ per layer. $\nu$ adds a constant
for diffuse scattering.

**Non-integer N.** $|N|$ is interpolated linearly between the integer stack sizes:
$S_N = (1 - w)\,S_{\lfloor |N|\rfloor} + w\,S_{\lfloor |N|\rfloor + 1}$ with $w = |N| - \lfloor |N|\rfloor$. The
sign of $N$ does not change the result.
"""

SUM = r"""
**Distribution of N (sum).** Stacks of different sizes scatter incoherently:

$$
S(q) = \nu + \frac{\sum_n g_n\,\big[(1-w)\,S_n(q) + w\,S_{n+1}(q)\big]}{\sum_n g_n}, \qquad
g_n = \exp\!\Big[-\frac{(n - \lfloor |N|\rfloor)^2}{2\sigma^2}\Big],
$$

summed over the integers $n$ from $\mathrm{round}(\lfloor |N|\rfloor - 2\sigma)$ to
$\mathrm{round}(\lfloor |N|\rfloor + 2\sigma)$, with the width

$$
\sigma = \sqrt{|N|} \;\; (|N| \ge 5), \qquad \sigma = \tfrac12(|N| - 1) \;\; (1 < |N| < 5).
$$
"""

SD = r"""
**Distribution of N (integral).** $S_x$ is continued linearly between the integers (as for non-integer $N$) and
averaged over a Gaussian $G(x)$ of mean $|N|$ and width $\sigma$:

$$
S(q) = \nu + \frac{\int_a^b G(x)\,S_x(q)\,dx}{\int_a^b G(x)\,dx}, \qquad a = |N| - 2\sigma, \quad b = |N| + 12\sigma,
$$

with $\sigma = \sqrt{|N|}$ for $|N| \ge 5$ and $\sigma = \frac12(|N| - 1)$ below. The lower limit keeps the stack
size above $\approx 1$; the integral is evaluated exactly on each interval $[m, m+1]$ with the error function.
"""

_HIST = ["2026-11-27 (C): fractional part of |N| (abs() of an int gave w = 0), k = N term only for N ≥ 1, closed "
         "forms of the N < 0 branches (cancellation, uninitialised series variables)."]
_HIST_SUM = ["2026-11-27 (C): n = 0 term (S₁ = 1) and fractional |N| of the sum.",
             "2026-12-13 (C): the weights are normalised; the continuous normalisation 1/(σ√(2π)) gave a total weight "
             "of 0.96 for |N| ≥ 5 and up to 8 for |N| → 1, where only n = 1 is summed. σ is a local variable (was "
             "written into p[MAXPAR−2] of the caller)."]
_HIST_SD = ["2026-11-27 (C): sasfit_intdeo (a rule for Fourier integrals) replaced by the exact integral per interval "
            "(errors up to 70 % at large q); ν added once.",
            "2026-12-13 (C): divided by the weight 0.977 of the truncated Gaussian; S_x is evaluated with a local copy "
            "of the parameters (N and p[MAXPAR−4…MAXPAR−1] of the caller were modified, a race when threads share "
            "them); errors of S_x are passed on."]


def _compare_models(fig, spec, p):
    """The four single-stack structure factors for the default N and d."""
    from pysasfit.studio.ports import get

    ax = fig.add_subplot(111)
    q = np.linspace(1e-3, 0.6, 1500) * 50.0 / p[1]
    for nm, x, c in (("perfect_ordered", 0.0, "#191919"), ("thermaldisorder", 3.0, "#1f77d0"),
                     ("paracrystalline", 3.0, "#e8743b"), ("modifiedcaille", 0.1, "#2b8a3e")):  # fmt: skip
        y = get("sq_" + nm).intensity(q, np.array([p[0], p[1], x, 0.0]))
        lab = {"perfect_ordered": "perfect", "thermaldisorder": "thermal, Δ = 3",
               "paracrystalline": "paracrystal, Δ = 3", "modifiedcaille": "Caillé, η = 0.1"}[nm]
        ax.semilogy(q, y, color=c, lw=1.2, label=lab)
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$S(q)$")
    ax.set_ylim(0.3, 1.5 * p[0] ** 2)
    ax.legend(fontsize=8, loc="upper right")


def _compare_distributions(name):
    def draw(fig, spec, p):
        from pysasfit.studio.ports import get

        ax = fig.add_subplot(111)
        q = np.linspace(1e-3, 0.45, 1200) * 50.0 / p[1]
        for sfx, c, lab in (("", "#191919", "single N"), ("_sum", "#1f77d0", "sum over n"),
                            ("_sd", "#e8743b", "integral over x")):  # fmt: skip
            ax.semilogy(q, get("sq_" + name + sfx).intensity(q, np.array(p[:4], float)), color=c, lw=1.2,
                        label=lab)  # fmt: skip
        ax.set_xlabel(r"$q$ [nm$^{-1}$]")
        ax.set_ylabel(r"$S(q)$")
        ax.legend(fontsize=8, loc="upper right")

    return draw


def _sheet(name, sfx):
    m = MODELS[name]
    full = "sq_" + name + sfx
    third = m["p3"]
    if sfx:
        nparam = P("mean number N of layers (|N| is used)", "–", "|N| > 1")
    else:
        nparam = P("number N of layers in the stack (|N| is used)", "–", "any; |N| ≥ 1 physical")
    suffix = {"": "", "_sum": " — Gaussian distribution of N (sum)", "_sd": " — Gaussian distribution of N (integral)"}
    summary = m["summary"]
    if sfx == "_sum":
        summary += "\nHere the stack sizes follow a Gaussian distribution, summed over the integer sizes around $|N|$.\n"
    elif sfx == "_sd":
        summary += ("\nHere the stack size is a continuous Gaussian variable of mean $|N|$ (the structure factor is "
                    "continued linearly between the integers).\n")
    math_text = STACK + "\n$$\n" + m["ck"] + "\n$$\n" + m["extra"] + STACK_END + (SUM if sfx == "_sum" else "") + (
        SD if sfx == "_sd" else "")
    vary = m["vary"] if not sfx or m["vary"][0] != 0 else (0, [3.0, 20.0])
    extra = ([("models", "The four single-stack structure factors for the same N and d (perfect, thermal disorder Δ = 3, "
               "paracrystal Δ = 3, modified Caillé η = 0.1).", _compare_models, (5.2, 2.9))] if not sfx else
             [("distribution", "Single stack size N compared with the Gaussian distributions of N (sum and integral) "
               "for the default parameters.", _compare_distributions(name), (5.2, 2.9))])
    notes = list(m["notes"])
    if sfx:
        notes += ["|N| ≤ 1 is refused (σ = (|N| − 1)/2 must be positive).",
                  "The width rule jumps at |N| = 5 (σ = 2 below, √5 = 2.24 above)."]
    notes.append("The _f and _v functions of the plugin return 0 (no closed form / no volume).")
    hist = _HIST + (_HIST_SUM if sfx == "_sum" else _HIST_SD if sfx == "_sd" else [])
    if name == "modifiedcaille":
        hist = hist + ["2026-12-13 (C): N < 0 is accepted as in the other lamellar models (|N| is used)."]
    others = [f"sq_{name}{s}" for s in ("", "_sum", "_sd") if s != sfx]
    others += [f"sq_{n}{sfx}" for n in MODELS if n != name]
    return Sheet(
        name=full, title=m["title"] + suffix[sfx], summary=summary,
        params={0: nparam, 1: P("stacking (repeat) distance d", "nm", "[0, ∞)"), 2: third,
                3: P("additive constant ν (diffuse scattering)", "–", "[0, ∞)")},
        math=math_text,
        plot=Plot(kind="sq", q=(1e-3, 0.6), vary=vary, semilogy=True),
        sketch=partial(sketches.lamellar_stack, kind=m["kind"], distributed=bool(sfx)),
        extra_plots=extra,
        references=m["refs"] + ([FRUEHWIRTH04] if FRUEHWIRTH04 not in m["refs"] else []) + [SASFIT],
        notes=notes, history=hist, see_also=others,
        keywords=["lamellar", "multilamellar", "stack", "Bragg peak", "structure factor",
                  *({"thermal": ["Debye–Waller", "first-kind disorder"], "para": ["paracrystal", "Hosemann",
                     "second-kind disorder"], "caille": ["Caillé", "smectic", "lipid bilayer", "vesicle"],
                     "perfect": ["Fejér kernel"]}[m["key"]]),
                  *(["polydispersity"] if sfx else [])],
    )  # fmt: skip


SHEETS = [_sheet(n, s) for n in MODELS for s in ("", "_sum", "_sd")]
