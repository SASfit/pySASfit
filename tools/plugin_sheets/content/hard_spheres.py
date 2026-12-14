"""Sheets of the plugin hard_spheres (Percus-Yevick, rational-function approximation, Verlet-Weis/Henderson-Grundke,
hard shell)."""

import math

import numpy as np

from functools import partial

from .. import sketches
from ..model import P, Pair, Plot, Ref, Sheet
from pysasfit.studio.ports import sqliquid as _L

from .common import PEDERSEN, SASFIT

PY = Ref("Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective "
         "coordinates. Phys. Rev. 110, 1–13.", doi="10.1103/PhysRev.110.1")
WERTHEIM = Ref("Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. "
               "Phys. Rev. Lett. 10, 321–323.", doi="10.1103/PhysRevLett.10.321")
THIELE = Ref("Thiele, E. (1963). Equation of state for hard spheres. J. Chem. Phys. 39, 474–479.",
             doi="10.1063/1.1734272")
KINNING = Ref("Kinning, D. J. & Thomas, E. L. (1984). Hard-sphere interactions between spherical domains in diblock "
              "copolymers. Macromolecules 17, 1712–1718.", doi="10.1021/ma00139a013")
YS91 = Ref("Yuste, S. B. & Santos, A. (1991). Radial distribution function for hard spheres. Phys. Rev. A 43, "
           "5418–5423.", doi="10.1103/PhysRevA.43.5418")
YLS96 = Ref("Yuste, S. B., López de Haro, M. & Santos, A. (1996). Structure of hard-sphere metastable fluids. Phys. "
            "Rev. E 53, 4820–4826.", doi="10.1103/PhysRevE.53.4820")
CS69 = Ref("Carnahan, N. F. & Starling, K. E. (1969). Equation of state for nonattracting rigid spheres. J. Chem. "
           "Phys. 51, 635–636.", doi="10.1063/1.1672048")
MV99 = Ref("Malijevský, A. & Veverka, J. (1999). New equations of state for pure and binary hard-sphere fluids. "
           "Phys. Chem. Chem. Phys. 1, 4267–4270.", doi="10.1039/A902831E")
SANCHEZ94 = Ref("Sanchez, I. C. (1994). Virial coefficients and close-packing of hard spheres and disks. J. Chem. "
                "Phys. 101, 7003–7006.", doi="10.1063/1.468456")
RENSBURG93 = Ref("Janse van Rensburg, E. J. (1993). Virial coefficients for hard discs and hard spheres. J. Phys. A: "
                 "Math. Gen. 26, 4805–4818.", doi="10.1088/0305-4470/26/19/014")
HR04 = Ref("López de Haro, M. & Robles, M. (2004). The structure factor and equation of state of hard-sphere fluids. "
           "J. Phys.: Condens. Matter 16, S2089–S2096.", doi="10.1088/0953-8984/16/22/007")
RH03 = Ref("Robles, M. & López de Haro, M. (2003). On the liquid-glass transition line in monatomic Lennard-Jones "
           "fluids. Europhys. Lett. 62, 56–62.", doi="10.1209/epl/i2003-00362-7")
VW72 = Ref("Verlet, L. & Weis, J.-J. (1972). Equilibrium theory of simple liquids. Phys. Rev. A 5, 939–952.",
           doi="10.1103/PhysRevA.5.939")
HG75 = Ref("Henderson, D. & Grundke, E. W. (1975). Direct correlation function: hard sphere fluid. J. Chem. Phys. "
           "63, 601–607.", doi="10.1063/1.431378")



def _hs_potential(r, p):
    return np.where(np.asarray(r) < 2.0 * p[0], np.inf, 0.0)


HS_PAIR = Pair(
    potential=_hs_potential,
    rmax=lambda p: 4.0 * 2.0 * p[0],
    density=lambda p: p[1] / (4.0 / 3.0 * math.pi * p[0] ** 3),
    contact=lambda p: (2.0 * p[0], (1.0 + p[1] / 2.0) / (1.0 - p[1]) ** 2),
    core=lambda p: 2.0 * p[0],
    contact_label="PY contact value",
)

SHEETS = [
    Sheet(
        name="sq_hard_sphere__py_",
        title="Hard spheres, Percus–Yevick",
        summary="""
Structure factor of a fluid of hard spheres of radius $R$ at volume fraction $\\eta$, from the analytic solution of
the Ornstein–Zernike equation with the Percus–Yevick closure. It is the standard model for excluded-volume
interactions of compact particles and the reference for the other hard-sphere approximations of the plugin.
Note that here $\\eta$ is a volume fraction, not a scattering length density.
""",
        params={0: P("hard-sphere (interaction) radius; contact distance 2R", "nm"),
                1: P("volume fraction of the hard spheres", "–", "[0, 1)")},
        math=r"""
With $A = 2qR$ and the volume fraction $\eta$,

$$
S(q) = \frac{1}{1 + 24\,\eta\, G(A)/A},
$$

$$
\begin{aligned}
G(A) ={}& \alpha\,\frac{\sin A - A\cos A}{A^2} + \beta\,\frac{2A\sin A + (2-A^2)\cos A - 2}{A^3} \\
&+ \gamma\,\frac{-A^4\cos A + 4\left[(3A^2-6)\cos A + (A^3-6A)\sin A + 6\right]}{A^5},
\end{aligned}
$$

$$
\alpha = \frac{(1+2\eta)^2}{(1-\eta)^4}, \qquad
\beta = -\frac{6\eta\,(1+\eta/2)^2}{(1-\eta)^4}, \qquad
\gamma = \frac{\eta\,\alpha}{2}.
$$

The forward value is the reduced isothermal compressibility of the PY fluid,

$$
S(0) = \frac{(1-\eta)^4}{(1+2\eta)^2},
$$

and the main peak lies near $q^* \approx 2\pi/(2R)$, moving to larger $q$ and growing with $\eta$.

**Interaction.** The pair potential and its Mayer function are, with the contact distance $\sigma = 2R$,

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ 0, & r \ge \sigma \end{cases}, \qquad
f(r) = e^{-U(r)/k_BT} - 1 = \begin{cases} -1, & r < \sigma \\ 0, & r \ge \sigma \end{cases},
$$

so the second virial coefficient is $B_2 = -2\pi\int_0^\infty f(r)\,r^2\,\mathrm dr = \tfrac{2\pi}{3}\sigma^3 = 4V_{\mathrm{HS}}$.
The pair distribution function $g(r)$ is 0 inside the core and jumps at contact to the PY value

$$
g(\sigma^+) = \frac{1 + \eta/2}{(1-\eta)^2}
$$

(the virial route gives the PY pressure $\beta P/n = 1 + 4\eta\, g(\sigma^+)$).
""",
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(1, [0.1, 0.4]), logy=False),
        sketch=sketches.hs_liquid,
        pair=HS_PAIR,
        references=[PY, WERTHEIM, THIELE, KINNING, PEDERSEN, SASFIT],
        notes=[
            ("Use the interaction radius, which may be larger than the particle radius of the form factor "
            "(stabiliser layer, electrostatic double layer). For polydisperse or anisotropic particles use the "
            "decoupling or local monodisperse approximation in SASfit."),
            ("The PY solution is accurate up to η ≈ 0.4; close to freezing (η ≈ 0.49) it underestimates the "
            "peak height. Compare with the Carnahan–Starling-based variants of the plugin."),
            "G(A)/A is evaluated with the kernels (sin A − A cos A)/A³ etc., which use their Taylor series for A < 1 "
            "(C and port).",
        ],
        history=[
            "2026-12-12 (C and port): the closed form cancels as 1/A⁵ and was used down to A = 2qR = 10⁻⁶ (below, a "
            "Taylor series): S(q) was wrong for 10⁻⁶ < A ≲ 0.05, e.g. 0.67 instead of 0.209 at A = 3·10⁻³, η = 0.2. "
            "Now kernels with Taylor series for A < 1; this also repairs the hard-shell and Verlet–Weis variants, "
            "which call the PY function.",
        ],
        see_also=["sq_hard_sphere__cs_", "sq_hard_sphere__mv_", "sq_hard_sphere__gh_", "sq_sticky_hard_sphere",
                  "ff_sphere"],
        keywords=["hard spheres", "Percus-Yevick", "structure factor"],
    ),
]


def _rfa_pair(Z, label):
    return Pair(potential=_hs_potential, rmax=lambda p: 8.0 * p[0], density=lambda p: p[1] / (4.0 / 3.0 * math.pi * p[0] ** 3),
                contact=lambda p: (2.0 * p[0], (Z(p[1]) - 1.0) / (4.0 * p[1])), core=lambda p: 2.0 * p[0],
                contact_label=label)  # fmt: skip


_RFA_MATH = r"""
The rational-function approximation (RFA) of Yuste and Santos constructs $g(r)$ of the hard-sphere fluid from its
Laplace transform. With $\sigma = 2R$ and $t$ the Laplace variable in units of $1/\sigma$,

$$
G(t) = \frac{t}{12\eta}\,\frac{1}{1 - e^{t}\,\Phi(t)}, \qquad
\Phi(t) = \frac{1 + S_1 t + S_2 t^2 + S_3 t^3 + S_4 t^4}{1 + L_1 t + L_2 t^2},
$$

and the structure factor follows on the imaginary axis $t = \mathrm i\,q\sigma$:

$$
S(q) = 1 - 24\,\eta\;\mathrm{Re}\!\left[\frac{t^2 G(t) - 1}{t^3}\right]_{t = \mathrm i q\sigma}.
$$

The six coefficients are fixed by the exact low-$t$ behaviour of $G$ (four conditions) and by two thermodynamic
inputs: the compressibility factor $Z = \beta P/n$ of an equation of state (through the contact value
$g(\sigma^+) = (Z-1)/(4\eta)$) and the consistent isothermal compressibility

$$
\chi = S(0) = \left[\frac{\mathrm d(\eta Z)}{\mathrm d\eta}\right]^{-1}.
$$

This gives

$$
S_4 = \frac{1-\eta}{36\,\eta\,(Z - \tfrac13)}\left[1 - \sqrt{1 + \frac{Z - \tfrac13}{Z - Z_{\mathrm{PY}}}
\left(\frac{\chi}{\chi_{\mathrm{PY}}} - 1\right)}\,\right], \qquad L_2 = -3\,(Z-1)\,S_4,
$$

$$
\begin{aligned}
L_1 &= \frac{\eta + 12\eta L_2 + 2 - 24\eta S_4}{2(1+2\eta)}, &
S_1 &= \frac{3\eta\,(-1 + 4L_2 - 8S_4)}{2(1+2\eta)}, \\
S_2 &= -\frac{1 - \eta + 8\eta L_2 - 2L_2 - 24\eta S_4}{2(1+2\eta)}, &
S_3 &= \frac{2\eta - \eta^2 + 12\eta^2 L_2 - 12\eta L_2 - 1 - 72\eta^2 S_4}{12\,\eta\,(1+2\eta)},
\end{aligned}
$$

with the Percus–Yevick values $Z_{\mathrm{PY}} = (1+2\eta+3\eta^2)/(1-\eta)^2$ and
$\chi_{\mathrm{PY}} = (1-\eta)^4/(1+2\eta)^2$. For $S_4 = L_2 = 0$ the RFA reduces to the PY solution. The physical
root requires $\chi \ge \chi_{\mathrm{PY}}$, which holds for the usual equations of state up to beyond freezing.

**Equation of state of this variant.**
"""

_RFA_INTERACTION = r"""

**Interaction.** Hard spheres, $U(r) = \infty$ for $r < \sigma$ and 0 otherwise; $f(r) = -1$ inside the core,
$B_2 = 2\pi\sigma^3/3 = 4V_{\mathrm{HS}}$. The RFA reproduces the contact value of the chosen equation of state
exactly, $g(\sigma^+) = (Z-1)/(4\eta)$ (marked in the $g(r)$ panel).
"""


def _rfa_sheet(key, title, short, zmath, Z, refs, notes, see, history=()):
    return Sheet(
        name=f"sq_hard_sphere__{key}_",
        title=f"Hard spheres, rational-function approximation ({title})",
        summary=f"""
Structure factor of a fluid of hard spheres of radius $R$ at volume fraction $\\eta$ in the rational-function
approximation (RFA) of Yuste and Santos, made thermodynamically consistent with the {short} equation of state:
$S(0)$ and the contact value $g(2R^+)$ follow exactly from that equation of state. It improves on Percus–Yevick
at high volume fractions (peak height, phase of the oscillations) at the same cost.
""",
        params={0: P("hard-sphere (interaction) radius; contact distance 2R", "nm"),
                1: P("volume fraction of the hard spheres", "–", "[0, 1)")},
        math=_RFA_MATH + zmath + _RFA_INTERACTION,
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(1, [0.1, 0.4]), logy=False),
        sketch=sketches.hs_liquid,
        pair=_rfa_pair(Z, f"{short} contact value"),
        references=[YS91, YLS96, HR04, *refs, PY, PEDERSEN, SASFIT],
        notes=[
            "Same parameters as the PY structure factor; use the interaction radius (it may exceed the particle "
            "radius of the form factor).",
            "The C code differentiates Z(η) numerically (central difference, h = 10⁻⁸), the Python port with a complex "
            "step; they agree to about 10⁻⁷.",
            "Reentrant since 2026-12-13: the RFA coefficients are kept on the stack (before in the scratch slots "
            "param->p[MAXPAR−1…MAXPAR−10] of the caller's parameter set).",
            "For q·2R < 0.25 the cancelling expression (t²G − 1)/t³ is evaluated with Cauchy's integral formula on "
            "|t| = 0.5 (C: 64-point trapezoid rule; port: its Taylor series from the same samples).",
            *notes,
        ],
        history=[
            "2026-12-12 (C): small-q evaluation by Cauchy's integral formula. The closed form cancels as 1/t³ and was "
            "used down to q = 0: S(q) was wrong below q·2R ≈ 0.03 (2.6·10³ at q·2R = 10⁻³, −1.8·10¹⁶ at 10⁻⁶, "
            "η = 0.2) and undefined at q = 0. The port already used the series.",
            *history,
        ],
        see_also=see,
        keywords=["hard spheres", "rational function approximation", "equation of state", "structure factor"],
    )


_SEE_HS = ["sq_hard_sphere__py_", "sq_hard_sphere__cs_", "sq_hard_sphere__mv_", "sq_hard_sphere__4_3_",
           "sq_hard_sphere__lhr_", "sq_hard_sphere__gh_"]


def _see(own):
    return [n for n in _SEE_HS if n != own]


def _hs_shell_pair():
    return Pair(
        potential=lambda r, p: np.where(np.asarray(r) < 2.0 * (p[0] + p[2]), np.inf, 0.0),
        rmax=lambda p: 8.0 * (p[0] + p[2]),
        density=lambda p: p[1] / (4.0 / 3.0 * math.pi * p[0] ** 3),
        contact=lambda p: (2.0 * (p[0] + p[2]), (1.0 + _eta_eff(p) / 2.0) / (1.0 - _eta_eff(p)) ** 2),
        core=lambda p: 2.0 * (p[0] + p[2]),
        contact_label="PY contact value (η_eff)",
    )


def _eta_eff(p):
    return p[1] * (1.0 + p[2] / p[0]) ** 3


SHEETS += [
    _rfa_sheet("cs", "Carnahan–Starling", "Carnahan–Starling", r"""
Carnahan–Starling,

$$
Z_{\mathrm{CS}} = \frac{1 + \eta + \eta^2 - \eta^3}{(1-\eta)^3}, \qquad
\chi_{\mathrm{CS}} = \frac{(1-\eta)^4}{1 + 4\eta + 4\eta^2 - 4\eta^3 + \eta^4},
$$

the standard interpolation between the virial and compressibility routes of the PY theory, accurate to a few
per mille up to freezing ($\eta \approx 0.49$).
""", _L._z_cs, [CS69], [], _see("sq_hard_sphere__cs_")),
    _rfa_sheet("mv", "Malijevský–Veverka", "Malijevský–Veverka", r"""
Malijevský–Veverka, a Padé-type fit to the virial series and simulation data,

$$
Z_{\mathrm{MV}} = \frac{1 + 1.0560\,\eta + 1.6539\,\eta^2 + 0.3262\,\eta^3}
{(1-\eta)^3\,\left(1 + 0.0560\,\eta + 0.5979\,\eta^2 + 0.3076\,\eta^3\right)} .
$$

In the dense fluid it lies 0.1–0.35 % above Carnahan–Starling, closer to the simulation data.
""", _L._z_mv, [MV99], [], _see("sq_hard_sphere__mv_")),
    _rfa_sheet("4_3", "Padé (4,3)", "Padé (4,3)", r"""
the Padé (4,3) approximant of the virial series built from the first eight virial coefficients,

$$
Z_{(4,3)} = \frac{1 + 1.024385\,\eta + 1.104537\,\eta^2 - 0.4611472\,\eta^3 - 0.7430382\,\eta^4}
{1 - 2.975615\,\eta + 3.007000\,\eta^2 - 1.097758\,\eta^3},
$$

which diverges at $\eta_0 \approx 0.7395$, close to crystalline close packing $\pi\sqrt2/6 = 0.7405$.
With this equation of state the RFA has a physical solution only up to $\eta = 0.5604$, identified with a glass
transition of the hard-sphere fluid (López de Haro & Robles 2004).
""", _L._z_43, [RENSBURG93, SANCHEZ94], [
            "Yuste, López de Haro & Santos (1996) used this equation of state with the RFA to describe the metastable "
            "fluid beyond freezing."], _see("sq_hard_sphere__4_3_")),
    _rfa_sheet("lhr", "López de Haro–Robles", "López de Haro–Robles (LHR)", r"""
the equation of state of López de Haro and Robles (LHR),

$$
Z_{\mathrm{LHR}} = \frac{1 + 0.153555\,\eta - 0.428376\,\eta^2 - 2.7987\,\eta^3 - 0.317417\,\eta^4
- 0.105806\,\eta^5}{1 - 3.84644\,\eta + 4.9574\,\eta^2 - 2.16386\,\eta^3} .
$$

It was built to reproduce the first eight virial coefficients of the Carnahan–Starling equation of state
($1, 4, 10, 18, 28, 40, 54, 70$, up to the rounding of the printed coefficients) and to diverge at random
close packing (pole at $\eta_{\mathrm{rcp}} = 0.6504$). It agrees with
Carnahan–Starling to better than 0.05 % up to $\eta = 0.4$ and lies 0.4 % above it at freezing ($\eta = 0.49$).
With this equation of state the RFA has a physical solution only up to $\eta = 0.5684$, identified with a glass
transition (López de Haro & Robles 2004).
""", _L._z_lhr, [RH03], [
            "The coefficients are those of Eq. (15) of Robles & López de Haro (2003). López de Haro & Robles (2004) "
            "reprint them rounded to four digits, with the η³ coefficient as 2.7981 (a misprint: the 2003 paper "
            "has 2.7987, which is also the value implied by the denominator and the Carnahan–Starling virial "
            "coefficients)."],
        _see("sq_hard_sphere__lhr_"),
        history=[
            "2026-12-13 (C and port): η² coefficient of the numerator corrected to 0.428376 as printed in the 2003 "
            "paper (the code had 0.428476, a digit slip). With it the η² term of the series of Z is 10 − 2·10⁻⁵ "
            "(was 10 − 1.2·10⁻⁴, Carnahan–Starling: 10); S(q) changes by at most 1.4·10⁻⁴ (η = 0.55)."]),
    Sheet(
        name="sq_hard_sphere__gh_",
        title="Hard spheres, Verlet–Weis / Henderson–Grundke",
        summary="""
Structure factor of a hard-sphere fluid from the semi-empirical $g(r)$ of Verlet and Weis with the
Henderson–Grundke Fourier transform: a Percus–Yevick $g(r)$ at a slightly reduced density and diameter, corrected by
a damped oscillating tail so that the Carnahan–Starling contact value and compressibility are reproduced. It is close
to simulation data up to freezing.
""",
        params={0: P("hard-sphere (interaction) radius; contact distance σ = 2R", "nm"),
                1: P("volume fraction of the hard spheres", "–", "[0, 1)")},
        math=r"""
With $\sigma = 2R$, Verlet and Weis write

$$
g(r) = \begin{cases} 0, & r < \sigma \\[2pt]
g_{\mathrm{PY}}(r;\,\sigma_0,\eta_0) + \dfrac{C}{r}\,e^{-m(r-\sigma)}\cos\!\big(m(r-\sigma)\big), & r > \sigma
\end{cases}
\qquad
\eta_0 = \eta\Big(1 - \frac{\eta}{16}\Big), \quad \sigma_0 = \sigma\Big(\frac{\eta_0}{\eta}\Big)^{1/3},
$$

so that the number density $n = 6\eta/(\pi\sigma^3) = 6\eta_0/(\pi\sigma_0^3)$ is unchanged. The amplitude $C$ makes
the contact value equal to the Carnahan–Starling one,

$$
C = \sigma\left[\frac{1 - \eta/2}{(1-\eta)^3} - g_0\!\Big(\frac{\sigma}{\sigma_0}\Big)\right], \qquad
g_0(s) = \frac{1 + \eta_0/2}{(1-\eta_0)^2} - \frac{9\eta_0(1+\eta_0)}{2(1-\eta_0)^3}\,(s - 1),
$$

where $g_0$ is the linear expansion of the PY $g(r)$ at contact (used in the thin shell $\sigma_0 < r < \sigma$). The
structure factor is

$$
S(q) = S_{\mathrm{PY}}(q;\,\sigma_0,\eta_0) + n\left[\hat\delta(q)
- \int_{\sigma_0}^{\sigma} 4\pi r^2\, g_0\!\Big(\frac{r}{\sigma_0}\Big)\, \frac{\sin qr}{qr}\,\mathrm dr\right],
$$

$$
\hat\delta(q) = \frac{2\pi C}{q}\left\{\cos(q\sigma)\left[\frac{q+m}{m^2+(q+m)^2} + \frac{q-m}{m^2+(q-m)^2}\right]
+ \sin(q\sigma)\left[\frac{m}{m^2+(q+m)^2} + \frac{m}{m^2+(q-m)^2}\right]\right\},
$$

($\hat\delta(0) = 2\pi C\sigma/m$). The decay constant $m$ makes $S(0)$ equal to the Carnahan–Starling
compressibility:

$$
m = \frac{12\,\eta\,C/\sigma^2}{\chi_{\mathrm{CS}} - \chi_{\mathrm{PY}}(\eta_0)
+ n\int_{\sigma_0}^{\sigma} 4\pi r^2 g_0(r/\sigma_0)\,\mathrm dr},
\qquad \chi_{\mathrm{CS}} = \frac{(1-\eta)^4}{1+4\eta+4\eta^2-4\eta^3+\eta^4}.
$$

**Interaction.** Hard spheres ($B_2 = 2\pi\sigma^3/3$); the contact value is the Carnahan–Starling one,
$g(\sigma^+) = (1-\eta/2)/(1-\eta)^3$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(1, [0.1, 0.4]), logy=False),
        sketch=sketches.hs_liquid,
        pair=Pair(potential=_hs_potential, rmax=lambda p: 8.0 * p[0],
                  density=lambda p: p[1] / (4.0 / 3.0 * math.pi * p[0] ** 3),
                  contact=lambda p: (2.0 * p[0], (1.0 - p[1] / 2.0) / (1.0 - p[1]) ** 3), core=lambda p: 2.0 * p[0],
                  contact_label="Carnahan–Starling contact value"),  # fmt: skip
        references=[VW72, HG75, CS69, PY, PEDERSEN, SASFIT],
        notes=[
            "The shell integral over σ₀ < r < σ is evaluated by 10-point Gauss–Legendre quadrature (exact to machine "
            "precision for the thin shell, stable at q → 0).",
            "Close to the RFA with the Carnahan–Starling equation of state (deviations below about 0.05 in S(q) up "
            "to η = 0.4), which shares S(0) and the contact value.",
            "Sources of the construction: Verlet & Weis (1972) Eqs. (2.5)–(2.17): η_w = η − η²/16 with η_w/d_w³ = "
            "η/d³, the tail (A/r) e^{−μ(r−d)} cos μ(r−d), A from the Carnahan–Starling contact value (2.10), and μ "
            "from the k → 0 limit (2.15′) of the transform, in which the shell term δh̃₂(0) = −4π∫_{d_w}^{d} g_W r² dr "
            "enters with a minus sign, so that the tail has to supply χ_CS − χ_PY + n·shell. Verlet & Weis neglect "
            "χ_CS − χ_PY (Eq. 2.16, about 1/200 at freezing); Henderson & Grundke (1975) keep it, Eqs. (17)–(18), "
            "as done here.",
            "Henderson & Grundke's Eq. (18) is printed as 12ηC/(mσ₀²) = χ_CS − χ_PY(η₀) − 24η₀∫₁^{σ/σ₀} g₀(s) s² ds. "
            "The minus sign of the integral contradicts their own Eq. (25) at k → 0 and Verlet & Weis Eq. (2.15′); "
            "with it S(0) is not χ_CS (0.146 instead of 0.212 at η = 0.2). The SASfit C code had taken this form "
            "literally (see history). The code now uses +24η₀∫… and the prefactor 12ηC/(mσ²) that follows from "
            "n = 6η/(πσ³).",
        ],
        history=[
            "2026-12-12 (C and port): the shell term in the compressibility condition for m had the wrong sign, so m "
            "was negative and the 'damped' tail grew: S(0) was 0.146 instead of χ_CS = 0.212 at η = 0.2, and S(q) "
            "was negative at small q for η = 0.4. Also m = 12ηC/σ² (was σ₀²), prefactor n with η (was η₀), and the "
            "shell integral by quadrature (the closed form cancelled as 1/(qσ₀)³ at small q). S(0) now equals "
            "χ_CS to machine precision.",
            "2026-12-13 (C): reentrant. The PY term is evaluated with a local parameter set; before, R and η of the "
            "caller's parameters were overwritten during the call, so parallel calls sharing one parameter set "
            "could change them permanently (seen in a threaded test: R = 50 → 47.7, η = 0.4 → 0.35).",
        ],
        see_also=_see("sq_hard_sphere__gh_"),
        keywords=["hard spheres", "Verlet-Weis", "Henderson-Grundke", "Carnahan-Starling", "structure factor"],
    ),
    Sheet(
        name="sq_hard_sphere_hard_shell_py",
        title="Hard spheres with a hard shell, Percus–Yevick",
        summary="""
Percus–Yevick structure factor for particles of radius $R$ at volume fraction $\\eta$ that interact as hard spheres
of the larger radius $R + \\Delta R$ (e.g. a stabilising polymer layer that is invisible in the form factor). The
interaction volume fraction is $\\eta\\,(1 + \\Delta R/R)^3$.
""",
        params={0: P("particle (core) radius", "nm"),
                1: P("volume fraction of the cores", "–", "[0, 1), with η(1+ΔR/R)³ < 1"),
                2: P("thickness of the hard shell; interaction radius R + ΔR", "nm", "[0, ∞)")},
        math=r"""
$$
S(q) = S_{\mathrm{PY}}\big(q;\; R_{\mathrm{HS}} = R + \Delta R,\; \eta_{\mathrm{HS}} = \eta\,(1 + \Delta R/R)^3\big),
$$

with the Percus–Yevick structure factor of [hard spheres](sq_hard_sphere__py_.md):

$$
S_{\mathrm{PY}}(q) = \frac{1}{1 + 24\,\eta_{\mathrm{HS}}\, G(A)/A}, \qquad A = 2qR_{\mathrm{HS}} .
$$

The number density is that of the cores, $n = \eta/(\tfrac43\pi R^3) = \eta_{\mathrm{HS}}/(\tfrac43\pi R_{\mathrm{HS}}^3)$.

**Interaction.** $U(r) = \infty$ for $r < 2(R + \Delta R)$; $B_2 = \tfrac{2\pi}{3}\,8(R+\Delta R)^3$; the PY contact
value $g(2R_{\mathrm{HS}}^+) = (1 + \eta_{\mathrm{HS}}/2)/(1 - \eta_{\mathrm{HS}})^2$.
""",
        plot=Plot(kind="sq", q=(0.0, 0.3), vary=(2, [0.0, 10.0]), logy=False),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: _eta_eff(p),
                       halos=lambda p: [(p[0] + p[2], "hard")],
                       labels=lambda p: [(p[0], "R"), (p[0] + p[2], "R+ΔR")],
                       note="orange: hard shell; interaction volume fraction η(1+ΔR/R)³"),  # fmt: skip
        pair=_hs_shell_pair(),
        references=[PY, WERTHEIM, KINNING, PEDERSEN, SASFIT],
        notes=[
            "ΔR = 0 is the plain PY structure factor. The C function refuses η(1+ΔR/R)³ ≥ 1 (returns 0 with an "
            "error); the port raises an error.",
            "Useful together with a core–shell form factor whose shell is not contrast-matched only in the interaction "
            "(e.g. sterically stabilised colloids in a good solvent).",
        ],
        see_also=["sq_hard_sphere__py_", "sq_sticky_hard_sphere_2", "ff_sphere"],
        keywords=["hard spheres", "hard shell", "Percus-Yevick", "structure factor"],
    ),
]
