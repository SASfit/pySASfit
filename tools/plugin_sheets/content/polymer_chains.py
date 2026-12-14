"""Sheets of the form factors in the menu group "polymer chains" (plugin polymer_chains): the Gaussian coil (Debye
function) with three ways of giving the forward scattering, the polydisperse (Schulz-Zimm) Gaussian coil, and the
generalized Gaussian coil with excluded volume (Flory exponent ν), again in three forms."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT

DEBYE47 = Ref("Debye, P. (1947). Molecular-weight determination by light scattering. J. Phys. Colloid Chem. 51, "
              "18–32.", doi="10.1021/j150451a002")
ZIMM48 = Ref("Zimm, B. H. (1948). Apparatus and methods for measurement and interpretation of the angular variation "
             "of light scattering; preliminary results on polystyrene solutions. J. Chem. Phys. 16, 1099–1116.",
             doi="10.1063/1.1746740")
HAMMOUDA93 = Ref("Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. "
                 "106, 87–133.", doi="10.1007/BFb0025862")
KIRKWOOD48 = Ref("Kirkwood, J. G. & Riseman, J. (1948). The intrinsic viscosities and diffusion constants of flexible "
                 "macromolecules in solution. J. Chem. Phys. 16, 565–573.")

# Example for the absolute-scale variants: deuterated polystyrene (C8D8, 112.2 g/mol, b = 1.0654e-11 cm per
# monomer, 1.12 g/cm³), M_w = 1e5 g/mol, in toluene (h: 0.94e10 cm⁻², d8: 5.66e10 cm⁻²).
_DPS_B = 9.5e-9  # cm, 891 monomers
_DPS_V = 1e5 / 1.12 / 6.0221415e23  # cm³
_ETA_TOL = [0.0, 0.94e10, 5.66e10]
_ETA_NOTE = ("Example (plot): one deuterated polystyrene chain, M_w = 10⁵ g/mol (b_p = 9.5·10⁻⁹ cm, ρ_p = 1.12 g/cm³, "
             "V = 1.48·10⁻¹⁹ cm³), in vacuum (η_s = 0), in toluene-h₈ (0.94·10¹⁰ cm⁻²) and in toluene-d₈ "
             "(5.66·10¹⁰ cm⁻²): the contrast, not the shape, changes.")


def _kratky(index, values, fmt):
    """Kratky plot q²I(q) for several values of parameter ``index``."""

    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        q = np.logspace(-3, 1, 600)
        for v, col in zip(values, (figures.INK, *figures.SERIES)):
            pv = np.array(p, float).copy()
            pv[index] = v
            y = figures.evaluate(spec, q, pv)
            ax.plot(q, q**2 * y / y[0], color=col, lw=1.4, label=fmt(v))
        ax.set_xscale("log")
        ax.set_xlabel(r"$q$ [nm$^{-1}$]")
        ax.set_ylabel(r"$q^2 I(q)/I(0)$ [nm$^{-2}$]")
        ax.set_xlim(q[0], q[-1])
        ax.legend(fontsize=8)

    return draw


def _chain(note, swollen=False, lengths=None):
    return lambda fig, p: sketches.polymer_coil(fig, p, swollen=swollen, lengths=lengths, note=note)


DEBYE_MATH = r"""
A Gaussian chain of $N$ segments, in which the distance of segments $i$ and $j$ is Gaussian distributed with
$\langle r_{ij}^2\rangle = |i - j|\,b^2$, has (Debye 1947)

$$
P(q) = \frac{1}{N^2}\sum_{i,j} e^{-q^2|i-j|b^2/6}
\;\xrightarrow{N\to\infty}\; P_\mathrm{D}(u) = \frac{2\,(e^{-u} + u - 1)}{u^2}, \qquad u = q^2R_g^2 ,
$$

with $R_g^2 = Nb^2/6$. $P_\mathrm D(0) = 1$, $P_\mathrm D \simeq 1 - u/3$ (Guinier) at small $q$ and
$P_\mathrm D \simeq 2/u = 2/(qR_g)^2$ at large $q$: the $q^{-2}$ tail of a random walk, which gives the plateau
$q^2 I \to 2 I(0)/R_g^2$ of the Kratky plot. Real chains deviate from it at $q \gtrsim 1/l_p$ (stiffness, see the
worm-like chains) and in good solvents (excluded volume, see the generalized Gaussian coil).

The amplitude function `_f` returns the amplitude of the chain relative to one of its ends,

$$
F(q) = \frac{1}{N}\sum_j e^{-q^2 j b^2/6} \to \frac{1 - e^{-u}}{u} ,
$$

as needed for chains grafted to a surface (corona of block-copolymer micelles); $F^2 \ne P$. The volume function
`_v` returns the volume $V = \tfrac{4\pi}{3}R_h^3$ of the equivalent hydrodynamic sphere of the non-draining coil,
$R_h = \tfrac{3\sqrt\pi}{8}R_g = 0.665\,R_g$ (Kirkwood & Riseman 1948).

For small $u$ the C code and the port use the Taylor series of $P_\mathrm D$ and `expm1` for $F$ (the closed forms
lose all digits by cancellation for $u \to 0$).
"""

GAUSS_HISTORY = [
    "2026-11-18: `_f` returned (1 − e^{+u})/u instead of (1 − e^{−u})/u; series for small u.",
    "2026-12-13: `_v` used ρ = 8/3/√π with integer division (ρ = 2/√π), so V was (4/3)³ = 2.37 times too large; now "
    "R_h = R_g·3√π/8.",
]

GGC_MATH = r"""
For a chain with excluded volume the mean square distance of two segments grows as
$\langle r_{ij}^2\rangle = |i-j|^{2\nu}\,b^2$ with the Flory exponent $\nu$ ($R \propto N^\nu$). Inserting this into the
Debye double sum, keeping the Gaussian distribution of $r_{ij}$ (Hammouda 1993), gives

$$
P(u) = \frac{1}{\nu}\left[u^{-\frac{1}{2\nu}}\,\gamma\!\left(\tfrac{1}{2\nu}, u\right)
      - u^{-\frac{1}{\nu}}\,\gamma\!\left(\tfrac{1}{\nu}, u\right)\right],
\qquad u = \frac{(2\nu+1)(2\nu+2)}{6}\,q^2R_g^2 ,
$$

with the lower incomplete gamma function $\gamma(a, u) = \int_0^u t^{a-1}e^{-t}\,\mathrm dt$ and
$R_g^2 = N^{2\nu}b^2/[(2\nu+1)(2\nu+2)]$. $P(0) = 1$, $P \simeq 1 - q^2R_g^2/3$ at small $q$, and

$$
P \simeq \frac{\Gamma(1/2\nu)}{\nu\,u^{1/2\nu}} \propto q^{-1/\nu}
$$

at large $q$ (mass-fractal dimension $1/\nu$). $\nu = 1/2$ gives the Debye function exactly; $\nu = 0.588$ (≈ 3/5) is a
swollen chain in a good solvent, $\nu = 1/3$ a collapsed globule (for which the model is only a rough description).

The amplitude function `_f` returns the amplitude relative to one chain end,
$F(u) = u^{-1/2\nu}\gamma(1/2\nu, u)/(2\nu)$, $F(0) = 1$. Both are evaluated exactly for all $q$: a power series for
small $u$, the regularised incomplete gamma function otherwise.
"""

GGC_HISTORY = [
    "2026-11-18: the C code replaced P by exp(−q²R_g²/3) for qR_g < 0.1 (relative error up to 3·10⁻⁶; reproduced "
    "by the port with `c_compat=True`); now exact everywhere.",
]

RG = P("radius of gyration R_g", "nm", "[0, ∞)")
NU = P("Flory exponent ν (1/3 collapsed, 1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)")
BP = P("total scattering length b_p of one chain", "cm")
VOL = P("dry volume V = M_w/(N_A ρ_p) of one chain", "cm³", "[0, ∞)")
MW = P("molar mass M_w of the chain", "g/mol", "[0, ∞)")
RHO = P("mass density ρ_p of the polymer", "g/cm³", "(0, ∞)")
ETA = P("scattering length density η_s of the solvent", "cm⁻²")
DUMMY = P("not used", "–")

_ABS2 = r"""
**Forward scattering.** $I(0) = (b_p - V\eta_s)^2$ is the square of the excess scattering length of one chain:
$b_p$ is the sum of the scattering lengths of its atoms, $V$ its dry volume and $\eta_s$ the scattering length
density of the solvent. In cm², i.e. the cross section per chain; multiplied with the number density of chains
(cm⁻³, e.g. as the parameter of a size distribution) it gives $I(q)$ in cm⁻¹.
"""
_ABS3 = _ABS2.replace("its dry volume", "its dry volume $V = M_w/(N_A\\rho_p)$, computed from the molar mass and the "
                      "mass density of the polymer,")

_UNITS = ("R_g in the unit reciprocal to q (nm for q in nm⁻¹). The scattering lengths are in cm and the volume in "
          "cm³, so that I(q) is the cross section of one chain in cm² (multiply by the number density of chains in "
          "cm⁻³ for I(q) in cm⁻¹).")

_ABS_SEE = ["ff_gauss", "ff_gauss2", "ff_gauss3", "ff_gauspoly", "ff_generalized_gaussian_coil",
            "ff_generalized_gaussian_coil_2", "ff_generalized_gaussian_coil_3"]


def _see(name):
    return [n for n in _ABS_SEE if n != name] + ["ff_kholodenko_worm", "ff_benoitstar"]


_ABS_PLOT_P = {2: _DPS_B, 3: _DPS_V, 5: 0.94e10}
_ABS3_PLOT_P = {2: _DPS_B, 3: 1e5, 4: 1.12, 5: 0.94e10}
_KR_GAUSS = ("kratky", "Kratky plot q²I(q)/I(0) for three radii of gyration: the plateau 2/R_g² of the Gaussian "
             "chain.", _kratky(0, [5.0, 10.0, 20.0], lambda v: f"R_g = {v:g} nm"), (5.2, 3.0))
_KR_NU = ("kratky", "Kratky plot q²I(q)/I(0) for ν = 1/3, 1/2 and 0.588 (R_g = 10 nm): only ν = 1/2 has a plateau; "
          "for ν > 1/2 q²I rises like q^{2−1/ν}, for ν < 1/2 it falls.",
          _kratky(1, [1.0 / 3.0, 0.5, 0.588], lambda v: f"$\\nu$ = {v:.3g}"), (5.2, 3.0))

SHEETS = [
    Sheet(
        name="ff_gauss",
        title="Gaussian coil (Debye function)",
        summary="""
Form factor of an ideal (Gaussian) polymer chain, the Debye function, scaled by the forward scattering $I_0$.
Describes flexible chains in a θ-solvent and in the melt, and is the reference for all other chain models.
`ff_gauss2` and `ff_gauss3` are the same function with $I(0)$ computed from scattering lengths.
""",
        params={0: RG, 1: DUMMY, 2: P("forward scattering I(q = 0)", "[I]")},
        math=r"$$I(q) = I_0\,P_\mathrm D(q^2R_g^2) .$$" + "\n" + DEBYE_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(0, [5.0, 20.0])),
        sketch=_chain("random walk (2D projection), dashed: R_g"),
        extra_plots=[_KR_GAUSS],
        references=[DEBYE47, KIRKWOOD48, PEDERSEN, SASFIT],
        notes=["The second parameter is not used.",
               "For polydisperse chains use `ff_gauspoly` (Schulz–Zimm) or a size distribution of R_g."],
        history=GAUSS_HISTORY, see_also=_see("ff_gauss"),
        keywords=["polymer", "Gaussian chain", "Debye", "random walk", "theta solvent"],
    ),
    Sheet(
        name="ff_gauss2",
        title="Gaussian coil (Debye function), I(0) from scattering length and volume",
        summary="""
Debye function of an ideal polymer chain on absolute scale: the forward scattering is the squared excess scattering
length $(b_p - V\\eta_s)^2$ of one chain, given by its scattering length $b_p$ and dry volume $V$. Use it for
contrast-variation series in which the chain stays the same and the solvent changes.
""",
        params={0: RG, 1: DUMMY, 2: BP, 3: VOL, 4: DUMMY, 5: ETA}, units=_UNITS,
        math=r"$$I(q) = (b_p - V\eta_s)^2\,P_\mathrm D(q^2R_g^2) .$$" + "\n" + _ABS2 + DEBYE_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(5, _ETA_TOL), params=_ABS_PLOT_P),
        sketch=_chain("random walk (2D projection), dashed: R_g"),
        references=[DEBYE47, KIRKWOOD48, PEDERSEN, SASFIT],
        notes=[_ETA_NOTE, "The second and fifth parameters are not used. The C code checks V ≥ 0 only."],
        history=GAUSS_HISTORY, see_also=_see("ff_gauss2"),
        keywords=["polymer", "Gaussian chain", "Debye", "contrast", "absolute scale"],
    ),
    Sheet(
        name="ff_gauss3",
        title="Gaussian coil (Debye function), I(0) from molar mass and density",
        summary="""
Debye function of an ideal polymer chain on absolute scale, with the dry volume of the chain computed from its molar
mass $M_w$ and the mass density $\\rho_p$ of the polymer: $I(0) = (b_p - M_w\\eta_s/(N_A\\rho_p))^2$.
""",
        params={0: RG, 1: DUMMY, 2: BP, 3: MW, 4: RHO, 5: ETA}, units=_UNITS,
        math=r"$$I(q) = \Big(b_p - \frac{M_w}{N_A\rho_p}\,\eta_s\Big)^2 P_\mathrm D(q^2R_g^2) .$$" + "\n" + _ABS3 + DEBYE_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(5, _ETA_TOL), params=_ABS3_PLOT_P),
        sketch=_chain("random walk (2D projection), dashed: R_g"),
        references=[DEBYE47, KIRKWOOD48, PEDERSEN, SASFIT],
        notes=[_ETA_NOTE, "N_A = 6.0221415·10²³ mol⁻¹. The second parameter is not used.",
               "b_p is the scattering length of the whole chain (∝ M_w): change it together with M_w."],
        history=GAUSS_HISTORY, see_also=_see("ff_gauss3"),
        keywords=["polymer", "Gaussian chain", "Debye", "molar mass", "absolute scale"],
    ),
    Sheet(
        name="ff_gauspoly",
        title="Polydisperse Gaussian coils (Schulz–Zimm)",
        summary="""
Debye function averaged over a Schulz–Zimm distribution of the chain length with the polydispersity index
$M_w/M_n$ (Zimm 1948). Polydispersity flattens the Guinier knee and raises the $q^{-2}$ tail relative to $I(0)$.
""",
        params={0: P("z-average radius of gyration R_g", "nm", "[0, ∞)"),
                1: P("weight-average molar mass M_w (only M_w/M_n is used)", "g/mol", "[M_n, ∞)"),
                2: P("number-average molar mass M_n", "g/mol", "(0, M_w]"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=r"""
For chains with a Schulz–Zimm distribution of the molar mass, $w(M) \propto M^{1/U}e^{-M/(U M_n)}$ (weight
fraction), $U = M_w/M_n - 1$, the weight-averaged Debye function is

$$
I(q) = I_0\,\frac{2\left[(1 + Ux)^{-1/U} + x - 1\right]}{(1 + U)\,x^2}, \qquad x = \frac{q^2R_g^2}{1 + 2U} .
$$

$R_g$ is the z-average radius of gyration, i.e. the one seen in a Guinier plot: $I \simeq I_0(1 - q^2R_g^2/3)$. At large $q$,

$$
I \simeq I_0\,\frac{2(1 + 2U)}{(1 + U)\,q^2R_g^2} ,
$$

$(1 + 2U)/(1 + U)$ times the tail of monodisperse chains with the same $R_g$. $U \to 0$ is the Debye function.
For $x(1 + U) < 1/4$ the C code and the port sum the Taylor series (the closed form loses digits by cancellation),
otherwise $(1 + Ux)^{-1/U}$ is evaluated as $\exp(-\mathrm{log1p}(Ux)/U)$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [1.0e4, 5.0e4])),
        sketch=_chain("chains of different length (Schulz–Zimm)", lengths=[40, 90, 160]),
        extra_plots=[("kratky", "Kratky plot q²I(q)/I(0) for M_w/M_n = 1, 2 and 5 at the same z-average R_g = 10 nm.",
                      _kratky(1, [1.0e4, 2.0e4, 5.0e4], lambda v: f"$M_w/M_n$ = {v / 1e4:g}"), (5.2, 3.0))],
        references=[ZIMM48, PEDERSEN, SASFIT],
        notes=["M_w and M_n enter only through M_w/M_n; I₀ is a free scale.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-18: Taylor series for small x (digits were lost by cancellation).",
                 "2026-12-13: M_n = 0 (division by zero) and M_w < M_n (U < 0: NaN for x > 1/|U|) are rejected."],
        see_also=_see("ff_gauspoly"),
        keywords=["polymer", "Gaussian chain", "polydispersity", "Schulz-Zimm", "Mw/Mn"],
    ),
    Sheet(
        name="ff_generalized_gaussian_coil",
        title="Generalized Gaussian coil (excluded volume)",
        summary="""
Form factor of a flexible chain with excluded volume, characterised by the Flory exponent $\\nu$: $\\nu = 1/2$ is the
Gaussian chain, $\\nu \\approx 0.588$ a swollen chain in a good solvent. The high-$q$ slope is $-1/\\nu$.
`_2` and `_3` give the same function with $I(0)$ from scattering lengths.
""",
        params={0: RG, 1: NU, 2: P("forward scattering I(q = 0) (|I₀| is used)", "[I]")},
        math=r"$$I(q) = |I_0|\,P(u) .$$" + "\n" + GGC_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [1.0 / 3.0, 0.5])),
        sketch=_chain("self-avoiding walk (2D projection), dashed: R_g", swollen=True),
        extra_plots=[_KR_NU],
        references=[HAMMOUDA93, SASFIT],
        notes=["The volume function returns the cube of the distributed parameter (no physical meaning).",
               "Fitting ν and R_g together needs data well beyond qR_g ≈ 3, where the slope −1/ν is reached."],
        history=GGC_HISTORY, see_also=_see("ff_generalized_gaussian_coil"),
        keywords=["polymer", "excluded volume", "Flory exponent", "good solvent", "swollen chain"],
    ),
    Sheet(
        name="ff_generalized_gaussian_coil_2",
        title="Generalized Gaussian coil, I(0) from scattering length and volume",
        summary="""
Generalized Gaussian coil (Flory exponent $\\nu$) on absolute scale: $I(0) = (b_p - V\\eta_s)^2$ from the scattering
length $b_p$ and the dry volume $V$ of one chain.
""",
        params={0: RG, 1: NU, 2: BP, 3: VOL, 4: DUMMY, 5: ETA}, units=_UNITS,
        math=r"$$I(q) = (b_p - V\eta_s)^2\,P(u) .$$" + "\n" + _ABS2 + GGC_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(5, _ETA_TOL), params=_ABS_PLOT_P),
        sketch=_chain("self-avoiding walk (2D projection), dashed: R_g", swollen=True),
        references=[HAMMOUDA93, SASFIT],
        notes=[_ETA_NOTE, "The fifth parameter is not used. The volume function returns the cube of the "
               "distributed parameter."],
        history=GGC_HISTORY, see_also=_see("ff_generalized_gaussian_coil_2"),
        keywords=["polymer", "excluded volume", "Flory exponent", "contrast", "absolute scale"],
    ),
    Sheet(
        name="ff_generalized_gaussian_coil_3",
        title="Generalized Gaussian coil, I(0) from molar mass and density",
        summary="""
Generalized Gaussian coil (Flory exponent $\\nu$) on absolute scale, with the dry volume $V = M_w/(N_A\\rho_p)$ of the
chain computed from its molar mass and the mass density of the polymer.
""",
        params={0: RG, 1: NU, 2: BP, 3: MW, 4: RHO, 5: ETA}, units=_UNITS,
        math=r"$$I(q) = \Big(b_p - \frac{M_w}{N_A\rho_p}\,\eta_s\Big)^2 P(u) .$$" + "\n" + _ABS3 + GGC_MATH,
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(5, _ETA_TOL), params=_ABS3_PLOT_P),
        sketch=_chain("self-avoiding walk (2D projection), dashed: R_g", swollen=True),
        references=[HAMMOUDA93, SASFIT],
        notes=[_ETA_NOTE, "N_A = 6.0221415·10²³ mol⁻¹. No volume function (`_v` returns 0)."],
        history=GGC_HISTORY + ["2026-12-13: `_f` returned 0; now the end-referenced amplitude, as for `_2`."],
        see_also=_see("ff_generalized_gaussian_coil_3"),
        keywords=["polymer", "excluded volume", "Flory exponent", "molar mass", "absolute scale"],
    ),
]
