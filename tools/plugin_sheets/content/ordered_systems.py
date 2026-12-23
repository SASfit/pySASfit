"""Sheets of the structure factors in the menu group "ordered obj." (plugin ordered_particle_systems): lattice factors
of nine lattices (sc, bcc, bct, fcc, hcp; hexagonal, square, centred rectangular rod packings; lamellae), each for
randomly oriented crystallites (iso) and for an oriented single crystal (aniso). One sheet per lattice and
orientation; the Gaussian function is the sheet's own function, the Lorentzian and Pearson VII functions are its
variants (same parameters, Pearson VII with the additional exponent p[13] = nu)."""

import math
from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT

FOERSTER05 = Ref("Förster, S., Timmann, A., Konrad, M., Schellbach, C., Meyer, A., Funari, S. S., Mulvaney, P. & "
                 "Knott, R. (2005). Scattering curves of ordered mesoscopic materials. J. Phys. Chem. B 109, "
                 "1347–1360.", doi="10.1021/jp0467494")
FOERSTER11 = Ref("Förster, S., Fischer, S., Zielske, K., Schellbach, C., Sztucki, M., Lindner, P. & Perlich, J. "
                 "(2011). Calculation of scattering-patterns of ordered nano- and mesoscale materials. Adv. Colloid "
                 "Interface Sci. 163, 53–83.", doi="10.1016/j.cis.2010.12.003")
LATTICES = {
    "sc": dict(title="Simple cubic (SC)", short="SC", dim=3, n=1, abar="a", omega="4π",
               desc="simple cubic lattice (Pm3̄m), one particle per cubic cell", pos="(0,0,0)"),
    "bcc": dict(title="Body-centred cubic (BCC)", short="BCC", dim=3, n=2, abar="a√3/2", omega="4π",
                desc="body-centred cubic lattice (Im3̄m)", pos="(0,0,0), (½,½,½)"),
    "bct": dict(title="Body-centred tetragonal (BCT)", short="BCT", dim=3, n=2, abar="a√3/2", omega="4π",
                desc="body-centred tetragonal lattice (I4/mmm), cell a = b, c", pos="(0,0,0), (½,½,½)"),
    "fcc": dict(title="Face-centred cubic (FCC)", short="FCC", dim=3, n=4, abar="a/√2", omega="4π",
                desc="face-centred cubic lattice (Fm3̄m)", pos="(0,0,0), (0,½,½), (½,0,½), (½,½,0)"),
    "hcp": dict(title="Hexagonal close packed (HCP)", short="HCP", dim=3, n=2, abar="a", omega="4π",
                desc="hexagonal close packing (P6₃/mmc), c = √(8/3) a, γ = 120°", pos="(0,0,0), (⅔,⅓,½)"),
    "hex": dict(title="Hexagonally packed rods (HEX)", short="HEX", dim=2, n=1, abar="a", omega="2π",
                desc="2D hexagonal lattice of parallel rods (p6mm), γ = 120°", pos="(0,0)"),
    "sq": dict(title="Square packed rods (SQ)", short="SQ", dim=2, n=1, abar="a", omega="2π",
               desc="2D square lattice of parallel rods (p4mm)", pos="(0,0)"),
    "crec": dict(title="Centred rectangular rods (CREC)", short="CREC", dim=2, n=2, abar="min(a, b)", omega="2π",
                 desc="2D centred rectangular lattice of parallel rods (cmm), cell a × b", pos="(0,0), (½,½)"),
    "lam": dict(title="Lamellae (LAM)", short="LAM", dim=1, n=1, abar="a", omega="1 (h > 0)",
                desc="1D lamellar stack of period a", pos="(0)"),
}

SHAPES_TXT = r"""
**Peak shapes** (radial, x = q − g_hkl, unit area; the three functions of the sheet):

| function | L(x) | δ is |
|---|---|---|
| `…_gaussian` | $\dfrac{2}{\pi\delta}\exp\!\left(-\dfrac{4x^2}{\pi\delta^2}\right)$ | FWHM/√(π ln 2) (σ = √(π/8) δ) |
| `…_lorentzian` | $\dfrac{2}{\pi\delta}\,\dfrac{1}{1 + 4x^2/\delta^2}$ | FWHM |
| `…_pearson` | $\dfrac{1}{\delta}\left(1 + \dfrac{B^2x^2}{\delta^2}\right)^{-\nu}$, $B = B(\nu - \tfrac12, \tfrac12)$ | integral breadth |

The Pearson VII shape has the additional parameter p[13] = ν (1 ≤ ν ≤ 100): ν = 1 is a Lorentzian of FWHM 2δ/π,
ν → ∞ a Gaussian of integral breadth δ. A domain of size D gives δ ≈ 4/D (Förster et al. 2011, eqs. 91–92).
"""

DISORDER_TXT = r"""
**Disorder of the first kind** (statistically independent displacements of the particles from their lattice points,
Förster et al. 2005, eqs. 24–25):

$$
S = Z_0\,G + 1 - G = 1 + (Z_0 - 1)\,G, \qquad G(q) = \exp\!\left(-\sigma_a^2\,\bar a^2 q^2\right),
$$

with the relative root-mean-square displacement σ_a and the nearest-neighbour distance ā. G damps the Bragg peaks
and returns S to 1 (diffuse scattering) at large q. In the decoupling approximation the intensity of a lattice of
particles is $I(q) \propto P(q)\,[1 + \beta(q)(Z_0 - 1)G]$ with β = ⟨F⟩²/⟨F²⟩ of the particles; these functions
correspond to β = 1.
"""

ISO_TXT = r"""
**Powder (randomly oriented crystallites)** — every reflection g_hkl of the reciprocal lattice is spread uniformly
over the sphere (circle, line) of radius g_hkl (Förster et al. 2005, eq. 23):

$$
Z_0(q) = \left(\frac{2\pi}{q}\right)^{d-1} \frac{c_L}{n\,V_d\,\Omega_d}\sum_{hkl}|F_{hkl}|^2\,L(q - g_{hkl}),
\qquad F_{hkl} = \sum_{j=1}^{n} e^{2\pi i\,(h x_j + k y_j + l z_j)} ,
$$

summed over all hkl with |h|, |k|, |l| ≤ max(hkl) (lamellae: h = 1 … max(hkl)), with the number n of particles per
cell, the volume (area, period) V_d of the cell and Ω₃ = 4π, Ω₂ = 2π, Ω₁ = 1. **c_L = 2π** normalises Z₀ so that
its mean over q is 1 (Z₀ → 1 between the peaks of a dense set of reflections); the default c_L = 1 of SASfit gives
Z₀/(2π). For d = 3 the factor 1/q² is the Lorentz factor of the powder average; lamellae (d = 1) have none (it belongs
to the form factor of the layers).
"""

ANISO_TXT = r"""
**Oriented single crystal** — each reflection is a radial peak in |q| − g_hkl times an azimuthal peak in the arc
length |q|ψ_hkl, ψ_hkl being the angle between **q** and **g**_hkl (Förster et al. 2005, 2011):

$$
Z_0(\mathbf q) = \frac{(2\pi)^3}{n\,V_d}\sum_{hkl}|F_{hkl}|^2\,L_q\bigl(|\mathbf q| - g_{hkl}\bigr)\,
L_\psi\bigl(|\mathbf q|\,\psi_{hkl}\bigr),
\qquad
L_\psi = \frac{f(|\mathbf q|\psi)}{2\pi g_{hkl}^2\,K},\quad K = \int_0^\pi f(g_{hkl}\psi)\,\sin\psi\,d\psi ,
$$

summed over all hkl ≠ 0 with |h|, |k|, |l| ≤ max(hkl) (the prefactor (2π)³ is used for the 2D and 1D lattices too).
L_q is the radial peak shape with δ_q, f the azimuthal profile of the same kind with δ_ψ: exp(−4x²/(πδ_ψ²)),
1/(1 + 4x²/δ_ψ²) or (1 + B²x²/δ_ψ²)^−ν. L_ψ is normalised on the sphere |q| = g_hkl.

**The normalisation K is evaluated in closed form** (SASfit's `K()`, derived with Maple, in place of the numerical
normalisation of Förster et al. 2011): for the Gaussian, with a = 4g²/(πδ_ψ²), y = 1/(2√a),

$$
K = \frac{F(y)}{\sqrt a} + \frac{\sqrt\pi}{2\sqrt a}\,e^{-\pi^2 a}\,\operatorname{Im} w\bigl(y + i\pi\sqrt a\bigr)
$$

(F: Dawson's integral, w: Faddeeva function; the C code writes it with the complex error function); for the
Lorentzian and Pearson VII profiles, (1 + aψ²)^−b, K is the Taylor series of sin ψ with the exact moments
∫₀^π ψ^{2n+1}(1 + aψ²)^−b dψ. The Python port evaluates the same closed forms (`pysasfit.scatter.ops_core`, shared with
pySCAtter, ≤ 4·10⁻¹³ for 10⁻¹⁰ ≤ a ≤ 10¹⁰). Since 2026-12-23 the C code computes K of the Lorentzian and Pearson VII
profiles by 64-point Gauss–Legendre quadrature (agreement ≤ 4·10⁻¹³; its truncated series deviated by up to 10⁻¹⁰
and 5·10⁻⁶).

**Scattering vector on the detector**: the function is evaluated on the Ewald sphere of the wavelength λ,
$\mathbf q = k\,(\cos\Psi\sin\theta,\ \sin\Psi\sin\theta,\ 1 - \cos\theta)$, k = 2π/λ, θ = 2 asin(qλ/4π), with the
detector angle Ψ = p[10] in degrees (Ψ = 0: horizontal). For Ψ < 0 the modulus is fixed, |q| = −Ψ, and the argument of
the function is the detector angle in degrees (an azimuthal scan). The lattice is rotated by
R = R_z(yaw) R_y(pitch) R_x(roll) (Tait–Bryan angles in degrees, z–y′–x″).
"""

_COMMON_NOTES = [
    "The three peak shapes are separate SASfit functions (`…_gaussian`, `…_lorentzian`, `…_pearson`) with the same "
    "parameters; the Pearson VII function has the additional exponent p[13] = ν.",
    "max(hkl) is truncated to an integer and should reach beyond the q range: max(hkl) ≳ q_max·a/(2π).",
    "The same lattice factor, with more lattices (Fd3m, bicontinuous cubic phases, orthorhombic), peak shapes and "
    "particles, is calculated by pySCAtter; both use the module `pysasfit.scatter.ops_core`. pySCAtter's powder "
    "lattice factor equals these iso functions with c_L = 2π.",
]
_HISTORY = [
    "2026-11-28 (C): the argument of K of the Pearson VII shape is (B g/Δψ)², as the peak shape requires (was "
    "(B/Δψ)² (g/Δψ)²).",
    "2026-12-13 (port): peaks, K, Debye–Waller factor and prefactors come from `pysasfit.scatter.ops_core`, shared "
    "with pySCAtter; K in closed form (before: adaptive quadrature).",
    ("2026-12-23 (C): K of the Lorentzian and Pearson VII shapes by Gauss–Legendre quadrature instead of truncated "
     "series (up to 5·10⁻⁶ off for the Pearson VII shape with ν = 1)."),
]


def _cell_sketch(kind):
    return partial(sketches.lattice_cell, kind=kind)


def _variants(kind, o, title):
    return {f"sq_{kind}_{o}_lorentzian": f"{title} — Lorentzian peaks",
            f"sq_{kind}_{o}_pearson": f"{title} — Pearson VII peaks"}


def _shapes_plot_iso(kind):
    def draw(fig, spec, p):
        from pysasfit.studio.ports import get

        ax = fig.add_subplot(111)
        a = p[0]
        q = np.linspace(0.05, 1.6, 3000) * 20.0 / a
        pv = np.array(p, float)
        for s, c, lab in (("gaussian", "#191919", "Gaussian"), ("lorentzian", "#1f77d0", "Lorentzian"),
                          ("pearson", "#e8743b", "Pearson VII, ν = 2")):  # fmt: skip
            pp = np.append(pv[:13], 2.0) if s == "pearson" else pv[:13]
            ax.semilogy(q, get(f"sq_{kind}_iso_{s}").intensity(q, pp), color=c, lw=1.2, label=lab)
        ax.set_xlabel(r"$q$ [nm$^{-1}$]")
        ax.set_ylabel(r"$S(q)$")
        ax.legend(fontsize=8, loc="upper right")

    return draw


def _first_reflection(kind, p):
    """|g| and detector angle (deg) of the strongest low-order reflection in the detector plane (unrotated)."""
    from pysasfit.studio.ports.lattice import _lattice_params, lattice, reflections

    lat = lattice(kind, *_lattice_params(kind, p))
    f2, g = reflections(lat, 2, iso=False)
    inplane = (np.abs(g[:, 2]) < 1e-9) & (f2 > 1e-9) & (g[:, 0] > -1e-12)
    gm = np.sqrt((g[inplane] ** 2).sum(1))
    j = int(np.argmin(gm))
    gg = g[inplane][j]
    return float(gm[j]), float(np.degrees(np.arctan2(gg[1], gg[0])))


def _shapes_plot_aniso(kind):
    def draw(fig, spec, p):
        from pysasfit.studio.ports import get

        ax = fig.add_subplot(111)
        g, psi0 = _first_reflection(kind, p)
        x = np.linspace(psi0 - 25.0, psi0 + 25.0, 1501)
        pv = np.array(p, float)
        pv[10] = -g                                   # Psi < 0: |q| = g fixed, argument = detector angle (deg)
        for s, c, lab in (("gaussian", "#191919", "Gaussian"), ("lorentzian", "#1f77d0", "Lorentzian"),
                          ("pearson", "#e8743b", "Pearson VII, ν = 2")):  # fmt: skip
            pp = np.append(pv[:13], 2.0) if s == "pearson" else pv[:13]
            ax.semilogy(x, get(f"sq_{kind}_aniso_{s}").intensity(x, pp), color=c, lw=1.2, label=lab)
        ax.set_xlabel(r"detector angle $\Psi$ [deg] at $|q| = g$")
        ax.set_ylabel(r"$S(g, \Psi)$")
        ax.legend(fontsize=8, loc="upper right")

    return draw


def _params(kind, aniso):
    L = LATTICES[kind]
    out = {0: P("lattice constant a" + (" (period)" if kind == "lam" else ""), "nm", "(0, ∞)"),
           3: P(f"relative rms displacement σ_a from the lattice points, in units of ā = {L['abar']}", "–", "[0, ∞)"),
           12: P("largest absolute value of h, k and l (truncated to an integer)", "–", "[0, ∞)")}
    if kind == "crec":
        out[1] = P("lattice constant b", "nm", "(0, ∞)")
    if kind == "bct":
        out[2] = P("lattice constant c", "nm", "(0, ∞)")
    if aniso:
        out.update({4: P("radial peak width δ_q", "nm⁻¹", "(0, ∞)"),
                    5: P("azimuthal peak width δ_ψ (arc length on the sphere |q| = g)", "nm⁻¹", "(0, ∞)"),
                    7: P("yaw: rotation of the lattice about z", "deg", "any"),
                    8: P("pitch: rotation about the new y axis", "deg", "any"),
                    9: P("roll: rotation about the new x axis", "deg", "any"),
                    10: P("detector angle Ψ of q (0: horizontal); Ψ < 0: |q| = −Ψ fixed, argument = angle in deg",
                          "deg", "any"),
                    11: P("wavelength λ (Ewald sphere)", "nm", "(0, ∞)")})  # fmt: skip
    else:
        out.update({4: P("peak width δ (≈ 4/D for a domain size D)", "nm⁻¹", "(0, ∞)"),
                    6: P("normalisation c_L of Z₀ (2π: mean of Z₀ = 1)", "–", "[0, ∞)")})
    return out


def _sheet(kind, aniso):
    L = LATTICES[kind]
    o = "aniso" if aniso else "iso"
    name = f"sq_{kind}_{o}_gaussian"
    title = f"{L['title']} lattice factor, " + ("oriented crystal" if aniso else "powder")
    lattice_txt = (f"\n**Lattice.** {L['desc'][0].upper() + L['desc'][1:]}: n = {L['n']} particle"
                   f"{'s' if L['n'] > 1 else ''} per cell at {L['pos']}, nearest-neighbour distance ā = {L['abar']}, "
                   f"d = {L['dim']}, Ω_d = {L['omega']}.\n")  # fmt: skip
    if aniso:
        summary = (f"Lattice factor S(q, Ψ) of a single crystal (domain) of the {L['desc']}, as seen on a 2D detector: "
                   "Bragg spots with radial and azimuthal peak shapes, rotated by yaw, pitch and roll, damped by the "
                   "Debye–Waller factor. For oriented mesophases (shear-aligned micelles, cylinders, lamellae) and "
                   "colloidal crystals. Three functions with Gaussian, Lorentzian or Pearson VII peaks.")
        math_txt = lattice_txt + ANISO_TXT + SHAPES_TXT + DISORDER_TXT
        qmax = 1.2
        rot = ("yaw 30°", {7: 30.0}) if kind == "lam" else ("yaw 15°, pitch 20°", {7: 15.0, 8: 20.0})
        plot = Plot(kind="2d", maps=[("unrotated", {}), rot], qmax=qmax,
                    extra_1d=True)
        extra = [("shapes", "Azimuthal profile of the first in-plane reflection at |q| = g (Ψ < 0 mode) for the three "
                  "peak shapes with the same δ_ψ.", _shapes_plot_aniso(kind), (5.2, 2.9))]
    else:
        summary = (f"Lattice factor S(q) of randomly oriented crystallites (powder) of the {L['desc']}: Bragg peaks at "
                   "the lengths g_hkl of the reciprocal lattice vectors with the chosen peak shape, damped by the "
                   "Debye–Waller factor. For ordered mesophases and colloidal crystals in the decoupling "
                   "approximation (Förster et al. 2005). Three functions with Gaussian, Lorentzian or Pearson VII peaks.")
        math_txt = lattice_txt + ISO_TXT + SHAPES_TXT + DISORDER_TXT
        plot = Plot(kind="sq", q=(0.02, 1.6), vary=(3, [0.02, 0.1]), params={6: 2 * math.pi}, semilogy=True)
        extra = [("shapes", "The three peak shapes with the same δ (c_L = 2π, other parameters at their defaults; "
                  "Pearson VII with ν = 2).", _shapes_plot_iso(kind), (5.2, 2.9))]
    notes = list(_COMMON_NOTES)
    if not aniso:
        notes.insert(0, "The plots use c_L = 2π (normalised Z₀) instead of the default c_L = 1.")
    if kind == "crec":
        notes.append("ā is min(a, b) (C: p[1], limited by a and b).")
    if kind == "lam" and not aniso:
        notes.append("The isotropic lamellar sum runs over h = 1 … max(hkl) with Ω₁ = 1 (equivalent to ±h with Ω₁ = 2).")
    others = [f"sq_{kind}_{'iso' if aniso else 'aniso'}_gaussian"]
    others += [f"sq_{k}_{o}_gaussian" for k in LATTICES if k != kind][:4]
    others += ["sq_paracrystalline", "sq_modifiedcaille"] if kind == "lam" else []
    return Sheet(
        name=name, title=title, summary=summary, params=_params(kind, aniso), math=math_txt, plot=plot,
        sketch=_cell_sketch(kind), extra_plots=extra,
        references=[FOERSTER05, FOERSTER11, SASFIT],
        notes=notes, history=list(_HISTORY), see_also=others,
        keywords=["lattice factor", "Bragg peak", "ordered mesophase", "colloidal crystal", L["short"],
                  "Debye–Waller", "Pearson VII", "Lorentzian", "Gaussian", *(["2D", "oriented"] if aniso else ["powder"])],
        variants=_variants(kind, o, title),
    )  # fmt: skip


SHEETS = [_sheet(k, an) for k in LATTICES for an in (False, True)]
