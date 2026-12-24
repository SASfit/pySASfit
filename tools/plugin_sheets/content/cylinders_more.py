"""Sheets of the remaining cylinder-like form factors: plugin cylinders (thin disc and rod, Porod approximations,
core-shell cylinders, torus), alignedcylshell, capped_cylinder, paracryst_hex_cyl and parallel_epiped.
Ports: pysasfit.studio.ports.cylinders, opo and lattice."""

import numpy as np

from ..model import Plot, Ref
from .common import GUINIER_FOURNET, PEDERSEN, curves, mk

POROD48 = Ref("Porod, G. (1948). Die Abhängigkeit der Röntgen-Kleinwinkelstreuung von Form und Größe der kolloiden "
              "Teilchen in verdünnten Systemen IV. Acta Phys. Austriaca 2, 255–292.")
KAYA04 = Ref("Kaya, H. (2004). Scattering from cylinders with globular end-caps. J. Appl. Cryst. 37, 223–230.",
             doi="10.1107/S0021889804000020")
HOSEMANN62 = Ref("Hosemann, R. & Bagchi, S. N. (1962). Direct Analysis of Diffraction by Matter. Amsterdam: "
                 "North-Holland.")
MITTELBACH61 = Ref("Mittelbach, P. & Porod, G. (1961). Zur Röntgenkleinwinkelstreuung verdünnter kolloider Systeme. "
                   "Die Berechnung der Streukurven von Parallelepipeden. Acta Phys. Austriaca 14, 185–211.")

SHEETS = []
_Q = r"$q$ [nm$^{-1}$]"

SHEETS.append(mk(
    "ff_disc", "Infinitely thin disc",
    "Form factor of a randomly oriented, infinitely thin disc of radius R (the thickness enters only through the "
    "contrast per area η): the limit of a flat cylinder for q t ≪ 1.",
    {0: ("R: disc radius", "nm", "[0, ∞)"), 1: ("unused", "–", ""), 2: ("unused", "–", ""),
     3: ("η: scattering length per area (contrast × thickness)", "nm⁻¹", "ℝ")},
    r"""
$$
I(q) = (\pi R^2\eta)^2\,\frac{2}{(qR)^2}\Big[1 - \frac{J_1(2qR)}{qR}\Big],
$$

$I \propto q^{-2}$ for $qR \gg 1$ (series below $qR = 0.25$). The amplitude function returns
$\eta\pi R^2\,\mathrm{sinc}^2(qR/2)$.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(0, [5.0, 80.0])),
    history=["2026-11-24: the C disc lost digits for 1e-6 < qR < 1e-2 (fixed)."],
    refs=[GUINIER_FOURNET], kw=["form factor", "disc", "thin objects"],
    see=["ff_rod", "ff_flatcylinder", "sq_p__q___thin_disc"]))

SHEETS.append(mk(
    "ff_rod", "Infinitely thin rod",
    "Form factor of a randomly oriented, infinitely thin rod of length L (the cross section enters only through the "
    "scattering length per length η).",
    {0: ("L: rod length", "nm", "[0, ∞)"), 1: ("unused", "–", ""), 2: ("unused", "–", ""),
     3: ("η: scattering length per length", "–", "ℝ")},
    r"""
$$
I(q) = \eta^2L^2\Big[\frac{2\,\mathrm{Si}(qL)}{qL} - \Big(\frac{\sin(qL/2)}{qL/2}\Big)^2\Big],\qquad
\mathrm{Si}(x) = \int_0^x\frac{\sin t}{t}\,\mathrm dt,
$$

$I \to \eta^2\pi L/q$ for $qL \gg 1$.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(0, [20.0, 500.0])),
    refs=[GUINIER_FOURNET], kw=["form factor", "rod", "thin objects"],
    see=["ff_disc", "ff_longcylinder", "sq_p__q___rod"]))

SHEETS.append(mk(
    "ff_longcylinder", "Porod approximations for long and flat cylinders",
    "Porod's closed-form approximations of the randomly oriented cylinder for long (L ≫ R) and flat (L ≪ R) "
    "cylinders, and ff_porodcylinder which switches between them by the aspect ratio.",
    {0: ("R: radius", "nm", "[0, ∞)"), 1: ("unused", "–", ""),
     2: ("L: length (porodcylinder_v2: ν = L/R)", "nm", "[0, ∞)"), 3: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
With $V = \pi R^2L$:

**Long cylinder** (`ff_longcylinder`, $\mu = qL$, $\sigma = 2qR$):

$$
I = (\eta V)^2\,\frac{2}{\mu}\Big[\Pi(\mu)\,\Lambda^2(\sigma/2) - \frac{\Omega(\sigma)}{\mu} - \frac{\sin\mu}{\mu^2}\Big],\quad
\Pi(\mu) = \mathrm{Si}(\mu) + \frac{\cos\mu}{\mu} + \frac{\sin\mu}{\mu^2},\quad
\Omega(\sigma) = \frac{8}{\sigma^2}\big(3J_2(\sigma) + J_0(\sigma) - 1\big),
$$

$\Lambda(x) = 2J_1(x)/x$.

**Flat cylinder** (`ff_flatcylinder`, $\sigma = qL$, $\mu = 2qR$):
$I = (\eta V)^2\,\frac{8}{\mu^2}\big[\xi(\sigma) + I_1(\mu)\Omega_s(\sigma)/\mu - \Lambda(\mu)\big]$ with
$\xi = (\sin(\sigma/2)/(\sigma/2))^2$ and Struve-function terms
$I_1(x) = 2xJ_0 - 2J_1 - \pi x(J_0H_1 - J_1H_0)$; valid for $qL \lesssim 1$ (it becomes negative beyond).

**Porod cylinder** (`ff_porodcylinder`): long for $2R/L < 0.75$, flat for $2R/L > 1.25$, linear blend between;
`ff_porodcylinder_v2` takes $L = \nu R$.

Below $q\max(L, 2R) <$ a small threshold both use their Taylor series.

**Accuracy** against the exact orientation average (`ff_cylinder`): the long-cylinder form is better than
$7\cdot10^{-4}$ ($L/R = 10$) and $1.3\cdot10^{-4}$ ($L/R = 20$) for $qR < 3$; up to $qR = 30$ it deviates by up to 8 %
($L/R = 20$), 0.8 % ($L/R = 50$) and 0.1 % ($L/R = 100$) in the minima. The flat form is better than $3\cdot10^{-5}$ for
$qL < 1$ and $R/L \ge 5$.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(2, [20.0, 400.0])),
    variants={"ff_flatcylinder": "Porod approximation for flat cylinders",
              "ff_porodcylinder": "Porod cylinder (long/flat by aspect ratio)",
              "ff_porodcylinder_v2": "Porod cylinder with L = ν R"},
    history=["2026-11-24: flatcylinder had _f and _v swapped (the amplitude returned the volume) (C fixed)."],
    refs=[POROD48], kw=["form factor", "cylinder", "approximation"],
    extra_plots=[("cmp", "Long-cylinder approximation and exact cylinder (ff_cylinder), R = 2, L = 100 nm.",
                  curves([("ff_longcylinder", "long cylinder (Porod)", None),
                          ("ff_cylinder", "exact (ff_cylinder)", lambda p: [p[0], 0.0, p[2], p[3]])],
                         np.logspace(-3, np.log10(5.0), 300), _Q, r"$I(q)$"), (5.2, 3.2))],
    see=["ff_cylinder", "ff_rod", "ff_disc"]))

SHEETS.append(mk(
    "ff_ellcylshell1", "Core-shell cylinder with elliptical or circular cross section",
    "Randomly oriented cylinder with an elliptical core (semi-axes R, εR) and a shell of thickness t on the mantle "
    "only (ellcylshell1) or also on both end caps (ellcylshell2); cylshell1/2 are the circular versions (ε = 1).",
    {0: ("R: core semi-axis", "nm", "[0, ∞)"), 1: ("t: shell thickness", "nm", "[0, ∞)"),
     2: ("ε: axis ratio of the core ellipse", "–", "(0, ∞)"), 3: ("L: core length", "nm", "[0, ∞)"),
     4: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
     5: ("η_shell: scattering length density of the shell", "nm⁻²", "ℝ"),
     6: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
With $\kappa = 0$ (type 1, mantle only) or $\kappa = 1$ (type 2, caps too), $\Lambda(u) = 2J_1(u)/u$ and
$r(\varphi) = \sqrt{a^2\sin^2\varphi + b^2\cos^2\varphi}$ for the semi-axes $(a, b)$:

$$
A = \pi\varepsilon R^2L(\eta_c-\eta_{sh})\,j_0\big(\tfrac{qL}{2}\cos\alpha\big)\Lambda(qr_{\rm in}\sin\alpha)
 + \pi(R+t)(\varepsilon R+t)(L+2\kappa t)(\eta_{sh}-\eta_{\rm sol})\,j_0\big(q(\tfrac L2+\kappa t)\cos\alpha\big)\Lambda(qr_{\rm out}\sin\alpha),
$$

$$
P(q) = \frac{2}{\pi}\int_0^{\pi/2}\mathrm d\varphi\int_0^{\pi/2}A^2\sin\alpha\,\mathrm d\alpha .
$$

`ff_cylshell1` and `ff_cylshell2` are the same with ε = 1 (the ε parameter is ignored).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [0.5, 2.0])),
    variants={"ff_ellcylshell2": "Elliptical core-shell cylinder with shell on the caps",
              "ff_cylshell1": "Core-shell cylinder (shell on the mantle)",
              "ff_cylshell2": "Core-shell cylinder (shell on mantle and caps)"},
    history=["2026-11-24: ellcylshell with ε ≠ 1 was ~1/(4π) too small (double weighting); the type-2 volumes "
             "omitted the caps (C fixed)."],
    refs=[PEDERSEN], kw=["form factor", "cylinder", "core-shell", "elliptical"],
    see=["ff_cylinder", "ff_longcylshell", "ff_pcs_ellcylsh"]))

SHEETS.append(mk(
    "ff_longcylshell", "Long core-shell cylinder (decoupling approximation)",
    "Long core-shell cylinder as the product of the circular core-shell cross-section factor and the form factor of "
    "a thin rod of length L.",
    {0: ("R: core radius", "nm", "[0, ∞)"), 1: ("t: shell thickness", "nm", "[0, ∞)"),
     2: ("L: length", "nm", "[0, ∞)"), 3: ("η_core", "nm⁻²", "ℝ"), 4: ("η_shell", "nm⁻²", "ℝ"),
     5: ("η_solv", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \Big[\pi R^2(\eta_c-\eta_{sh})\Lambda(qR) + \pi(R+t)^2(\eta_{sh}-\eta_{\rm solv})\Lambda(q(R+t))\Big]^2
L^2\Big[\frac{2\,\mathrm{Si}(qL)}{qL} - \Big(\frac{\sin(qL/2)}{qL/2}\Big)^2\Big],
$$

valid for $L \gg R + t$.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(1, [0.0, 4.0])),
    refs=[PEDERSEN], kw=["form factor", "cylinder", "core-shell", "thin objects"],
    see=["ff_ellcylshell1", "ff_pcs_ellcylsh"]))

SHEETS.append(mk(
    "ff_torus", "Torus with shell",
    "Randomly oriented ring torus (major radius R, tube radius a) with a shell Δa around the tube and a height "
    "scale factor ν (elliptical tube cross section).",
    {0: ("R: major radius (centre of the tube)", "nm", "[0, ∞)"), 1: ("a: tube radius of the core", "nm", "[0, ∞)"),
     2: ("Δa: shell thickness", "nm", "[0, ∞)"), 3: ("ν: height scale of the tube cross section", "–", "(0, ∞)"),
     4: ("η_c: scattering length density of the core", "nm⁻²", "ℝ"),
     5: ("η_sh: scattering length density of the shell", "nm⁻²", "ℝ"),
     6: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
For a tube radius $a$ the amplitude at the angle θ between q and the torus axis is

$$
K(\theta; a) = \int 4\pi r\gamma(r)\,J_0(qr\sin\theta)\,j_0\big(q\gamma(r)\cos\theta\big)\,\mathrm dr,\qquad
\gamma = \nu\sqrt{a^2 - (r-R)^2},\ r \ge 0,
$$

$A = (\eta_{sh}-\eta_{sol})K(a+\Delta a) + (\eta_c-\eta_{sh})K(a)$ and $P = \int_0^{\pi/2}A^2\sin\theta\,\mathrm d\theta$.
For $a > R$ (horn/spindle torus) only $r \ge 0$ counts.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [1.5, 6.0])),
    history=["2026-11-24: the core integral started at R − a < 0 for a > R (C fixed)."],
    refs=[], kw=["form factor", "torus", "ring"], see=["ff_cylinder"]))

SHEETS.append(mk(
    "ff_alignedcylshell", "Aligned core-shell cylinder",
    "Core-shell cylinder with a fixed orientation in the lab frame (2D detector pattern), e.g. rods aligned by "
    "flow or a field.",
    {0: ("R: core radius", "nm", "[0, ∞)"), 1: ("t: shell thickness", "nm", "[0, ∞)"), 2: ("unused", "–", ""),
     3: ("L: length", "nm", "[0, ∞)"), 4: ("η_core", "nm⁻²", "ℝ"), 5: ("η_shell", "nm⁻²", "ℝ"),
     6: ("η_solv", "nm⁻²", "ℝ"), 7: ("ψ: direction of q on the detector", "deg", "ℝ"),
     8: ("θ: polar angle of the axis from the detector y axis (beam along z)", "deg", "ℝ"),
     9: ("φ: azimuth of the axis", "deg", "ℝ")},
    r"""
The cylinder axis is $\hat{\mathbf u} = (\sin\theta\cos\varphi, \cos\theta, \sin\theta\sin\varphi)$ and
$\mathbf Q = q(\cos\psi, \sin\psi, 0)$, so $\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\cos\theta$. Then

$$
I(q,\psi) = \Big[\pi R^2L(\eta_c-\eta_{sh})\,j_0\big(\tfrac{qL}{2}\cos\gamma\big)\Lambda(qR\sin\gamma)
 + \pi(R+t)^2L(\eta_{sh}-\eta_{\rm solv})\,j_0\big(\tfrac{qL}{2}\cos\gamma\big)\Lambda(q(R+t)\sin\gamma)\Big]^2 .
$$

θ = 90°, φ = 0 puts the axis along the detector x axis (streak along y).
""",
    Plot(kind="2d", qmax=1.0, maps=[("θ = 90°, φ = 0°", {8: 90.0, 9: 0.0}), ("θ = 45°, φ = 0°", {8: 45.0, 9: 0.0})]),
    refs=[], kw=["form factor", "cylinder", "oriented", "2D"],
    see=["ff_cylinder_opo", "ff_sheared_cylinders__maier_saupe_"]))

SHEETS.append(mk(
    "ff_capped_cylinder", "Cylinder with spherical end caps",
    "Randomly oriented cylinder (radius R, length L) with spherical caps whose centres lie at the distance h beyond "
    "the ends (h = 0: hemispheres, h < 0: lens-shaped caps), with log-normal distributions of R and L; "
    "e.g. rod-like micelles or nanorods with rounded ends.",
    {0: ("r: cylinder radius (median)", "nm", "(0, ∞)"), 1: ("σ_r: width of the log-normal of r", "–", "(0, ∞)"),
     2: ("h: distance of the cap centres from the cylinder ends (cap radius √(h² + r²))", "nm", "ℝ"),
     3: ("unused", "–", ""), 4: ("L: cylinder length (median)", "nm", "[0, ∞)"),
     5: ("σ_L: width of the log-normal of L", "–", "(0, ∞)"), 6: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
With the cap radius $R_c = \sqrt{h^2 + r^2}$ and the angle α between q and the axis (Kaya 2004),

$$
A = \pi r^2L\,j_0\big(\tfrac{qL}{2}\cos\alpha\big)\Lambda(qr\sin\alpha)
 + 4\pi R_c^3\int_{-h/R_c}^{1}\cos\big[q\cos\alpha\,(R_ct + h + L/2)\big](1-t^2)\,
 \frac{J_1\big(qR_c\sin\alpha\sqrt{1-t^2}\big)}{qR_c\sin\alpha\sqrt{1-t^2}}\,\mathrm dt,
$$

$I = \eta^2\langle\int_0^1 A^2\,\mathrm d\cos\alpha\rangle_{r,L}$. As in the C code, only the cylinder radius is
distributed; the caps keep the radius $R_c$ of the median r. The log-normal averages use 48-point Gauss–Hermite
quadrature in ln r and ln L, the orientation and the cap integral Gauss–Legendre rules (C and port).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [-5.0, 5.0])),
    notes=["The port requires σ_r, σ_L > 0 as the C code (log-normal integration)."],
    history=[("2026-12-23 (C): Gauss–Hermite / Gauss–Legendre rules as in the port instead of sasfit_cubature over "
              "the truncated ranges of find_LogNorm_int_range (which took minutes per q); C and port agree to 10⁻⁹.")],
    refs=[KAYA04], kw=["form factor", "cylinder", "capped", "micelle"],
    see=["ff_cylinder", "ff_rodlike_micelle_plusprism"]))

SHEETS.append(mk(
    "ff_paracryst_hex_cyl_perp", "2D hexagonal paracrystal of cylinders",
    "Scattering of a bundle of parallel cylinders on a distorted 2D hexagonal lattice (paracrystal), with q "
    "perpendicular to the axes; the _rnd version approximates random orientation with the thin-rod factor.",
    {0: ("R: mean cylinder radius", "nm", "(0, ∞)"),
     1: ("ΔR/R: relative width of the Gaussian radius distribution", "–", "[0, ∞)"),
     2: ("unused", "–", ""), 3: ("unused", "–", ""), 4: ("a: lattice constant", "nm", "(0, ∞)"),
     5: ("Δa/a: relative paracrystalline distortion", "–", "(0, ∞)"),
     6: ("version: ≤ 0 clamps q below q₀(a) (C behaviour), > 0 uses the actual q", "–", "")},
    r"""
$$
I_\perp(q) = \langle F^2\rangle + \langle F\rangle^2\big(Z(q) - 1\big),\qquad F = \pi R^2\,\frac{2J_1(qR)}{qR}
$$

averaged over a Gaussian distribution of R (σ = R·ΔR/R, truncated at 0), with the orientation-averaged lattice
factor of the 2D paracrystal

$$
Z(q) = \frac1\pi\int_0^\pi Z_1Z_2\,\mathrm d\psi,\qquad
Z_i = \frac{1 - F_d^2}{1 - 2F_d\cos x_i + F_d^2},\quad F_d = e^{-\frac12\Delta^2(x_1^2+x_2^2)},
$$

$x_1 = -aq\cos(\psi - \pi/6)$, $x_2 = aq\sin\psi$, Δ = Δa/a. For version ≤ 0 the C code evaluates Z at
$q_0 = 7.061\cdot10^{-5}a^2 - 0.007413a + 0.2465$ when $q < q_0$ (an empirical low-q cut).
`ff_paracryst_hex_cyl_rnd` (p[7] = L, p[8] = σ_L) returns $I_\perp(q)\,P'_{\rm rod}(q)$ with the log-normal thin-rod
factor.
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(5, [0.05, 0.2]), params={6: 1.0}),
    variants={"ff_paracryst_hex_cyl_rnd": "2D hexagonal paracrystal of cylinders, random orientation"},
    notes=["The main plot uses version = 1 (no low-q clamp).",
           "Without lattice order (Z = 1) I_⊥ is the cross-section factor ff_pcs_homogeneouscyl with unit contrast.",
           "The q₀(a) clamp of the C code is empirical (units of q in nm⁻¹ assumed by the polynomial)."],
    history=[("2026-12-24 (C and port): the cylinder amplitude was πR²J₁(qR)/(qR), half the cross-section amplitude "
              "πR²·2J₁(qR)/(qR), so the intensity was 4 times too small (also the SASfit manual gave this amplitude).")],
    refs=[HOSEMANN62], kw=["form factor", "paracrystal", "hexagonal", "cylinder bundle"],
    see=["ff_cylinder", "sq_paracrystal_1d_random"]))

SHEETS.append(mk(
    "ff_parallelepiped_abc", "Parallelepiped (rectangular box)",
    "Randomly oriented rectangular parallelepiped with edges A, B, C; the variants abc1, abc2, abc3 add a log-normal "
    "distribution of the scale of one, two or all three edges.",
    {0: ("A: edge length (abc1–3: median ν·a)", "nm", "[0, ∞)"), 1: ("B: edge length (abc2, abc3: median ν·b)", "nm", "[0, ∞)"),
     2: ("C: edge length (abc3: median ν·c)", "nm", "[0, ∞)"),
     3: ("σ: width of the log-normal scale distribution (unused for abc)", "–", "[0, ∞)"),
     4: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \eta^2(ABC)^2\Big\langle\Big[j_0\big(\tfrac{qA}{2}\sin\theta\cos\varphi\big)\,
j_0\big(\tfrac{qB}{2}\sin\theta\sin\varphi\big)\,j_0\big(\tfrac{qC}{2}\cos\theta\big)\Big]^2\Big\rangle_{\theta,\varphi}
$$

(Mittelbach & Porod). In `ff_parallelepiped_abcN` the first N edges are multiplied by a common factor ν with a
log-normal distribution (median 1, width σ, Gauss–Hermite in ln ν).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(2, [10.0, 100.0])),
    variants={"ff_parallelepiped_abc1": "Parallelepiped, one edge distributed",
              "ff_parallelepiped_abc2": "Parallelepiped, two edges distributed",
              "ff_parallelepiped_abc3": "Parallelepiped, all edges distributed"},
    refs=[MITTELBACH61], kw=["form factor", "parallelepiped", "box"],
    see=["ff_parallelepiped_opo", "ff_hexahedra__opo_random_"]))
