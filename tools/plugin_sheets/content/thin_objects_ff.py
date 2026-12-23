"""Sheets of the form factors of the plugin thin_objects (18 functions): cross-section factors Pcs(q) and thin
objects P(q) = Pcs(q) P'(q). Port: pysasfit.studio.ports.thin_objects."""

import numpy as np

from ..model import Plot
from .common import PEDERSEN, curves, mk

SHEETS = []

_LN = r"""
**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.
"""
_DECOUPLE = r"""
**Decoupling.** For objects whose thickness is small compared with their other dimensions,
$P(q) \approx P_{cs}(q)\,P'(q)$ (Pedersen 1997): the cross-section factor $P_{cs}$ (per unit length or area) times
the form factor $P'$ of the infinitely thin object (line, disc, shell); see the structure-factor slot functions
{ref}`sq_p__q___rod`, {ref}`sq_p__q___thin_disc`, {ref}`sq_p__q___thin_ellipsoidal_shell` and
{ref}`sq_p__q___thin_hollow_cylinder`.
"""

SHEETS.append(mk(
    "ff_pcs_ellcylsh", "Elliptical core-shell cross section; thin rods and worms with this cross section",
    "Cross-section factor P_cs(q) of a long cylinder with an elliptical core-shell cross section, and the complete "
    "form factors of a thin rod and of worm-like chains (Pedersen–Schurtenberger, Kholodenko) with this cross "
    "section.",
    {0: ("R₀: core semi-axis (median)", "nm", "[0, ∞)"), 1: ("σ_R0: width of the log-normal of R", "–", "[0, ∞)"),
     2: ("ε: axis ratio of the core ellipse (semi-axes R, εR)", "–", "(0, ∞)"),
     3: ("t₀: shell thickness (median)", "nm", "[0, ∞)"), 4: ("σ_t0: width of the log-normal of t", "–", "[0, ∞)"),
     5: ("unused (rod: L₀; worms: see the variants)", "–", ""), 6: ("unused", "–", ""),
     7: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
     8: ("η_shell: scattering length density of the shell", "nm⁻²", "ℝ"),
     9: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
A(q,\alpha) = \pi\varepsilon R^2(\eta_c - \eta_{sh})\,\Lambda(qr_{\rm in}) + \pi(R+t)(\varepsilon R+t)(\eta_{sh} - \eta_{\rm solv})\,\Lambda(qr_{\rm out}),
\qquad \Lambda(u) = \frac{2J_1(u)}{u},
$$

with $r(\alpha) = \sqrt{a^2\sin^2\alpha + b^2\cos^2\alpha}$ for the semi-axes $(a, b)$ of the inner $(R, \varepsilon R)$
and outer $(R+t, \varepsilon R+t)$ ellipse; $P_{cs} = \frac{2}{\pi}\int_0^{\pi/2}\langle A^2\rangle\,\mathrm d\alpha$
averaged over the log-normal R and t.

**Rod** (`ff_rod_sd_ellcylsh`, p[5] = L₀, p[6] = σ_L0, contrasts at p[8..10]):
$I = P_{cs}(q)\,\big\langle L^2\big[\frac{2\,\mathrm{Si}(qL)}{qL} - \big(\frac{\sin(qL/2)}{qL/2}\big)^2\big]\big\rangle_L$.

**Worms** (`ff_worm_ps1_sd_ellcylsh`, `_ps2_`, `_ps3_`, `ff_worm_kholodenko_sd_ellcylsh`: Kuhn length $l_b$,
contour length L; ps1 has an excluded-volume switch): $I = P_{cs}(q)\,L^2S(q)$ with the worm-like chain $S(q)$ of
{ref}`ff_worms_ps1_`, {ref}`ff_worms_ps2_`, {ref}`ff_worms_ps3_` or {ref}`ff_kholodenko_worm`. $I(0) = (\Delta\eta AL)^2$.
""" + _LN + _DECOUPLE,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [0.5, 3.0])),
    variants={"ff_rod_sd_ellcylsh": "Thin rod with an elliptical core-shell cross section",
              "ff_worm_ps1_sd_ellcylsh": "Worm (Pedersen–Schurtenberger 1) with elliptical core-shell cross section",
              "ff_worm_ps2_sd_ellcylsh": "Worm (Pedersen–Schurtenberger 2) with elliptical core-shell cross section",
              "ff_worm_ps3_sd_ellcylsh": "Worm (Pedersen–Schurtenberger 3) with elliptical core-shell cross section",
              "ff_worm_kholodenko_sd_ellcylsh": "Kholodenko worm with elliptical core-shell cross section"},
    history=["2026-11-24: P_cs for ε ≠ 1 was not divided by π/2; the worm variants passed their own parameter vector "
             "to P_cs (methods 1–3 read l_b as σ_t, Kholodenko read the contrasts one place too early) (C fixed)."],
    refs=[PEDERSEN], kw=["form factor", "cross section", "thin objects", "worm-like"],
    extra_plots=[("objects", "Rod (L = 100 nm) and worms (l_b = 20 nm, L = 500 nm) with the default cross section.",
                  curves([("ff_rod_sd_ellcylsh", "rod", None), ("ff_worm_ps1_sd_ellcylsh", "worm ps1", None),
                          ("ff_worm_ps3_sd_ellcylsh", "worm ps3", None),
                          ("ff_worm_kholodenko_sd_ellcylsh", "Kholodenko", None)],
                         np.logspace(-3, np.log10(5.0), 250), r"$q$ [nm$^{-1}$]", r"$I(q)$"), (5.2, 3.2))],
    see=["ff_pcs_homogeneouscyl", "sq_p__q___rod", "ff_worms_ps3_"]))

SHEETS.append(mk(
    "ff_pcs_homogeneouscyl", "Cross section of a homogeneous cylinder",
    "Cross-section factor P_cs(q) of a long homogeneous cylinder with a log-normal radius, for the decoupling "
    "approximation of rods and worms.",
    {0: ("R: radius (median)", "nm", "[0, ∞)"), 1: ("σ_R: width of the log-normal", "–", "[0, ∞)"),
     **{i: ("unused", "–", "") for i in range(2, 7)}, 7: ("η_core: scattering length density", "nm⁻²", "ℝ"),
     8: ("unused", "–", ""), 9: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
P_{cs}(q) = \Big\langle\Big(\pi R^2(\eta_{\rm core} - \eta_{\rm sol})\,\frac{2J_1(qR)}{qR}\Big)^2\Big\rangle_R,
$$

per unit length; $P_{cs} \propto q^{-3}$ at high q (times $q^{-1}$ of the rod: Porod $q^{-4}$).
""" + _LN + _DECOUPLE,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [0.1, 0.3])),
    refs=[PEDERSEN], kw=["form factor", "cross section", "thin objects", "cylinder"],
    see=["ff_pcs_ellcylsh", "ff_pcs_homogeneousplate"]))

_PLANAR_CMP = curves([("ff_pcs_homogeneousplate", "homogeneous plate", None),
                      ("ff_pcs_layeredcentrosymmetricxs", "layered (core + shells)", None),
                      ("ff_pcs_bilayergauss", "Gaussian bilayer", None),
                      ("ff_pcs_twoinfinitelythinlayers", "two thin layers (P_cs(0) = 1)", None)],
                     np.logspace(-2, np.log10(5.0), 300), r"$q$ [nm$^{-1}$]", r"$P_{cs}(q)$")
SHEETS.append(mk(
    "ff_pcs_homogeneousplate", "Planar cross sections: plate, layered, Gaussian bilayer, two thin layers",
    "Cross-section factors P_cs(q) of planar layers (per unit area): homogeneous plate, a centrosymmetric "
    "core-shell layer, a bilayer of Gaussian head and tail profiles, and two infinitely thin layers; for vesicles, "
    "discs and lamellae in the decoupling approximation.",
    {0: ("t: thickness (median)", "nm", "[0, ∞)"), 1: ("σ_t: width of the log-normal of t", "–", "[0, ∞)"),
     2: ("unused", "–", ""), 3: ("unused", "–", ""),
     4: ("η_L: scattering length density of the layer", "nm⁻²", "ℝ"),
     5: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
**Homogeneous plate:** $P_{cs} = (\eta_L - \eta_{\rm solv})^2\big\langle t^2j_0(qt/2)^2\big\rangle_t$
(σ_t ≤ 10⁻⁶: monodisperse).

**Layered centrosymmetric** (`ff_pcs_layeredcentrosymmetricxs`: core thickness $L_c$, shell thickness $L_{sh}$ on
both sides, widths, $\eta_{Lc}$, $\eta_{Lsh}$, $\eta_{\rm solv}$):
$P_{cs} = \big\langle\big[(\eta_{sh}-\eta_{\rm solv})(L_c+2L_{sh})\,j_0\big(\tfrac{q(L_c+2L_{sh})}{2}\big) - (\eta_{sh}-\eta_c)L_c\,j_0\big(\tfrac{qL_c}{2}\big)\big]^2\big\rangle$.

**Gaussian bilayer** (`ff_pcs_bilayergauss`: σ_core, b_core, σ_out, b_out, D, σ_D): a Gaussian core profile and two
Gaussian head groups at ±νD/2,
$P_{cs} = \big\langle\big(\sqrt{2\pi}\sigma_cb_ce^{-q^2\sigma_c^2/2} + 2\sqrt{2\pi}\sigma_ob_oe^{-q^2\sigma_o^2/2}\cos(qD\nu/2)\big)^2\big\rangle_\nu$,
ν log-normal with median 1 and width σ_D.

**Two infinitely thin layers** (`ff_pcs_twoinfinitelythinlayers`: t, σ_t): $P_{cs} = \langle\cos^2(qt/2)\rangle_t$,
normalised to $P_{cs}(0) = 1$.

$j_0(x) = \sin x/x$.
""" + _LN + _DECOUPLE,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [0.1, 0.3])),
    variants={"ff_pcs_layeredcentrosymmetricxs": "Planar cross section, centrosymmetric core-shell layer",
              "ff_pcs_bilayergauss": "Planar cross section, Gaussian bilayer",
              "ff_pcs_twoinfinitelythinlayers": "Planar cross section, two infinitely thin layers"},
    history=["2026-11-24: Pcs:BilayerGauss used an uninitialised parameter structure for the log-normal and had no "
             "amplitude (C fixed)."],
    refs=[PEDERSEN], kw=["form factor", "cross section", "thin objects", "planar", "bilayer"],
    extra_plots=[("cmp", "The four planar cross sections with their default parameters.", _PLANAR_CMP, (5.2, 3.2))],
    see=["ff_disc_sd_homoxs", "ff_ellsh_sd_homoxs", "ff_pcs_plate_chains_rw_"]))

SHEETS.append(mk(
    "ff_pcs_plate_chains_rw_", "Planar layer with grafted Gaussian chains (cross section)",
    "Cross-section factor of a planar core layer with Gaussian chains grafted on both sides (planar block copolymer "
    "micelle / brush, Pedersen's model), per unit area.",
    {0: ("L_core: core thickness", "nm", "[0, ∞)"), 1: ("n_agg: chains per unit area", "nm⁻²", "(0, ∞)"),
     2: ("V_brush: volume of one chain", "nm³", "[0, ∞)"),
     3: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
     4: ("η_brush: scattering length density of the chains", "nm⁻²", "ℝ"),
     5: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ"),
     6: ("x_solv,core: solvent fraction in the core", "–", "[0, 1)"),
     7: ("R_g: radius of gyration of a chain", "nm", "(0, ∞)"),
     8: ("d: distance of the chain centres from the surface in units of R_g (≈ 1)", "–", "ℝ")},
    r"""
With $\beta_s = V_c(\eta_c - \eta_{\rm solv})$, $V_c = L_c(1-x_{\rm solv})/n_{\rm agg}$ (core volume per chain),
$\beta_c = V_{\rm brush}(\eta_{\rm brush} - \eta_{\rm solv})$, the Debye function $P_c$, the chain amplitude
$\psi = (1 - e^{-q^2R_g^2})/(q^2R_g^2)$, $F_s = j_0(qL_c/2)$ and $c = \cos\big(q(L_c/2 + dR_g)\big)$:

$$
I = \frac{1}{S^2}\Big[N^2\beta_s^2F_s^2 + N\beta_c^2P_c + N(N-1)\beta_c^2\psi^2c^2 + 2N^2\beta_s\beta_c\psi F_sc\Big],
$$

for $N = Sn_{\rm agg}$ chains on a reference area $S = \pi(100\max(L_c, 1))^2$ (as in the C code), i.e. per unit
area.
""" + _DECOUPLE,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(7, [1.0, 4.0])),
    notes=["The reference area enters through the N(N−1) term only; for N ≫ 1 the result is independent of it."],
    refs=[PEDERSEN], kw=["form factor", "cross section", "thin objects", "planar", "brush"],
    see=["ff_pcs_homogeneousplate"]))

SHEETS.append(mk(
    "ff_disc_sd_homoxs", "Thin disc with homogeneous or Gaussian-bilayer cross section",
    "Form factor of a thin disc (radius R with log-normal distribution) as P_cs · P'_disc: with a homogeneous plate "
    "cross section, or with the Gaussian bilayer cross section (ff_disc_sd_bilayergauss); bicelles, clay platelets, "
    "lipid discs.",
    {0: ("t: thickness (median)", "nm", "[0, ∞)"), 1: ("σ_t: width of the log-normal of t", "–", "[0, ∞)"),
     2: ("R₀: disc radius (median)", "nm", "[0, ∞)"), 3: ("σ_R0: width of the log-normal of R", "–", "[0, ∞)"),
     4: ("unused", "–", ""), 5: ("unused", "–", ""),
     6: ("η_l: scattering length density of the layer", "nm⁻²", "ℝ"),
     7: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = P_{cs}(q)\,\Big\langle(\pi R^2)^2\,\frac{2}{(qR)^2}\Big(1 - \frac{J_1(2qR)}{qR}\Big)\Big\rangle_R,
$$

the thin-disc factor (series below $qR = 0.1$), with $P_{cs}$ of the homogeneous plate
({ref}`ff_pcs_homogeneousplate`). In `ff_disc_sd_bilayergauss`, p[6..9] are σ_out, b_out, σ_core, b_core of the
Gaussian bilayer, with D = t and σ_D = σ_t.
""" + _LN,
    Plot(kind="ff", q=(1e-3, 5.0), vary=(2, [20.0, 200.0])),
    variants={"ff_disc_sd_bilayergauss": "Thin disc with Gaussian-bilayer cross section"},
    history=["2026-11-24: P'_disc was 0/0 at q = 0 and lost digits at small qR; ff_disc_sd_homoxs used R₀/2 as the "
             "radius (C fixed)."],
    refs=[PEDERSEN], kw=["form factor", "thin objects", "disc", "bilayer"],
    see=["sq_p__q___thin_disc", "ff_pcs_homogeneousplate", "ff_ellsh_sd_homoxs"]))

SHEETS.append(mk(
    "ff_ellsh_sd_homoxs", "Thin spheroidal shell (vesicle) with homogeneous or Gaussian-bilayer cross section",
    "Form factor of a thin closed spheroidal shell (semi-axes R, R, εR; log-normal R) as P_cs · P': unilamellar "
    "vesicles of spherical (ε = 1) or spheroidal shape, with a homogeneous or Gaussian-bilayer membrane profile.",
    {0: ("t: thickness (median)", "nm", "[0, ∞)"), 1: ("σ_t: width of the log-normal of t", "–", "[0, ∞)"),
     2: ("R₀: equatorial radius (median)", "nm", "[0, ∞)"), 3: ("σ_R0: width of the log-normal of R", "–", "[0, ∞)"),
     4: ("ε: axis ratio of the spheroid", "–", "(0, ∞)"), 5: ("unused", "–", ""),
     6: ("η_l: scattering length density of the layer", "nm⁻²", "ℝ"),
     7: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = P_{cs}(q)\,\Big\langle\int_0^1 F(q,\alpha)^2\,\mathrm d\cos\alpha\Big\rangle_R,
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
(the normal thickness of the $(R+t, \varepsilon R+t)$ shell is slightly below $t$ between pole and equator).

$P_{cs}$ of the homogeneous plate or (`ff_ellsh_sd_bilayergauss`, p[6..9] = σ_out, b_out, σ_core, b_core) of the
Gaussian bilayer. For a thin homogeneous layer the function equals {ref}`ff_ellipsoidal_shell_0` (core and solvent
alike) to $O(t/R)$. The volume function returns ⟨V'⟩ t.
""" + _LN,
    Plot(kind="ff", q=(1e-3, 5.0), vary=(4, [0.5, 2.0])),
    variants={"ff_ellsh_sd_bilayergauss": "Thin spheroidal shell with Gaussian-bilayer cross section"},
    history=["2026-11-24: the bilayer version had amplitude 0 and a volume (4πR₀/3)³e^{9σ²/2}; the homogeneous version "
             "had volume 0 (C fixed).",
             ("2026-12-23 (C and port): the amplitude was S j₀(q r(α)) (the thin limit of a scaled shell, up to a factor "
              "2 off ff_ellipsoidal_shell_0 near the minima for ε ≠ 1) with a wrong surface S (−35 % … +28 %); now the "
              "thin limit of ff_ellipsoidal_shell_0, volume ⟨V'⟩ t. Same change in libsasfit EllSh+SD+homoXS.")],
    refs=[PEDERSEN], kw=["form factor", "thin objects", "vesicle", "bilayer"],
    see=["sq_p__q___thin_ellipsoidal_shell", "ff_cylsh_sd_homoxs", "ff_disc_sd_homoxs"]))

SHEETS.append(mk(
    "ff_cylsh_sd_homoxs", "Thin closed cylindrical shell with homogeneous or Gaussian-bilayer cross section",
    "Form factor of a thin closed cylindrical shell (radius R, height H, both log-normal) as P_cs · P': tubular "
    "vesicles or capsules with a membrane of homogeneous or Gaussian-bilayer profile.",
    {0: ("t: thickness (median)", "nm", "[0, ∞)"), 1: ("σ_t: width of the log-normal of t", "–", "[0, ∞)"),
     2: ("R: radius (median)", "nm", "[0, ∞)"), 3: ("σ_R: width of the log-normal of R", "–", "[0, ∞)"),
     4: ("H: height (median)", "nm", "[0, ∞)"), 5: ("σ_H: width of the log-normal of H", "–", "[0, ∞)"),
     6: ("η_l: scattering length density of the layer", "nm⁻²", "ℝ"),
     7: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
P'(q) = \Big\langle\int_0^1\Big(2\pi R^2\Lambda(qR\sin\alpha)\cos\big(\tfrac{qH}{2}\cos\alpha\big)
 + 2\pi RH\,J_0(qR\sin\alpha)\,j_0\big(\tfrac{qH}{2}\cos\alpha\big)\Big)^2\mathrm d\cos\alpha\Big\rangle_{R,H},
$$

(end caps plus mantle, $\Lambda(u) = 2J_1(u)/u$), $I = P_{cs}P'$ with $P_{cs}$ of the homogeneous plate or
(`ff_cylsh_sd_bilayergauss`, p[6..9] = σ_out, b_out, σ_core, b_core) of the Gaussian bilayer.
""" + _LN,
    Plot(kind="ff", q=(1e-3, 5.0), vary=(4, [50.0, 400.0])),
    variants={"ff_cylsh_sd_bilayergauss": "Thin closed cylindrical shell with Gaussian-bilayer cross section"},
    notes=["The C functions have no amplitude and no volume function."],
    refs=[PEDERSEN], kw=["form factor", "thin objects", "tube", "bilayer"],
    see=["sq_p__q___thin_hollow_cylinder", "ff_ellsh_sd_homoxs"]))
