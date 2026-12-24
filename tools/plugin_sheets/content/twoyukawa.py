"""Sheets of the plugin twoyukawa: hard spheres with one or two Yukawa tails in the mean spherical approximation
(MSA), the two-Yukawa pair potential and the pair correlation function g(r) of the two-Yukawa MSA."""

import math
from functools import partial

import numpy as np

from .. import sketches
from ..model import P, Pair, Plot, Ref, Sheet
from .common import SASFIT

HOYE77 = Ref("Høye, J. S. & Blum, L. (1977). Solution of the Yukawa closure of the Ornstein–Zernike equation. "
             "J. Stat. Phys. 16, 399–413.")
HP81 = Ref("Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, "
           "109–118.", doi="10.1080/00268978100100091")
LCC05 = Ref("Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, "
            "044507.")
BAXTER70 = Ref("Baxter, R. J. (1970). Ornstein–Zernike relation and Percus–Yevick approximation for fluid mixtures. "
               "J. Chem. Phys. 52, 4559–4562.", doi="10.1063/1.1673684")
SASVIEW_2Y = Ref("SasView model two_yukawa (sasmodels 1.0.8 and later), with the test values of the MatLab code TYSQ22 "
                 "of Y. Liu.", url="https://www.sasview.org/docs/user/models/two_yukawa.html")

_R = P("radius of the hard core; contact distance σ = 2R", "nm")
_PHI = P("volume fraction of the particles (used if molarity = 0)", "–", "[0, 1)")
_MOL = P("particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴ (R in nm)", "mol/l", "[0, ∞)")
_K = P("strength K in k_BT, U(σ⁺)/k_BT = −K: K > 0 attraction, K < 0 repulsion", "k_BT", "ℝ, |K| ≥ 10⁻⁴")
_L = P("range λ in units of σ = 2R; Z = 1/λ is the reduced inverse screening length", "σ", "(0, ∞)")

PARAMS_2Y = {0: _R,
             1: P("strength K₁ in k_BT of the first Yukawa term (K > 0 attraction, K < 0 repulsion)", "k_BT"),
             2: P("range λ₁ of the first term in units of σ = 2R; Z₁ = 1/λ₁", "σ", "(0, ∞)"),
             3: P("strength K₂ in k_BT of the second Yukawa term", "k_BT"),
             4: P("range λ₂ of the second term in units of σ; Z₂ = 1/λ₂", "σ", "(0, ∞), λ₂ ≠ λ₁"),
             5: _PHI, 6: _MOL}


def _phi(p, i_phi=5, i_mol=6):
    if p[i_mol] > 0:
        return 4.0 / 3.0 * math.pi * p[0] ** 3 * 6.02214199e23 * p[i_mol] * 1e-24
    return abs(p[i_phi])


def _n(p, i_phi=5, i_mol=6):
    return _phi(p, i_phi, i_mol) / (4.0 / 3.0 * math.pi * p[0] ** 3)


def _yukawa(r, sigma, terms):
    """U/kT = sum -K exp(-Z (x-1))/x for x = r/sigma >= 1, inf inside the core."""
    x = np.asarray(r, float) / sigma
    xs = np.where(x < 1, 1.0, x)
    u = sum(-K * np.exp(-(xs - 1) / lam) / xs for K, lam in terms)
    return np.where(x < 1, np.inf, u)


def _pair_2y(sq="", density=True):
    return Pair(
        potential=lambda r, p: _yukawa(r, 2 * p[0], [(p[1], p[2]), (p[3], p[4])]),
        rmax=lambda p: max(3.0, 1.0 + 5.0 * max(p[2], p[4])) * 2 * p[0],
        density=_n if density else None,
        core=lambda p: 2 * p[0],
        sq=sq,
    )


def _halos_2y(p):
    out = []
    for K, lam in ((p[1], p[2]), (p[3], p[4])):
        out.append((p[0] * (1 + lam), "well" if K > 0 else "shoulder"))
    return out


_SKETCH_2Y = partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: _phi(p), halos=_halos_2y,
                     labels=lambda p: [(p[0], "R"), (p[0] * (1 + p[4]), "R(1+λ₂)")],
                     note="blue: attraction, orange: repulsion (range λ)")  # fmt: skip

MSA = r"""
**Mean spherical approximation.** The Ornstein–Zernike equation is closed by $g(r) = 0$ for $r < \sigma$ and
$c(r) = -U(r)/k_BT$ for $r > \sigma$. For hard spheres with Yukawa tails it has an analytic solution by Baxter's
factorisation (Høye & Blum 1977); with $k = q\sigma$ the structure factor has the form of the Percus–Yevick hard-sphere
result plus one term per Yukawa tail,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[a^2 f_2(k) + b_0 f_3(k) + \tfrac12\phi a^2 f_5(k) + \sum_j h(k; Z_j, K_j, v_j)\right],
$$

with the kernels $f_2 = (\sin k - k\cos k)/k^3$, $f_3 = (2k\sin k - (k^2-2)\cos k - 2)/k^4$,
$f_5 = ((4k^3-24k)\sin k - (k^4-12k^2+24)\cos k + 24)/k^6$ (as for the hard-sphere structure factors) and

$$
h(k; Z, K, v) = \frac{v}{Z}\Big(1 - \frac{v}{2KZe^{Z}}\Big)\Big[\frac{1-\cos k}{k^2} - \frac{1}{Z^2+k^2}\Big]
- \frac{v^2 (k\cos k - Z\sin k)}{4KZ^2 k (Z^2+k^2)}
+ \frac{k\cos k + Z\sin k}{k(Z^2+k^2)}\Big[\frac{v}{Ze^{Z}} - \frac{v^2}{4KZ^2e^{2Z}} - K\Big].
$$

Here $b_0 = -12\phi\big[\tfrac12(a+b)^2 + a\sum_j c_j e^{-Z_j}\big]$ and $v_j = 24\phi K_j e^{Z_j} g(Z_j)$, where $g(s)$ is
the Laplace transform of $r\,g(r)$. The coefficients $a, b, c_j, d_j$ follow from a set of linear equations and one
nonlinear equation per Yukawa term (the MSA closure at the Yukawa decay rates). For one Yukawa term this is a quartic
in $d$; for two terms the system reduces to a polynomial of degree 22 in $d_2$ (code of M. Hennig, after Liu, Chen &
Chen 2005). For one term, every real root is a candidate. For two terms, every real root with $a > 0$ is a candidate
after Newton iteration on the two nonlinear equations (since 2026-12-23; the condition $g(Z_j) > 0$ is not used,
because for repulsive short-ranged terms $g(Z_j)$ of the physical root is about zero and came out slightly negative).
If several candidates remain, the one whose $g(r)$ is closest to zero inside the core is chosen ($\sum |g|$ over the
core of a transform of $S$ on $2^{14}$ points). The truncated transform leaves a noise of its own in this sum; it is
measured with the hard-sphere (Percus–Yevick) $S(q)$, and candidates within 1.5 times this level are decided by the
smallest $|d|$ (two terms: $|d_1| + |d_2|$), i.e. the branch that ends in the hard-sphere solution ($d = 0$) for
$K \to 0$ (since 2026-12-23).

**Forward value.** $S(0) = 1/(1 - C(0))$ with $f_2(0) = \tfrac13$, $f_3(0) = \tfrac14$, $f_5(0) = \tfrac16$; it is the
isothermal compressibility in units of the ideal gas, from the compressibility route of the MSA.
"""


SHEETS = [
    Sheet(
        name="sq_one_yukawa",
        title="One-Yukawa fluid (MSA)",
        summary="""
Structure factor of hard spheres of diameter $\\sigma = 2R$ with one Yukawa tail, attractive ($K > 0$) or repulsive
($K < 0$), in the mean spherical approximation. For $K < 0$ this is the screened Coulomb (DLVO) structure factor of
Hayter & Penfold without the rescaling of `sq_RMSA`, i.e. with $K = -\\beta U(\\sigma^+)$ and $1/\\lambda = \\kappa\\sigma$;
the physical parameters of charged colloids (charge, salt, temperature) are converted in `sq_RMSA`.
""",
        params={0: _R, 1: _K, 2: _L, 5: _PHI, 6: _MOL},
        math=r"""
**Interaction.** With $x = r/\sigma$ and $Z = 1/\lambda$,

$$
\frac{U(r)}{k_BT} = \begin{cases} \infty & x < 1 \\ -K\,\dfrac{e^{-Z(x-1)}}{x} & x \ge 1, \end{cases}
$$

so $K > 0$ is an attraction of depth $K\,k_BT$ at contact and $K < 0$ a repulsion. The volume fraction is $\phi$, or
$\phi = \tfrac{4\pi}{3}R^3 N_A c$ for a molar concentration $c > 0$.
""" + MSA + r"""
**Relation to `sq_RMSA`.** For $K < 0$, $Z = \kappa\sigma$ and $-K = \gamma e^{-\kappa\sigma}$ (the Hayter–Penfold
contact potential) the result is identical to the unrescaled Hayter–Penfold MSA (checked to $10^{-15}$).
""",
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(1, [-3.0, 0.5])),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: _phi(p),
                       halos=lambda p: [(p[0] * (1 + p[2]), "well" if p[1] > 0 else "shoulder")],
                       labels=lambda p: [(p[0], "R"), (p[0] * (1 + p[2]), "R(1+λ)")],
                       note="dashed: range of the Yukawa tail (one decay length)"),  # fmt: skip
        pair=Pair(potential=lambda r, p: _yukawa(r, 2 * p[0], [(p[1], p[2])]),
                  rmax=lambda p: max(3.0, 1.0 + 5.0 * p[2]) * 2 * p[0], density=_n, core=lambda p: 2 * p[0]),
        references=[HOYE77, HP81, LCC05, SASFIT],
        notes=[
            "Strong attraction (here K ≳ 1 at φ = 0.1, λ = 0.5) drives the MSA to its spinodal (S(0) → ∞) and "
            "beyond it the equations have no physical root: the C function reports \"Could not solve the equations\", "
            "the port raises an error.",
            "For strongly repulsive, dilute systems the MSA gives g(r) < 0 near contact; use sq_RMSA, which rescales "
            "the diameter (Hansen–Hayter) so that g(σ⁺) = 0.",
            ("|K| < 10⁻⁴ is set to ±10⁻⁴ (until 2026-12-23: ±0.001) and Z < 0.001 to 0.001 (numerically degenerate "
             "equations)."),
            "p[3] and p[4] are not used (the parameter list is shared with the two-Yukawa functions).",
        ],
        history=[
            "2026-12-13 (C): the parameters are no longer written back (φ and the molarity went into p[5], p[6], so that "
            "after the first call φ followed R³; a small negative K became +0.001); the cache of solutions is "
            "per thread, the work arrays of the root finder cpoly are thread-local.",
            ("2026-12-23 (C and port): for small K (about |K| < 10⁻³, short and long range) the selection by the "
             "smallest g(r) inside the core often took a spurious root with a large d, whose g(r) differs from the "
             "physical one by less than the noise of the transform: S(q) was off by more than 100 times the effect of the "
             "attraction (φ = 0.3, λ = 0.1, K = 10⁻⁴: 4.5·10⁻³ from the numerical OZ/MSA solution instead of < 10⁻⁶). "
             "Candidates within the noise level are now decided by the smallest |d|. The clamp of |K| was lowered "
             "from 0.001 to 10⁻⁴."),
        ],
        see_also=["sq_RMSA", "sq_two_yukawa", "sq_clusteryukawa", "sq_hard_sphere__py_"],
        keywords=["Yukawa", "mean spherical approximation", "MSA", "screened Coulomb", "structure factor"],
    ),
    Sheet(
        name="sq_two_yukawa",
        title="Two-Yukawa fluid (MSA)",
        summary="""
Structure factor of hard spheres of diameter $\\sigma = 2R$ with two Yukawa tails in the mean spherical
approximation (Liu, Chen & Chen 2005). The typical use is a short-range attraction plus a long-range repulsion
(SALR), which describes cluster formation of proteins and colloids (the default: $K_1 = 6$, $\\lambda_1 = 0.1$,
$K_2 = -1$, $\\lambda_2 = 0.5$); two attractive or two repulsive terms are also possible.
""",
        params=PARAMS_2Y,
        math=r"""
**Interaction.** With $x = r/\sigma$ and $Z_j = 1/\lambda_j$,

$$
\frac{U(r)}{k_BT} = \begin{cases} \infty & x < 1 \\[2pt]
-K_1\,\dfrac{e^{-Z_1(x-1)}}{x} - K_2\,\dfrac{e^{-Z_2(x-1)}}{x} & x \ge 1, \end{cases}
$$

$K_j > 0$ attractive, $K_j < 0$ repulsive (SasView's `two_yukawa` uses the opposite sign of $K$). The solver needs
$Z_1 > Z_2$: the terms are swapped internally if $\lambda_1 > \lambda_2$ (the result does not depend on the order).
For $|Z_1 - Z_2| < 0.001$ the two terms are merged into one with $K = K_1 + K_2$.
""" + MSA,
        plot=Plot(kind="sq", q=(0.0, 0.2), vary=(1, [3.0, 10.0])),
        sketch=_SKETCH_2Y,
        pair=_pair_2y(),
        references=[LCC05, HOYE77, SASVIEW_2Y, SASFIT],
        notes=[
            "Checked against SasView two_yukawa (with K → −K) to 1e-6 and against the MatLab reference values "
            "S(q) = 0.242317, 0.869463 at q = 0.0012513, 0.0311018 Å⁻¹ (R = 50 Å, φ = 0.1, K₁ = 6, Z₁ = 10, K₂ = −2, "
            "Z₂ = 2) to 1e-8.",
            "The MSA has no solution beyond its spinodal (strong attraction, high φ): the C function reports "
            "\"Could not solve the equations\", the port raises an error. A low-q peak of S(q) indicates clusters "
            "(Liu, Chen & Chen 2005).",
            "The polynomial of degree 22 is solved with the Jenkins–Traub algorithm in C and with numpy.roots in the "
            "port; the roots are polished by Newton iteration on the two nonlinear equations (C and port), and the "
            "selected coefficients agree to about 1e-10.",
            ("In 200 random parameter sets, 124 of them with a physical solution of the numerical OZ/MSA equations "
             "(pysasfit.oz), C and port agree with OZ/MSA in 122. The other two lie next to the spinodal, where the OZ "
             "grid limits the accuracy."),
        ],
        history=[
            "2026-12-13 (C): with λ₁ > λ₂ the function swapped K₁ and K₂ inside the caller's parameters, so every "
            "second call with the same parameter block paired K and Z wrongly (in a q loop: every second point 0 with "
            "an error). It also wrote φ and the molarity back (φ then followed R³) and kept the solver state in shared "
            "variables (several threads: wrong results and heap corruption). Now local parameters and thread-local "
            "solver state.",
            ("2026-12-23 (C and port): one coefficient of the reduction, TY_A22, had -2φ instead of -12φ in one term. "
             "With it the polynomial had no root at the physical solution for many parameters: wrong S(q), e.g. S(0) "
             "8.08 instead of 4.54 for φ = 0.1, K₁ = 2, λ₁ = 0.3, K₂ → 0, or \"Could not solve the equations\". The "
             "filter g(Z_j) > 0 rejected the physical root of repulsive short-ranged terms. Now Newton polishing of the "
             "roots, selection by g(r) inside the core, and series for the hard-sphere moments at qσ < 0.5."),
            ("2026-12-23 (C and port): |K| < 10⁻⁴ is set to ±10⁻⁴ (was ±0.001: K₂ → 0 differed from sq_one_yukawa by "
             "up to 1 %, now 0.1 %; sasmodels uses 10⁻⁴ too). For small K the root with the smallest g(r) inside the "
             "core was often a spurious one with large d₁ (10²…10⁶), off by up to 10⁻² from the numerical OZ/MSA "
             "solution; candidates within the noise level of the transform are now decided by the smallest "
             "|d₁| + |d₂|."),
        ],
        see_also=["sq_two_yukawa_potential", "sq_two_yukawa_gr", "sq_one_yukawa", "sq_RMSA"],
        keywords=["two-Yukawa", "SALR", "cluster", "mean spherical approximation", "structure factor"],
    ),
    Sheet(
        name="sq_two_yukawa_potential",
        title="Two-Yukawa pair potential",
        summary="""
The pair potential $U(r)/k_BT$ for which `sq_two_yukawa` is solved, as a function of the distance $r$ (the
argument that is called q for the other functions). Useful to look at the potential behind a fit; it is not a
structure factor and is not used in an intensity.
""",
        params={**PARAMS_2Y, 5: P("not used", "–"), 6: P("not used", "–")},
        math=r"""
With $x = r/(2R)$ and $Z_j = 1/\lambda_j$,

$$
\frac{U(r)}{k_BT} = -K_1\,\frac{e^{-Z_1(x-1)}}{x} - K_2\,\frac{e^{-Z_2(x-1)}}{x} \quad (x \ge 1), \qquad
\frac{U(r)}{k_BT} = 10^{42} \quad (x < 1).
$$

At contact $U(\sigma^+)/k_BT = -K_1 - K_2$. The Mayer function $f = e^{-U/k_BT} - 1$ gives the second virial
coefficient $B_2 = -2\pi\int_0^\infty f(r)\,r^2\,dr$ (below; the hard core contributes $2\pi\sigma^3/3$).
""",
        plot=Plot(kind="ur", q=(0.0, 400.0), vary=(4, [0.25, 1.0])),
        sketch=_SKETCH_2Y,
        pair=_pair_2y(sq="sq_two_yukawa"),
        references=[LCC05, SASFIT],
        notes=["The plot leaves out the hard core (U = 10⁴² for r < 2R).",
               "The g(r) panel belongs to the structure factor sq_two_yukawa with the same parameters."],
        history=[
            "2026-12-13 (C and port): the factor 1/x was missing, i.e. the function was not the potential of the MSA "
            "solution of sq_two_yukawa (it gave −K₁e^{−Z₁(x−1)} − K₂e^{−Z₂(x−1)}). Z₁, Z₂ are no longer written into "
            "p[MAXPAR−1], p[MAXPAR−2], and a small K is clipped to ±0.001 with its sign.",
            "2026-12-23 (C and port): a small K is clipped to ±10⁻⁴ (as in sq_two_yukawa).",
        ],
        see_also=["sq_two_yukawa", "sq_two_yukawa_gr"],
        keywords=["two-Yukawa", "pair potential", "SALR"],
    ),
    Sheet(
        name="sq_two_yukawa_gr",
        title="Two-Yukawa pair correlation function g(r)",
        summary="""
The radial distribution function $g(r)$ of the two-Yukawa fluid in the MSA, as a function of the distance $r$ (the
argument that is called q for the other functions): the Fourier transform of $S(q)$ of `sq_two_yukawa`.
Useful to look at the local structure behind a fit, e.g. the contact peak of the attraction and the depletion
caused by the repulsion.
""",
        params=PARAMS_2Y,
        math=r"""
$$
g(r) = 1 + \frac{1}{2\pi^2 n r}\int_0^\infty q\,[S(q) - 1]\sin(qr)\,dq, \qquad n = \frac{\phi}{\tfrac{4\pi}{3}R^3},
$$

evaluated in reduced units ($\sigma = 1$) as a discrete sine transform of $S$ on 65 536 points
$q_i\sigma = 0.004\,i$ (up to $q\sigma \approx 262$, FFT of Numerical Recipes), which gives $g$ on the grid
$r_k = k\,\Delta r$, $\Delta r = 2\pi\sigma/(65\,536 \cdot 0.004) \approx 0.024\,\sigma$. Between the grid points $g$ is
interpolated (Steffen's monotone cubic); $g = 0$ for $r < \Delta r$ and $g = 1$ beyond the grid. The result is
cached for the last parameter set (per thread).

Inside the core the MSA gives $g \approx 0$ (exactly 0 in the exact solution; the truncated transform leaves small
oscillations); the contact value $g(\sigma^+)$ is large for a strong short-range attraction.
""",
        plot=Plot(kind="gr", q=(0.0, 400.0), vary=(1, [3.0])),
        sketch=_SKETCH_2Y,
        pair=_pair_2y(sq="sq_two_yukawa"),
        references=[LCC05, SASFIT],
        notes=["The g(r) panel below is an independent transform of the S(q) of sq_two_yukawa (Lanczos-windowed "
               "quadrature) and agrees with this function up to the ringing of the transforms.",
               "Each new parameter set costs one solution of the MSA and 65 536 evaluations of S(q) plus an FFT."],
        history=[
            "2026-11-27 (C): the transform used the dimensional q step (g ≈ 1 inside the core), S(q) and g(r) were "
            "shifted by one grid point, and the cache never recognised R.",
            "2026-12-13 (C): parameters no longer written back (K₁/K₂ swapped in place for λ₁ > λ₂, φ and molarity, "
            "Z₁/Z₂ into p[MAXPAR−1/−2]); cache and spline per thread; the three work arrays of 65 536 doubles "
            "(1.5 MB) are allocated on the heap instead of the stack.",
            "2026-12-23 (C): clamp |K| ≥ 10⁻⁴ and root selection for small K as in sq_two_yukawa.",
        ],
        see_also=["sq_two_yukawa", "sq_two_yukawa_potential"],
        keywords=["two-Yukawa", "pair correlation function", "radial distribution function", "g(r)"],
    ),
]
