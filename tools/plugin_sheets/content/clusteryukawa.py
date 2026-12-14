"""Sheet of the plugin clusteryukawa: one-Yukawa MSA structure factor times a 1D paracrystal of clusters."""

from functools import partial

from .. import sketches
from ..model import P, Pair, Plot, Sheet
from .common import SASFIT
from .twoyukawa import HOYE77, HP81, LCC05, _yukawa

_PHI = P("volume fraction of the particles (used if molarity = 0)", "–", "(0, 1)")


def _n(p):
    import math

    phi = 4.0 / 3.0 * math.pi * p[0] ** 3 * 6.02214199e23 * p[4] * 1e-24 if p[4] > 0 else abs(p[3])
    return phi / (4.0 / 3.0 * math.pi * p[0] ** 3)


SHEETS = [
    Sheet(
        name="sq_clusteryukawa",
        title="Yukawa fluid of small linear clusters",
        summary="""
A heuristic structure factor for particles that form small clusters: the one-Yukawa MSA structure factor of the
particles (as `sq_one_yukawa`) multiplied by the orientation-averaged structure factor of a one-dimensional
paracrystal of $n$ particles with mean distance $D$ and Gaussian spread $\\Delta$ (as `sq_paracrystal_1d_random`).
The first factor describes the interaction between particles, the second the arrangement inside a cluster.
""",
        params={0: P("radius of the hard core of a particle; contact distance σ = 2R", "nm"),
                1: P("Yukawa strength K in k_BT, U(σ⁺)/k_BT = −K: K > 0 attraction, K < 0 repulsion", "k_BT"),
                2: P("Yukawa range λ in units of σ = 2R; Z = 1/λ", "σ", "(0, ∞)"),
                3: _PHI,
                4: P("particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴", "mol/l", "[0, ∞)"),
                5: P("mean distance D between neighbouring particles in a cluster", "nm", "[0, ∞)"),
                6: P("number n of particles per cluster (non-integer n interpolates between ⌊n⌋ and ⌊n⌋+1)", "–",
                     "[1, ∞)"),
                7: P("standard deviation Δ of the distance between neighbours", "nm", "(0, ∞)")},
        math=r"""
$$
S(q) = S_{1Y}(q; R, K, \lambda, \phi)\; S_{pc}(q; D, \Delta, n),
$$

where $S_{1Y}$ is the one-Yukawa MSA structure factor (`sq_one_yukawa`, interaction
$U/k_BT = -K e^{-(x-1)/\lambda}/x$, $x = r/2R$) and $S_{pc}$ the structure factor of a randomly oriented linear
chain of $n$ particles with Gaussian distributed distances (`sq_paracrystal_1d_random`),

$$
S_{pc}(q) = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\int_0^1 \cos(kDq\mu)\,e^{-k q^2\mu^2\Delta^2/2}\,d\mu ,
$$

the average over the angle $\mu = \cos\gamma$ between $q$ and the chain axis. For $q \to 0$,
$S_{pc} \to n$, so $S(0) = n\,S_{1Y}(0)$: the forward value grows with the cluster size.

The product is not a solution of a liquid-state theory (the clusters and their interaction are not treated
consistently); it is meant as a phenomenological fit function.
""",
        plot=Plot(kind="sq", q=(0.0, 0.5), vary=(6, [1.0, 6.0])),
        sketch=partial(sketches.halo_liquid, core=lambda p: p[0], phi=lambda p: p[3],
                       halos=lambda p: [(p[0] * (1 + p[2]), "well" if p[1] > 0 else "shoulder")],
                       labels=lambda p: [(p[0], "R"), (p[0] * (1 + p[2]), "R(1+λ)")],
                       note="the arrangement in clusters is not drawn"),  # fmt: skip
        pair=Pair(potential=lambda r, p: _yukawa(r, 2 * p[0], [(p[1], p[2])]),
                  rmax=lambda p: max(3.0, 1.0 + 5.0 * p[2]) * 2 * p[0], density=None, core=lambda p: 2 * p[0]),
        references=[HOYE77, HP81, LCC05, SASFIT],
        notes=[
            "Δ = 0 is refused by the paracrystal part (\"sigma != 0 required\"); n < 1 likewise.",
            "D is independent of R; physically D ≥ 2R for touching particles.",
            "The interaction panel shows the Yukawa potential of the particles only; no g(r) is drawn, because the "
            "product structure factor does not belong to one pair potential.",
        ],
        history=["2026-12-13: header texts written (they were the plugin template), menu group \"devel plugins\" → "
                 "\"Yukawa like\". The one-Yukawa part no longer changes its parameters (see sq_one_yukawa).",
                 "2026-12-13 (C): errors of the two factors (no MSA solution, Δ = 0, n < 1) were lost and the function "
                 "returned 0 without an error; they are now passed on."],
        see_also=["sq_one_yukawa", "sq_paracrystal_1d_random", "sq_two_yukawa"],
        keywords=["Yukawa", "clusters", "paracrystal", "structure factor"],
    ),
]
