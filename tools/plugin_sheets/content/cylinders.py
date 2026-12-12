"""Sheets of the plugin cylinders (pilot: cylinder)."""

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import GUINIER_FOURNET, PEDERSEN, SASFIT

FOURNET = Ref("Fournet, G. (1951). Étude théorique et expérimentale de la diffusion des rayons X par les ensembles "
              "denses de particules. Bull. Soc. Fr. Minéral. Cristallogr. 74, 39–113.")

SHEETS = [
    Sheet(
        name="ff_cylinder",
        title="Cylinder",
        summary="""
Homogeneous right circular cylinder of radius $R$ and length $L$, averaged over all orientations (isotropic
solution). It covers the whole range from flat discs ($L \\ll R$) to long rods ($L \\gg R$); for very long
cylinders `ff_longcylinder` evaluates the same model faster with the rod approximation.
""",
        params={0: P("radius of the cross-section", "nm"), 2: P("length of the cylinder", "nm"),
                3: P("scattering length density contrast to the solvent", "[η]")},
        math=r"""
For a cylinder whose axis makes the angle $\alpha$ with $\mathbf q$ the amplitude is

$$
F(q,\alpha) = \eta\,\pi R^2 L\; \frac{2 J_1(qR\sin\alpha)}{qR\sin\alpha}\;
\frac{\sin(\tfrac12 qL\cos\alpha)}{\tfrac12 qL\cos\alpha},
$$

with the Bessel function $J_1$. The orientation average gives

$$
I(q) = \int_0^{\pi/2} F(q,\alpha)^2 \sin\alpha \,\mathrm d\alpha ,
\qquad
\bar F(q) = \int_0^{\pi/2} F(q,\alpha) \sin\alpha \,\mathrm d\alpha ,
$$

where $\bar F$ is what the amplitude function `_f` returns. The volume function `_v` returns $V = \pi R^2 L$.

Limits: $I(0) = \eta^2 V^2$ and $R_g^2 = R^2/2 + L^2/12$. For long cylinders ($L \gg R$) the intermediate range
$1/L \ll q \ll 1/R$ shows the rod behaviour $I(q) \simeq \eta^2 (\pi R^2)^2 L\,\pi/q$, for discs ($L \ll R$) the
$q^{-2}$ behaviour of a thin sheet. At large $q$, $\langle I\rangle \simeq 2\pi\eta^2 S q^{-4}$ with
$S = 2\pi R^2 + 2\pi R L$.
""",
        plot=Plot(kind="ff", q=(1e-3, 5.0), vary=(2, [10.0, 400.0])),
        sketch=sketches.cylinder,
        references=[FOURNET, GUINIER_FOURNET, PEDERSEN, SASFIT],
        notes=[
            ("The orientation average is a one-dimensional integral; the port uses Gauss–Legendre panels whose "
            "number grows with q·max(R, L/2), so that the oscillations of the integrand are resolved at every q."),
            "R and L can each carry a size distribution; the volume function then uses the distributed value.",
        ],
        see_also=["ff_longcylinder", "ff_disc", "ff_rod", "ff_cylshell1", "ff_cylinder_opo"],
        keywords=["cylinder", "rod", "disc"],
    ),
]
