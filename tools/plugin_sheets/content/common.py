"""References and text blocks shared by many sheets."""

from ..model import Ref

SASFIT = Ref("Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data "
             "analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598.",
             doi="10.1107/S1600576715016544")
PEDERSEN = Ref("Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: "
               "modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210.",
               doi="10.1016/S0001-8686(97)00312-6")
GUINIER_FOURNET = Ref("Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.")
RAYLEIGH = Ref("Rayleigh, Lord (1911). The incidence of light upon a transparent sphere of dimensions comparable "
               "with the wave-length. Proc. R. Soc. Lond. A 84, 25–46.", doi="10.1098/rspa.1911.0008")

SPHERE_AMPLITUDE = r"""
with the normalised amplitude of a homogeneous sphere

$$
\Phi(x) = \frac{3\,(\sin x - x\cos x)}{x^3}, \qquad \Phi(0) = 1, \qquad V(R) = \frac{4\pi}{3}R^3 .
$$
"""
