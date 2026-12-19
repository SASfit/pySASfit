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


def _pp(d):
    from ..model import P

    return {i: (v if isinstance(v, P) else P(*v)) for i, v in d.items()}


def mk(name, title, summary, params, math_, plot, *, variants=None, notes=(), refs=(), history=(), kw=(), see=(),
       extra_plots=(), sketch=None, extra_sketches=(), profile=None):
    """Compact Sheet constructor used by the later content modules (params: {idx: (desc, unit, domain)})."""
    from ..model import Sheet

    return Sheet(name=name, title=title, summary=summary, params=_pp(params), math=math_, plot=plot,
                 variants=variants or {}, references=[*refs, SASFIT], notes=list(notes), history=list(history),
                 see_also=list(see), keywords=list(kw), extra_plots=list(extra_plots), sketch=sketch,
                 extra_sketches=list(extra_sketches), profile=profile)


def curves(items, x, xlabel, ylabel, scale="loglog", legend=True, ylim=None):
    """Extra plot drawing several port functions: items = [(name, label, p_fun(p) -> parameter vector or None)].
    p_fun receives the default vector of the sheet's main function; None uses the defaults of ``name``."""
    import numpy as np

    from pysasfit.studio import ports

    from .. import figures

    def draw(fig, spec, p):
        ax = fig.add_subplot(111)
        xx = np.asarray(x, float)
        for k, (name, label, pf) in enumerate(items):
            s = ports.get(name)
            pv = np.array(s.defaults(), float) if pf is None else np.asarray(pf(np.array(p, float)), float)
            y = np.asarray(s.intensity(xx, pv), float)
            col = figures.INK if k == 0 else figures.SERIES[(k - 1) % len(figures.SERIES)]
            ax.plot(xx, y, color=col, lw=1.5 if k == 0 else 1.2, label=label)
        if scale in ("loglog", "logx"):
            ax.set_xscale("log")
        if scale in ("loglog", "logy"):
            ax.set_yscale("log")
        if ylim:
            ax.set_ylim(*ylim)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        if legend and len(items) > 1:
            ax.legend(fontsize=8)

    return draw
