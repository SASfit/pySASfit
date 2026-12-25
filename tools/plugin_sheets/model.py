"""Data model of a plugin sheet: the hand-written part of the documentation page of one SASfit function.

Everything that can be computed (parameter names, defaults, domains, C source, availability of the amplitude and
volume, plots, characteristic numbers) is taken from the Python port (:mod:`pysasfit.studio.ports`) when the page
is generated. A :class:`Sheet` only holds what has to be written by hand: the description, the mathematics, the
meaning and unit of each parameter, the sketch, the plot recipe, notes and the references.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Ref:
    """One literature reference. ``text`` in the usual form "Authors (year). Title. Journal vol, pages."."""

    text: str
    doi: str = ""
    url: str = ""

    def markdown(self):
        link = f"https://doi.org/{self.doi}" if self.doi else self.url
        if self.doi:
            return f"{self.text} [doi:{self.doi}]({link})"
        if link:
            return f"{self.text} [link]({link})"
        return self.text


@dataclass(frozen=True)
class P:
    """Meaning of one parameter: description, unit and (optionally) a domain text that replaces the one derived
    from the C checks, e.g. ``"[0, R1]"`` when the bound is another parameter."""

    desc: str
    unit: str = ""
    domain: str = ""


@dataclass
class Pair:
    """Interaction potential of a structure factor, for the panel U(r), Mayer function and g(r).

    potential:
        ``potential(r, p)`` -> U(r)/k_BT (``numpy.inf`` inside a hard core).
    rmax:
        ``rmax(p)`` -> upper end of the r axis.
    density:
        ``density(p)`` -> number density n of the particles; with it g(r) is computed from S(q)
        (g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) - 1] sin(qr) dq). None: no g(r) panel.
    contact:
        ``contact(p)`` -> (r_c, g(r_c+)) of an analytic contact value, drawn as a marker (or None).
    core:
        ``core(p)`` -> diameter of a hard core (shaded in the U panel), or None.
    adhesion:
        ``adhesion(p)`` -> (r_c, w): the Mayer function contains the adhesive (Baxter) term w·δ(r - r_c) (w is a
        length). Drawn as arrows in the U and f panels and included in B₂ = -2π ∫ f r² dr. None: no δ term.
    adhesion_label:
        label of the δ term in the f panel (MathText).
    sq:
        name of the port whose S(q) gives the g(r) panel, when the function of the sheet is not S(q) itself (e.g.
        the pair potential or g(r) of a model; default: the function of the sheet).
    """

    potential: object
    rmax: object
    density: object = None
    contact: object = None
    core: object = None
    contact_label: str = "analytic contact value"
    adhesion: object = None
    adhesion_label: str = r"$w\,\delta(r-r_c)$"
    sq: str = ""


@dataclass
class Plot:
    """Plot recipe.

    kind:
        ``"ff"`` log-log I(q) of a form factor, ``"sq"`` linear S(q), ``"sd"`` size distribution f(x),
        ``"2d"`` detector maps of a ψ-dependent function, ``"peak"`` linear peak shape, ``"gr"`` / ``"ur"`` a pair
        correlation function g(r) / pair potential U(r)/k_BT whose argument is r instead of q.
    q:
        (min, max) of the abscissa (q, or x for a size distribution).
    vary:
        ``(index, [values])``: curves for several values of one parameter (the default value is added if missing).
    params:
        ``{index: value}`` changes of the default vector used for all plots of this sheet (e.g. a more instructive
        orientation for a 2D map).
    maps:
        for ``kind="2d"``: list of ``(title, {index: value})`` - one detector map per entry.
    qmax:
        for ``kind="2d"``: half width of the detector map.
    extra_1d:
        for ``kind="2d"``: also draw I(q) along ψ = 0° and 90°.
    unit:
        length unit of the axis labels (q in 1/unit, r in unit), default nm.
    """

    kind: str = "ff"
    q: tuple = (1e-2, 10.0)
    vary: tuple | None = None
    params: dict = field(default_factory=dict)
    maps: list = field(default_factory=list)
    qmax: float = 1.0
    extra_1d: bool = True
    logy: bool = True
    unit: str = "nm"  # length unit of the axes (q in 1/unit, r in unit); e.g. "Å" for sq_RMSA
    loglog: bool = False  # structure factors spanning decades (fractals): log-log axes, logarithmic q grid
    semilogy: bool = False  # linear q, logarithmic S(q) (Bragg peaks of lamellar stacks)
    npix: int = 301  # for kind="2d": pixels per side of a detector map (fewer for slow ports)
    npts: int = 0  # points of a 1D curve (0: 600 log / 800 linear; fewer for very slow ports)
    xlabel: str = ""  # axis labels overriding the defaults of the kind (kind="xy": any abscissa, e.g. t or z)
    ylabel: str = ""


@dataclass
class Sheet:
    """Hand-written content of the sheet of one function (see the module doc)."""

    name: str  # SASfit function name, e.g. "ff_sphere"
    title: str  # page title, e.g. "Sphere"
    summary: str  # one paragraph: what the function models and when to use it
    params: dict  # index -> P (indices, because several parameters may be called "dummy")
    math: str  # MyST Markdown with $...$ / $$...$$
    plot: Plot = field(default_factory=Plot)
    sketch: object = None  # callable(fig, p) drawing the object for the parameter vector p, or None
    profile: object = None  # callable(p) -> (r, eta, xlabel, ylabel): SLD / density profile, or None
    pair: object = None  # Pair: interaction potential, Mayer function and g(r) of a structure factor
    # further plots below the main plot: [(key, caption, callable(fig, spec, p), (width_in, height_in))]
    extra_plots: list = field(default_factory=list)
    # further drawings below the sketch: [(key, caption, callable(fig, p), (width_in, height_in))]
    extra_sketches: list = field(default_factory=list)
    # figures of the SASfit manual (files in tools/plugin_sheets/images/): [(relative path, caption, width)]
    images: list = field(default_factory=list)
    references: list = field(default_factory=list)  # [Ref]
    notes: list = field(default_factory=list)  # [str] usage notes, limits, numerical remarks
    history: list = field(default_factory=list)  # [str] dated changes of the C code / the port
    see_also: list = field(default_factory=list)  # [function name]
    # cross-checked relations, filled by content/_related.py: [(a, b, sentence with {a}, {b})] and the same model in
    # other packages [(function, package, model, remark)]
    relations: list = field(default_factory=list)
    counterparts: list = field(default_factory=list)
    keywords: list = field(default_factory=list)
    family: str = ""  # page group in the index, defaults to the plugin collection
    # further functions documented on this page, {name: title}: functions that differ only in a choice such as the
    # peak shape, or related functions with other parameters that the text names and explains (each gets a short
    # page that points here, so that F1 in pySASstudio finds it)
    variants: dict = field(default_factory=dict)
    # replaces the general sentence on units below the parameter table (e.g. for functions on absolute scale whose
    # parameters carry their own units)
    units: str = ""
