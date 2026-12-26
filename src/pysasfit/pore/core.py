"""Porosity from the scattering invariant of one curve or of a contrast series.

Three phases: solid (SLD rho_s), open pores filled with a solvent of known SLD rho_o, and empty closed pores
(SLD 0). With the invariant Q* = int q^2 I dq the mean square SLD fluctuation is V = Q*/(2 pi^2), and the law of
total variance gives

    V(rho_o) = phi_o (1 - phi_o) (rho_o - rho_m)^2 + (1 - phi_o) x (1 - x) rho_s^2,   rho_m = (1 - x) rho_s

with x the closed-pore share of the skeleton (solid + closed pores). The parabola gives the open porosity phi_o from
its curvature, the match point rho_m from its position and the closed pores from its minimum:

    R = V_min / ((1 - phi_o) rho_m^2),   x = R / (1 + R),   phi_closed = x (1 - phi_o)

Models (:attr:`Options.model`):

* ``closed``: open and closed pores, at least three contrasts; nothing about the matrix has to be known
* ``open``: open pores only, V = phi (1 - phi) (rho_o - rho_s)^2; two contrasts on both sides of rho_s (its rough value
  :attr:`Options.rho_solid` is used to check that)
* ``single``: open pores only and a known rho_s; every contrast gives a porosity, the weighted mean is reported

phi and 1 - phi give the same invariant: :attr:`Options.solid_majority` chooses the branch.

Optional steps before the invariant: the correction for multiple scattering (:attr:`Options.ms_correct`,
:mod:`pysasfit.pore.msas`), SESANS data for the part below the first point (:attr:`Curve.sesans`,
:mod:`pysasfit.pore.sesans`) and two-dimensional patterns of oriented pores (:meth:`Curve.load_2d`,
:mod:`pysasfit.pore.texture`).
"""

from __future__ import annotations

import os
from dataclasses import asdict, dataclass, field, replace

import numpy as np

from ..core.sample_shape import SampleShape
from .msas import NORMS, single_scattering, tau_from_measured
from .sesans import SesansSet

__all__ = ["Curve", "Options", "Invariant", "Result", "analyse", "invariant", "multiple_scattering", "d2o_sld",
           "MODELS", "H2O_SLD", "D2O_SLD"]

#: int q^2 I dq [nm^-3 cm^-1] -> <delta rho^2> [1e20 cm^-4]
Q_TO_VAR = 10.0 / (2.0 * np.pi**2)
H2O_SLD, D2O_SLD = -0.56, 6.36
MODELS = {"auto": "automatic (from the number of contrasts)", "closed": "open + closed pores (≥ 3 contrasts)",
          "open": "open pores, matrix SLD fitted (≥ 2 contrasts)", "single": "open pores, matrix SLD known"}


def d2o_sld(fraction):
    """SLD (1e10 cm^-2) of an H2O/D2O mixture with the volume fraction ``fraction`` of D2O at 25 °C."""
    return H2O_SLD + (D2O_SLD - H2O_SLD) * np.asarray(fraction, float)


@dataclass
class Curve:
    """One measured curve: q [1/nm], I and dI [1/cm], SLD of the pore filling ``rho`` [1e10 cm^-2] (air: 0).
    ``background``: None = flat background fitted with the Porod law, a number = subtracted as it is.

    ``sesans``: SESANS curve of the same sample and filling (:class:`pysasfit.pore.sesans.Sesans`); for oriented pores several
    curves with their directions (:class:`pysasfit.pore.sesans.SesansSet`). ``pattern``: the
    two-dimensional data of :meth:`load_2d`; q, I, dI are then the ring average, which :func:`analyse` replaces by the
    average over all directions (``texture`` holds the details)."""

    q: np.ndarray
    I: np.ndarray
    dI: np.ndarray
    rho: float
    name: str = ""
    background: float | None = None
    use: bool = True
    path: str | None = None
    q_scale: float = 1.0
    sesans: object = None
    pattern: object = None
    texture: object = None

    def __post_init__(self):
        self.q, self.I, self.dI = (np.asarray(v, float) for v in (self.q, self.I, self.dI))
        if not (self.q.ndim == 1 and self.q.shape == self.I.shape == self.dI.shape):
            raise ValueError(f"{self.name}: q, I and dI must have the same length")

    @classmethod
    def load(cls, path, rho, name=None, background=None, q_scale=1.0, use=True, relative_error=0.03):
        """Read q, I[, dI] (:func:`pysasfit.morph.io.load_curve`); ``q_scale=10`` for q in 1/Å. Files without an
        error column get ``relative_error`` * I."""
        from ..morph.io import load_curve

        q, I, s = load_curve(path, q_scale=q_scale)
        if s is None:
            s = relative_error * np.abs(I)
        return cls(q, I, s, float(rho), name or os.path.splitext(os.path.basename(str(path)))[0], background, use,
                   os.path.abspath(str(path)), q_scale)

    @classmethod
    def from_pattern(cls, pattern, rho, name=None, background=None, use=True, path=None, q_scale=None):
        """Curve of a two-dimensional pattern (:class:`pysasfit.morph.anisotropic.Data2D`, q in 1/nm)."""
        from .texture import ring_average

        q, I, s = ring_average(pattern)
        return cls(q, I, s, float(rho), name or pattern.name, background, use, path, q_scale, pattern=pattern)

    @classmethod
    def load_2d(cls, path, rho, name=None, background=None, q_scale=None, use=True):
        """Read a two-dimensional pattern of an oriented sample (:func:`pysasfit.pore.texture.load_pattern`)."""
        from .texture import load_pattern

        return cls.from_pattern(load_pattern(path, q_scale), rho, name, background, use, os.path.abspath(str(path)),
                                q_scale)


@dataclass
class Options:
    """Settings of :func:`analyse`. ``q_porod`` None: ``porod_start`` times the largest q of each curve.
    ``scale_error``: relative error of the absolute scale, common to all curves.

    ``ms_correct``: correct the curves for multiple scattering, with ``wavelength`` [nm], ``thickness`` [cm] and the
    normalisation ``ms_norm`` of the data (:data:`pysasfit.pore.msas.NORMS`); otherwise these only serve the estimate.
    ``ms_low``: scattering below the first point in this correction: "constant" intensity, "unscattered" (counted with the
    direct beam, as in a measured transmission) or "auto": constant unless this part were more than 20 % of all scattering.
    ``texture`` (:data:`pysasfit.pore.texture.TEXTURES`), ``axis_deg`` (for "angle") and ``lmax``: symmetry axis and
    Legendre orders of two-dimensional patterns.
    ``shape``: dictionary of a :class:`pysasfit.core.sample_shape.SampleShape`; the SESANS curves are corrected for its path
    lengths and refraction. Its ``sld`` None: calculated for every curve from the solid, the pore filling and the porosity.
    None: flat plate with the thickness of the SESANS data.
    ``detector``: add the neutrons back that were scattered beyond the detector of the SESANS instrument, if its largest angles are
    known (:attr:`pysasfit.pore.sesans.Sesans.acceptance`)."""

    model: str = "auto"
    rho_solid: float = 3.47
    solid_majority: bool = True
    q_min: float | None = None
    q_max: float | None = None
    q_porod: float | None = None
    porod_start: float = 0.5
    scan: bool = True
    scale_error: float = 0.05
    wavelength: float = 0.6
    thickness: float = 0.1
    ms_warning: float = 0.1
    ms_correct: bool = False
    ms_norm: str = "transmission"
    ms_low: str = "auto"
    texture: str = "fibre"
    axis_deg: float = 0.0
    lmax: int = 10
    shape: dict | None = None
    detector: bool = True

    def to_dict(self):
        return asdict(self)


@dataclass
class Invariant:
    """Invariant of one curve. ``value``: int_0^inf q^2 (I - B) dq [nm^-3 cm^-1]; ``porod``: K [nm^-4 cm^-1]."""

    value: float
    sigma: float
    porod: float
    background: float
    q_porod: float
    low_fraction: float
    tail_fraction: float
    porod_chi2: float

    @property
    def variance(self):
        return self.value * Q_TO_VAR

    @property
    def variance_sigma(self):
        return self.sigma * Q_TO_VAR


MIN_POROD_POINTS = 5


def _porod_weights(q, dI, q_porod, background):
    """(mask, P, off): (K, B) = P @ I + off of the Porod fit K/q^4 + B for q >= q_porod."""
    hi = q >= q_porod
    if hi.sum() < MIN_POROD_POINTS:
        raise ValueError(f"fewer than {MIN_POROD_POINTS} points above q = {q_porod:.4g} 1/nm for the Porod fit")
    P = np.zeros((2, q.size))
    x = q[hi] ** -4
    if background is None:
        A = np.column_stack([x, np.ones(hi.sum())]) / dI[hi, None]
        P[:, hi] = np.linalg.pinv(A) / dI[hi]
        return hi, P, np.zeros(2)
    g = x / dI[hi] ** 2
    P[0, hi] = g / np.sum(g * x)
    return hi, P, np.array([-background * P[0].sum(), background])


def invariant(q, I, dI, q_porod, background=None, low=None, chain=None):
    """Scattering invariant with the Porod law I = K/q^4 + B fitted for q >= q_porod.

    Trapezoidal rule in the measured range, constant I below the first point, K/q^4 above the last one. ``background``:
    None fits B together with K, a number is taken as known. The result is linear in I, so its error includes the
    correlation with K and B. ``low`` = (value, error) of int q^2 I dq below the first point replaces the constant.
    ``chain`` = (J, dI_measured) if I was calculated from measured intensities with dI/dI_measured = J."""
    q, I, dI = (np.asarray(v, float) for v in (q, I, dI))
    if q.size < 8 or not (np.all(np.diff(q) > 0) and q[0] > 0 and np.all(dI > 0)):
        raise ValueError("at least 8 points with increasing q > 0 and errors > 0 are needed")
    hi, P, off = _porod_weights(q, dI, q_porod, background)
    w = np.zeros_like(q)
    dq = np.diff(q)
    w[:-1] += dq / 2
    w[1:] += dq / 2
    w *= q**2
    if low is None:
        w[0] += q[0] ** 3 / 3
    K, B = P @ I + off
    L = w + P[0] / q[-1] - P[1] * w.sum()
    Q = L @ I + off[0] / q[-1] - off[1] * w.sum() + (low[0] if low else 0.0)
    var = np.sum((L * dI) ** 2) if chain is None else np.sum((L @ chain[0] * chain[1]) ** 2)
    if low:
        var += low[1] ** 2
    dof = hi.sum() - (2 if background is None else 1)
    chi2 = float(np.sum(((I[hi] - K * q[hi] ** -4 - B) / dI[hi]) ** 2) / max(1, dof))
    return Invariant(float(Q), float(np.sqrt(var)), float(K), float(B), float(q_porod),
                     float((low[0] if low else q[0] ** 3 / 3 * (I[0] - B)) / Q), float(K / q[-1] / Q), chi2)


def multiple_scattering(q, I, wavelength, thickness, background=0.0):
    """S(0) = lambda^2 t / (2 pi) * int q I dq (small angles; wavelength in nm, thickness in cm, I in 1/cm).

    For the *single* scattering this is the mean number of scattering events per neutron, tau; from a measured curve
    :func:`pysasfit.pore.msas.tau_from_measured` gives tau. Constant I is assumed below the first point; what the
    instrument did not reach at small q is missing, so this is a lower limit."""
    q, y = np.asarray(q, float), np.asarray(I, float) - background
    return float(wavelength**2 * thickness / (2 * np.pi) * (np.trapezoid(q * y, q) + y[0] * q[0] ** 2 / 2))


# ---------------------------------------------------------------------------------------------- series
def _branch(p, solid_majority):
    root = np.sqrt(np.clip(1 - 4 * p, 0, None))
    return (1 - root) / 2 if solid_majority else (1 + root) / 2


def _fit_closed(rho, V, s, maj):
    """-> values (phi_open, phi_closed, rho_match, rho_solid), curvature, chi2_red, function(V) -> values."""
    r0 = rho.mean()
    A = np.column_stack([np.ones_like(rho), rho - r0, (rho - r0) ** 2])
    M = np.linalg.inv((A / s[:, None] ** 2).T @ A) @ (A / s[:, None] ** 2).T

    def solve(v):
        c0, c1, c2 = M @ v
        phi = _branch(c2, maj)
        star = r0 - c1 / (2 * c2)
        R = (c0 - c1**2 / (4 * c2)) / ((1 - phi) * star**2)
        x = R / (1 + R)
        return np.array([phi, x * (1 - phi), star, star / (1 - x)])

    c = M @ V
    if c[2] <= 0:
        raise ValueError("the invariants do not form a parabola that opens upwards: check the SLDs and the scale")
    dof = rho.size - 3
    chi2 = float(np.sum(((V - A @ c) / s) ** 2) / dof) if dof else np.nan
    return solve(V), float(c[2]), chi2, solve


def _fit_open(rho, V, s, maj, rho_s):
    i, j = int(np.argmin(rho)), int(np.argmax(rho))
    if np.unique(np.round(rho, 6)).size == 2 and not rho[i] < rho_s < rho[j]:
        # two invariants fit a matrix between the solvents as well as one outside: the rough value decides
        raise ValueError(f"the solvent SLDs must lie on both sides of the matrix SLD (about {rho_s:.3g}), e.g. air or "
                         "H2O and D2O")

    def solve(v):
        v = np.clip(v, 1e-300, None)
        a, b = np.sqrt(v[i]), np.sqrt(v[j])
        p = np.array([(a + b) ** 2 / (rho[j] - rho[i]) ** 2, (a * rho[j] + b * rho[i]) / (a + b)])
        if rho.size > 2:
            for _ in range(50):
                J = np.column_stack([(rho - p[1]) ** 2, -2 * p[0] * (rho - p[1])]) / s[:, None]
                step = np.linalg.lstsq(J, (v - p[0] * (rho - p[1]) ** 2) / s, rcond=None)[0]
                p = p + step
                if np.all(np.abs(step) < 1e-12 * np.abs(p)):
                    break
        solve.p = p
        return np.array([_branch(p[0], maj), 0.0, p[1], p[1]])

    val = solve(V)
    p = solve.p
    if not rho[i] < p[1] < rho[j]:
        raise ValueError("the solvent SLDs must lie on both sides of the matrix SLD (e.g. air or H2O and D2O)")
    dof = rho.size - 2
    chi2 = float(np.sum(((V - p[0] * (rho - p[1]) ** 2) / s) ** 2) / dof) if dof else np.nan
    return val, float(p[0]), chi2, solve


def _fit_single(rho, V, s, maj, rho_s):
    d2 = (rho - rho_s) ** 2
    if np.any(d2 < 1e-6):
        raise ValueError("a solvent has the SLD of the matrix: no contrast")
    w = d2**2 / s**2                                           # weights of the V/d2

    def solve(v):
        return np.array([_branch(np.sum(w * v / d2) / w.sum(), maj), 0.0, rho_s, rho_s])

    p = float(np.sum(w * V / d2) / w.sum())
    dof = rho.size - 1
    chi2 = float(np.sum(((V - p * d2) / s) ** 2) / dof) if dof else np.nan
    return solve(V), p, chi2, solve


NAMES = ("phi_open", "phi_closed", "rho_match", "rho_solid")
CHECK = 0.1                                                    # largest error of a useful comparison of the wavelengths
OVERLAP = 2.5                                                  # largest (first q) * (shortest spin-echo length) of a safe connection


@dataclass
class Result:
    """Porosities, their error budget and everything needed for the plots (see :func:`analyse`)."""

    model: str
    phi_open: float
    phi_closed: float
    rho_match: float
    rho_solid: float
    errors: dict                    # name -> {"statistics", "porod", "scale", "total"}
    curvature: float                # phi_open (1 - phi_open)
    chi2_red: float
    curves: list
    invariants: list
    tau: list
    options: Options
    single: list = field(default_factory=list)      # (q, I, dI) of every curve as analysed: no background, corrected
    sesans: list = field(default_factory=list)      # None or a dict of the SESANS data of every curve
    axis: float = np.nan                            # symmetry axis [deg] of two-dimensional patterns
    alternative: tuple | None = None                # (normalisation, values) with the other normalisation of the data
    warnings: list = field(default_factory=list)

    @property
    def rho(self):
        return np.array([c.rho for c in self.curves])

    @property
    def variance(self):
        return np.array([v.variance for v in self.invariants])

    @property
    def variance_sigma(self):
        return np.array([v.variance_sigma for v in self.invariants])

    @property
    def total_porosity(self):
        return self.phi_open + self.phi_closed

    def parabola(self, rho):
        """V(rho) of the fitted model [1e20 cm^-4]."""
        rho = np.asarray(rho, float)
        x = self.phi_closed / (1 - self.phi_open)
        return self.curvature * (rho - self.rho_match) ** 2 + (1 - self.phi_open) * x * (1 - x) * self.rho_solid**2

    def specific_surface(self):
        """S/V [1/nm] = pi phi (1 - phi) K/Q* and pore size 4 phi/(S/V) [nm], median over the curves; without closed
        pores only (nan otherwise). Independent of the absolute scale."""
        if self.model == "closed":
            return np.nan, np.nan
        sv = np.pi * self.curvature * np.median([v.porod / v.value for v in self.invariants])
        return float(sv), float(4 * self.phi_open / sv)

    def report(self):
        """The result as text."""
        e = self.errors
        lab = {"phi_open": "open porosity", "phi_closed": "closed porosity", "rho_match": "match point (1e10 cm^-2)",
               "rho_solid": "SLD of the solid (1e10 cm^-2)"}
        show = NAMES if self.model == "closed" else (("phi_open",) if self.model == "single" else ("phi_open", "rho_solid"))
        out = [f"model: {MODELS[self.model]}", "",
               f"{'':31s}{'value':>9s}{'± total':>10s}{'counting':>10s}{'Porod':>9s}{'scale':>9s}"]
        for n in show:
            out.append(f"{lab[n]:31s}{getattr(self, n):9.4f}{e[n]['total']:10.4f}{e[n]['statistics']:10.4f}"
                       f"{e[n]['porod']:9.4f}{e[n]['scale']:9.4f}")
        if self.model == "closed":
            out.append(f"{'total porosity':31s}{self.total_porosity:9.4f}")
        if self.model == "single":
            out.append(f"{'SLD of the solid (given)':31s}{self.rho_solid:9.4f}")
        sv, d = self.specific_surface()
        if np.isfinite(sv):
            out.append(f"{'S/V from the Porod law (1/nm)':31s}{sv:9.4f}   pore size 4φ/(S/V) = {d:.3g} nm")
        if np.isfinite(self.chi2_red):
            out.append(f"{'χ²_red of the contrast fit':31s}{self.chi2_red:9.3g}")
        out += ["", f"{'curve':20s}{'SLD':>7s}{'<Δρ²>':>10s}{'±':>9s}{'bkg':>10s}{'low q':>8s}{'tail':>8s}{'τ (MS)':>8s}"]
        for c, v, t in zip(self.curves, self.invariants, self.tau):
            out.append(f"{c.name[:19]:20s}{c.rho:7.2f}{v.variance:10.4f}{v.variance_sigma:9.4f}{v.background:10.4g}"
                       f"{100 * v.low_fraction:7.1f}%{100 * v.tail_fraction:7.1f}%{t:8.3f}")
        o = self.options
        if o.ms_correct:
            out += ["", f"corrected for multiple scattering: λ = {o.wavelength:g} nm, t = {10 * o.thickness:g} mm, "
                    f"data {NORMS[o.ms_norm]}"]
            if self.alternative:
                n, val = self.alternative
                out.append(f"   if the data are {NORMS[n]}: " + ("not possible" if val is None else
                           "open {:.4f}, closed {:.4f}".format(*val[:2])))
        for c, d in zip(self.curves, self.sesans):
            if d:
                out.append(f"SESANS {c.name}: τ = {d['tau'][0]:.3f} ± {d['tau'][1]:.3f} at λ and t of the SANS data"
                           f"{'' if d['saturated'] else ' (lower limit: no plateau)'}; scale of the low-q part {d['scale']:.2f}")
                if c.sesans.detector:
                    out.append(f"   detector {c.sesans.detector_text()}: " + (
                        f"up to {100 * c.sesans.missed:.3g} % of the neutrons missed it, added back from this curve"
                        if self.options.detector else "neutrons that missed it are not taken into account"))
                if self.options.shape:
                    out.append("   corrected for the sample shape: " + SampleShape.from_dict(self.options.shape).describe()
                               + (f" ({c.sesans.note})" if c.sesans.note else ""))
                for a, change, err in d.get("check", []):
                    out.append("   G at equal spin-echo length, longest against shortest wavelength"
                               + ("" if a is None else f" ({a:g}°)") + f": {100 * change:+.1f} ± {100 * err:.1f} %")
                if isinstance(c.sesans, SesansSet):
                    out.append("   spin-echo length at " + ", ".join(dict.fromkeys(f"{a:.0f}°" for a in c.sesans.theta()))
                               + f" to the axis, χ² = {d['chi2']:.2f}")
        if np.isfinite(self.axis):
            out += ["", f"oriented pores: axis at {self.axis:.1f}° from q_x, average over all directions (not over the ring)"]
            for c, v in zip(self.curves, self.invariants):
                if c.texture is not None:
                    q, tx = c.q, c.texture
                    m = lambda y: np.trapezoid(q**2 * (y - v.background), q)  # noqa: E731, B023
                    out.append(f"   {c.name}: invariant / ring average {m(tx.Il[:, 0]) / m(tx.ring):.3f}, with the axis turned by 90° "
                               f"it would be × {tx.other:.3f}")
        if self.warnings:
            out += [""] + ["! " + w for w in self.warnings]
        return "\n".join(out)


def _cut(c, o):
    m = np.isfinite(c.q) & np.isfinite(c.I) & (c.dI > 0) & (c.q > 0)
    if o.q_min:
        m &= c.q >= o.q_min
    if o.q_max:
        m &= c.q <= o.q_max
    q, k = np.unique(c.q[m], return_index=True)
    if q.size < 8:
        raise ValueError(f"{c.name}: fewer than 8 points in the q range")
    return q, c.I[m][k], c.dI[m][k]


def _q_porod(q, o):
    return o.q_porod if o.q_porod else o.porod_start * q[-1]


def _solve_model(model, rho, V, s, o):
    if model == "closed":
        return _fit_closed(rho, V, s, o.solid_majority)
    if model == "open":
        return _fit_open(rho, V, s, o.solid_majority, o.rho_solid)
    return _fit_single(rho, V, s, o.solid_majority, o.rho_solid)


#: starts of the Porod window tried for its systematic error, relative to the chosen one
SCAN = (0.7, 0.85, 1.2, 1.4)


def _reduce_patterns(used, o):
    """Two-dimensional patterns -> curves averaged over all directions about their common axis."""
    from .texture import add_map, components, find_axis

    pats = [c.pattern for c in used if c.pattern is not None]
    if not pats:
        return used, np.nan
    axis = find_axis(pats, o.texture, o.axis_deg, o.q_min, o.q_max)
    out = []
    for c in used:
        if c.pattern is None:
            if isinstance(c.sesans, SesansSet):
                c = replace(c, sesans=c.sesans.with_axis(axis))
            out.append(c)
            continue
        ses = c.sesans
        if ses is not None:
            ses = (ses if isinstance(ses, SesansSet) else SesansSet([ses])).with_axis(axis)
            ses.theta()                                        # every curve needs its direction
        p = c.pattern.subset(o.q_min, o.q_max)
        q, tx = components(p, axis, o.lmax)
        if o.ms_correct or ses is not None:
            add_map(tx, p)
        q2, t2 = components(p, axis + 90.0, 0)
        b = c.background if c.background is not None else 0.0
        if c.background is None:                               # rough: the smallest intensity at large q
            b = min(0.98 * tx.ring[-max(3, q.size // 10):].min(), np.inf)
        f = lambda x, y: np.trapezoid(x**2 * (y - b), x)  # noqa: E731, B023
        tx.other = float(f(q2, t2.Il[:, 0]) / f(q, tx.Il[:, 0]))
        out.append(replace(c, q=q, I=tx.Il[:, 0], dI=tx.dIl[:, 0], texture=tx, sesans=ses))
    return out, axis


class _LowQ:
    """Intensity below the first point of a curve or pattern: one function fitted to the SESANS data and the first points
    (:class:`pysasfit.pore.projection.Projection`). ``y``, ``dy``: the measured curve without background."""

    SHAPE = 0.02                                               # error of the fit beyond the counting errors (simulations)
    TOP, MOST = 6.0, 25                                        # points up to TOP times the first q, not more than MOST

    def __init__(self, ses, q, y, dy, o, tx=None, M=None):
        self.q = np.geomspace(min(0.2 / ses.delta[-1], q[0] / 5), q[0], 60)
        prior = np.sqrt(2) * max(o.scale_error, 0.02)          # both absolute scales are uncertain
        self.axis = None if tx is None else tx.axis
        if tx is None:
            self.m = self._first(q)
            self.at, start, err = q[self.m], y[self.m], dy[self.m]
        else:
            from .texture import harmonics

            qm, self.orders = tx.map[0], ses.projection.orders
            m = self._first(qm)
            self.at, start = qm[m], harmonics(M[m], self.axis, self.orders)
            rel = np.interp(np.log(self.at), np.log(q), dy / np.maximum(np.abs(y), 1e-3 * np.abs(y).max()))
            err = (rel * np.abs(start[:, 0]))[:, None] * np.where(self.orders > 0, np.sqrt(2), 1.0)
        self.fit = ses.connection(self.at, start, err, prior)
        self.fit.intensity(self.q, start)

    def _first(self, q):
        m = np.flatnonzero(q <= self.TOP * q[0])
        m = m if m.size >= 5 else np.arange(min(5, q.size))
        return m if m.size <= self.MOST else m[np.unique(np.linspace(0, m.size - 1, self.MOST).astype(int))]

    @property
    def scale(self):
        """Curve/SESANS."""
        return 1.0 / self.fit.u

    def __call__(self, I):
        """Intensity at :attr:`q` in the scale of the curve ``I``."""
        return self.fit.intensity(self.q, np.asarray(I)[self.m])[:, 0]

    def pattern(self, k, I):
        """(q, I(q, psi)) below the first point for a polar field ``I`` on the grid ``k``: for :func:`pysasfit.pore.texture.correct`."""
        from .texture import harmonics

        n_psi, x = I.shape[1], np.log(k)
        H = np.array([np.interp(np.log(self.at), x, h) for h in harmonics(I, self.axis, self.orders).T]).T
        low = self.fit.intensity(self.q, H)
        return self.q, low @ np.cos(np.outer(self.orders, np.pi * np.arange(n_psi) / n_psi - np.radians(self.axis)))

    def integral(self):
        """(int q^2 I dq, error) below the first point for the last intensities, averaged over all directions in space; sets
        :attr:`value` and :attr:`error`, this average at :attr:`q`."""
        from .projection import average

        v = average(self.fit.intensity(self.q, draws=True), self.fit.orders)
        self.value, self.error = v[0], np.std(v[1:], axis=0)
        f = np.trapezoid(self.q**2 * v, self.q, axis=1) + v[:, 0] * self.q[0] ** 3 / 3
        return float(f[0]), float(np.hypot(np.std(f[1:]), self.SHAPE * f[0]))


def _evaluate(c, cut, o, f=1.0, scale=1.0, field=False):
    """(Invariant, (q, I, dI) as analysed, tau, info, texture) of one curve; ``f`` moves the Porod window, ``scale`` multiplies
    the intensities. ``field``: info["field"] = (k, I(k, psi)) of the single scattering, with SESANS data below the first point."""
    q, I, dI = cut
    I, dI = scale * I, scale * dI
    bg = None if c.background is None else scale * c.background
    qp = f * _q_porod(q, o)
    v0 = invariant(q, I, dI, qp, bg)
    y = I - v0.background
    info, tx, low = None, c.texture, None
    if c.sesans is not None:
        low = _LowQ(c.sesans, q, y, dI, o, tx, None if tx is None else scale * tx.map[1] - v0.background)
    if not o.ms_correct:
        if low is not None:
            v0 = invariant(q, I, dI, qp, bg, low=low.integral())
        ring = c.texture.ring if c.texture is not None and c.texture.ring.size == q.size else I
        S0 = multiple_scattering(q, scale * ring if ring is not I else I, o.wavelength, o.thickness, v0.background)
        tau, single, v = tau_from_measured(S0, o.ms_norm), (q, y, dI), v0
    else:
        _hi, P, _off = _porod_weights(q, dI, qp, bg)
        row = _porod_weights(q, dI, qp, 0.0)[1][0]
        below = o.ms_low
        if below == "auto":
            all_ = np.trapezoid(q * y, q) + y[0] * q[0] ** 2 / 2
            below = "unscattered" if y[0] * q[0] ** 2 / 2 > 0.2 * all_ else "constant"
        elif below not in ("constant", "unscattered"):
            raise ValueError("ms_low must be auto, constant or unscattered")
        if c.texture is None:
            y1, tau, J, inf = single_scattering(q, y, o.wavelength, o.thickness, o.ms_norm, row,
                                                (None if below == "constant" else below) if low is None else (low.q, low))
        else:
            from .texture import correct

            new, tau, inf = correct(tx, q, o.wavelength, o.thickness, o.ms_norm, v0.background, scale, qp, below,
                                    None if low is None else low.pattern)
            y1 = new.Il[:, 0].copy()
            new.Il[:, 0] += v0.background                      # as in the measured components
            new.ring += v0.background
            # error propagation: with the derivatives of the isotropic formula for the ring average
            J = single_scattering(q, scale * tx.ring - v0.background, o.wavelength, o.thickness, o.ms_norm, row,
                                  None if below == "constant" else below)[2]
        J = J - np.outer(J.sum(1), P[1])                       # y = I - B(I)
        d1 = np.sqrt((J**2) @ dI**2)
        v = invariant(q, y1, d1, qp, 0.0, low=None if low is None else low.integral(), chain=(J, dI))
        v.background, v.porod_chi2 = v0.background, v0.porod_chi2
        single = (q, y1, d1)
        if inf["clipped"] > 0:
            info = "noise"
        tx = tx if tx is None else new
    if low is not None:
        info = {"tau": c.sesans.tau(o.wavelength, o.thickness), "saturated": c.sesans.saturated, "scale": low.scale,
                "chi2": c.sesans.chi2, "overlap": float(q[0] * c.sesans.delta[0]), "low": (low.q, low.value),
                "low_error": low.error}
        if field:
            info["field"] = inf["field"] if o.ms_correct and tx is not None else _field(low, single, v, c.texture, scale)
    return v, single, tau, info, tx


def _field(low, single, v, tx, scale):
    """(k, I(k, psi)) of a curve or, with ``tx``, of a pattern as it was measured: SESANS below the first point, the Porod law above
    the last ones."""
    from ..core import ms2d

    q, y, _d = single
    if tx is None:
        k = ms2d.log_grid(low.q[0], q[-1])
        I = ms2d.extend(q, y[:, None], k, 1, (low.q, low.value[:, None]), v.q_porod)
        if v.porod > 0:
            I[k >= v.q_porod, 0] = v.porod / k[k >= v.q_porod] ** 4
        return k, I
    qm, M, _p = tx.map
    k = ms2d.log_grid(min(qm[0], q[0]), max(qm[-1], q[-1]), 768)
    M = scale * M - v.background
    return k, ms2d.extend(qm, M, k, 64, low.pattern(k, ms2d.extend(qm, M, k, 64, "constant", v.q_porod)), v.q_porod)


def _prepare_sesans(used, cut, o, model):
    """The curves with their SESANS data as if every scattered neutron had reached the detector (``o.detector``) and the sample were
    a flat plate (``o.shape``). Both need what the analysis finds, the single scattering at larger angles and the mean SLD of the
    sample: repeated until nothing changes."""
    shape = SampleShape.from_dict(o.shape) if o.shape else None
    det = [o.detector and c.sesans is not None and c.sesans.detector for c in used]
    if not any(c.sesans is not None for c in used) or not (shape or any(det)):
        return used
    rho = np.array([c.rho for c in used], float)
    free = shape is not None and shape.sld is None
    slds = 0.7 * o.rho_solid + 0.3 * rho if free else np.full(rho.size, shape.sld if shape else 0.0)

    def corrected(slds, fields):
        out = []
        for c, v, f in zip(used, slds, fields):
            s = c.sesans
            if f is not None:
                s = s.with_detector(*f, shape)
            if s is not None and shape:
                s = s.with_shape(replace(shape, sld=float(v)))
            out.append(replace(c, sesans=s))
        return out

    now = corrected(slds, [None] * len(used))
    if not (free or any(det)):
        return now
    for _ in range(8):
        ev = [_evaluate(c, d, o, field=f) for c, d, f in zip(now, cut, det)]
        old, change = slds, 0.0
        if free:                                               # the porosity itself hardly depends on the refraction
            p, x, _match, solid = _solve_model(model, rho, np.array([e[0].variance for e in ev]),
                                               np.array([e[0].variance_sigma for e in ev]), o)[0]
            slds = (1 - p - max(x, 0)) * solid + p * rho
            change = np.max(np.abs(slds - old)) / 0.01
        fields = [(e[3]["field"][0], np.maximum(e[3]["field"][1], 0) / e[3]["scale"]) if f else None for e, f in zip(ev, det)]
        new = corrected(slds, fields)
        for a, b, f in zip(now, new, det):
            if f:                                              # in units of 1/10 of the errors
                a, b = a.sesans, b.sesans
                change = max(change, 10 * abs(a.plateau()[0] - b.plateau()[0]) / np.hypot(b.plateau()[1], 1e-3 * b.plateau()[0]))
        now = new
        if change < 1:
            break
    return now


def analyse(curves, options=None, n_mc=2000, seed=0):
    """Porosity from the invariants of ``curves`` (those with ``use``). Returns a :class:`Result`.

    Error budget: *statistics* (counting errors, Monte Carlo through the non-linear solution; scaled by χ² when the
    contrasts scatter more than their errors), *porod* (largest change when the start of the Porod window is moved,
    :data:`SCAN`), *scale* (all intensities changed together by ``scale_error``); *total* is their quadratic sum."""
    o = options or Options()
    used = [c for c in curves if c.use]
    n = len(used)
    if n == 0:
        raise ValueError("no curve is selected")
    model = o.model
    rho = np.array([c.rho for c in used], float)
    n_diff = np.unique(np.round(rho, 6)).size
    if model == "auto":
        model = "closed" if n_diff >= 3 else ("open" if n_diff == 2 else "single")
    need = {"closed": 3, "open": 2, "single": 1}[model]
    if n_diff < need:
        raise ValueError(f"this model needs at least {need} different solvent SLDs, there are {n_diff}")
    used, axis = _reduce_patterns(used, o)
    cut = [_cut(c, o) for c in used]
    used = _prepare_sesans(used, cut, o, model)

    def evaluate(f=1.0, scale=1.0, opt=o):
        return [_evaluate(c, d, opt, f, scale) for c, d in zip(used, cut)]

    def solution(ev, opt=o):
        return _solve_model(model, rho, np.array([e[0].variance for e in ev]),
                            np.array([e[0].variance_sigma for e in ev]), opt)[0]

    ev = evaluate()
    inv, single, tau, info, textures = (list(x) for x in zip(*ev))
    V, s = np.array([v.variance for v in inv]), np.array([v.variance_sigma for v in inv])
    if np.any(V <= 0):
        bad = [c.name for c, v in zip(used, V) if v <= 0]
        raise ValueError(f"negative invariant ({', '.join(bad)}): check the background")
    val, curv, chi2, solve = _solve_model(model, rho, V, s, o)
    k = np.sqrt(chi2) if np.isfinite(chi2) and chi2 > 1 else 1.0
    draws = np.array([solve(V + k * s * z) for z in np.random.default_rng(seed).standard_normal((n_mc, n))])
    stat = np.nanstd(draws, axis=0)
    porod = np.zeros(4)
    failed = 0
    if o.scan:
        for f in SCAN:
            try:
                porod = np.fmax(porod, np.abs(solution(evaluate(f)) - val))
            except ValueError:
                failed += 1
    scale = np.zeros(4)
    scale_failed = False
    if o.scale_error:
        for e in (1 - o.scale_error, 1 + o.scale_error):
            try:                                               # not simply V * e with the multiple-scattering correction
                x = solution(evaluate(1.0, e)) if o.ms_correct else solve(V * e)
                scale = np.fmax(scale, np.abs(x - val))
            except ValueError:
                scale_failed = True
    alternative = None
    if o.ms_correct:
        other = replace(o, ms_norm=next(m for m in NORMS if m != o.ms_norm))
        try:
            alternative = (other.ms_norm, solution(evaluate(opt=other), other))
        except ValueError:
            alternative = (other.ms_norm, None)
    total = np.sqrt(stat**2 + porod**2 + scale**2)
    errors = {m: {"statistics": float(a), "porod": float(b), "scale": float(c), "total": float(d)}
              for m, a, b, c, d in zip(NAMES, stat, porod, scale, total)}
    ses = [i if isinstance(i, dict) else None for i in info]
    for c, d in zip(used, ses):
        if d:
            each = c.sesans.directions() if isinstance(c.sesans, SesansSet) else {c.sesans.angle: c.sesans}
            d["check"] = [(a, *x) for a, x in ((a, s.wavelength_check()) for a, s in each.items()) if x and x[1] < CHECK]
    shown = [c if t is c.texture else replace(c, texture=t) for c, t in zip(used, textures)]
    res = Result(model, *map(float, val), errors, curv, chi2, shown, inv, tau, o, single, ses, axis, alternative)
    res.warnings = _warnings(res, failed)
    res.warnings += [f"{c.name}: noise dominates the multiple-scattering correction" for c, i in zip(used, info)
                     if i == "noise"]
    if scale_failed:
        res.warnings.append("the scale error could not be propagated in both directions")
    return res


def _warnings(r, failed):
    w, o = [], r.options
    if r.curvature > 0.25:
        w.append("φ(1−φ) from the invariants is larger than 1/4: porosity set to 0.5; check the absolute scale, the "
                 "sample thickness and the SLDs")
    elif r.curvature > 0.235:
        w.append("porosity close to 0.5: φ(1−φ) hardly changes there, so small errors of the invariant have a large effect")
    for c, v, t, d in zip(r.curves, r.invariants, r.tau, r.sesans or [None] * len(r.curves)):
        if not np.isfinite(t):
            w.append(f"{c.name}: more than 100 % of the neutrons would be scattered: check thickness, wavelength, absolute "
                     "scale and the normalisation of the data")
        elif t > o.ms_warning and not o.ms_correct:
            w.append(f"{c.name}: about {t:.2f} scattering events per neutron (τ, lower limit): multiple scattering "
                     "distorts the curve and its invariant; switch the correction on"
                     + ", or use a thinner sample or a shorter wavelength")
        elif t > 2 and o.ms_correct:
            w.append(f"{c.name}: τ = {t:.1f}: the multiple-scattering correction is large, small errors of the scale and "
                     "of the thickness are amplified")
        if v.low_fraction > 0.05 and not d:
            w.append(f"{c.name}: {100 * v.low_fraction:.0f} % of the invariant lies below the first point: the curve "
                     "does not reach the structure peak or a plateau (SESANS data can fill this gap)")
        if v.tail_fraction > 0.25:
            w.append(f"{c.name}: {100 * v.tail_fraction:.0f} % of the invariant comes from the extrapolated Porod tail")
        if v.porod <= 0:
            w.append(f"{c.name}: negative Porod constant: move the start of the Porod window or fix the background")
    if o.ms_correct and max(r.tau) > o.ms_warning:
        w.append("the corrected porosity depends on how the data were normalised: see the value for the other normalisation")
    for c, d, t in zip(r.curves, r.sesans, r.tau):
        if not d:
            continue
        if not d["saturated"]:
            w.append(f"{c.name}: the SESANS curve has no plateau: larger structures than its spin-echo lengths are missing")
        if d["overlap"] > OVERLAP:
            w.append(f"{c.name}: the shortest spin-echo length ({c.sesans.delta[0]:.3g} nm) is too large to connect SESANS with the first "
                     f"point; needed: below {OVERLAP / c.q[0]:.3g} nm")
        if abs(np.log(d["scale"])) > 0.25:
            w.append(f"{c.name}: SESANS and scattering differ by a factor {d['scale']:.2f} at the first points: absolute "
                     "scale, thickness or multiple scattering")
        sets = c.sesans.sets if isinstance(c.sesans, SesansSet) else [c.sesans]
        if o.detector and c.sesans.detector:
            if c.sesans.missed > 0.4:
                w.append(f"{c.name}: up to {100 * c.sesans.missed:.0f} % of the neutrons miss the detector of the SESANS instrument: "
                         "leave out the longest wavelengths or use a thinner sample")
            q_max = max(np.max(4 * np.pi / np.asarray(s.wavelength) * np.sin(np.fmin(*np.atleast_2d(s.acceptance).T).clip(0, np.pi) / 2))
                        for s in sets if s.detector)
            if q_max < 0.9 * c.q[0]:
                w.append(f"{c.name}: the detector of the SESANS instrument ends at q = {q_max:.2g}, the curve starts at {c.q[0]:.2g} 1/nm: "
                         "the scattering between them is interpolated")
        for a, change, err in d.get("check", []):
            if abs(change) > max(3 * err, 0.02):
                w.append(f"{c.name}: G at equal spin-echo length depends on the wavelength ({100 * change:+.0f} ± {100 * err:.0f} % from "
                         "the shortest to the longest): check the angles of the detector and the sample shape")
        if o.shape:
            path = 10 * (c.sesans.sets[0] if isinstance(c.sesans, SesansSet) else c.sesans).thickness
            if abs(path / (10 * o.thickness) - 1) > 0.1 and o.ms_correct:
                w.append(f"{c.name}: the mean path through the sample shape is {path:.3g} mm, the thickness for the multiple "
                         f"scattering of the curve {10 * o.thickness:.3g} mm: right only if it was measured on another sample")
        a, b = d["tau"]
        if o.ms_correct and d["saturated"] and abs(t - a) > 0.15 * a + 2 * b:
            w.append(f"{c.name}: τ from the corrected curve ({t:.2f}) and from SESANS ({a:.2f}) differ: try the other "
                     "normalisation, check the thickness")
    for c in r.curves:
        tx = c.texture
        if tx is None:
            continue
        if tx.tail > 0.05:
            w.append(f"{c.name}: the texture is very sharp: the multiple-scattering correction of single directions is not reliable")
        if tx.asymmetry > 0.05:
            w.append(f"{c.name}: the pattern is not symmetric about the axis ({100 * tx.asymmetry:.0f} %): a single "
                     "orientation of the sample is then not enough")
        if abs(tx.other - 1) > 0.05 and o.texture != "angle":
            w.append(f"{c.name}: the invariant depends on the direction of the axis (× {tx.other:.2f} if turned by 90°): "
                     "make sure that the kind of texture is right")
    if np.isfinite(r.axis):
        if any(c.texture is None for c in r.curves):
            w.append("one-dimensional curves are mixed with patterns of an oriented sample: a ring average has the wrong "
                     "invariant")
        w.append("the axis is assumed to be perpendicular to the beam; the pattern cannot show a tilt")
    if r.model == "closed":
        if r.phi_closed < 0:
            w.append("negative closed porosity: consistent with none if the error is larger, otherwise the background "
                     "or the scale of single curves is wrong")
        if not r.rho.min() < r.rho_match < r.rho.max():
            w.append("the match point is outside the measured solvent SLDs (extrapolated)")
        if np.isfinite(r.chi2_red) and r.chi2_red > 4:
            w.append("the invariants scatter around the parabola more than their errors (scale of single curves, H/D "
                     "exchange, incomplete filling)")
    if r.model == "open" and len(r.curves) == 2:
        w.append("two contrasts: closed pores, H/D exchange or incomplete filling cannot be recognised")
    if o.scan and failed == len(SCAN):
        w.append("the Porod window could not be varied: its systematic error is missing")
    return w
