"""SESANS data of a sample next to its scattering curve: the part of the invariant below the first point, and tau.

G(delta) - G(0) = ln(P/P0)/(lambda^2 t) is free of multiple scattering. Its plateau -G(0) gives the mean number of scattering events
tau = lambda^2 t G(0), and the projected correlation function, fitted by :class:`pysasfit.pore.projection.Projection`, the intensity
at the q that the instrument did not reach.

A textured sample gives a different curve for every direction of the spin-echo length (:attr:`Sesans.angle`). With the
symmetry axis in the detector plane, :class:`SesansSet` combines several directions; the invariant needs the average over all
directions in space.

Neutrons scattered beyond the largest angles of the detector (:attr:`Sesans.acceptance`, from the .ses file) are missing in the
measured polarisation, more of them at longer wavelengths: the measured curve is a Hankel transform that ends at
q_max = 4 pi/lambda sin(theta_max/2) (Kohlbrecher & Studer, J. Appl. Cryst. 50 (2017) 1395). :meth:`Sesans.with_detector` adds the
missing part, which follows from the scattering at larger q in the SANS curve, for any number of scattering events
(:func:`pysasfit.core.ms2d.sesans_missed`). In time-of-flight data every spin-echo length has its own wavelength; several files
(settings of the instrument) make one curve with :meth:`Sesans.join`.

Lengths in nm, G in nm^-2 cm^-1, I in 1/cm, angles in degrees.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field, replace

import numpy as np

from ..core import hankel
from .projection import Projection, average

__all__ = ["Sesans", "SesansSet"]


def _angles(a):
    """Largest angles [rad] along and across the spin-echo length, last axis of size 2. 90 deg, inf or 0: no limit (inf). nan: not
    known; with one known angle the detector is taken as round, as in SASfit: (angle, nan)."""
    a = np.asarray(a, float)
    a = np.where(np.isnan(a) | ((a > 0) & (a < 1.5)), a, np.inf)
    along, across = a[..., 0], a[..., 1]
    other = np.isnan(along)
    along, across = np.where(other, across, along), np.where(other, np.nan, across)
    none = np.isnan(along) | np.isinf(along) & np.isnan(across)
    return np.stack([np.where(none, np.inf, along), np.where(none, np.inf, across)], axis=-1)


class _Fitted:
    """What one curve and a set of curves have in common: the fitted projected correlation function."""

    @property
    def projection(self):
        """The fit of the SESANS data alone."""
        method = hankel.defaults()["method"]
        if self._fit is None or self._fit.method != method:
            self._fit = Projection(self._curves(), self._orders(), method=method)
        return self._fit

    def connection(self, q, I, dI, prior):
        """The fit together with the first points of the scattering curve; kept for the next call with the same points."""
        method = hankel.defaults()["method"]
        key = (np.asarray(q, float).tobytes(), round(float(prior), 6), method)
        if key not in self._joint:
            self._joint = {key: Projection(self._curves(), self._orders(), q, I, dI, prior, method=method)}
        return self._joint[key]

    @property
    def chi2(self):
        return self.projection.chi2

    def plateau(self):
        """G(0) [nm^-2 cm^-1], the same for every direction of the spin-echo length, and its error; a lower limit if not
        :attr:`saturated`."""
        return self.projection.plateau()

    def tau(self, wavelength, thickness):
        """Mean number of scattering events, and its error, of a sample ``thickness`` [cm] at ``wavelength`` [nm]."""
        g, s = self.plateau()
        return wavelength**2 * thickness * g, wavelength**2 * thickness * s

    def harmonics(self, q):
        """(orders n, I_n(q)) of the scattering in the detector plane, I(q, psi) = sum_n I_n cos(n psi) with psi from the axis [1/cm];
        shape (q, orders). From the SESANS data alone."""
        return self.projection.orders, self.projection.intensity(q)

    def intensity(self, q):
        """(I(q), error) in 1/cm, averaged over all directions in space, from the SESANS data alone: reliable up to about
        1/(shortest spin-echo length)."""
        d = average(self.projection.intensity(q, draws=True), self.projection.orders)
        return d[0], np.std(d[1:], axis=0)


@dataclass
class Sesans(_Fitted):
    """One SESANS curve: spin-echo length ``delta``, ``G`` = G(delta) - G(0) and its error ``dG``. ``angle``: direction of the
    spin-echo length [deg] in the frame of the two-dimensional patterns (from q_x towards q_y), for textured samples.
    ``wavelength`` [nm] and ``thickness`` [cm] (one value or one per point) are those with which G was calculated from the
    polarisation; only :meth:`with_shape` and :meth:`with_detector` need them. ``acceptance``: largest scattering angles [rad] that
    reach the detector, along and across the spin-echo length, one pair or one per point; inf: no limit; nan across: round detector;
    None: not known, all scattered neutrons are taken as detected. ``parts``: the files of a curve made by :meth:`join`; ``missed``:
    largest share of the neutrons that :meth:`with_detector` added."""

    delta: np.ndarray
    G: np.ndarray
    dG: np.ndarray
    name: str = ""
    path: str | None = None
    load_options: dict = field(default_factory=dict)
    angle: float | None = None
    wavelength: np.ndarray | float | None = None
    thickness: np.ndarray | float | None = None
    note: str = ""
    acceptance: np.ndarray | None = None
    parts: list | None = field(default=None, repr=False)
    missed: float = 0.0

    def __post_init__(self):
        self.delta, self.G, self.dG = (np.asarray(v, float) for v in (self.delta, self.G, self.dG))
        if not self.delta.ndim == 1 or not self.delta.shape == self.G.shape == self.dG.shape:
            raise ValueError(f"{self.name}: delta, G and dG must have the same length")
        ok = np.isfinite(self.G) & np.isfinite(self.dG) & (self.dG > 0) & (self.delta > 0)
        o = np.argsort(self.delta[ok], kind="stable")
        for name in ("wavelength", "thickness"):
            if np.ndim(getattr(self, name)) == 1:
                setattr(self, name, np.asarray(getattr(self, name), float)[ok][o])
        if self.acceptance is not None:
            self.acceptance = np.asarray(self.acceptance, float)
            if self.acceptance.shape not in ((2,), (ok.size, 2)):
                raise ValueError(f"{self.name}: the size of the detector needs two angles, or two for every point")
            if self.acceptance.ndim == 2:
                self.acceptance = self.acceptance[ok][o]
            self.acceptance = _angles(self.acceptance)
            if np.all(np.isinf(self.acceptance)):
                self.acceptance = None
        self.delta, self.G, self.dG = (v[ok][o] for v in (self.delta, self.G, self.dG))
        if self.delta.size < 5:
            raise ValueError(f"{self.name}: at least 5 SESANS points with errors are needed")
        self._fit, self._joint = None, {}

    def _curves(self):
        return [(self.delta, self.G, self.dG, 0.0)]

    def _orders(self):
        return (0,)

    @classmethod
    def load(cls, path, angle=None, **options):
        """Read a ``.ses`` file (:func:`pysasfit.core.sesans_io.load_sesans`; ``options``: its delta_unit, wavelength_unit,
        thickness_cm, theta_max and theta_max_y for files with wrong or missing values; 0: without the angle of the file). If there
        is only one of the two largest angles, the detector is taken as round."""
        from ..core.sesans_io import load_sesans

        d = load_sesans(path, length_unit="nm", **options)
        acc = None
        if d.theta_max or d.theta_max_y:
            acc = [d.theta_max or np.nan, d.theta_max_y or np.nan]
        elif d.q_accept:                                       # Delft files: largest q instead of the angle
            a = 2 * np.arcsin(np.minimum(d.q_accept * d.wavelength / (4 * np.pi), 1))
            acc = np.column_stack([a, np.full(np.shape(a), np.nan)])
        return cls(d.delta, d.G, d.dG, os.path.splitext(os.path.basename(str(path)))[0], os.path.abspath(str(path)),
                   {k: v for k, v in options.items() if v is not None}, angle, d.wavelength, d.thickness, acceptance=acc)

    @classmethod
    def join(cls, curves):
        """One curve from several files of the same sample, e.g. the settings of a time-of-flight instrument. Every point keeps
        its own wavelength, thickness and detector size; ``parts`` keeps the files."""
        parts = [p for c in curves for p in (c.parts or [c])]
        if len(parts) == 1:
            return parts[0]
        if not parts:
            raise ValueError("no SESANS curves")
        if len({p.angle for p in parts}) > 1:
            raise ValueError("SESANS curves of different directions cannot be joined")

        def points(name, shape=(), unknown=np.nan):
            v = [getattr(p, name) for p in parts]
            if all(x is None for x in v):
                return None
            return np.concatenate([np.broadcast_to(unknown if x is None else np.asarray(x, float), (p.delta.size, *shape))
                                   for x, p in zip(v, parts)])

        return cls(*(np.concatenate([getattr(p, n) for p in parts]) for n in ("delta", "G", "dG")),
                   ", ".join(p.name for p in parts), angle=parts[0].angle, wavelength=points("wavelength"),
                   thickness=points("thickness"), acceptance=points("acceptance", (2,), np.inf), parts=parts)

    # ------------------------------------------------------------------ instrument and sample
    def _phase(self):
        """lambda^2 t of every point, or None if the wavelength or the thickness is not known."""
        if self.wavelength is None or self.thickness is None:
            return None
        lt = np.broadcast_to(np.asarray(self.wavelength, float) ** 2 * np.asarray(self.thickness, float), self.delta.shape)
        return lt if np.all(np.isfinite(lt)) and np.all(lt > 0) else None

    @property
    def detector(self):
        """The limits of the detector are known and matter: angles, wavelength and thickness are given."""
        return self.acceptance is not None and bool(np.isfinite(self.acceptance).any()) and self._phase() is not None

    def angles(self):
        """:attr:`acceptance` as nested lists for files and scripts: None across = round detector, 90 deg = no limit."""
        a = np.where(np.isinf(self.acceptance), np.pi / 2, self.acceptance)
        return np.where(np.isnan(a), None, a).tolist()

    def detector_text(self):
        """Largest angles as text, e.g. "±4.8 × ±6.3 mrad" or "±4.8 mrad, round"."""
        if self.acceptance is None or not np.isfinite(self.acceptance).any():
            return "no limit"
        a = 1e3 * np.atleast_2d(self.acceptance)

        def one(v):
            v = v[np.isfinite(v)]
            if not v.size:
                return "no limit"
            return f"±{v.min():.3g}" + (f"…{v.max():.3g}" if v.max() > 1.005 * v.min() else "")

        return f"{one(a[:, 0])} mrad, round" if np.isnan(a[:, 1]).all() else f"{one(a[:, 0])} × {one(a[:, 1])} mrad"

    def with_detector(self, k, I, shape=None):
        """The curve as if every scattered neutron had been detected, for the single scattering ``I(k, psi)`` [1/cm] on the grid
        of :func:`pysasfit.core.ms2d.log_grid`. ``shape``: the sample, if it is not the flat plate of the file (its mean path counts;
        :meth:`with_shape` comes after this)."""
        return _with_detector([self], k, I, shape)[0]

    def with_shape(self, shape):
        """The curve of the material itself: corrected for the path lengths and the refraction of a
        :class:`pysasfit.core.sample_shape.SampleShape`. Points at which the shape leaves no information are dropped."""
        lt = self._phase()
        if lt is None:
            raise ValueError(f"{self.name}: the correction for the sample shape needs the wavelength and the thickness of the "
                             "SESANS data")
        lam = np.broadcast_to(np.asarray(self.wavelength, float), self.delta.shape)
        P = np.exp(lt * self.G)
        angle = None if self.angle is None else float(self.angle)
        G, dG = shape.material(self.delta, P, P * lt * self.dG, lam, angle)
        lost = int(np.sum(~(np.isfinite(G) & np.isfinite(dG))))
        if self.delta.size - lost < 5:
            raise ValueError(f"{self.name}: with this sample shape only {self.delta.size - lost} SESANS points can be corrected")
        return replace(self, G=G, dG=dG, wavelength=lam.copy(), thickness=shape.summary(angle)["mean"] / 10,
                       note=f"{lost} of {self.delta.size} points dropped" if lost else "")

    @property
    def saturated(self):
        """G has reached its plateau: the largest structures are inside the range of spin-echo lengths."""
        n = max(3, self.G.size // 6)
        return bool(np.ptp(self.G[-n:]) < 0.1 * np.ptp(self.G) + 2 * np.median(self.dG[-n:]))

    @property
    def fit(self):
        """G(delta) - G(0) of the fitted correlation function at the points."""
        return self.projection.fit

    def wavelength_check(self):
        """(change, error): relative change of G from the shortest to the longest wavelength *at equal spin-echo length*, or None
        with a single wavelength. Zero for correct data; neutrons that miss the detector make it negative. The error is large when
        no spin-echo length was measured with different wavelengths. A wrong thickness does not show up here."""
        if np.ndim(self.wavelength) == 0 or not np.ptp(self.wavelength) > 0.01 * np.min(self.wavelength):
            return None
        l2 = self.wavelength**2
        h = self.fit * (l2 - l2.min()) / np.ptp(l2)
        h = h - self.projection.smooth(h)                      # what no smooth G(delta) can explain
        w = 1 / self.dG**2
        n = np.sum(w * h * h)
        return float(np.sum(w * h * (self.G - self.fit)) / n), float(self.projection.noise / np.sqrt(n))


def _with_detector(sets, k, I, shape=None):
    """:meth:`Sesans.with_detector` for several curves of one sample (one calculation of the multiple scattering)."""
    from ..core.ms2d import sesans_missed

    use = [s for s in sets if s.detector]
    if not use:
        return list(sets)
    join = lambda f: np.concatenate([np.broadcast_to(f(s), s.delta.shape) for s in use])  # noqa: E731
    t = join(lambda s: s.thickness if shape is None else shape.summary(s.angle)["mean"] / 10)
    m0, m = sesans_missed(k, I, join(lambda s: s.delta), join(lambda s: s.angle or 0.0), join(lambda s: s.wavelength), t,
                          np.concatenate([np.broadcast_to(s.acceptance, (s.delta.size, 2)) for s in use]))
    done, a = {}, 0
    for s in use:
        j = slice(a, a + s.delta.size)
        a = j.stop
        lt = s._phase()
        P = (1 - m0[j]) * np.exp(lt * s.G)
        with np.errstate(invalid="ignore", divide="ignore"):
            G = np.where(P + m[j] > 0, np.log(P + m[j]) / lt, np.nan)
        done[id(s)] = replace(s, G=G, dG=s.dG * P / np.where(P + m[j] > 0, P + m[j], np.nan), missed=float(m0[j].max()))
    return [done.get(id(s), s) for s in sets]


class SesansSet(_Fitted):
    """SESANS curves ``sets`` of one textured sample, each with its :attr:`Sesans.angle`, and the symmetry axis ``axis`` [deg]
    (perpendicular to the beam). Behaves like one :class:`Sesans` whose intensity is the average over all directions in space.

    ``orders``: highest harmonic cos(n chi) of the fitted function; default two times the number of different angles to the axis
    minus 2, at most 6."""

    def __init__(self, sets, axis=None, orders=None):
        self.sets = list(sets)
        if not self.sets:
            raise ValueError("no SESANS curves")
        self.axis, self.orders = axis, orders
        self._fit, self._joint = None, {}
        self.delta = np.unique(np.concatenate([s.delta for s in self.sets]))

    @property
    def name(self):
        return ", ".join(s.name for s in self.sets)

    def with_shape(self, shape):
        """Every curve corrected for the sample shape in its own direction (:meth:`Sesans.with_shape`)."""
        return SesansSet([s.with_shape(shape) for s in self.sets], self.axis, self.orders)

    def with_detector(self, k, I, shape=None):
        """Every curve with the neutrons that missed the detector (:meth:`Sesans.with_detector`)."""
        return SesansSet(_with_detector(self.sets, k, I, shape), self.axis, self.orders)

    @property
    def detector(self):
        return any(s.detector for s in self.sets)

    def detector_text(self):
        t = list(dict.fromkeys(s.detector_text() for s in self.sets))
        return ", ".join(t[:2]) + (" …" if len(t) > 2 else "")

    @property
    def missed(self):
        return max(s.missed for s in self.sets)

    @property
    def note(self):
        return "; ".join(f"{s.name}: {s.note}" for s in self.sets if s.note)

    def with_axis(self, axis):
        """The same curves with the axis of the patterns."""
        return SesansSet(self.sets, float(axis), self.orders)

    def theta(self):
        """Angles between the spin-echo lengths and the axis, folded to 0 ... 90 deg."""
        if any(s.angle is None for s in self.sets):
            raise ValueError("every SESANS curve of a textured sample needs the direction of its spin-echo length")
        if self.axis is None or not np.isfinite(self.axis):
            raise ValueError("the symmetry axis is not known")
        a = np.abs((np.array([s.angle for s in self.sets], float) - self.axis + 90) % 180 - 90)
        return a

    def _curves(self):
        return [(s.delta, s.G, s.dG, a) for s, a in zip(self.sets, self.theta())]

    def _orders(self):
        n = np.unique(np.round(self.theta() / 5)).size         # directions closer than 5 deg are not different
        if n < 2:
            raise ValueError("SESANS of a textured sample: at least two different angles between the spin-echo length and the "
                             "axis are needed (better 0, 30, 60 and 90 deg)")
        return np.arange(0, (self.orders if self.orders is not None else min(2 * (n - 1), 6)) + 1, 2)

    @property
    def fits(self):
        """G(delta) - G(0) of the fitted correlation function at the points of every curve."""
        return self.projection.fits()

    @property
    def saturated(self):
        """All curves have reached the common plateau: the last points are within 3 % (or their errors) of -G(0)."""
        G0 = self.plateau()[0]
        return all(-np.mean(s.G[-3:]) > 0.97 * G0 - 2 * np.mean(s.dG[-3:]) for s in self.directions().values())

    def directions(self):
        """{angle: curve} with the files of every direction joined."""
        out = {}
        for s in self.sets:
            out.setdefault(None if s.angle is None else round(float(s.angle), 3), []).append(s)
        return {a: Sesans.join(v) for a, v in out.items()}
