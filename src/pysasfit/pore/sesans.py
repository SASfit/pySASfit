"""SESANS data of a sample next to its scattering curve: the part of the invariant below the first point, and tau.

G(delta) - G(0) = ln(P/P0)/(lambda^2 t) is free of multiple scattering. Its plateau -G(0) = -2 int C(r) dr gives the
mean number of scattering events tau = lambda^2 t G(0), and the regularised Abel inversion of pySASmorph
(:func:`pysasfit.morph.sesans.invert_sesans`) gives C(r), i.e. the intensity at the q that the instrument did not reach.

A textured sample gives a different curve for every direction of the spin-echo length (:attr:`Sesans.angle`). With the
symmetry axis in the detector plane, :class:`SesansSet` combines several directions: the correlation function

    C(r, mu) = sum_l C_l(r) P_l(mu),   G(delta, theta) - G(0) = 2 int [C(r, mu) - C(s, 0)] ds,  r^2 = delta^2 + s^2,

with mu = delta cos(theta)/r (theta: angle between the spin-echo length and the axis) is fitted to all of them together;
C_0 is the average over all directions in space that the invariant needs.

Lengths in nm, G in nm^-2 cm^-1, I in 1/cm, angles in degrees.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.special import eval_legendre, spherical_jn

__all__ = ["Sesans", "SesansSet"]


@dataclass
class Sesans:
    """One SESANS curve: spin-echo length ``delta``, ``G`` = G(delta) - G(0) and its error ``dG``. ``angle``: direction of the
    spin-echo length [deg] in the frame of the two-dimensional patterns (from q_x towards q_y), for textured samples.
    ``wavelength`` [nm] (one value or one per point) and ``thickness`` [cm] are those with which G was calculated from the
    polarisation; only :meth:`with_shape` needs them."""

    delta: np.ndarray
    G: np.ndarray
    dG: np.ndarray
    name: str = ""
    path: str | None = None
    load_options: dict = field(default_factory=dict)
    angle: float | None = None
    wavelength: np.ndarray | float | None = None
    thickness: float | None = None
    note: str = ""

    def __post_init__(self):
        self.delta, self.G, self.dG = (np.asarray(v, float) for v in (self.delta, self.G, self.dG))
        if not self.delta.ndim == 1 or not self.delta.shape == self.G.shape == self.dG.shape:
            raise ValueError(f"{self.name}: delta, G and dG must have the same length")
        ok = np.isfinite(self.G) & np.isfinite(self.dG) & (self.dG > 0) & (self.delta > 0)
        o = np.argsort(self.delta[ok])
        if np.ndim(self.wavelength) == 1:
            self.wavelength = np.asarray(self.wavelength, float)[ok][o]
        self.delta, self.G, self.dG = (v[ok][o] for v in (self.delta, self.G, self.dG))
        if self.delta.size < 5:
            raise ValueError(f"{self.name}: at least 5 SESANS points with errors are needed")
        self._inv = None

    @classmethod
    def load(cls, path, angle=None, **options):
        """Read a ``.ses`` file (:func:`pysasfit.core.sesans_io.load_sesans`; ``options``: its delta_unit,
        wavelength_unit and thickness_cm for files with wrong or missing labels)."""
        from ..core.sesans_io import load_sesans

        d = load_sesans(path, length_unit="nm", **options)
        return cls(d.delta, d.G, d.dG, os.path.splitext(os.path.basename(str(path)))[0], os.path.abspath(str(path)),
                   {k: v for k, v in options.items() if v is not None}, angle,
                   d.wavelength, d.thickness)

    def with_shape(self, shape):
        """The curve of the material itself: corrected for the path lengths and the refraction of a
        :class:`pysasfit.core.sample_shape.SampleShape`. Points at which the shape leaves no information are dropped."""
        lam, t = self.wavelength, self.thickness
        if lam is None or t is None or not np.all(np.isfinite(lam)) or not np.isfinite(t):
            raise ValueError(f"{self.name}: the correction for the sample shape needs the wavelength and the thickness of the "
                             "SESANS data")
        lam = np.broadcast_to(np.asarray(lam, float), self.delta.shape)
        P = np.exp(lam**2 * t * self.G)
        angle = None if self.angle is None else float(self.angle)
        G, dG = shape.material(self.delta, P, P * lam**2 * t * self.dG, lam, angle)
        lost = int(np.sum(~(np.isfinite(G) & np.isfinite(dG))))
        if self.delta.size - lost < 5:
            raise ValueError(f"{self.name}: with this sample shape only {self.delta.size - lost} SESANS points can be corrected")
        return replace(self, G=G, dG=dG, wavelength=lam.copy(), thickness=shape.summary(angle)["mean"] / 10,
                       note=f"{lost} of {self.delta.size} points dropped" if lost else "")

    def _inversions(self, n_draws=20):
        """The inversion of the data and of ``n_draws`` copies with their noise (fixed seed), done once."""
        if self._inv is None:
            from ..morph.sesans import invert_sesans

            rng = np.random.default_rng(0)
            first = invert_sesans(self.delta, self.G, self.dG)
            kw = {"alphas": [first.alpha]}
            self._inv = [first] + [invert_sesans(self.delta, first.G_fit + self.dG * rng.standard_normal(self.G.size),
                                                 self.dG, **kw) for _ in range(n_draws)]
        return self._inv

    @property
    def saturated(self):
        """G has reached its plateau: the largest structures are inside the range of spin-echo lengths."""
        return self._inversions()[0].saturated

    @property
    def chi2(self):
        return self._inversions()[0].chi2

    def plateau(self):
        """G(0) = 2 int C dr [nm^-2 cm^-1] and its error; a lower limit if not :attr:`saturated`."""
        v = [2 * np.trapezoid(i.C, i.r) for i in self._inversions()]
        return float(v[0]), float(np.std(v[1:]))

    def tau(self, wavelength, thickness):
        """Mean number of scattering events, and its error, of a sample ``thickness`` [cm] at ``wavelength`` [nm]."""
        g, s = self.plateau()
        return wavelength**2 * thickness * g, wavelength**2 * thickness * s

    def intensity_draws(self, q):
        """I(q) = 4 pi int C(r) r^2 sin(qr)/(qr) dr [1/cm]: first row from the data, the others from the noisy copies."""
        q = np.atleast_1d(np.asarray(q, float))
        inv = self._inversions()
        r = np.concatenate([[0.0], np.geomspace(inv[0].r[1] / 20, inv[0].r[-1], 1500)])
        kernel = 4 * np.pi * r**2 * np.sinc(np.outer(q, r) / np.pi)
        return np.array([np.trapezoid(kernel * (i.gamma(r) * i.C0), r, axis=1) for i in inv])

    def intensity(self, q):
        """(I(q), error) in 1/cm."""
        d = self.intensity_draws(q)
        return d[0], np.std(d[1:], axis=0)


class SesansSet:
    """SESANS curves ``sets`` of one textured sample, each with its :attr:`Sesans.angle`, and the symmetry axis ``axis`` [deg]
    (perpendicular to the beam). Behaves like one :class:`Sesans` whose correlation function is the average over all
    directions in space.

    ``orders``: Legendre orders l = 0, 2, ...; default two times the number of different angles to the axis minus 2, at most 6."""

    NODES = 45

    def __init__(self, sets, axis=None, orders=None):
        self.sets = list(sets)
        if not self.sets:
            raise ValueError("no SESANS curves")
        self.axis, self.orders, self._inv = axis, orders, None
        self.delta = np.unique(np.concatenate([s.delta for s in self.sets]))

    @property
    def name(self):
        return ", ".join(s.name for s in self.sets)

    def with_shape(self, shape):
        """Every curve corrected for the sample shape in its own direction (:meth:`Sesans.with_shape`)."""
        return SesansSet([s.with_shape(shape) for s in self.sets], self.axis, self.orders)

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

    def _solve(self, n_draws=20):
        if self._inv is not None:
            return self._inv
        th = self.theta()
        n = np.unique(np.round(th / 5)).size                   # directions closer than 5 deg are not different
        if n < 2:
            raise ValueError("SESANS of a textured sample: at least two different angles between the spin-echo length and the "
                             "axis are needed (better 0, 30, 60 and 90 deg)")
        L = self.orders if self.orders is not None else min(2 * (n - 1), 6)
        ls = np.arange(0, L + 1, 2)
        r = np.concatenate([[0.0], np.geomspace(self.delta[0] / 3, 1.2 * self.delta[-1], self.NODES)])
        nr = r.size

        def row(s, mu_of):                                     # 2 int_0^inf ds of the node functions at r(s)
            rho, w = s
            j = np.clip(np.searchsorted(r, rho, "right") - 1, 0, nr - 2)
            f = (rho - r[j]) / (r[j + 1] - r[j])
            ins = rho < r[-1]
            out = np.empty((ls.size, nr))
            for a, l in enumerate(ls):
                g = 2 * w * ins * eval_legendre(l, mu_of(rho))
                out[a] = np.bincount(j, g * (1 - f), nr) + np.bincount(j + 1, g * f, nr)
            return out.ravel()

        def line(d):                                           # rho = sqrt(d^2 + s^2), s = geometric + 0
            e = np.concatenate([[0.0], np.geomspace(min(d, r[1]) / 50 if d else r[1] / 50, r[-1], 600)])
            s = 0.5 * (e[1:] + e[:-1])
            return np.sqrt(d * d + s * s), np.diff(e)

        zero = row(line(0.0), lambda x: 0 * x)
        A, y, sig = [], [], []
        for q, t in zip(self.sets, th):
            c = np.cos(np.radians(t))
            for d, g, dg in zip(q.delta, q.G, q.dG):
                A.append(row(line(d), lambda x: np.minimum(c * d / x, 1)) - zero)  # noqa: B023
                y.append(g)
                sig.append(dg)
        sig, y = np.array(sig), np.array(y)
        A = np.array(A) / sig[:, None]
        y = y / sig
        D = np.diff(np.eye(nr), 2, axis=0)
        P, F = np.zeros((ls.size * nr,) * 2), np.zeros((ls.size * nr,) * 2)
        big = 1e6 * np.trace(A.T @ A) / A.shape[1]
        for a, l in enumerate(ls):
            k = slice(a * nr, (a + 1) * nr)
            P[k, k] = (1 + 0.3 * l) ** 2 * D.T @ D + (0.03 * l) ** 2 * np.eye(nr)
            F[a * nr + nr - 1, a * nr + nr - 1] = big          # C = 0 at the last node, C_l(0) = 0 for l > 0
            if l:
                F[a * nr, a * nr] = big
        AA, b = A.T @ A, A.T @ y
        scale = np.trace(AA) / np.trace(P)
        best = None
        for al in scale * np.logspace(4, -8, 49):
            x = np.linalg.solve(AA + al * P + F, b)
            chi = float(np.mean((A @ x - y) ** 2))
            if best is None or chi < best[2] * 0.999:
                best = (al, x, chi)
            if chi <= 1.0:
                break
        al, x, chi = best
        M = np.linalg.solve(AA + al * P + F, A.T)
        rng = np.random.default_rng(0)
        fit = A @ x
        xs = [x] + [M @ (fit + rng.standard_normal(y.size)) for _ in range(n_draws)]
        self._inv = {"r": r, "ls": ls, "C": np.array([v.reshape(ls.size, nr) for v in xs]), "chi2": chi,
                     "zero": np.array([zero @ v for v in xs]), "fit": fit * sig}
        return self._inv

    @property
    def chi2(self):
        return self._solve()["chi2"]

    @property
    def saturated(self):
        """All curves have reached the common plateau: the last points are within 3 % (or their errors) of -G(0)."""
        G0 = self.plateau()[0]
        return all(-np.mean(s.G[-3:]) > 0.97 * G0 - 2 * np.mean(s.dG[-3:]) for s in self.sets)

    def plateau(self):
        """G(0) for this beam direction [nm^-2 cm^-1], the same for every angle, and its error."""
        z = self._solve()["zero"]
        return float(z[0]), float(np.std(z[1:]))

    tau = Sesans.tau

    def components(self, q, draws=False):
        """(orders l, I_l(q) [1/cm]) of the scattering, I(q, mu) = sum_l I_l P_l(mu); shape (orders, q) or, with ``draws``,
        (noisy copies, orders, q)."""
        s = self._solve()
        q = np.atleast_1d(np.asarray(q, float))
        r = np.concatenate([[0.0], np.geomspace(s["r"][1] / 20, s["r"][-1], 1500)])
        C = s["C"] if draws else s["C"][:1]
        out = np.empty((len(C), s["ls"].size, q.size))
        for a, l in enumerate(s["ls"]):
            K = 4 * np.pi * (-1) ** (l // 2) * r**2 * spherical_jn(l, np.outer(q, r))
            for n, c in enumerate(C):
                out[n, a] = np.trapezoid(K * np.interp(r, s["r"], c[a]), r, axis=1)
        return s["ls"], (out if draws else out[0])

    def intensity_draws(self, q):
        """Average of I over all directions in space: first row from the data, the others from noisy copies."""
        return self.components(q, True)[1][:, 0]

    def intensity(self, q):
        """(I, error) in 1/cm, averaged over all directions in space."""
        d = self.intensity_draws(q)
        return d[0], np.std(d[1:], axis=0)
