"""Shape of a homogeneous sample in the neutron beam: path lengths, refraction at the surface, and what they do to SESANS.

Every neutron crosses its own thickness t, and a sloped surface refracts it. For an illuminated area much larger than the
spin-echo length delta,

    P(delta) = < T exp{lambda^2 t [G(delta) - G(0)]} cos(lambda rho delta s) > / < T >,    s = dt/de,  T = exp(-mu t),

averaged over the beam: rho = scattering length density of the sample (mean over solid and pores) minus that of its
surroundings, s = slope of the thickness along the direction e of the spin-echo length, mu = attenuation (absorption,
incoherent scattering). A flat plate has s = 0 at every tilt. The part of the beam that misses the sample has t = 0.

Frame: the beam runs along z; x and y are the axes q_x and q_y of the patterns. The body is turned about its own axes with
``tilt_x`` and ``tilt_y`` (about x, then about y) and then by ``turn`` about the beam. The direction of the spin-echo length is an
angle in this frame, from x towards y (:attr:`pysasfit.pore.sesans.Sesans.angle`): the sample is rotated between the measurements,
while the beam, ``width`` along and ``height`` across the spin-echo length, stays.

Bodies: "slab" and "box" with ``size`` = (x, y, z), z = thickness along the beam without tilt; "cylinder" with ``size`` =
(diameter, length), its axis along y without tilt.

Units: body and beam in mm, wavelength and spin-echo length in nm, SLD in 1e10 cm^-2, attenuation in 1/cm, G in nm^-2 cm^-1.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from functools import lru_cache

import numpy as np

__all__ = ["SampleShape", "BODIES"]

BODIES = {"slab": ("x", "y", "thickness"), "box": ("x", "y", "z"), "cylinder": ("diameter", "length")}
GRID = 401                                                     # neutrons across the beam in each direction
SLD = 1e-4                                                     # 1e10 cm^-2 in nm^-2


@dataclass(frozen=True)
class SampleShape:
    """A body in the beam, see the module docstring. ``beam``: "rectangle" or "circle" (diameter ``width``); ``offset``: beam centre
    minus centre of the body, in the frame of the sample; ``sld``: mean SLD of the sample (solid and pores together), None when it is
    not known yet; ``surroundings``: SLD of what is around the sample (air: 0, or a matching liquid); ``encoding``: direction of the spin-echo length of curves without their
    own."""

    body: str = "slab"
    size: tuple = (10.0, 10.0, 1.0)
    tilt_x: float = 0.0
    tilt_y: float = 0.0
    turn: float = 0.0
    beam: str = "rectangle"
    width: float = 5.0
    height: float = 5.0
    offset: tuple = (0.0, 0.0)
    sld: float | None = None
    surroundings: float = 0.0
    attenuation: float = 0.0
    encoding: float = 0.0

    def __post_init__(self):
        if self.body not in BODIES:
            raise ValueError(f"the body must be one of {', '.join(BODIES)}")
        if self.beam not in ("rectangle", "circle"):
            raise ValueError("the beam must be a rectangle or a circle")
        object.__setattr__(self, "size", tuple(float(v) for v in self.size))
        object.__setattr__(self, "offset", tuple(float(v) for v in self.offset))
        if len(self.size) != len(BODIES[self.body]):
            raise ValueError(f"{self.body}: the size needs {', '.join(BODIES[self.body])}")
        if min(self.size) <= 0 or self.width <= 0 or (self.height <= 0 and self.beam == "rectangle"):
            raise ValueError("the dimensions of the sample and of the beam must be positive")
        if self.attenuation < 0:
            raise ValueError("the attenuation must not be negative")

    def to_dict(self):
        d = asdict(self)
        d["size"], d["offset"] = list(self.size), list(self.offset)
        return d

    @classmethod
    def from_dict(cls, d):
        return cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})

    @property
    def contrast(self):
        """Mean SLD of the sample minus that of its surroundings."""
        if self.sld is None:
            raise ValueError("the refraction needs the mean SLD of the sample")
        return self.sld - self.surroundings

    # ------------------------------------------------------------------ geometry
    def rotation(self):
        """Matrix R: point in the laboratory = R @ point in the body."""
        a, b, c = np.radians([self.tilt_x, self.tilt_y, self.turn])
        X = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
        Y = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
        Z = np.array([[np.cos(c), -np.sin(c), 0], [np.sin(c), np.cos(c), 0], [0, 0, 1]])
        return Z @ Y @ X

    def path(self, x, y):
        """(t, dt/dx, dt/dy): path length [mm] and its slopes for neutrons at (x, y) [mm] from the centre of the body."""
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        R = self.rotation()
        d = R[2]                                               # beam direction in the body
        o = x[..., None] * R[0] + y[..., None] * R[1]
        near, far = np.full(x.shape, -np.inf), np.full(x.shape, np.inf)
        gn, gf = np.zeros(x.shape + (2,)), np.zeros(x.shape + (2,))       # d near/d(x, y), d far/d(x, y)
        hit = np.ones(x.shape, bool)

        def cut(z0, z1, g0, g1):
            nonlocal near, far, gn, gf
            m = z0 > near
            near, gn = np.where(m, z0, near), np.where(m[..., None], g0, gn)
            m = z1 < far
            far, gf = np.where(m, z1, far), np.where(m[..., None], g1, gf)

        if self.body == "cylinder":
            planes = {1: self.size[1] / 2}
            r = self.size[0] / 2
            a = d[0] ** 2 + d[2] ** 2
            c = o[..., 0] ** 2 + o[..., 2] ** 2 - r**2
            if a < 1e-14:
                hit &= c < 0
            else:
                b = o[..., 0] * d[0] + o[..., 2] * d[2]
                D = b**2 - a * c
                hit &= D > 0
                w = np.sqrt(np.where(D > 0, D, 1.0))
                z = [(-b - w) / a, (-b + w) / a]
                g = []
                for k, s in enumerate((-1, 1)):
                    n0, n2 = o[..., 0] + z[k] * d[0], o[..., 2] + z[k] * d[2]
                    g.append(-(n0[..., None] * R[:2, 0] + n2[..., None] * R[:2, 2]) / (s * w)[..., None])
                cut(z[0], z[1], g[0], g[1])
        else:
            planes = {i: h / 2 for i, h in enumerate(self.size)}
        for i, h in planes.items():
            if abs(d[i]) < 1e-12:
                hit &= np.abs(o[..., i]) < h
                continue
            e = np.sign(d[i]) * h
            g = -R[:2, i] / d[i]
            cut((-e - o[..., i]) / d[i], (e - o[..., i]) / d[i], g, g)
        t = far - near
        hit &= t > 0
        g = np.where(hit[..., None], gf - gn, 0.0)
        return np.where(hit, t, 0.0), g[..., 0], g[..., 1]

    def points(self, angle=None, n=GRID):
        """Positions (x, y) [mm] and weights of neutrons over the beam, for the spin-echo length along ``angle`` [deg]. The grid
        is finer towards the edges of the beam, where the rim of a cylinder often is."""
        a = np.radians(self.encoding if angle is None else angle)
        b = np.pi * ((np.arange(n) + 0.5) / n - 0.5)
        u, w = 0.5 * np.sin(b), np.cos(b) / np.cos(b).sum()
        W = np.outer(w, w)
        U, V = np.meshgrid(u * self.width, u * (self.width if self.beam == "circle" else self.height), indexing="ij")
        if self.beam == "circle":
            m = np.hypot(U, V) < self.width / 2
            U, V, W = U[m], V[m], W[m] / W[m].sum()
        return (self.offset[0] + (U * np.cos(a) - V * np.sin(a)).ravel(),
                self.offset[1] + (U * np.sin(a) + V * np.cos(a)).ravel(), W.ravel())

    @lru_cache(maxsize=256)  # noqa: B019 -- small arrays, frozen class
    def rays(self, angle=None, n=GRID):
        """(t [mm], slope along the spin-echo length, weight): distinct paths and the share of the beam that takes them.
        Rays that differ by less than 1/4000 in path and slope are taken together, with their mean values."""
        a = np.radians(self.encoding if angle is None else angle)
        x, y, w = self.points(angle, n)
        t, gx, gy = self.path(x, y)
        s = np.abs(gx * np.cos(a) + gy * np.sin(a))
        N = 4000
        key = np.rint(N * t / max(t.max(), 1e-300)).astype(np.int64) * (N + 1) + np.rint(N * np.arctan(s) * 2 / np.pi).astype(int)
        key = np.where(t > 0, key + 1, 0)                      # never mixed with neutrons beside the sample
        _u, j = np.unique(key, return_inverse=True)
        c = np.bincount(j, w)
        return np.bincount(j, w * t) / c, np.bincount(j, w * s) / c, c

    # ------------------------------------------------------------------ consequences
    def _weights(self, angle, n):
        t, s, w = self.rays(angle, n)
        w = w * np.exp(-self.attenuation * t / 10)
        return t, s, w / w.sum()

    def polarisation(self, delta, G, wavelength, angle=None, n=GRID):
        """P/P0 at the spin-echo lengths ``delta`` [nm] for ``G`` = G(delta) - G(0) [nm^-2 cm^-1] of the material (0: refraction
        alone). ``wavelength`` [nm]: one value or one per point."""
        delta, G, lam = np.broadcast_arrays(np.atleast_1d(np.asarray(delta, float)), np.asarray(G, float),
                                            np.asarray(wavelength, float))
        t, s, w = self._weights(angle, n)
        return np.array([np.sum(w * np.exp(L**2 * t / 10 * g) * np.cos(L * self.contrast * SLD * d * s))
                         for d, g, L in zip(delta, G, lam)])

    def material(self, delta, P, dP, wavelength, angle=None, n=GRID):
        """(G, dG) of the material from the measured polarisation ``P`` +- ``dP``: the inverse of :meth:`polarisation`. NaN where
        the shape leaves no information: ``P`` cannot be reached, or it hardly depends on G."""
        delta, P, dP, lam = (np.array(v, float) for v in np.broadcast_arrays(
            np.atleast_1d(np.asarray(delta, float)), np.asarray(P, float), np.asarray(dP, float), np.asarray(wavelength, float)))
        t, s, w = self._weights(angle, n)
        if not t.max() > 0:
            raise ValueError("the beam misses the sample")
        tm = np.sum(w * t) / 10
        G, dG = np.full(delta.shape, np.nan), np.full(delta.shape, np.nan)
        for i, (d, p, e, L) in enumerate(zip(delta, P, dP, lam)):
            c = w * np.cos(L * self.contrast * SLD * d * s)
            k = L**2 * t / 10
            f = lambda g: np.sum(c * np.exp(k * g))  # noqa: E731, B023
            f1 = lambda g: np.sum(c * k * np.exp(k * g))  # noqa: E731, B023
            unit = 1 / (L**2 * tm)                             # one scattering event in the mean thickness
            hi = 0.0
            while f(hi) < p and hi < 3 * unit:                 # noise can put P above the value without scattering
                hi += 0.05 * unit
            if f(hi) < p:
                continue
            step, lo = 0.05 * unit, hi
            while f(lo) > p:                                   # downhill from G = 0: the physical branch
                new = lo - step
                if f(new) >= f(lo) or lo < -200 * unit:
                    lo = np.nan
                    break
                lo, step = new, 1.2 * step
            if not np.isfinite(lo):
                continue
            for _ in range(60):
                m = 0.5 * (lo + hi)
                lo, hi = (lo, m) if f(m) > p else (m, hi)
            g = 0.5 * (lo + hi)
            G[i], dG[i] = g, e / f1(g) if f1(g) > 0 else np.nan
        return G, dG

    def summary(self, angle=None, n=GRID):
        """Mean, smallest and largest path [mm] of the neutrons that hit the sample, and their share of the beam."""
        t, _s, w = self.rays(angle, n)
        m = t > 0
        if not m.any():
            return {"mean": 0.0, "min": 0.0, "max": 0.0, "share": 0.0}
        return {"mean": float(np.sum(w[m] * t[m]) / w[m].sum()), "min": float(t[m].min()), "max": float(t[m].max()),
                "share": float(w[m].sum())}

    def turned(self, **angles):
        """The same sample with other tilts."""
        return replace(self, **angles)

    def describe(self):
        size = " × ".join(f"{v:g}" for v in self.size)
        beam = f"beam ⌀ {self.width:g} mm" if self.beam == "circle" else f"beam {self.width:g} × {self.height:g} mm"
        tilt = [f"{n} {v:g}°" for n, v in (("about x", self.tilt_x), ("about y", self.tilt_y), ("about the beam", self.turn)) if v]
        return (f"{self.body} {size} mm" + (", tilted " + ", ".join(tilt) if tilt else "") + f", {beam}, "
                "SLD of the sample " + ("from the porosity" if self.sld is None else f"{self.sld:.3g}")
                + f", around it {self.surroundings:g}")
