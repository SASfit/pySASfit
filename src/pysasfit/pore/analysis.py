"""Pore analysis of the 3D model: simulated mercury intrusion, pore size distribution, tortuosity.

Scattering fixes the volumes and pair correlations of the pores, not their connectivity. These quantities depend on it, so
comparing them with a measurement (mercury intrusion, diffusion) tests the 3D model. They belong to the model, not to the
scattering data.

* **Mercury intrusion** (PoreSpy, ``simulations.drainage``): spheres enter the open pores; a pore behind a narrow throat is
  counted with the diameter of the throat, as in the experiment. Pressure by the Washburn equation.
* **Pore size distribution** (the same simulation without the way from outside): diameter of the largest sphere that fits into
  the open pores and covers a point ("local thickness"), weighted by volume.
* **Tortuosity** tau = phi/(D_eff/D_0) of the open pores along x, y, z: diffusion on the voxels, solved here (PoreSpy's own
  function would need OpenPNM too).

The box of the model is periodic and stands for an endless sample. Mercury therefore enters from the part of the pores that
runs through the whole sample. (From the faces of the box, as in the examples of PoreSpy, it would find too wide ways, because
in a small box nearly every pore is close to a face: the median diameter comes out 13 to 20 % too large in a box of six pore
distances.) Throats are a few voxels wide, so the voxels are divided first, along the surface of the same structure.

PoreSpy is optional (``pip install porespy``): J. Gostick et al., J. Open Source Softw. 4 (2019) 1296. The tortuosity is
calculated without it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

__all__ = ["PoreAnalysis", "analyse_pores", "mercury_intrusion", "pore_sizes", "tortuosity", "diffusion", "fine_pores",
           "washburn", "porespy_version", "INSTALL"]  # fmt: skip

INSTALL = ('PoreSpy is not installed. In the pySASfit folder: pixi add --feature morph "porespy>=3.3" "dask>=2025.1" (pixi), '
           'or pip install "porespy>=3.3"')
GAMMA, ANGLE = 0.485, 130.0                                    # mercury: surface tension [N/m], contact angle [deg]


def porespy_version():
    """Version of the installed PoreSpy (3 or later), or None (without importing it)."""
    from importlib import metadata

    try:
        v = metadata.version("porespy")
        return v if int(v.split(".")[0]) >= 3 else None
    except (metadata.PackageNotFoundError, ValueError):
        return None


def _porespy():
    """The package; ImportError with a text for the user if it is missing or does not work."""
    if porespy_version() is None:
        raise ImportError(INSTALL)
    try:
        import porespy
    except Exception as exc:  # noqa: BLE001 - e.g. an old dask, which does not know NumPy 2
        text = (str(exc) or type(exc).__name__).splitlines()[0]
        raise ImportError(f"PoreSpy is installed but cannot be loaded ({text}). The usual reason is an old dask. In the "
                          'pySASfit folder: pixi add --feature morph "dask>=2025.1" (pixi), or pip install -U dask') from exc
    return porespy


def washburn(d, gamma=GAMMA, angle=ANGLE):
    """Pressure [MPa] at which mercury enters a cylindrical pore of diameter ``d`` [nm] (gamma in N/m, contact angle in deg);
    or the diameter for a pressure."""
    return -4e3 * gamma * np.cos(np.radians(angle)) / np.asarray(d, float)


# ------------------------------------------------------------------------------------- result
@dataclass
class PoreAnalysis:
    """``d``: diameters in nm, decreasing (those that occur on the voxels); ``intruded``: share of the open pore volume that
    mercury has entered when it passes throats of the diameter ``d``; ``thickness``: share filled by spheres of at least this
    diameter; ``connected``: share of the open pores in the network through the sample; ``enters``: widest throat on the way
    through the sample, where mercury enters (nan: no way); ``tau``, ``D``: tortuosity and D_eff/D_0 along x, y, z,
    extrapolated to vanishing voxels if ``tau_voxels`` (the value of these voxels) is given. ``d`` is None without PoreSpy."""

    d: np.ndarray | None
    intruded: np.ndarray | None
    thickness: np.ndarray | None
    voxel_size: float
    phi: float
    connected: float
    tau: tuple = ()
    D: tuple = ()
    oriented: bool = False
    warnings: list = field(default_factory=list)
    enters: float = float("nan")
    tau_voxels: tuple = ()
    voxels: int = 0
    gamma: float = GAMMA
    angle: float = ANGLE

    @staticmethod
    def _at(d, share, level):
        """Diameter where the share reaches ``level``."""
        k = int(np.argmax(share >= level))
        if share[k] < level:
            return float("nan")
        if k == 0 or share[k - 1] == 0:                        # a step: nothing at larger diameters
            return float(d[k])
        return float(np.exp(np.interp(level, share[k - 1 : k + 1], np.log(d[k - 1 : k + 1]))))

    @property
    def mercury_median(self):
        return float("nan") if self.d is None else self._at(self.d, self.intruded, 0.5)

    @property
    def thickness_median(self):
        return float("nan") if self.d is None else self._at(self.d, self.thickness, 0.5)

    def pressure(self):
        """Mercury pressure [MPa] of the diameters ``d``."""
        return washburn(self.d, self.gamma, self.angle)

    def distribution(self, which="thickness", width=1.0):
        """(edges, dV/dlog10 d) of the pore volume, in steps of ``thickness`` or ``intruded`` (volume: share of the open pores).
        ``width``: ratio of the diameters that every step covers at least; small diameters are few voxels wide and ragged."""
        s = np.append(0.0, self.intruded if which == "intruded" else self.thickness)[::-1]
        e = np.append(1.05 * self.d[0], self.d)[::-1]          # rising
        keep = [e.size - 1]
        for k in range(e.size - 2, -1, -1):
            if e[keep[-1]] >= width * e[k]:
                keep.append(k)
        if keep[-1]:                                           # the rest goes into the step above it
            keep = [*(keep[:-1] or keep), 0]
        e, s = e[keep[::-1]], s[keep[::-1]]
        return e, (s[:-1] - s[1:]) / np.diff(np.log10(e))

    def report(self):
        def number(v):                                         # three digits, at most seven characters
            if v != v:
                return "–"
            return f"{v:.0f}" if 1e3 <= v < 1e6 else f"{v:.1e}" if 0 < v < 1e-3 else f"{v:#.3g}".rstrip(".")

        def row(name, values, form=number):
            return f"{name:<24}" + "".join(f"{form(v):>8}" for v in values)

        levels = (0.1, 0.5, 0.9)
        out = [row("open pores", [self.phi], "{:.4f}".format),
               row("in one network", [100 * self.connected], "{:.3g} %".format),
               row("voxels, size (nm)", [f"{self.voxels}³", number(self.voxel_size)], str)]  # fmt: skip
        if self.d is not None:
            out.append(row("share of the open pores", levels, "{:.0%}".format))
            if np.isfinite(self.enters):
                d = np.array([self._at(self.d, self.intruded, v) for v in levels])
                out.append(row("mercury, throats (nm)", d))
                out.append(row("   pressure (MPa)", washburn(d, self.gamma, self.angle)))
            out.append(row("largest spheres (nm)", [self._at(self.d, self.thickness, v) for v in levels]))
        if self.tau:
            out += [row("along", "xyz", str), row("tortuosity", self.tau), row("D_eff/D_0", self.D)]
            if self.tau_voxels:
                out.append(row("tortuosity, these voxels", self.tau_voxels))
        out.append("")
        if np.isfinite(self.enters):
            out.append(f"Mercury enters through throats of {number(self.enters)} nm. Pressures for {self.gamma:g} N/m, "
                       f"{self.angle:g}°.")
        if self.tau_voxels:
            out.append("Tortuosity and D_eff/D_0 are extrapolated to vanishing voxels.")
        if self.tau and self.oriented:
            out.append("x is the axis of the sample.")
        out += ["! " + w for w in self.warnings]
        out.append("These are properties of the 3D model: a deviation from a measurement means that its connectivity differs.")
        return "\n".join(out)


# ------------------------------------------------------------------------------------- voxels
def fine_pores(structure, finer=None, largest=256):
    """(open pores as a boolean array, voxel size [nm]) of a :class:`pysasfit.pore.model3d.PoreStructure`.

    ``finer``: divide the edge of every voxel by this number. The surface then follows the Gaussian field from which the pores
    were cut, interpolated with its Fourier series; the porosity stays the same. None: as fine as ``largest`` voxels per edge
    of the box allow."""
    from scipy import fft

    from .model3d import OPEN

    labels, a = np.asarray(structure.labels), float(structure.voxel_size)
    pores, n, psi = labels == OPEN, labels.shape[0], getattr(structure, "open_field", None)
    if finer is None:
        finer = max(1, int(largest) // n) if psi is not None else 1
    finer = int(finer)
    if finer <= 1:
        return pores, a
    if psi is None:
        raise ValueError("this structure has no Gaussian field, so its voxels cannot be divided")
    m, h = finer * n, n // 2
    F = fft.rfftn(psi, workers=-1)
    G = np.zeros((m, m, m // 2 + 1), F.dtype)
    lo, hi = np.r_[0:h, n - h + 1 : n], np.r_[0:h, m - h + 1 : m]    # without the highest frequency of an even n
    G[np.ix_(hi, hi, np.arange(h))] = F[np.ix_(lo, lo, np.arange(h))]
    fine = fft.irfftn(G, s=(m,) * 3, workers=-1)
    k = round(float(1.0 - pores.mean()) * fine.size)
    return fine > np.partition(fine, k - 1, axis=None)[k - 1], a / finer


def _distance(mask):
    """Distance [voxels] of the points of ``mask`` to the next point outside."""
    try:
        from edt import edt                                    # comes with PoreSpy, much faster
    except ImportError:
        from scipy.ndimage import distance_transform_edt
        return distance_transform_edt(mask).astype(np.float32)
    return edt(mask)


def _wrap(a, pad):
    """The periodic array with ``pad`` more voxels on every side."""
    return np.pad(a, pad, mode="wrap")


def _periodic_distance(pores):
    pad = int(np.ceil(_distance(pores).max())) + 1             # never smaller than the distance in the periodic structure
    return _distance(_wrap(pores, pad))[(slice(pad, -pad),) * 3]


def _through(mask):
    """The clusters of ``mask`` (neighbours share a face) that run through the endless sample, i.e. are connected to their own
    image in another period."""
    from scipy import ndimage as ndi

    lab, n = ndi.label(mask)
    parent, shift = list(range(n + 1)), [(0, 0, 0)] * (n + 1)  # shift: period of a cluster relative to its parent
    through = [False] * (n + 1)

    def find(c):
        path = []
        while parent[c] != c:
            path.append(c)
            c = parent[c]
        s = (0, 0, 0)
        for p in reversed(path):
            s = tuple(x + y for x, y in zip(s, shift[p]))
            parent[p], shift[p] = c, s
        return c, s

    for axis in range(3):
        a, b = np.take(lab, -1, axis).ravel(), np.take(lab, 0, axis).ravel()
        ok = (a > 0) & (b > 0)
        for i, j in np.unique(np.column_stack([a[ok], b[ok]]), axis=0).tolist():
            (ri, si), (rj, sj) = find(i), find(j)              # j lies one period further along the axis than i
            d = tuple(x + (k == axis) - y for k, (x, y) in enumerate(zip(si, sj)))
            if ri != rj:
                parent[rj], shift[rj] = ri, d
                through[ri] = through[ri] or through[rj]
            elif any(d):
                through[ri] = True
    keep = np.array([through[find(c)[0]] for c in range(n + 1)])
    keep[0] = False
    return keep[lab]


# ------------------------------------------------------------------------------------- mercury and pore sizes
def _radii(dist, pores, ratio=1.05):
    """The distances that occur on the grid, decreasing, neighbours at least ``ratio`` apart [voxels]."""
    out = []
    for v in np.unique(np.round(dist[pores], 4)):
        if not out or v >= ratio * out[-1]:
            out.append(float(v))
    return np.array(out[::-1])


def _spheres(pores, dist, radii, inlets=None, pad=0):
    """Share of the pore volume that spheres of every radius (or a larger one) reach: PoreSpy's drainage simulation."""
    ps = _porespy()
    w = lambda a: _wrap(a, pad) if pad else a  # noqa: E731
    quiet, ps.settings.tqdm["disable"] = ps.settings.tqdm.get("disable", False), True
    try:
        with np.errstate(divide="ignore", invalid="ignore"):   # pressure 2/r in units of the voxel; the solid has r = 0
            r = ps.simulations.drainage(w(pores), dt=w(dist), inlets=None if inlets is None else w(inlets),
                                        steps=2.0 / radii * (1 + 1e-4))  # fmt: skip
    finally:
        ps.settings.tqdm["disable"] = quiet
    p = np.asarray(r.im_pc, float)[(slice(pad, -pad or None),) * 3][pores]
    size = np.where(np.isfinite(p) & (p > 0), 2.0 / np.where(p > 0, p, 1.0), 0.0)
    return np.array([np.mean(size >= R * (1 - 1e-3)) for R in radii])


def mercury_intrusion(pores, _dist=None):
    """(diameters [voxels], decreasing; share of the pores that mercury has entered; diameter where it enters, or nan) of a
    periodic boolean voxel image. It enters where the widest way through the sample has its narrowest throat."""
    pores = np.asarray(pores, bool)
    dist = _periodic_distance(pores) if _dist is None else _dist
    radii = _radii(dist, pores)
    lo, hi, net = -1, radii.size, None                         # bisection: the largest radius with a way through
    while hi - lo > 1:
        k = (lo + hi) // 2
        t = _through(dist >= radii[k] - 1e-3)
        lo, hi, net = (lo, k, t) if t.any() else (k, hi, net)
    share = np.zeros(radii.size)
    if net is None:
        return 2 * radii, share, float("nan")
    pad = max(int(np.ceil(radii[0])) + 1, min(pores.shape) // 8)
    share[hi:] = _spheres(pores, dist, radii[hi:], net, pad)
    return 2 * radii, share, float(2 * radii[hi])


def pore_sizes(pores, _dist=None):
    """(diameters [voxels], decreasing; share of the pores covered by spheres of this diameter or a larger one) of a periodic
    boolean voxel image."""
    pores = np.asarray(pores, bool)
    dist = _periodic_distance(pores) if _dist is None else _dist
    radii = _radii(dist, pores)
    return 2 * radii, _spheres(pores, dist, radii, None, int(np.ceil(radii[0])) + 1)


# ------------------------------------------------------------------------------------- diffusion
class _Multigrid:
    """Preconditioner of the conjugate gradients: blocks of 2x2x2 voxels, damped Jacobi steps, W cycle."""

    def __init__(self, A, at, shape):
        from scipy import sparse

        self.levels = []
        while A.shape[0] > 1500 and max(shape) > 2:
            shape = tuple((s + 1) // 2 for s in shape)
            u, inv = np.unique(np.ravel_multi_index([c // 2 for c in at], shape), return_inverse=True)
            P = sparse.csr_matrix((np.ones(inv.size), inv, np.arange(inv.size + 1)), shape=(inv.size, u.size))
            self.levels.append((A, 0.8 / np.maximum(A.diagonal(), 1e-300), P, P.T.tocsr()))
            A, at = (self.levels[-1][3] @ A @ P).tocsr(), np.unravel_index(u, shape)
        self.last = np.linalg.pinv(A.toarray(), hermitian=True)

    def __call__(self, b, k=0):
        if k == len(self.levels):
            return self.last @ b
        A, w, P, R = self.levels[k]
        x = w * b
        r = R @ (b - A @ x)
        e = self(r, k + 1)
        if 0 < k + 1 < len(self.levels):
            e += self(r - self.levels[k + 1][0] @ e, k + 1)
        x += P @ e
        x += w * (b - A @ x)
        return x


def diffusion(pores, axes=(0, 1, 2), tol=1e-4, progress=None):
    """(D_eff/D_0 along the ``axes``, share of the pores in the network through the sample) of a periodic boolean voxel image.

    A concentration gradient is applied along every axis in turn; the deviation from the linear profile is periodic. Every
    voxel exchanges with its neighbours across the six faces. With fixed concentrations on two faces and closed side walls the
    equations are those of PoreSpy's ``tortuosity_fd``."""
    from scipy import sparse
    from scipy.sparse.linalg import LinearOperator, cg

    pores = np.asarray(pores, bool)
    net = _through(pores)                                      # isolated pores carry nothing
    n, D = int(net.sum()), np.zeros(len(axes))
    if n == 0:
        return D, 0.0
    index = np.full(pores.shape, -1, np.int64)
    index[net] = np.arange(n)
    pairs = []
    for axis in range(3):
        nb = np.roll(index, -1, axis)
        m = net & (nb >= 0)
        pairs.append((index[m], nb[m]))
    i, j = (np.concatenate(v) for v in zip(*pairs))
    A = sparse.csr_matrix((np.ones(i.size), (i, j)), shape=(n, n))
    A = A + A.T
    A = (sparse.diags(np.asarray(A.sum(axis=1)).ravel()) - A).tocsr()
    M = LinearOperator((n, n), matvec=_Multigrid(A, np.nonzero(net), pores.shape))
    for k, axis in enumerate(axes):
        if progress:
            progress(f"tortuosity along {'xyz'[axis]} …")
        i, j = pairs[axis]
        b = np.bincount(i, minlength=n).astype(float) - np.bincount(j, minlength=n)
        u, info = cg(A, b, rtol=tol, maxiter=1000, M=M)
        if info:
            raise RuntimeError("the diffusion problem did not converge")
        D[k] = float(np.sum(u[j] - u[i] + 1.0)) / pores.size
    D[D < 1e-6 * pores.mean()] = 0.0
    return D, n / int(pores.sum())


def tortuosity(pores, axis=0, tol=1e-4):
    """(tau, D_eff/D_0) of a periodic boolean voxel image along ``axis``; (inf, 0) if no pore runs through the sample."""
    D = float(diffusion(pores, (axis,), tol)[0][0])
    return (float(np.mean(pores)) / D, D) if D > 0 else (np.inf, 0.0)


# ------------------------------------------------------------------------------------- everything
def analyse_pores(structure, tau=True, progress=None, finer=None, largest=256, gamma=GAMMA, angle=ANGLE):
    """:class:`PoreAnalysis` of the open pores of a :class:`pysasfit.pore.model3d.PoreStructure`.

    ``tau`` False: without the tortuosity; ``progress``: called with a text; ``finer``, ``largest``: see :func:`fine_pores`
    (``finer=1``: the voxels of the structure, fast); ``gamma``, ``angle``: of mercury, for the pressures. Without PoreSpy, or
    if it cannot be loaded, only the tortuosity is calculated."""
    tell = progress or (lambda _t: None)
    missing = None
    tell("PoreSpy …")
    try:
        _porespy()
    except ImportError as exc:
        if not tau:
            raise
        missing = str(exc)
    tell("voxels …")
    im, a = fine_pores(structure, finer, largest)
    if im.sum() < 100:
        raise ValueError("the 3D model has no open pores")
    res = PoreAnalysis(None, None, None, a, float(im.mean()), 1.0, oriented=bool(getattr(structure, "oriented", False)),
                       voxels=im.shape[0], gamma=float(gamma), angle=float(angle))
    warn = res.warnings
    if missing:
        warn.append(missing)
    else:
        dist = _periodic_distance(im)
        tell("mercury intrusion (PoreSpy) …")
        d, res.intruded, enters = mercury_intrusion(im, dist)
        tell("pore size distribution (PoreSpy) …")
        res.thickness = pore_sizes(im, dist)[1]
        res.d, res.enters = d * a, enters * a
        if not np.isfinite(enters):
            warn.append("the open pores of the model form no network through the sample: mercury cannot enter")
        elif enters < 5:
            warn.append(f"the throats are only {enters:.1f} voxels wide: use more voxels (diameters are uncertain by one voxel "
                        f"of {a:.2g} nm)")
    if not tau:
        res.connected = float(_through(im).sum() / im.sum())
        return res
    D, res.connected = diffusion(im, progress=tell)
    inverse = lambda v: tuple(res.phi / x if x > 0 else np.inf for x in v)  # noqa: E731
    ratio = round(float(structure.voxel_size) / a)
    if ratio > 1 and np.any(D > 0):  # the steps of the voxels hinder the diffusion, in proportion to the voxel size
        tell("tortuosity with larger voxels …")
        r = ratio / (ratio // 2)
        coarse = diffusion(fine_pores(structure, ratio // 2)[0])[0]
        limit = np.where(D > 0, D + (D - coarse) / (r - 1.0), 0.0)
        if np.all(coarse[D > 0] > 0) and np.all(limit <= 1.0):
            res.tau_voxels, D = inverse(D), limit
    res.D, res.tau = tuple(float(v) for v in D), inverse(D)
    if not np.all(np.isfinite(res.tau)):
        warn.append("the open pores do not run through the sample in every direction")
    return res
