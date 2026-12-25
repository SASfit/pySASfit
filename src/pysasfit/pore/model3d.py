"""Representative 3D pore structure from the analysed curves.

At every q the intensity is a parabola in the solvent SLD, I = 0.1 [rho_o^2 S_oo + 2 rho_o rho_s S_so + rho_s^2 S_ss];
its coefficients are the partial structure factors, and S_cc = S_oo + 2 S_so + S_ss belongs to the closed pores
(:func:`partials`). Without closed pores all curves are multiples of the same S_oo.

S_oo gives the correlation g(r) of a Gaussian random field that is cut at the open porosity; the closed pores come
from a second, independent field with the g(r) of S_cc, placed only inside the solid at least ``wall`` voxels away from
open pores (:func:`build`). ``two_fields=False`` cuts one field at two levels, as pySASmorph does: the size of the
closed pores is then tied to that of the open ones. The result is one structure with the measured pair correlations,
not the only possible one: scattering does not fix the connectivity or the shape of the pores.

Two-dimensional patterns of oriented pores: the same linear equations hold for every Legendre component, so S_oo and S_cc
are obtained with their own texture, and both fields get a g(r) that depends on the direction. The symmetry axis is the
first axis (x) of the box.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from types import SimpleNamespace

import numpy as np
from scipy import fft

__all__ = ["Partials", "PoreStructure", "partials", "build", "voxel_partials", "SOLID", "OPEN", "CLOSED"]

SOLID, OPEN, CLOSED = 0, 1, 2


@dataclass
class Partials:
    """Partial structure factors [nm^3] on a common q grid [1/nm]; ``ratio``: (I - B)/contrast² of every curve,
    which is the same for all of them if there are no closed pores."""

    q: np.ndarray
    oo: np.ndarray
    cc: np.ndarray | None
    so: np.ndarray | None = None
    ss: np.ndarray | None = None
    ratio: list = field(default_factory=list)
    names: list = field(default_factory=list)
    ls: np.ndarray | None = None               # Legendre orders of oriented samples
    oo_l: np.ndarray | None = None             # (nq, nl); the first column is ``oo``
    cc_l: np.ndarray | None = None

    def direction(self, which, mu):
        """S_oo or S_cc ("oo", "cc") in the direction with the cosine ``mu`` to the axis (1 along, 0 across)."""
        from scipy.special import eval_legendre

        S = getattr(self, which + "_l")
        return S @ np.array([eval_legendre(l, mu) for l in self.ls])


def _on(q, single):
    qs, y, dy = single
    return np.interp(np.log(q), np.log(qs), y), np.interp(np.log(q), np.log(qs), dy)


def partials(res):
    """Partial structure factors of a :class:`pysasfit.pore.core.Result`."""
    o = res.options
    lo = max([c.q[c.q > 0].min() for c in res.curves] + [o.q_min or 0])
    hi = min([c.q.max() for c in res.curves] + [o.q_max or np.inf])
    ref = min(res.curves, key=lambda c: c.q.size).q
    q = np.unique(ref[(ref >= lo * (1 - 1e-9)) & (ref <= hi * (1 + 1e-9))])
    if q.size < 8:
        raise ValueError("the curves have fewer than 8 points in a common q range")
    Y, E = (np.array(v) for v in zip(*[_on(q, x) for x in res.single]))
    rho, rs = res.rho, res.rho_solid
    names = [c.name for c in res.curves]
    if all(c.texture is not None for c in res.curves):
        return _oriented_partials(res, q, Y, E, names)
    if res.model == "closed":
        A = 0.1 * np.column_stack([rho**2, 2 * rho * rs, np.full_like(rho, rs**2)])
        S = np.array([np.linalg.lstsq(A / e[:, None], y / e, rcond=None)[0] for y, e in zip(Y.T, E.T)]).T
        return Partials(q, S[0], S[0] + 2 * S[1] + S[2], S[1], S[2], [], names)
    d2 = 0.1 * (rho - rs) ** 2
    R, w = Y / d2[:, None], (d2[:, None] / E) ** 2
    return Partials(q, (w * R).sum(0) / w.sum(0), None, None, None, list(R), names)


def _oriented_partials(res, q, Y, E, names):
    """Every Legendre component is the same parabola in rho_o (weights from the errors of I_0)."""
    rho, rs = res.rho, res.rho_solid
    tx = [c.texture for c in res.curves]
    ls = tx[0].ls
    Yl = np.array([[np.interp(np.log(q), np.log(c.q), t.Il[:, i]) for i in range(ls.size)]
                   for c, t in zip(res.curves, tx)])           # (curve, l, q)
    Yl[:, 0] = Y
    if res.model == "closed":
        A = 0.1 * np.column_stack([rho**2, 2 * rho * rs, np.full_like(rho, rs**2)])
        S = np.array([np.linalg.lstsq(A / e[:, None], Yl[:, :, k] / e[:, None], rcond=None)[0]
                      for k, e in enumerate(E.T)])             # (q, 3, l)
        oo, cc = S[:, 0], S[:, 0] + 2 * S[:, 1] + S[:, 2]
        return Partials(q, oo[:, 0], cc[:, 0], S[:, 1, 0], S[:, 2, 0], [], names, ls, oo, cc)
    d2 = 0.1 * (rho - rs) ** 2
    w = (d2[:, None] / E) ** 2
    oo = np.einsum("cq,clq->ql", w, Yl / d2[:, None, None]) / w.sum(0)[:, None]
    return Partials(q, oo[:, 0], None, None, None, list(Y / d2[:, None]), names, ls, oo, None)


# ------------------------------------------------------------------------------------- Gaussian field
def correlation(q, S, r, q_porod):
    """C(r) = 1/(2 pi²) int q² S sin(qr)/(qr) dq; constant S below the first point, Porod tail above ``q_porod``."""
    hi = q >= q_porod
    if hi.sum() < 3:
        hi = q >= np.sort(q)[-3]
        q_porod = q[hi][0]
    K = np.sum(S[hi] * q[hi] ** -4.0) / np.sum(q[hi] ** -8.0)
    qf = np.arange(0, 40 * q[-1], np.pi / (12 * r.max()))
    Sf = np.interp(qf, q, S)
    t = qf > q_porod
    Sf[t] = max(K, 0) / qf[t] ** 4
    y = qf**2 * Sf
    C = np.array([np.sum(y * np.sinc(qf * x / np.pi)) for x in r]) * qf[1]
    return C / (2 * np.pi**2)


def field_correlation(C, phi, C0=None):
    """g(r) of the Gaussian field whose cut at the volume fraction ``phi`` has the correlation C(r)."""
    from scipy.special import ndtri

    a = ndtri(1 - phi)
    n = 4001
    t = np.sin(np.linspace(-np.pi / 2, np.pi / 2, n))          # dt/sqrt(1 - t²) = d theta
    f = np.exp(-(a**2) / (1 + np.clip(t, -1 + 1e-12, None)))
    c = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2)]) * np.pi / (n - 1) / (2 * np.pi)
    return np.interp(C / (C[0] if C0 is None else C0) * phi * (1 - phi), c - np.interp(0, t, c), t)


def _taper(g, r, L):
    return g * np.where(r < 0.35 * L, 1, np.cos(np.pi / 2 * np.clip((r / L - 0.35) / 0.15, 0, 1)) ** 2)


def _oriented_field(q, Sl, ls, phi, r, L, n, voxel, seed, q_porod):
    """Gaussian field with the correlation of the components ``Sl`` (nq, nl); axis = box x. -> (field, share of negative
    power)."""
    from scipy.special import eval_legendre

    from ..morph.anisotropic import _bilinear, field_from_grid_correlation, spherical_transform

    C = [correlation(q, Sl[:, 0], r, q_porod)]
    hi = q >= min(q_porod, np.sort(q)[-3])
    qn = np.concatenate([np.linspace(0, q[0], 12)[:-1], q])
    for i, l in enumerate(ls[1:], start=1):
        K = float(np.mean(Sl[hi, i] * q[hi] ** 4))
        C.append(spherical_transform(qn, np.where(qn < q[0], Sl[0, i] * (qn / q[0]) ** 2, np.interp(qn, q, Sl[:, i])),
                                     int(l), r, K))
    mu = np.linspace(0, 1, 65)
    Cm = sum(c[:, None] * eval_legendre(l, mu)[None, :] for c, l in zip(C, ls))
    g = field_correlation(Cm, phi, C[0][0]) * _taper(np.ones_like(r), r, L)[:, None]
    x = np.minimum(np.arange(n), n - np.arange(n)) * voxel
    X = np.broadcast_to(x[:, None, None], (n,) * 3)
    R = np.sqrt(X**2 + x[None, :, None] ** 2 + x[None, None, :] ** 2)
    return field_from_grid_correlation(_bilinear(r, mu, g, R, X).astype(np.float32), seed)


def _gaussian_field(g, r, n, voxel, seed):
    k = np.minimum(np.arange(n), n - np.arange(n)) * voxel
    R = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    P = fft.rfftn(np.interp(R, r, g, right=0.0).astype(np.float32), workers=-1).real
    neg = float(-P[P < 0].sum() / np.abs(P).sum())
    z = np.random.default_rng(seed).standard_normal((n,) * 3, dtype=np.float32)
    psi = fft.irfftn(fft.rfftn(z, workers=-1) * np.sqrt(np.clip(P, 0, None)), s=(n,) * 3, workers=-1)
    return ((psi - psi.mean()) / psi.std()).astype(np.float32), neg


class PoreStructure:
    """Labelled voxel structure (0 solid, 1 open pore, 2 closed pore). Has the attributes the 3D panel and the exports
    of pySASmorph need (``labels``, ``levels``, ``psi``, ``voxel_size``, ``params``)."""

    def __init__(self, labels, voxel, psi=None, levels=None, negative_share=0.0):
        self.labels = labels
        self.voxel_size = float(voxel)
        self.psi, self.levels = psi, levels
        self.open_field = None                                 # Gaussian field that was cut to get the open pores
        self.negative_share = negative_share
        names = ["solid", "open pores"] + (["closed pores"] if np.any(labels == CLOSED) else [])
        self.params = SimpleNamespace(names=names, box_size=labels.shape[0] * voxel)
        self.checks = []
        self.oriented = False

    def chords(self, phase=OPEN):
        """Mean chord length [nm] of a phase along the box axes (x: symmetry axis of an oriented sample), or None."""
        from ..morph.anisotropic import chord_lengths

        m = self.labels == phase
        return chord_lengths(m, self.voxel_size)[0]["pore"] if m.any() else None

    @property
    def phi_open(self):
        return float(np.mean(self.labels == OPEN))

    @property
    def phi_closed(self):
        return float(np.mean(self.labels == CLOSED))

    def statistics(self):
        """Surface, pore size and connectivity of the open pores (:mod:`pysasfit.morph.statistics`)."""
        from ..morph.statistics import phase_connectivity, specific_surface_voxels

        o = self.labels == OPEN
        sv = specific_surface_voxels(o, self.voxel_size)
        c = phase_connectivity(o)
        return {"S_over_V": sv, "pore_size": 4 * self.phi_open / sv if sv else np.nan,
                "largest_cluster": c["largest_fraction"], "percolates": c["percolates"]}

    def report(self):
        s = self.statistics()
        out = [f"box {self.params.box_size:.4g} nm, {self.labels.shape[0]}³ voxels of {self.voxel_size:.3g} nm",
               f"open porosity {self.phi_open:.4f}, closed porosity {self.phi_closed:.4f}",
               f"open pores: S/V = {s['S_over_V']:.4f} 1/nm, pore size 4φ/(S/V) = {s['pore_size']:.3g} nm, "
               f"{100 * s['largest_cluster']:.0f} % in one connected network"]
        if self.oriented:
            for k, name in ((OPEN, "open pores"), (CLOSED, "closed pores")):
                ch = self.chords(k)
                if ch:
                    out.append(f"{name}: mean chord along the axis {ch[0]:.3g} nm, across {(ch[1] + ch[2]) / 2:.3g} nm")
        for name, contrast, expected, dev in self.checks:
            out.append(f"{name}: contrast from the scale {contrast:.2f} (expected {expected:.2f}), "
                       f"rms of ln(I_model/I) {dev:.2f}")
        if self.negative_share > 0.05:
            out.append(f"! {100 * self.negative_share:.0f} % of the field spectrum was negative and set to zero: the "
                       "structure reproduces the curve only roughly")
        out.append("One representative structure: scattering does not fix the connectivity or the pore shape.")
        return "\n".join(out)


def voxel_partials(labels, voxel, q_max):
    """(q, {(i, j): S_ij}) of a labelled structure, radially averaged [1/nm, nm³]."""
    n = labels.shape[0]
    k = fft.fftfreq(n, 1 / n).astype(np.float32)
    kz = np.arange(n // 2 + 1, dtype=np.float32)
    m = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz**2)
    ib = np.rint(m).astype(np.int32).ravel()
    wt = np.broadcast_to(np.where((kz == 0) | (kz == n / 2), 1.0, 2.0), m.shape).ravel()
    nb = min(n // 2, max(4, int(q_max * n * voxel / (2 * np.pi))))
    cnt = np.bincount(ib, wt)[1:nb + 1]
    q = np.bincount(ib, wt * m.ravel())[1:nb + 1] / cnt * 2 * np.pi / (n * voxel)
    F = {p: fft.rfftn((labels == p).astype(np.float32), workers=-1) for p in (SOLID, OPEN)}
    S = {}
    for i, j in ((SOLID, SOLID), (SOLID, OPEN), (OPEN, OPEN)):
        p = (F[i] * F[j].conj()).real.ravel()
        S[i, j] = np.bincount(ib, wt * p)[1:nb + 1] / cnt * voxel**3 / n**3
    return q, S


def build(res, n=128, voxel=None, seed=1, phi_open=None, phi_closed=None, two_fields=True, wall=1.5, part=None):
    """3D structure for a :class:`pysasfit.pore.core.Result`. ``voxel`` None: from the largest q (pi/(2.5 q_max)) but so
    that the box holds the structure peak several times; ``phi_open``/``phi_closed`` replace the fitted values."""
    p = part or partials(res)
    phi = float(res.phi_open if phi_open is None else phi_open)
    phic = float(max(res.phi_closed, 0) if phi_closed is None else phi_closed)
    if not 0.01 <= phi <= 0.99:
        raise ValueError("an open porosity between 0.01 and 0.99 is needed for the 3D model")
    if voxel is None:
        peak = p.q[np.argmax(p.q**2 * p.oo)]
        voxel = max(np.pi / (2.5 * p.q[-1]), 6 * 2 * np.pi / peak / n)
    qp = float(np.median([v.q_porod for v in res.invariants]))
    r = np.arange(0, n * voxel / 2 + voxel, voxel / 2)
    L = n * voxel

    def gaussian(which, fraction, seed):
        if p.ls is not None:
            return _oriented_field(p.q, getattr(p, which + "_l"), p.ls, fraction, r, L, n, voxel, seed, qp)
        g = _taper(field_correlation(correlation(p.q, getattr(p, which), r, qp), fraction), r, L)
        return _gaussian_field(g, r, n, voxel, seed)

    psi, neg = gaussian("oo", phi, seed)
    srt = np.sort(psi, axis=None)
    level = float(srt[int(round((1 - phi) * (srt.size - 1)))])
    lab = np.zeros(psi.shape, np.int8)
    lab[psi > level] = OPEN
    levels, open_field = np.array([level]), psi
    need = int(round(phic * lab.size))
    if need > 0 and p.cc is not None:
        if two_fields:
            from scipy import ndimage as ndi

            psi2, neg2 = gaussian("cc", phic, seed + 1000)
            neg = max(neg, neg2)
            room = ndi.distance_transform_edt(lab == SOLID) > wall
            v = psi2[room]
            if need >= v.size:
                raise ValueError("the closed pores do not fit into the solid of this structure")
            lab[room & (psi2 > np.partition(v, v.size - need)[v.size - need])] = CLOSED
        else:
            lab[psi < srt[need]] = CLOSED
        psi, levels = None, None                               # surfaces from the voxels
    out = PoreStructure(lab, voxel, psi, levels, neg)
    out.oriented, out.open_field = p.ls is not None, open_field
    _compare(out, res, p)
    out.result = res
    return out


def _compare(st, res, p):
    """Contrast that the absolute scale of every curve asks for, and the deviation of the shape."""
    q, S = voxel_partials(st.labels, st.voxel_size, min(p.q[-1], 0.6 * np.pi / st.voxel_size))
    st.q, st.S = q, S
    st.model = []
    for c, x in zip(res.curves, res.single):
        y, _e = _on(q, x)
        I = 0.1 * (c.rho**2 * S[OPEN, OPEN] + 2 * c.rho * res.rho_solid * S[SOLID, OPEN]
                   + res.rho_solid**2 * S[SOLID, SOLID])
        m = (q >= max(c.q.min(), 3 * q[0])) & (q <= c.q.max()) & (y > 0) & (I > 0)
        st.model.append((q, I))
        if m.sum() < 3:
            continue
        ln = np.log(y[m] / I[m])
        exp = abs(c.rho - res.rho_match)
        st.checks.append((c.name, exp * np.exp(ln.mean() / 2), exp, float(ln.std())))
