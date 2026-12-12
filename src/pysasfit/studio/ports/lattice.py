"""Batch 10 (2026-11-28), sub-batch lattice: the 54 structure factors of ordered_particle_systems (sq_<lattice>_
<iso|aniso>_<lorentzian|gaussian|pearson>, lattices sc, bcc, bct, fcc, hcp, hex, sq, crec, lam) and the two form
factors of paracryst_hex_cyl.

ordered_particle_systems (Förster et al., J. Phys. Chem. B 109 (2005) 1347) is implemented once, from tables of the
lattices and of the three peak shapes:

* isotropic:   S(q) = (Z(q) - 1) G(q) + 1,  Z = (2π/q)^(d-1) c_L / (n v_d Ω) Σ_hkl |F_hkl|² L(q - g_hkl)
* anisotropic: S(q) = Z(q) G(q) + 1 - G(q), Z = (2π)³ / (n v_d) Σ_hkl |F_hkl|² L_q(q - g_hkl) L_ψ(q ψ_hkl)

with the Debye-Waller factor G = exp(-(σ_a ā q)²). The C conventions are kept: max(hkl) is truncated to an integer,
the isotropic lamellar sum runs over h = 1..max(hkl) only, the anisotropic sums over all hkl ≠ 0 (also for the 2D/1D
lattices with the prefactor (2π)³), the scattering vector of the anisotropic functions is
q = k (cos φ sin θ, sin φ sin θ, 1 - cos θ) with θ = 2 asin(qλ/4π), and the lattice is rotated by
R = Rz(yaw) Ry(pitch) Rx(roll) (Tait-Bryan z-y'-x'' convention of the C code). Psi (deg) >= 0: x = q and the
detector angle φ = Psi; Psi < 0: q = -Psi and x is φ in degrees (C convention).

The normalisation K of the azimuthal peak L_ψ, K = ∫_0^π f(ψ) sin ψ dψ, is evaluated by adaptive quadrature. The C
code uses closed forms: exact (complex error function) for the Gaussian, truncated Taylor series of sin ψ for the
Lorentzian and the Pearson VII shape (relative deviations <= 1e-10 for the Lorentzian, up to 5e-6 for the Pearson VII
shape with nu = 1; see the notes of the specs). The argument of K of the Pearson VII shape is (B g/Δψ)², B = B(ν-1/2, 1/2), as required by the peak shape;
the C code used (B/Δψ)² (g/Δψ)² (fixed 2026-11-28).
"""

from __future__ import annotations

import math
import warnings

import numpy as np
from scipy import integrate, special

from .common import make_spec
from .thin_objects import rod_pprime

_OPS = "plugins/ordered_particle_systems/sasfit_sq_"
_PHC = "plugins/paracryst_hex_cyl/sasfit_ff_"

LATTICES = ("sc", "bcc", "bct", "fcc", "hcp", "hex", "sq", "crec", "lam")
SHAPES = ("lorentzian", "gaussian", "pearson")


def _q(q):
    return np.atleast_1d(np.asarray(q, float))


def _out(q, v):
    return np.asarray(v, float).reshape(np.shape(q))


def _err(cond, msg):
    if cond:
        raise ValueError(msg)


# ============================================================================================ lattice definitions
def lattice(kind, a, b=0.0, c=0.0):
    """Lattice of the C function init_osp: dict with dim, n, positions, a*, b*, c* (rows), v_d, ā, Ω."""
    deg = math.pi / 180.0
    pos = [(0.0, 0.0, 0.0)]
    al = be = 90 * deg
    ga = 90 * deg
    if kind == "sc":
        dim, bd, cd, abar = 3, a, a, a
    elif kind in ("bcc", "bct"):
        dim, bd, cd = 3, a, (a if kind == "bcc" else c)
        pos = [(0, 0, 0), (0.5, 0.5, 0.5)]
        abar = a * math.sqrt(3) * 0.5
    elif kind == "fcc":
        dim, bd, cd = 3, a, a
        pos = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
        abar = a * math.sqrt(2) * 0.5
    elif kind == "hcp":
        dim, bd, cd, ga = 3, a, math.sqrt(8.0 / 3.0) * a, 120 * deg
        pos = [(0, 0, 0), (2.0 / 3.0, 1.0 / 3.0, 0.5)]
        abar = a
    elif kind == "hex":
        dim, bd, cd, ga, abar = 2, a, 0.0, 120 * deg, a
    elif kind == "sq":
        dim, bd, cd, abar = 2, a, 0.0, a
    elif kind == "crec":
        dim, bd, cd = 2, b, 0.0
        pos = [(0, 0, 0), (0.5, 0.5, 0.0)]
        abar = min(b, a)  # C: abar = PBD, limited by a and b (= PBD)
    elif kind == "lam":
        dim, bd, cd, abar = 1, 0.0, 0.0, a
    else:
        raise ValueError(kind)
    z = np.zeros(3)
    if dim == 3:
        av = np.array([a, 0.0, 0.0])
        bv = bd * np.array([math.cos(ga), math.sin(ga), 0.0])
        cx = math.cos(be)
        cy = (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
        cv = cd * np.array([cx, cy, math.sqrt(max(1.0 - cx * cx - cy * cy, 0.0))])
        vol = float(np.dot(av, np.cross(bv, cv)))
        ast, bst, cst = (2 * math.pi / vol * np.cross(bv, cv), 2 * math.pi / vol * np.cross(cv, av),
                         2 * math.pi / vol * np.cross(av, bv))  # fmt: skip
        omega = 4 * math.pi
    elif dim == 2:
        ast = 2 * math.pi / a * np.array([1.0, -math.cos(ga) / math.sin(ga), 0.0])
        bst = np.array([0.0, 2 * math.pi / (bd * math.sin(ga)), 0.0])
        cst = z
        vol = a * bd * math.sin(ga)
        omega = 2 * math.pi
    else:
        ast, bst, cst = np.array([2 * math.pi / a, 0.0, 0.0]), z, z
        vol = a
        omega = 1.0
    return {"dim": dim, "n": len(pos), "pos": np.array(pos, float), "rec": np.vstack([ast, bst, cst]),
            "vd": vol, "abar": abar, "omega": omega}  # fmt: skip


def rotation(yaw, pitch, roll):
    """Rotation matrix of the C convention Z1_Y2_X3 (angles in degrees): Rz(yaw) Ry(pitch) Rx(roll)."""
    g, b, a = (math.radians(v) for v in (yaw, pitch, roll))
    s0, c0, s1, c1, s2, c2 = math.sin(g), math.cos(g), math.sin(b), math.cos(b), math.sin(a), math.cos(a)
    return np.array([[c0 * c1, c0 * s1 * s2 - c2 * s0, s0 * s2 + c0 * c2 * s1],
                     [c1 * s0, c0 * c2 + s0 * s1 * s2, c2 * s0 * s1 - c0 * s2],
                     [-s1, c1 * s2, c1 * c2]])  # fmt: skip


def reflections(lat, maxhkl, iso):
    """hkl ≠ 0 of the C loops with |F_hkl|² and the reciprocal vectors g_hkl (rows, unrotated)."""
    m = int(maxhkl)  # C: int maxhkl = scalar parameter (truncation)
    r = np.arange(-m, m + 1)
    if lat["dim"] == 3:
        h, k, l = (v.ravel() for v in np.meshgrid(r, r, r, indexing="ij"))
    elif lat["dim"] == 2:
        h, k = (v.ravel() for v in np.meshgrid(r, r, indexing="ij"))
        l = np.zeros_like(h)
    else:
        h = np.arange(1, m + 1) if iso else r
        k = l = np.zeros_like(h)
    hkl = np.stack([h, k, l], axis=1)
    hkl = hkl[np.any(hkl != 0, axis=1)]
    ph = 2 * math.pi * hkl @ lat["pos"].T
    f2 = np.cos(ph).sum(axis=1) ** 2 + np.sin(ph).sum(axis=1) ** 2
    return f2, hkl.astype(float) @ lat["rec"]


# ================================================================================================== peak shapes
def _pearson_b(nu):
    return special.beta(nu - 0.5, 0.5)


def peak(shape, x, delta, nu=None, aniso=False):
    """Normalised radial peak L(x) (∫ L dx = 1) of the C functions L_hkl_iso / Lq_hkl."""
    if shape == "gaussian":
        return 2.0 / (math.pi * delta) * np.exp(-4.0 * x * x / (delta * delta * math.pi))
    if shape == "lorentzian":
        if aniso:
            return 2.0 / (math.pi * delta) / (1.0 + 4.0 * x * x / (delta * delta))
        return delta / (2 * math.pi) / (x * x + (0.5 * delta) ** 2)
    return (1.0 + (_pearson_b(nu) * x / delta) ** 2) ** (-nu) / delta


def k_norm(shape, arg, nu=None):
    """K = ∫_0^π f(ψ) sin ψ dψ, f = exp(-a ψ²), 1/(1 + b ψ²) or (1 + c ψ²)^-ν."""
    if shape == "gaussian":
        f = lambda t: math.exp(-arg * t * t) * math.sin(t)  # noqa: E731
    elif shape == "lorentzian":
        f = lambda t: math.sin(t) / (1.0 + arg * t * t)  # noqa: E731
    else:
        f = lambda t: math.sin(t) * (1.0 + arg * t * t) ** (-nu)  # noqa: E731
    w = 1.0 / math.sqrt(arg) if arg > 0 else math.pi
    pts = sorted({min(math.pi, s * w) for s in (0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0)} - {math.pi})
    return integrate.quad(f, 0.0, math.pi, points=pts or None, epsabs=0.0, epsrel=1e-13, limit=500)[0]


def _psi_peak(shape, x, g, dpsi, nu):
    """Azimuthal peak L_ψ(x = q ψ_hkl) normalised on the sphere |q| = g (scalar) (C: Lpsi_hkl)."""
    if shape == "gaussian":
        arg = 4.0 * (g / dpsi) ** 2 / math.pi
        prof = np.exp(-((2.0 * x / dpsi) ** 2) / math.pi)
    elif shape == "lorentzian":
        arg = 4.0 * (g / dpsi) ** 2
        prof = 1.0 / (1.0 + (2.0 * x / dpsi) ** 2)
    else:
        bb = _pearson_b(nu)
        arg = (bb * g / dpsi) ** 2
        prof = (1.0 + (bb * x / dpsi) ** 2) ** (-nu)
    return prof / (2.0 * math.pi * g * g * k_norm(shape, arg, nu))


# ============================================================================================ structure factors
def _lattice_params(kind, p):
    return p[0], (p[1] if kind == "crec" else 0.0), (p[2] if kind == "bct" else 0.0)


def _check(kind, shape, p, aniso):
    _err(p[0] < 0, f"a({p[0]:g}) < 0")
    if kind == "crec":
        _err(p[1] < 0, f"b({p[1]:g}) < 0")
    if kind == "bct":
        _err(p[2] < 0, f"c({p[2]:g}) < 0")
    if aniso:
        for i, nm in ((3, "sigma_a"), (4, "delta_q"), (5, "delta_psi"), (11, "lambda"), (12, "max(hkl)")):
            _err(p[i] < 0, f"{nm}({p[i]:g}) < 0")
    if shape == "pearson":
        _err(p[13] < 1.0 or p[13] > 100.0, f"nu({p[13]:g}) not in [1;100]")


def ops_iso(kind, shape, q, p):
    q = _q(q)
    _check(kind, shape, p, False)
    _err(np.any(q < 0), "q < 0")
    lat = lattice(kind, *_lattice_params(kind, p))
    f2, g = reflections(lat, p[12], iso=True)
    gm = np.sqrt(np.sum(g * g, axis=1))
    nu = p[13] if shape == "pearson" else None
    with np.errstate(divide="ignore", invalid="ignore"):
        L = peak(shape, q[:, None] - gm[None, :], p[4], nu)
        z = (L * f2[None, :]).sum(axis=1)
        z = z * (2 * math.pi / q) ** (lat["dim"] - 1) * p[6] / (lat["n"] * lat["vd"] * lat["omega"])
    G = np.exp(-((p[3] * lat["abar"] * q) ** 2))
    return _out(q, (z - 1.0) * G + 1.0)


def ops_aniso(kind, shape, x, p, psi=None):
    x = _q(x)
    _check(kind, shape, p, True)
    if p[10] >= 0:
        qm = x
        phi = np.full(x.shape, math.radians(p[10])) if psi is None else np.broadcast_to(np.asarray(psi, float), x.shape)
    else:
        qm = np.full(x.shape, -p[10])
        phi = np.radians(x) if psi is None else np.broadcast_to(np.asarray(psi, float), x.shape)
    lam = p[11]
    k = 2 * math.pi / lam
    with np.errstate(invalid="ignore"):
        th = 2.0 * np.arcsin(qm * lam / (4 * math.pi))
    qv = k * np.stack([np.cos(phi) * np.sin(th), np.sin(phi) * np.sin(th), 1.0 - np.cos(th)], axis=1)
    lat = lattice(kind, *_lattice_params(kind, p))
    f2, g = reflections(lat, p[12], iso=False)
    g = g @ rotation(p[7], p[8], p[9]).T
    gm = np.sqrt(np.sum(g * g, axis=1))
    nu = p[13] if shape == "pearson" else None
    # azimuthal normalisation once per distinct |g|
    ug, inv = np.unique(np.round(gm, 12), return_inverse=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        cos_ = (qv @ g.T) / np.abs(qm[:, None] * gm[None, :])
        psi_hkl = np.arccos(cos_)  # C: acos without clipping (NaN for |cos| > 1 by rounding)
        lq = peak(shape, qm[:, None] - gm[None, :], p[4], nu, aniso=True)
        lpsi = np.empty_like(lq)
        for j, gj in enumerate(ug):
            sel = inv == j
            lpsi[:, sel] = _psi_peak(shape, qm[:, None] * psi_hkl[:, sel], float(gm[sel][0]), p[5], nu)
        z = (lq * lpsi * f2[None, :]).sum(axis=1) * (2 * math.pi) ** 3 / (lat["n"] * lat["vd"])
    G = np.exp(-((p[3] * lat["abar"] * qm) ** 2))
    return _out(x, z * G + (1.0 - G))


# ===================================================================================================== specs
_ISO_PARS = ["a", "dummy", "dummy", "sigma_a", "delta", "dummy", "cL", "dummy", "dummy", "dummy", "dummy", "dummy",
             "max(hkl)"]  # fmt: skip
_ANISO_PARS = ["a", "dummy", "dummy", "sigma_a", "delta_q", "delta_psi", "dummy", "yaw", "pitch", "roll", "Psi (deg)",
               "lambda", "max(hkl)"]  # fmt: skip


def _pars(kind, shape, aniso):
    pars = list(_ANISO_PARS if aniso else _ISO_PARS)
    if kind == "crec":
        pars[1] = "b"
    if kind == "bct":
        pars[2] = "c"
    if shape == "pearson":
        pars.append("nu")
    return pars


def _sample(kind, shape, aniso):
    s = {0: (8.0, 30.0, "lin"), 3: (0.0, 0.1, "lin"), 12: (2.0, 4.99, "lin")}
    if kind == "crec":
        s[1] = (8.0, 30.0, "lin")
    if kind == "bct":
        s[2] = (8.0, 30.0, "lin")
    if aniso:
        s.update({4: (0.005, 0.05, "log"), 5: (0.005, 0.05, "log"), 7: (-60.0, 60.0, "lin"), 8: (-60.0, 60.0, "lin"),
                  9: (-60.0, 60.0, "lin"), 10: (0.0, 180.0, "lin"), 11: (0.3, 1.0, "lin")})  # fmt: skip
    else:
        s.update({4: (0.005, 0.05, "log"), 6: (0.5, 2.0, "lin")})
    if shape == "pearson":
        s[13] = (1.0, 10.0, "log")
    return s


def _make(kind, shape, aniso):
    name = f"sq_{kind}_{'aniso' if aniso else 'iso'}_{shape}"
    src = _OPS + name[3:] + ".c"
    pars = _pars(kind, shape, aniso)
    if not aniso:
        def f(q, p, kind=kind, shape=shape):
            return ops_iso(kind, shape, q, p)

        f.__doc__ = f"Isotropic {shape} {kind} lattice factor (ordered_particle_systems)."
        return make_spec(name, f, pars, _sample(kind, shape, False), rtol=1e-10, source=src, group="sq",
                         reduced=lambda q, p: q * p[0], reduced_label="q a")  # fmt: skip

    def fa(q, p, psi=None, c_compat=False, kind=kind, shape=shape):
        return ops_aniso(kind, shape, q, np.asarray(p, float), psi)

    fa.__name__ = name
    fa.__doc__ = f"Anisotropic {shape} {kind} lattice factor (ordered_particle_systems), ψ = p[10] (deg)."
    notes = {"gaussian": "azimuthal normalisation K by quadrature (C: complex error function, same value)",
             "lorentzian": "K by quadrature; C: series / closed form (relative deviation <= 1e-10)",
             "pearson": "K by quadrature with the argument (B g/Δψ)² (C before 2026-11-28: (B/Δψ)² (g/Δψ)²; "
                        "the C closed forms are truncated series: deviations up to 5e-6 for nu = 1, < 1e-8 for nu >= 3)"}[shape]  # fmt: skip
    return {"name": name, "intensity": fa, "parameters": pars, "psi_index": 10, "psi_unit": "deg",
            "sample": _sample(kind, shape, True), "rtol": {"gaussian": 1e-9, "lorentzian": 1e-8, "pearson": 2e-5}[shape],
            "source": src, "notes": notes, "group": "sq", "reduced": lambda q, p: q * p[0], "reduced_label": "q a"}  # fmt: skip


# ========================================================================================== paracryst_hex_cyl
def _gauss_pdf(x, s, r0):
    """GaussPDF of the plugin: normal distribution truncated at 0, normalised on [0, ∞) (s = 0: 1)."""
    if s == 0:
        return np.ones_like(x)
    c = 0.5 * math.sqrt(2 * math.pi) * abs(s) * (1.0 + math.erf(0.5 / abs(s) * r0 * math.sqrt(2.0)))
    return np.exp(-((x - r0) ** 2) / (2 * s * s)) / c


def gauss_int_range(dim, x0, sigma):
    """find_Gauss_int_range of the plugin (0.1 % criterion on x^dim p(x)), returns (Xstart, Xend)."""
    n = int(dim)
    rmax = 0.5 * x0 + 0.5 * math.sqrt(x0 * x0 + 4 * n * sigma * sigma)
    tmp = rmax if x0 > 0 else 1.0
    ref = rmax ** dim * 0.1 / 100.0 * float(_gauss_pdf(np.array([rmax]), sigma, x0)[0])
    while (n * rmax + tmp) ** dim * float(_gauss_pdf(np.array([n * rmax + tmp]), sigma, x0)[0]) > ref:
        n += 1
    rn = n * rmax
    xs = rmax - (rn + tmp) if rn + tmp < rmax else 0.0
    return xs, rn + tmp


def _jinc(x):
    xs = np.where(np.abs(x) < 1e-6, 1.0, x)
    return np.where(np.abs(x) < 1e-6, 0.5 - x * x / 16.0 + x ** 4 / 384.0, special.j1(xs) / xs)


def _hex_sq(q, A, da, version):
    """(1/π) ∫_0^π Z1 Z2 dψ of the 2D paracrystal (C: ZZ / calc_Zq)."""
    q0 = 7.061e-5 * A * A - 0.007413 * A + 0.2465
    qq = q0 if (q <= q0 and version <= 0) else q

    def zz(psi):
        qa1 = -A * qq * math.cos(psi - math.pi / 6.0)
        qa2 = A * qq * math.sin(psi)
        e = -0.5 * da * da * (qa1 * qa1 + qa2 * qa2)
        F = math.exp(e)
        omf, omf2 = -math.expm1(e), -math.expm1(2 * e)  # 1 - F, 1 - F² without cancellation
        # 1 - 2 F cos(x) + F² = (1 - F)² + 4 F sin²(x/2) (the direct form loses ~1e-6 at the sharp peaks)
        z1 = omf2 / (omf * omf + 4 * F * math.sin(0.5 * qa1) ** 2)
        z2 = omf2 / (omf * omf + 4 * F * math.sin(0.5 * qa2) ** 2)
        return z1 * z2

    # peaks where A q cos(ψ - π/6) or A q sin ψ is a multiple of 2π: break points there
    pts = set()
    m = int(A * qq / (2 * math.pi)) + 1
    for j in range(-m, m + 1):
        v = 2 * math.pi * j / (A * qq) if A * qq > 0 else 2.0
        if abs(v) <= 1:
            for t in (math.asin(v), math.pi - math.asin(v), math.acos(-v) + math.pi / 6, math.pi / 6 - math.acos(-v),
                      math.acos(v) + math.pi / 6, math.pi / 6 - math.acos(v)):  # fmt: skip
                t = t % math.pi
                if 1e-12 < t < math.pi - 1e-12:
                    pts.add(t)
    # the peaks have widths ~ (1 - F) / (A q): graded break points towards every peak resolve them
    grad = set()
    for t0 in pts | {0.0, math.pi}:
        for kk in range(1, 16):
            for t in (t0 - 10.0 ** -kk, t0 + 10.0 ** -kk):
                if 0.0 < t < math.pi:
                    grad.add(t)
    edges = sorted({0.0, math.pi} | pts | grad)
    tot = 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", integrate.IntegrationWarning)  # round-off limit near the sharp peaks
        for a, b in zip(edges[:-1], edges[1:]):
            if b - a > 1e-14:
                tot += integrate.quad(zz, a, b, epsabs=0.0, epsrel=1e-12, limit=400)[0]
    return tot / math.pi


def paracryst_hex_cyl_perp(q, p):
    """2D paracrystal of parallel cylinders, q perpendicular to the axes: <F²> + <F>² (S(q) - 1).

    p = [R, dR_ratio, dummy, dummy, a, da_ratio, version(SQ)]; F = π R² J1(qR)/(qR) averaged over the Gaussian
    distribution of R (σ = R dR_ratio, truncated at 0) on the C integration range."""
    q = _q(q)
    R, dRr, A, da, ver = p[0], p[1], p[4], p[5], p[6]
    for v, nm in ((R, "R"), (dRr, "dR_ratio"), (A, "a"), (da, "da_ratio")):
        _err(v < 0, f"{nm}({v:g}) < 0")
    _err(np.any(q < 0), "q < 0")
    dR = R * dRr
    out = np.empty(q.shape)
    for i, qi in enumerate(q):
        if dR == 0:
            F = math.pi * R * R * float(_jinc(np.array([qi * R]))[0])
            F2 = F * F
        else:
            if R == 0:
                out[i] = 0.0
                continue
            vals = []
            for nn in (1, 2):
                xs, xe = gauss_int_range(2 * nn, R, dR)

                def f(r, nn=nn):
                    return float(_gauss_pdf(np.array([r]), dR, R)[0]) * (math.pi * r * r * float(_jinc(np.array([qi * r]))[0])) ** nn

                pts = [t for t in (R - 8 * dR, R - 3 * dR, R, R + 3 * dR, R + 8 * dR) if xs < t < xe]
                vals.append(integrate.quad(f, xs, xe, points=pts or None, epsabs=0.0, epsrel=1e-12, limit=500)[0])
            F, F2 = vals
        S = _hex_sq(qi, A, da, ver)
        out[i] = F2 + F * F * (S - 1.0)
    return _out(q, out)


def paracryst_hex_cyl_rnd(q, p):
    """Random orientation approximated as I_perp(q) P'(q) of a thin rod (L = p[7], log-normal width p[8])."""
    q = _q(q)
    _err(p[7] < 0, f"L({p[7]:g}) < 0")
    _err(p[8] < 0, f"sigma_L({p[8]:g}) < 0")
    return _out(q, paracryst_hex_cyl_perp(q, p) * rod_pprime(q, p[7], p[8]))


_PHC_PARS = ["R", "dR_ratio", "dummy", "dummy", "a", "da_ratio", "version(SQ)"]
_PHC_SAMPLE = {0: (2.0, 10.0, "lin"), 1: (0.0, 0.2, "lin"), 4: (15.0, 40.0, "lin"), 5: (0.02, 0.3, "log"),
               6: (-1.0, 1.0, "lin")}  # fmt: skip

SPECS = [_make(k, s, an) for an in (False, True) for k in LATTICES for s in SHAPES] + [
    make_spec("ff_paracryst_hex_cyl_perp", paracryst_hex_cyl_perp, _PHC_PARS, _PHC_SAMPLE, rtol=1e-9,
              source=_PHC + "paracryst_hex_cyl_perp.c", c_integrates=True,
              notes="Z of the paracrystal in the cancellation-free form (C changed 2026-11-28; before: ~1e-7 at small q)", group="ff_plugins_cylindrical_obj",
              reduced=lambda q, p: q * p[4], reduced_label="q a"),  # fmt: skip
    make_spec("ff_paracryst_hex_cyl_rnd", paracryst_hex_cyl_rnd, _PHC_PARS + ["L", "sigma_L"],
              {**_PHC_SAMPLE, 7: (50.0, 500.0, "log"), 8: (0.0, 0.0, "lin")}, rtol=1e-9,
              source=_PHC + "paracryst_hex_cyl_rnd.c", c_integrates=True, group="ff_plugins_cylindrical_obj",
              notes="C (before 2026-11-28): sub-parameters of the rod P'(q) not initialised (dummy p[1] undefined)",
              reduced=lambda q, p: q * p[4], reduced_label="q a"),  # fmt: skip
]
