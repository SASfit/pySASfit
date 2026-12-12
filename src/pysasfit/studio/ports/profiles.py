"""Python ports of the metalog and t_r_y form factors (batch 10, 2026-11-28).

Two kinds of form factors are built on the size distributions of ``ports/distributions.py``:

* ``*_sphere`` (metalog, metaloglog, metaloglogit, fgld, egu_w_l, w_l_e, n_l_c): spheres with radii distributed
  by the distribution, weighted with R^-alpha (alpha resp. dim):

      I(q) = N ∫_{y0}^{y1} R(y)^(6-alpha) (4π/3 Φ(q R(y)))² dy,   R(y) = Q(y) the quantile function,

  y0 = F(bl), y1 = F(bu) (0 and 1 where the C code integrates over all y).

* ``*_profile`` and its transforms: a radial density profile ρ(x) = N (1 - F(x)) (F the normalised cumulative
  distribution), 0 beyond bu (and the constant N (1 - F(bl)) below bl for fgld / w_l_e / n_l_c). ``*_profile``
  returns ρ(x); ``*_profile_sphere``, ``_PcsCyl``, ``_PcsPlanar`` return A(q)² with

      A(q) = r^d ∫ ρ(x) K(q r x) dx,   K = 4π x² j0 (sphere), 2π x J0 (cylinder cross section), 2 cos (planar),

  r = RSCALE (t_r_y; metalog: r = 1). In the quantile variable: dx = Q'(y) dy.

The integrals are evaluated on panels that are equidistant in x = Q(y) (half a period π/q of the kernel each),
with tanh-sinh nodes in y inside every panel (end-point singularities of Q'(y) at y = 0, 1 are integrated
exactly).

C fixes (2026-11-28), reproduced here:
  - metalog profile transforms multiplied by the density m(y) = 1/Q'(y) (``mk``/``mLog``/``mLogit``) instead of
    the Jacobian Q'(y);
  - metalog log/logit profile: N (1 - F) with F = CDF/N (the sd CDF is N F since batch 9);
  - egu_w_l / w_l_e / n_l_c profile transforms: N - CDF instead of N (1 - CDF) (CDF = N F);
  - egu_w_l_sphere: upper limit F(bu) = CDF(bu)/N; w_l_e_sphere: upper limit from its own quantile (was n_l_c);
  - w_l_e / n_l_c profile_PcsPlanar: factor r (RSCALE) was missing (egu_w_l had it);
  - fgld_profile_sphere: plateau volume 4π/3 (bl r)³ (was (bl r)²);
  - metaloglog_sphere: q was never stored (stale q);
  - w_l_e_profile_PcsCyl: was a copy of the sd template (returned the pdf); now the PcsCyl transform.
"""

from __future__ import annotations

import numpy as np
from scipy import special

from .common import make_spec, phi_sphere
from .distributions import _EGUWL, _FGLD, _NLC, _WLE, _Metalog
from .quadrature import tanh_sinh_01

__all__ = ["SPECS"]

_TS = tanh_sinh_01(1.0 / 16.0, 3.6)  # about 115 nodes per panel (h = 1/8 is not enough: 5e-5)


_QEDGES = np.concatenate([[1e-9, 1e-6, 1e-4, 1e-3], np.linspace(0.01, 0.99, 50), [0.999, 1 - 1e-4, 1 - 1e-6, 1 - 1e-9]])


def _expit(t):
    return special.expit(t)


def _solve_y(d, x, lo=-45.0, hi=45.0):
    """y in (0, 1) with Q(y) = x for every x (vectorised bisection in t = logit y)."""
    x = np.atleast_1d(np.asarray(x, float))
    a = np.full(x.shape, lo)
    b = np.full(x.shape, hi)
    for _ in range(80):
        m = 0.5 * (a + b)
        with np.errstate(all="ignore"):
            v = d.Q(_expit(m))
        up = v > x
        b = np.where(up, m, b)
        a = np.where(up, a, m)
    return _expit(0.5 * (a + b))


def _F(d, x):
    """Normalised cumulative distribution at x (d.cdf if closed form, else by inversion of Q)."""
    x = np.atleast_1d(np.asarray(x, float))
    if type(d).cdf is not _Metalog.cdf and hasattr(type(d), "cdf") and "cdf" in type(d).__dict__:
        return np.asarray(d.cdf(x), float)
    with np.errstate(all="ignore"):
        q0, q1 = d.Q(np.array([_expit(-45.0)]))[0], d.Q(np.array([_expit(45.0)]))[0]
    y = _solve_y(d, x)
    return np.where(x <= q0, 0.0, np.where(x >= q1, 1.0, y))


def _yquad(d, y0, y1, g, qmax, ymax=1.0 - 1e-12):
    """∫_{y0}^{y1} g(y) dy, g(y) -> (..., ny); panels equidistant in x = Q(y), width <= π/qmax."""
    y0, y1 = float(y0), float(y1)
    if not y1 > y0:
        return 0.0
    ya, yb = max(y0, 1e-300), min(y1, ymax)
    with np.errstate(all="ignore"):
        xa, xb = d.Q(np.array([ya]))[0], d.Q(np.array([yb]))[0]
    span = xb - xa if np.isfinite(xb - xa) else 0.0
    n = int(np.clip(np.ceil(qmax * span / np.pi) + 6, 6, 3000))
    xe = np.linspace(xa, xb, n + 1)[1:-1]
    ye = np.concatenate([[y0], _solve_y(d, xe), [y1]]) if n > 1 else np.array([y0, y1])
    ye = np.maximum.accumulate(ye)
    t, tc, w = _TS
    a, b = ye[:-1, None], ye[1:, None]
    L = b - a
    y = (a + L * t).ravel()
    ww = (L * w).ravel()
    keep = ww > 0
    y, ww = y[keep], ww[keep]
    return np.asarray(g(y)) @ ww


# ---------------------------------------------------------------------------------------------- kernels
def _kernel(kind, u, x):
    if kind == "sphere":
        return 4.0 * np.pi * x * x * np.sinc(u / np.pi)
    if kind == "cyl":
        return 2.0 * np.pi * x * special.j0(u)
    return 2.0 * np.cos(u)


_DIMS = {"sphere": 3, "cyl": 2, "planar": 1}


def _sphere_size(d, q, N, alpha, y0, y1):
    """N ∫ R^(6-alpha) (4π/3 Φ(qR))² dy."""
    q = np.asarray(q, float)

    def g(y):
        with np.errstate(all="ignore"):
            R = d.Q(y)
        R = np.where(np.isfinite(R) & (R > 0), R, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            w = np.where(R > 0, R ** (6.0 - alpha), 0.0)
        return N * w * (4.0 / 3.0 * np.pi * phi_sphere(q[:, None] * R[None, :])) ** 2

    return _yquad(d, y0, y1, g, float(np.max(q, initial=0.0)) + 1e-12)


def _profile_amp(d, q, N, kind, x_lo, x_hi, r=1.0):
    """A(q) = r^d ∫_{x_lo}^{x_hi} N (1 - F(x)) K(q r x, x) dx.

    Evaluated in x (the profile is smooth there); F at the nodes by d.cdf or by inversion of the quantile. In the
    quantile variable (dx = Q'(y) dy) the end-point singularity Q' ~ y^(a-1) of the logit/log metalogs is too
    strong for a fixed tanh-sinh rule."""
    q = np.asarray(q, float)
    qq = q * r
    x_lo, x_hi = float(x_lo), float(x_hi)
    if not x_hi > x_lo:
        return np.zeros_like(q)
    n = int(np.clip(np.ceil(float(np.max(qq, initial=0.0)) * (x_hi - x_lo) / np.pi) + 6, 6, 3000))
    t, tc, w = _TS
    # panel edges: equidistant (kernel oscillation) and at quantiles (steep parts of F)
    with np.errstate(all="ignore"):
        xq = d.Q(_QEDGES)
    xq = xq[np.isfinite(xq) & (xq > x_lo) & (xq < x_hi)]
    a = np.unique(np.concatenate([np.linspace(x_lo, x_hi, n + 1), xq]))
    L = (a[1:] - a[:-1])[:, None]
    x = (a[:-1, None] + L * t).ravel()
    ww = (L * w).ravel()
    F = _F(d, x)
    v = N * (1.0 - F)[None, :] * _kernel(kind, qq[:, None] * x[None, :], x[None, :])
    return (v @ ww) * r ** _DIMS[kind]


def _x_start(d, y0):
    """x = Q(y0) (Q(0+) for y0 = 0)."""
    with np.errstate(all="ignore"):
        return float(d.Q(np.array([max(float(y0), 1e-300)]))[0])


def _plateau(kind, q, rho0, R0):
    """Amplitude of the constant density rho0 inside R0 (sphere / cylinder cross section / slab)."""
    q = np.asarray(q, float)
    u = q * R0
    if kind == "sphere":
        return rho0 * 4.0 / 3.0 * np.pi * R0**3 * phi_sphere(u)
    if kind == "cyl":
        with np.errstate(divide="ignore", invalid="ignore"):
            jinc = np.where(np.abs(u) < 1e-8, 0.5, special.j1(u) / np.where(u == 0, 1.0, u))
        return rho0 * 2.0 * np.pi * R0**2 * jinc
    with np.errstate(divide="ignore", invalid="ignore"):
        return rho0 * 2.0 * R0 * np.where(u == 0, 1.0, np.sin(u) / np.where(u == 0, 1.0, u))


def _sphere_size_log(p, q):
    """metaloglog_sphere: N ∫ R^(6-alpha) (4π/3 Φ(qR))² dy with R = bl + e^M(y), in t = logit y.

    The radii have a power-law tail R ~ (1-y)^-a2: in y the integrand is singular at y = 1 (and the y = 1 - 1e-16
    limit of double precision cuts a part of order (1e-16)^(1 - a2 (6 - alpha))). In t, y(1-y) dt = dy and the
    integrand decays like exp((a2 (6 - alpha) - 1) t); M(t) is evaluated with logit y = t exactly."""
    q = np.asarray(q, float)
    a = np.asarray(p[4:14], float)
    bl = min(p[1], p[2])
    N, alpha = p[0], p[3]

    def M_of_t(tt):
        y = special.expit(tt)
        c = y - 0.5
        M = a[0] + a[1] * tt + a[2] * c * tt + a[3] * c
        for k in range(5, 11):
            M = M + (a[k - 1] * c ** ((k - 1) // 2) if k % 2 else a[k - 1] * c ** (k // 2 - 1) * tt)
        return M

    # panels: equidistant in t (width 1/4) on [-60, 60], then wider ones up to the point where the integrand
    # (log scale: (6-alpha) M - |t|) has dropped by 60 orders of magnitude
    edges = list(np.arange(-60.0, 60.0001, 0.25))
    for tt in np.arange(70.0, 740.0, 10.0):
        edges.append(tt)
        ln = (6.0 - alpha) * float(np.log(bl + np.exp(min(float(M_of_t(np.array([tt]))[0]), 700.0)))) - tt
        if ln < -140.0:
            break
    edges = np.array(edges)
    ts, tsc, w = _TS
    A, B = edges[:-1, None], edges[1:, None]
    L = B - A
    tt = (A + L * ts).ravel()
    ww = (L * w).ravel()
    M = M_of_t(tt)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        R = bl + np.exp(M)
        lw = (6.0 - alpha) * np.log(R) + np.log(special.expit(tt)) + np.log(special.expit(-tt))
        wgt = np.where(np.isfinite(lw) & (R > 0), np.exp(np.minimum(lw, 700.0)), 0.0)
        R = np.where(np.isfinite(R), R, 0.0)
    with np.errstate(over="ignore", invalid="ignore"):
        ph = phi_sphere(q[:, None] * R[None, :])
        v = N * wgt[None, :] * (4.0 / 3.0 * np.pi * np.where(np.isfinite(ph), ph, 0.0)) ** 2
    return np.where(np.isfinite(v), v, 0.0) @ ww


# ---------------------------------------------------------------------------------------------- metalog
_MPARS_S = ["N", "bl", "bu", "alpha"] + [f"a{i}" for i in range(1, 11)]
_MPARS_LOGS = ["N", "bl", "dummy", "alpha"] + [f"a{i}" for i in range(1, 11)]
_MPARS_P = ["N", "dummy", "bu", "dummy"] + [f"a{i}" for i in range(1, 11)]
_SMP = {0: (0.5, 2.0, "lin"), 1: (0.0, 1.0, "lin"), 2: (20.0, 30.0, "lin"), 3: (0.0, 1.0, "lin"), 4: (8.0, 12.0, "lin"),
        5: (0.5, 1.5, "lin"), 6: (-0.2, 0.2, "lin"), 7: (-0.5, 0.5, "lin")}
_SMP_LOG = {**_SMP, 4: (1.5, 2.5, "lin"), 5: (0.1, 0.3, "lin"), 6: (-0.02, 0.02, "lin"), 7: (-0.05, 0.05, "lin")}
_SMP_P = {0: (0.5, 2.0, "lin"), 2: (20.0, 30.0, "lin"), 4: (8.0, 12.0, "lin"), 5: (0.5, 1.5, "lin"),
          6: (-0.2, 0.2, "lin"), 7: (-0.5, 0.5, "lin")}
_SMP_PLOG = {0: (0.5, 2.0, "lin"), 2: (20.0, 30.0, "lin"), 4: (1.5, 2.5, "lin"), 5: (0.1, 0.3, "lin"),
             6: (-0.02, 0.02, "lin"), 7: (-0.05, 0.05, "lin")}


def _bounds(p):
    return min(p[1], p[2]), max(p[1], p[2])


def _metalog(p, kind, bl=None, bu=None):
    lo, hi = _bounds(p)
    return _Metalog(p[4:14], lo if bl is None else bl, hi if bu is None else bu, kind)


def _metalog_specs():
    out = []
    src = "plugins/metalog/sasfit_ff_{}.c"

    # size-distributed spheres
    def sph_plain(q, p):
        bl, bu = _bounds(p)
        d = _metalog(p, "plain")
        y0, y1 = _F(d, [bl])[0], _F(d, [bu])[0]
        return _sphere_size(d, q, p[0], p[3], y0, y1)

    def sph_log(q, p):
        return _sphere_size_log(p, q)

    def sph_logit(q, p):
        return _sphere_size(_metalog(p, "logit"), q, p[0], p[3], 0.0, 1.0)

    for name, f, pars, smp in (("metalog_sphere", sph_plain, _MPARS_S, _SMP),
                               ("metaloglog_sphere", sph_log, _MPARS_LOGS, {**_SMP_LOG, 2: (0.0, 0.0, "lin")}),
                               ("metaloglogit_sphere", sph_logit, _MPARS_S, _SMP_LOG)):
        f.__doc__ = f"SASfit ff_{name}: spheres with metalog distributed radii, weight R^-alpha."
        out.append(make_spec("ff_" + name, f, pars, smp, rtol=1e-8, c_integrates=True, source=src.format(name),
                             group="metalog"))

    # profiles: bl is 0 (C sets p[1] = 0)
    def mk_profile(kind):
        def prof(x, p):
            x = np.asarray(x, float)
            N, bu = p[0], max(0.0, p[2])
            d = _metalog(p, kind, bl=0.0, bu=bu)
            out = N * (1.0 - _F(d, x))
            if kind == "plain":
                return np.where((x >= bu) | (N == 0), 0.0, out)
            below = (x < 0) if kind == "log" else (x <= 0)
            return np.where(x >= bu, 0.0, np.where(below, N, out))

        return prof

    def mk_transform(kind, geo):
        def amp(q, p):
            N, bu = p[0], max(0.0, p[2])
            d = _metalog(p, kind, bl=0.0, bu=bu)
            # C: y from F(0) (plain) resp. 0 (log, logit) to F(bu) resp. 1, i.e. x from max(0, Q(0+)) to bu
            x0 = max(0.0, _x_start(d, 0.0)) if kind == "plain" else 0.0
            return _profile_amp(d, q, N, geo, x0, bu)

        def inten(q, p):
            return amp(q, p) ** 2

        return inten, amp

    for kind, tag, smp in (("plain", "clipped", _SMP_P), ("log", "log", _SMP_PLOG), ("logit", "logit", _SMP_PLOG)):
        name = f"metalog_{tag}_profile"
        prof = mk_profile(kind)
        prof.__doc__ = f"SASfit ff_{name}: radial profile N (1 - F(x)), 0 beyond bu."
        out.append(make_spec("ff_" + name, prof, _MPARS_P, smp, rtol=1e-8, source=src.format(name), group="metalog"))
        for geo, suf in (("sphere", "sphere"), ("cyl", "PcsCyl"), ("planar", "PcsPlanar")):
            inten, amp = mk_transform(kind, geo)
            inten.__doc__ = f"SASfit ff_{name}_{suf}: |A(q)|² of the profile N (1 - F(x)) ({geo})."
            out.append(make_spec(f"ff_{name}_{suf}", inten, _MPARS_P, smp, amplitude=amp, rtol=1e-8,
                                 c_integrates=True, source=src.format(f"{name}_{suf}"), group="metalog"))
    return out


# ---------------------------------------------------------------------------------------------- t_r_y
def _try_specs():
    out = []
    src = "plugins/t_r_y/sasfit_ff_{}.c"
    fam = {
        "fgld": (["N", "bl", "bu", "{3}", "kappa", "alpha", "beta", "dummy", "delta"],
                 lambda p: _FGLD(p[4], p[5], p[6], p[8]),
                 {0: (0.5, 2.0, "lin"), 1: (0.0, 1.0, "lin"), 2: (50.0, 60.0, "lin"), 4: (0.0, 2.0, "lin"),
                  5: (8.0, 12.0, "lin"), 6: (0.5, 2.0, "lin"), 8: (-2.0, 2.0, "lin")}, "y"),
        "egu_w_l": (["N", "dummy", "bu", "{3}", "k", "alpha", "beta", "c", "lambda"],
                    lambda p: _EGUWL(p[4], p[5], p[6], p[7], p[8]),
                    {0: (0.5, 2.0, "lin"), 2: (50.0, 60.0, "lin"), 4: (0.2, 2.0, "lin"), 5: (1.0, 3.0, "lin"),
                     6: (0.5, 3.0, "lin"), 7: (0.5, 2.0, "lin"), 8: (2.0, 10.0, "lin")}, "x"),
        "w_l_e": (["N", "bl", "bu", "{3}", "theta", "alpha", "beta"],
                  lambda p: _WLE(p[4], p[5], p[6]),
                  {0: (0.5, 2.0, "lin"), 1: (0.0, 1.0, "lin"), 2: (50.0, 60.0, "lin"), 4: (0.2, 2.0, "lin"),
                   5: (0.5, 3.0, "lin"), 6: (0.5, 3.0, "lin")}, "x"),
        "n_l_c": (["N", "bl", "bu", "{3}", "theta", "dummy", "dummy", "mu", "sigma"],
                  lambda p: _NLC(p[4], p[7], p[8]),
                  {0: (0.5, 2.0, "lin"), 1: (0.0, 1.0, "lin"), 2: (50.0, 60.0, "lin"), 4: (0.2, 2.0, "lin"),
                   7: (-1.0, 1.0, "lin"), 8: (0.3, 2.0, "lin")}, "x"),
    }
    # parameter name of p[3] per function (header)
    p3 = {"fgld_profile": "dummy", "fgld_sphere": "dim", "egu_w_l_profile": "dummy", "egu_w_l_sphere": "dim",
          "w_l_e_profile": "dummy", "w_l_e_sphere": "dummy", "n_l_c_profile": "dummy", "n_l_c_sphere": "dummy"}

    for base, (pars0, shape, smp0, space) in fam.items():
        bl_zero = base == "egu_w_l"  # C sets p[1] = 0 (bl is a dummy)

        def pars_for(fn):
            name3 = p3.get(fn, "r")
            return [name3 if s == "{3}" else s for s in pars0]

        def lims(p, bl_zero=bl_zero):
            bl, bu = _bounds(p)
            return (0.0 if bl_zero else bl), bu

        # spheres with distributed radii (p[3] = dim, R^-dim weighting)
        def sph(q, p, shape=shape, lims=lims, base=base):
            d = shape(p)
            bl, bu = lims(p)
            y0 = 0.0 if base == "egu_w_l" else _F(d, [bl])[0]
            y1 = _F(d, [bu])[0]
            return _sphere_size(d, q, p[0], p[3], y0, y1)

        smp_s = {**smp0, 3: (0.0, 3.0, "lin")}
        sph.__doc__ = f"SASfit ff_{base}_sphere: spheres with {base} distributed radii, weight R^-dim."
        out.append(make_spec(f"ff_{base}_sphere", sph, pars_for(f"{base}_sphere"), smp_s, rtol=1e-8,
                             c_integrates=True, source=src.format(f"{base}_sphere"), group="t_r_y"))

        # profile
        def prof(x, p, shape=shape, lims=lims, base=base):
            x = np.asarray(x, float)
            d = shape(p)
            bl, bu = lims(p)
            N = p[0]
            F = _F(d, np.maximum(x, bl))
            v = N * (1.0 - F)
            return np.where(x > bu, 0.0, v)

        prof.__doc__ = f"SASfit ff_{base}_profile: radial profile N (1 - F(x)), N (1 - F(bl)) below bl, 0 beyond bu."
        out.append(make_spec(f"ff_{base}_profile", prof, pars_for(f"{base}_profile"), smp0, rtol=1e-8,
                             source=src.format(f"{base}_profile"), group="t_r_y"))

        smp_p = {**smp0, 3: (0.5, 2.0, "lin")}
        if base == "fgld":  # F(bu) < 1: the C reference evaluates (1-y) Q'(y) at y = 1 (0 * inf) for bu deep in the tail
            smp_p[2] = (11.0, 14.0, "lin")
        for geo, suf in (("sphere", "sphere"), ("cyl", "PcsCyl"), ("planar", "PcsPlanar")):
            def amp(q, p, shape=shape, lims=lims, base=base, geo=geo, space=space):
                q = np.asarray(q, float)
                r = p[3]
                if r == 0:
                    return np.zeros_like(q)
                d = shape(p)
                bl, bu = lims(p)
                if geo == "planar":
                    bl = 0.0  # C sets p[1] = 0 in all PcsPlanar functions
                N = p[0]
                if space == "y":  # fgld: C integrates y from F(bl), i.e. x from max(bl, Q(0+)), plus the plateau below bl
                    y0 = _F(d, [bl])[0]
                    a = _profile_amp(d, q, N, geo, max(bl, _x_start(d, 0.0)), bu, r)
                    if bl > 0:
                        a = a + _plateau(geo, q, N * (1.0 - y0), bl * r)
                    return a
                # closed-form cdf: x from 0 to bu (C sets p[1] = 0)
                return _profile_amp(d, q, N, geo, 0.0, bu, r)

            def inten(q, p, amp=amp):
                return amp(q, p) ** 2

            inten.__doc__ = f"SASfit ff_{base}_profile_{suf}: |A(q)|² of the profile N (1 - F(x)) ({geo}), x -> r x."
            out.append(make_spec(f"ff_{base}_profile_{suf}", inten, pars_for(f"{base}_profile_{suf}"), smp_p,
                                 amplitude=amp, rtol=1e-8, c_integrates=True,
                                 source=src.format(f"{base}_profile_{suf}"), group="t_r_y"))
    return out


SPECS = _metalog_specs() + _try_specs()
