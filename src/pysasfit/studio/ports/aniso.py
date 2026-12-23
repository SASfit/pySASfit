"""Python ports of the azimuthal (I(ψ) at fixed q), tiltsans1, def_rnd_oriented_gGc, dab_1d_2d, dab_epsilon,
test_hankel_gdab and vifor plugins (batch 10 / aniso, 2026-11-25).

The azimuthal functions take the azimuthal angle ψ on the detector as argument (``x`` = ψ in degrees for the
``_deg`` functions, in radians for the ``_rad`` functions); ff_azimuthal_sheared_* evaluate the sheared
cylinders/spheroids of ports/sheared.py at the fixed scattering vector Q = p[6] as a function of ψ (degrees).
ff_tiltsans1 takes the velocity selector rotation speed as argument.

C fixes of 2026-11-25 (SASfitGit and port_reference): OnsagerODF used the integer ``abs`` on a double
(θ truncated to 0 or 1 rad); affine_shrinkage_rad converted ψ as if in degrees; elliptically_averaged_rad used
the exponent -N/2 (deg: -N); maiersaupe_rad was not normalised like the deg version.

The long-structure functions use the substitution u = tan θ, u² = tan²ψ + v² that removes the 1/√ end-point
singularity of the Kratky and Leadbetter–Norris kernels; their normalisation (mean over ψ of I(ψ)) is reduced to
a single integral by exchanging the order of integration: ∫₀^θ Kratky dψ = sin θ K(sin²θ),
∫₀^θ LN dψ = (π/2) sin θ.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy import integrate, special

from .sheared import sheared_intensity

_PI2 = 0.5 * math.pi
_SRC = "plugins/azimuthal/sasfit_"


def _p(p, n):
    p = np.asarray(p, float)
    if p.size < n:
        p = np.concatenate([p, np.zeros(n - p.size)])
    return p


# ---- helpers of sasfit_ff_azimuthal_utils.c ----------------------------------------------------------------------
def psi_quarter(psi, period):
    """ψ folded into [0, period/2] (period = π or 180): psi_quarter_rad / psi_quarter_deg."""
    tf = np.fmod(np.abs(psi) / period, 1.0) * period
    return np.where(tf <= 0.5 * period, tf, period - tf)


def _odf_scaled(kind, theta, kappa):
    """Orientation distribution up to a constant factor (scaled to avoid overflow; the factor cancels)."""
    theta = np.asarray(theta, float)
    if kind == "ms":
        c2 = np.cos(theta) ** 2
        return np.exp(kappa * (c2 - 1.0)) if kappa > 0 else np.exp(kappa * c2)
    # Onsager: cosh(kappa cos θ) (kappa > 0), cosh(kappa sin θ) (kappa < 0), constant (kappa = 0)
    if kappa == 0:
        return np.ones_like(theta)
    a = abs(kappa)
    x = np.cos(theta) if kappa > 0 else np.sin(theta)
    return 0.5 * (np.exp(a * (np.abs(x) - 1.0)) + np.exp(-a * (np.abs(x) + 1.0)))


def maier_saupe_odf(psi, kappa):
    """MaierSaupeODF(ψ, κ) = exp(κ cos²ψ)/∫₀^π exp(κ cos²ψ) sin ψ dψ."""
    if kappa < 0:
        u = math.sqrt(-kappa)
        norm = math.sqrt(math.pi) * math.erf(u) / u
    elif kappa == 0:
        norm = 2.0
    else:
        u = math.sqrt(kappa)
        norm = 2.0 * math.exp(kappa) * special.dawsn(u) / u
    return np.exp(kappa * np.cos(psi) ** 2) / norm


def onsager_odf(x, kappa):
    """OnsagerODF(x, κ) of the C code (with the fabs fix)."""
    theta = np.abs(np.fmod(np.asarray(x, float) / math.pi, 1.0) * math.pi)
    if kappa == 0:
        return np.full_like(theta, 0.25 / math.pi)
    if kappa > 0:
        p = 0.5 * kappa * np.cosh(kappa * np.cos(theta)) / math.sinh(kappa) if kappa <= 10 else \
            0.5 * kappa * np.exp(_lncosh(kappa * np.cos(x)) - _lncosh(kappa) - math.log(math.tanh(kappa)))
    else:
        p = np.cosh(kappa * np.sin(theta)) / (math.pi * special.modstruve(-1, -kappa))
    return p / (2 * math.pi)


def _lncosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - math.log(2.0)


# ---- simple azimuthal functions -------------------------------------------------------------------------------------
def _unit(deg):
    return (math.pi / 180.0) if deg else 1.0


def _a_bsin2_csin4(deg):
    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 4)
        s = np.sin(np.asarray(x, float) * _unit(deg) - p[3] * _unit(deg))
        return p[0] + p[1] * s**2 + p[2] * s**4

    return f


def _maiersaupe(deg):
    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 4)
        k = p[2]
        arg = np.asarray(x, float) * _unit(deg) - p[3] * _unit(deg)
        # MaierSaupeODF / (exp(κ/2) I0(κ/2)/norm) = exp(κ cos²) / (exp(κ/2) I0(κ/2)): mean 1 over ψ
        return p[0] + p[1] * np.exp(k * np.cos(arg) ** 2 - 0.5 * k - abs(0.5 * k)) / special.i0e(0.5 * k)

    return f


@lru_cache(maxsize=256)
def _affine_norm(kappa):
    kern = lambda d: kappa**2 / (math.cos(d) ** 2 + (kappa * math.sin(d)) ** 2) ** 1.5  # noqa: E731
    return integrate.quad(kern, 0.0, _PI2, epsabs=0.0, epsrel=1e-13, limit=400)[0]


def _affine(deg):
    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 4)
        kappa = abs(p[2])
        if kappa == 0:
            raise ValueError("lambda == 0")
        d = psi_quarter(np.asarray(x, float) - p[3], 180.0 if deg else math.pi) * _unit(deg)
        k = kappa**2 / (np.cos(d) ** 2 + (kappa * np.sin(d)) ** 2) ** 1.5
        k = np.where(np.abs(_PI2 - d) < 1e-6 * _PI2, 1.0 / kappa, k)
        return p[0] + p[1] * k / _affine_norm(kappa) * _PI2

    return f


def _elliptic(deg):
    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 5)
        a = np.asarray(x, float) * _unit(deg) - p[4] * _unit(deg)
        return np.hypot(np.cos(a) / p[0], np.sin(a) / p[1]) ** (-p[3]) + p[2]

    return f


# ---- long structures (Kratky / Leadbetter-Norris kernels, Maier-Saupe / Onsager ODF) -----------------------------
@lru_cache(maxsize=256)
def _ls_norm(kernel, odf, kappa, analytic=False):
    if analytic:  # mean of exp(w) I0(w), w = κ cos²ψ/2 (K_MS_anal, constant factors cancel)
        g = lambda s: special.i0e(0.5 * kappa * math.cos(s) ** 2) * math.exp(  # noqa: E731
            0.5 * kappa * math.cos(s) ** 2 + abs(0.5 * kappa * math.cos(s) ** 2) - abs(kappa))
        return integrate.quad(g, 0.0, _PI2, epsabs=0.0, epsrel=1e-13, limit=400)[0] / _PI2
    if kernel == "kratky":
        # variable u = π/2 - t: cos t = sin u keeps full precision at the logarithmic singularity of K at t = π/2
        # (in t the last pieces were only ~100 ulp wide and QUADPACK reported round-off; 2026-12-23)
        def g(u):  # sin t = cos u, K(m = sin²t) = ellipkm1(cos²t) = ellipkm1(sin²u)
            return float(_odf_scaled(odf, _PI2 - u, kappa)) * math.cos(u) * special.ellipkm1(math.sin(u) ** 2)

        pts = [_PI2 * 10.0**-k for k in range(14, 0, -1)]  # log singularity of K at u = 0
        var = lambda t: _PI2 - t  # noqa: E731
    else:
        g = lambda t: float(_odf_scaled(odf, t, kappa)) * math.sin(t) * _PI2  # noqa: E731
        pts = []
        var = lambda t: t  # noqa: E731
    edges = [0.0] + pts + [_PI2]
    if kappa > 1:  # ODF width 1/sqrt(κ) around t = 0
        w = 1.0 / math.sqrt(kappa)
        edges = sorted(set(edges + [var(e) for e in (0.5 * w, w, 2 * w, 4 * w, 8 * w) if e < _PI2]))
    tot = sum(integrate.quad(g, a, b, epsabs=0.0, epsrel=1e-12, limit=800)[0] for a, b in zip(edges[:-1], edges[1:]))
    return tot / _PI2


def _ls_point(kernel, odf, kappa, dpsi):
    t0 = math.tan(dpsi)
    c = math.cos(dpsi)

    def g(v):
        u2 = t0 * t0 + v * v
        th = math.atan(math.sqrt(u2))
        w = float(_odf_scaled(odf, th, kappa))
        return w / (1 + u2) if kernel == "kratky" else w / (1 + u2) ** 1.5

    # v in [0, inf): v = tan φ
    h = lambda ph: g(math.tan(ph)) / math.cos(ph) ** 2  # noqa: E731
    edges = [0.0, _PI2]
    if kappa > 1:
        w = 1.0 / math.sqrt(kappa)
        edges = sorted(set([0.0] + [math.atan(e) for e in (0.25 * w, 0.5 * w, w, 2 * w, 4 * w, 8 * w)] + [_PI2]))
    res = sum(integrate.quad(h, a, b, epsabs=0.0, epsrel=1e-12, limit=400)[0] for a, b in zip(edges[:-1], edges[1:]))
    return res / c if kernel == "kratky" else res / (c * c)


def _longstructure(kernel, odf, deg):
    analytic = kernel == "kratky" and odf == "ms" and deg  # the deg C function returns K_MS_anal (exact)

    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 4)
        kappa = p[2]
        x = np.asarray(x, float)
        if deg:
            dpsi = psi_quarter(x - 90.0 - p[3], 180.0) * math.pi / 180.0
        else:
            dpsi = psi_quarter(x - _PI2 - p[3], math.pi)
        if analytic:
            w = 0.5 * kappa * np.cos(dpsi) ** 2
            i = special.i0e(w) * np.exp(w + np.abs(w) - abs(kappa))
            return p[0] + p[1] * i / _ls_norm(kernel, odf, float(kappa), True)
        dpsi = np.where(np.abs(_PI2 - dpsi) < 1e-4 * _PI2, (1.0 - 1e-4) * _PI2, dpsi)
        flat = dpsi.ravel()
        cache = {}
        out = np.empty(flat.size)
        for j, d in enumerate(flat):
            d = float(d)
            if d not in cache:
                cache[d] = _ls_point(kernel, odf, float(kappa), d)
            out[j] = cache[d]
        return p[0] + p[1] * out.reshape(dpsi.shape) / _ls_norm(kernel, odf, float(kappa))

    return f


# ---- sheared objects at fixed Q as a function of ψ ---------------------------------------------------------------
def _azimuthal_sheared(shape, kind):
    def f(x, p, psi=None, c_compat=False):
        p = _p(p, 11)
        q = p[6]
        return sheared_intensity(q, p, psi=np.radians(np.asarray(x, float)), shape=shape, kind=kind)

    return f


# ---- other plugins --------------------------------------------------------------------------------------------------
def tiltsans_lambda(rot, tilt):
    return ((12721 - 611.74127 * tilt - 12.44417 * tilt**2 - 0.12411 * tilt**3 + 0.00583 * tilt**4) / rot
            + 0.0122 + 3.61e-4 * tilt + 3.14e-4 * tilt**2 + 3.05e-5 * tilt**3 + 9.32e-7 * tilt**4)  # fmt: skip


def ff_tiltsans1(rot, p, psi=None, c_compat=False):
    """Wavelength of the tilted velocity selector at rotation speed ``rot`` (TOForAgBeh >= 1) or the scattering
    angle 2θ (deg) of the d001 reflection at that wavelength."""
    p = _p(p, 4)
    rot = np.asarray(rot, float)
    lam = tiltsans_lambda(rot, -p[0] - p[1])
    if p[3] >= 1:
        return lam
    with np.errstate(invalid="ignore"):
        return 2 * np.arcsin(lam / (2 * p[2])) * 180 / math.pi


_GL_MU = np.polynomial.legendre.leggauss(64)


def ff_def_rnd_oriented_gGc(q, p, psi=None, c_compat=False):
    """Randomly oriented deformed generalized Gaussian coil: ∫₀¹ gGc(q; Rg(μ)) dμ,
    Rg(μ)² = (Rg_p μ)² + Rg_e² (1-μ²)."""
    from . import get

    p = _p(p, 4)
    q = np.asarray(q, float)
    gGc = get("ff_generalized_gaussian_coil").intensity
    x, w = _GL_MU
    edges = np.linspace(0.0, 1.0, 5)
    out = np.zeros(q.shape)
    for a, b in zip(edges[:-1], edges[1:]):
        mu = 0.5 * (b - a) * x + 0.5 * (a + b)
        for m, wi in zip(mu, 0.5 * (b - a) * w):
            rg = math.sqrt((p[0] * m) ** 2 + p[1] ** 2 * (1 - m * m))
            out = out + wi * gGc(q, np.array([rg, p[2], p[3]]))
    return out


def ff_dab_1d(q, p, psi=None, c_compat=False):
    p = _p(p, 3)
    return p[2] ** 2 / (1 + (np.asarray(q, float) * p[0]) ** 2) ** (0.5 + p[1])


def ff_dab_2d(q, p, psi=None, c_compat=False):
    p = _p(p, 3)
    return p[2] ** 2 / (1 + (np.asarray(q, float) * p[0]) ** 2) ** (1.0 + p[1])


def ff_dab_epsilon(q, p, psi=None, c_compat=False):
    """Debye-Anderson-Brumberger correlation of spheroidally deformed structure (axis ratio epsilon), randomly
    oriented."""
    p = _p(p, 4)
    xi, e = p[0], p[1]
    q = np.asarray(q, float)
    pref = (p[3] * e * (2 * xi) ** 3 * math.pi) ** 2
    x2 = (q * xi) ** 2
    out = np.empty(q.shape)
    small = x2 * (2 + e * e) < 1e-6
    out[small] = 1 - 2.0 / 3.0 * x2[small] * (2 + e * e)
    xs = x2[~small]
    u2 = 1 + xs
    e2 = e * e
    if e == 1:
        P = 1.0 / u2**2
    elif e < 1:
        g = np.sqrt((1 - e2) * u2 * (u2 - 1))
        m, pp = u2 - g, u2 + g
        P = 0.25 * (np.log(pp / m) / (g * u2) + 2 / (m * pp))
    else:
        u = np.sqrt(u2)
        al = np.sqrt((e2 - 1) * (u2 - 1)) / u
        be = np.sqrt(1 + e2 * (u2 - 1)) / u
        P = (al + 2 * be**2 * np.arctan(al) - be**2 * (np.arctan(al - be) + np.arctan(al + be))) / (
            2.0 * u2 * al * (1 + e2 * (u2 - 1)))
    out[~small] = P
    return pref * out


def _gdab(q, p):
    """sasfit_ff_g_dab: C (1+q²ξ²)^-(3/2+H), C = ((2ξ)³ (H)_{3/2} η)² π³."""
    xi, h, eta = p[0], p[1], p[3]
    poch = math.exp(special.gammaln(h + 1.5) - special.gammaln(h))
    return ((2 * xi) ** 3 * poch * eta) ** 2 * math.pi**3 / (1 + (np.asarray(q, float) * xi) ** 2) ** (1.5 + h)


def ff_hankel_gdab_(r, p, psi=None, c_compat=False):
    """(G(r) - G(0))/(2π), G(r) = ∫₀^∞ J0(q r) I_gDAB(q) q dq (closed form; the C code integrates numerically)."""
    p = _p(p, 4)
    xi, h = p[0], p[1]
    nu = h + 0.5
    c = _gdab(0.0, p)
    x = np.abs(np.asarray(r, float)) / xi
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.where(x > 0, x**nu * special.kv(nu, x) / (2**nu * special.gamma(nu + 1)), 1.0 / (2 * nu))
    return c / (2 * math.pi * xi**2) * (g - 1.0 / (2 * nu))


def ff_hankel2_gdab(q, p, psi=None, c_compat=False):
    """Hankel transform of the Hankel transform of I_gDAB = I_gDAB itself (the C code tests sasfit_hankel)."""
    p = _p(p, 4)
    return _gdab(np.abs(np.asarray(q, float)), p)


_ETA_D2O, _ETA_H2O = 6.3884e10, -0.56096e10


def ff_akaganeite_ellsh(q, p, psi=None, c_compat=False):
    """Akaganeite (β-FeOOH) ellipsoidal shell in H2O/D2O: ellipsoidal_shell_2 with contrast-matched SLDs."""
    from . import get

    p = _p(p, 13)
    d2o = p[8]
    xcc, xcsh = abs(p[9]), abs(p[10])
    eta_solv = (d2o * _ETA_D2O + (100 - d2o) * _ETA_H2O) / 100.0
    eta_sh = (d2o * p[7] + (100 - d2o) * p[6]) / 100.0
    eta_core = (d2o * p[5] + (100 - d2o) * p[4]) / 100.0
    eta_core = xcc / (xcc + xcsh) * eta_core + xcsh / (xcc + xcsh) * eta_sh
    sub = np.array([p[3] * abs(p[0]), p[3] * abs(p[1]), 0.0, abs(p[2]), 0.0, eta_core, eta_sh, eta_solv,
                    abs(p[11]), abs(p[12])])  # fmt: skip
    return get("ff_ellipsoidal_shell_2").intensity(np.asarray(q, float), sub)


# ---- specs ---------------------------------------------------------------------------------------------------------
_AZ = "ff_azimuthal"
SPECS = []


def _add(name, f, pars, sample, rtol=1e-10, source=None, notes="", c_integrates=False, group=_AZ, label="", **kw):
    SPECS.append({"name": name, "intensity": f, "parameters": pars, "sample": sample, "rtol": rtol,
                  "source": source or (_SRC + name + ".c"), "notes": notes, "c_integrates": c_integrates,
                  "group": group, "label": label, **kw})  # fmt: skip


for _deg, _u in ((True, "deg"), (False, "rad")):
    _ang = (0.0, 180.0, "lin") if _deg else (0.0, math.pi, "lin")
    _add(f"ff_a_bsin2_csin4__{_u}_", _a_bsin2_csin4(_deg), ["A", "B", "C", "Delta"],
         {0: (0.0, 2.0, "lin"), 1: (-1.0, 1.0, "lin"), 2: (-1.0, 1.0, "lin"), 3: _ang})
    _add(f"ff_maiersaupe__{_u}_", _maiersaupe(_deg), ["I0", "A", "kappa", "delta"],
         {0: (0.0, 2.0, "lin"), 1: (0.1, 2.0, "lin"), 2: (-5.0, 20.0, "lin"), 3: _ang},
         notes="rad: normalised like the deg version (C fixed 2026-11-25)" if not _deg else "")
    _add(f"ff_affine_shrinkage_{_u}", _affine(_deg), ["I0", "A", "lambda", "delta"],
         {0: (0.0, 2.0, "lin"), 1: (0.1, 2.0, "lin"), 2: (0.2, 5.0, "log"), 3: _ang}, rtol=1e-9, c_integrates=True,
         notes="rad: ψ in radians (C fixed 2026-11-25)" if not _deg else "",
         source=_SRC + f"ff_affine_shrinkage_{_u}.c")
    _add(f"ff_elliptically_averaged_{_u}_", _elliptic(_deg), ["A", "B", "C", "N", "Delta"],
         {0: (0.5, 2.0, "lin"), 1: (0.5, 2.0, "lin"), 2: (0.0, 1.0, "lin"), 3: (0.5, 4.0, "lin"), 4: _ang},
         source=_SRC + f"ff_elliptically_averaging_{_u}_.c",
         notes="rad: exponent -N as the deg version (C fixed 2026-11-25)" if not _deg else "")
    for _k in ("kratky", "ln"):
        for _o, _on in (("ms", "ms"), ("onsager", "onsager")):
            _nm = f"ff_longstructures__{_k}_{_on}_{_u}_"
            _add(_nm, _longstructure(_k, _o, _deg), ["I0", "A", "kappa", "Delta"],
                 {0: (0.0, 2.0, "lin"), 1: (0.1, 2.0, "lin"),
                  2: (-5.0, 20.0, "lin") if _o == "ms" else (-5.0, 20.0, "lin"), 3: _ang},
                 rtol=1e-7, c_integrates=True,
                 notes="Onsager ODF: C fixed 2026-11-25 (integer abs)" if _o == "onsager" else "")

_SH_KINDS = ("maier_saupe", "heavyside", "boltzmann", "gauss", "hayterpenfold", "onsager")
_KAPPA = {"maier_saupe": (-5.0, 10.0, "lin"), "gauss": (-3.0, 5.0, "lin"), "boltzmann": (-3.0, 5.0, "lin"),
          "onsager": (-5.0, 10.0, "lin"), "heavyside": (-3.0, 3.0, "lin"), "hayterpenfold": (0.2, 20.0, "log")}
for _shape, _cn in (("cylinder", "cylinders"), ("spheroid", "spheroid")):
    for _kd in _SH_KINDS:
        _pars = (["R", "t", "L"] if _shape == "cylinder" else ["R_equatorial", "t", "R_polar"]) + [
            "eta_core", "eta_shell", "eta_solv", "Q", "sigma", "kappa", "dummy", "dummy"]
        _add(f"ff_azimuthal_sheared_{_cn}_{_kd}", _azimuthal_sheared(_shape, _kd), _pars,
             {0: (5.0, 50.0, "log"), 1: (1.0, 10.0, "log"), 2: (20.0, 200.0, "log"), 3: (1.0, 2.0, "lin"),
              4: (2.0, 3.0, "lin"), 5: (0.0, 0.5, "lin"), 6: (0.005, 0.2, "log"), 7: (0.0, 0.0, "lin"),
              8: _KAPPA[_kd]}, rtol=1e-6, c_integrates=True,
             notes="ports/sheared.py at Q = p[6] as a function of ψ (deg)")

_add("ff_tiltsans1", ff_tiltsans1, ["tilt0", "Delta_tilt", "d001", "TOForAgBeh"],
     {0: (-5.0, 5.0, "lin"), 1: (-1.0, 1.0, "lin"), 2: (20.0, 60.0, "lin"), 3: (0.0, 0.9, "lin")},
     source="plugins/tiltsans1/sasfit_ff_tiltsans1.c", group="ff_sans",
     notes="argument: velocity selector rotation speed (rpm)")
_add("ff_def_rnd_oriented_gGc", ff_def_rnd_oriented_gGc, ["Rg_p", "Rg_e", "nu", "I0"],
     {0: (5.0, 50.0, "log"), 1: (5.0, 50.0, "log"), 2: (0.3, 0.7, "lin"), 3: (0.5, 2.0, "lin")},
     rtol=1e-10, c_integrates=True, source="plugins/def_rnd_oriented_gGc/sasfit_ff_def_rnd_oriented_gGc.c",
     group="ff_devel")
_add("ff_dab_1d", ff_dab_1d, ["xi", "H", "eta"], {0: (1.0, 100.0, "log"), 1: (-0.4, 2.0, "lin"), 2: (-2.0, 2.0, "lin")},
     source="plugins/dab_1d_2d/sasfit_ff_dab_1d.c", group="ff_plugins_pcslocalplanar")
_add("ff_dab_2d", ff_dab_2d, ["xi", "H", "eta"], {0: (1.0, 100.0, "log"), 1: (-0.9, 2.0, "lin"), 2: (-2.0, 2.0, "lin")},
     source="plugins/dab_1d_2d/sasfit_ff_dab_2d.c", group="ff_plugins_pcslocalcylindrical")
_add("ff_dab_epsilon", ff_dab_epsilon, ["xi", "epsilon", "dummy", "eta"],
     {0: (1.0, 100.0, "log"), 1: (0.2, 5.0, "log"), 3: (-2.0, 2.0, "lin")},
     rtol=1e-9, source="plugins/dab_epsilon/sasfit_ff_dab_epsilon.c", group="ff_non-particulate",
     notes="eta may be negative (C check removed 2026-11-25)")
_add("ff_hankel_gdab_", ff_hankel_gdab_, ["a", "H", "dummy", "eta"],
     {0: (1.0, 50.0, "log"), 1: (0.1, 2.0, "lin"), 3: (-2.0, 2.0, "lin")},
     rtol=1e-7, c_integrates=True, source="plugins/test_hankel_gdab/sasfit_ff_hankel_gdab_.c", group="ff_user1",
     notes="closed form (Hankel transform of the gDAB intensity); the C plugin tests sasfit_hankel numerically")
_add("ff_hankel2_gdab", ff_hankel2_gdab, ["a", "H", "dummy", "eta"],
     {0: (1.0, 50.0, "log"), 1: (0.1, 2.0, "lin"), 3: (-2.0, 2.0, "lin")},
     rtol=1e-6, c_integrates=True, source="plugins/test_hankel_gdab/sasfit_ff_hankel2_gdab.c", group="ff_user1",
     notes="= ff_g_dab (double Hankel transform is the identity); the C plugin tests sasfit_hankel numerically")
_add("ff_akaganeite_ellsh", ff_akaganeite_ellsh,
     ["R_polar", "R_equatorial", "t", "r", "etacore_H", "etacore_D", "etash_H", "etash_D", "D2O", "xc_c", "xc_sh",
      "xc_solv", "xsh_solv"],
     {0: (0.5, 2.0, "lin"), 1: (0.5, 2.0, "lin"), 2: (1.0, 10.0, "lin"), 3: (10.0, 50.0, "lin"),
      4: (1e10, 5e10, "lin"), 5: (1e10, 5e10, "lin"), 6: (-1e10, 3e10, "lin"), 7: (1e10, 6e10, "lin"),
      8: (0.0, 100.0, "lin"), 9: (0.1, 1.0, "lin"), 10: (0.1, 1.0, "lin"), 11: (0.0, 0.5, "lin"),
      12: (0.0, 0.5, "lin")},
     rtol=1e-8, source="plugins/vifor/sasfit_ff_akaganeite_ellsh.c", group="ff_user1")
