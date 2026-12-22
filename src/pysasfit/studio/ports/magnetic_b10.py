"""Batch 10 (2026-11-28): magnetic and related SASfit plugins.

* ``ferrofluid`` (31): core-shell spheres with a polymer brush (random walk "rw", self-avoiding "saw",
  parabolic profile "parabolic") and a magnetic core/shell with Langevin statistics of the moments.
* ``langevin_polaris`` (18): time-resolved (stroboscopic / TISANE) SANSPOL of a ferrofluid in an oscillating field.
* ``magnetic_correlation`` (2): spin-misalignment correlation function C(r) and intensity I(q).
* ``mie`` (2): Mie scattering of a homogeneous and of a coated sphere (light scattering, |S1|², |S2|²).
* ``msans`` (4): multiple small-angle scattering (Hankel transform of exp(τ G(z)/G(0)) ...) of spheres,
  polydisperse spheres, the generalised DAB model and the generalised Gaussian coil.
* ``sesans`` (4): SESANS projected correlation functions G(z) - G(0) of the same models.

Spin labels. SASfit labels the polarised cross sections by the neutron **moment**: C ``_pp`` / ``up_up``
(nuclear-magnetic interference -2 F_N F_M sin²ψ) is I−− in the Moon–Riste–Koehler convention used by
:mod:`pysasfit.studio.polarisation` (+ = neutron spin parallel to the field), C ``_mm`` is I++, C ``_pm`` = ``_mp``
is the spin-flip intensity. The ``*_psi`` and ``*_radial`` ferrofluid ports return the basis terms (NN, NM, MH, MSF,
CH) and follow an active polarisation setting; without one they use the ``pol`` parameter with SASfit's moment
labels (pol = +1: I = I_pp + I_pm in C labels = I−− + I−+ here). The explicit C channels (``_pp``, ``_mm``, ...),
the POLARIS functions (analyser transmissions T+, T−), the "magnetic" and "cross term" functions are plain ports
(fixed C channel, not changed by a polarisation setting).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import optimize, special

from .. import polarisation as pol
from .common import make_spec

__all__ = ["SPECS"]

_KB = 1.3806504e-23
_SRC = "plugins/"


# ====================================================================== ferrofluid
def _sinc(x):
    x = np.asarray(x, float)
    small = np.abs(x) <= 1e-4
    xs = np.where(small, 1.0, x)
    x2 = x * x
    return np.where(small, 1.0 - x2 / 6.0 + x2 * x2 / 120.0 - x2**3 / 5040.0 + x2**4 / 362880.0, np.sin(xs) / xs)


def _phi_sph(x):
    """3 (sin x - x cos x)/x³ with the series below |x| = 0.01 (C FFphi, fixed 2026-11-28: cancellation)."""
    x = np.asarray(x, float)
    small = np.abs(x) < 0.01
    xs = np.where(small, 1.0, x)
    x2 = x * x
    ser = 1.0 - x2 / 10.0 + x2 * x2 / 280.0 - x2**3 / 15120.0 + x2**4 / 1330560.0
    return np.where(small, ser, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)


def _ffdebye(x):
    x = np.asarray(x, float)
    small = x <= 1.0e-5
    xs = np.where(small, 1.0, x)
    ser = 1.0 - x / 3.0 + x**2 / 12.0 - x**3 / 60.0 + x**4 / 360.0 - x**5 / 2520.0
    return np.where(small, ser, 2.0 * (xs - 1.0 + np.exp(-xs)) / (xs * xs))


def _ffdaniels(x, n):
    x = np.asarray(x, float)
    zero = x == 0.0
    xs = np.where(zero, 1.0, x)
    v = _ffdebye(xs) + 1.0 / (15.0 * n) * (4.0 + 7.0 / xs - (11.0 + 7.0 / xs) * np.exp(-xs))
    return np.where(zero, 1.0, v)


def _ecorr(n):
    return 1.0 - 1.5 / n + 1.5 / (n * n) - 0.75 / (n**3) * (1.0 - math.exp(-2.0 * n))


def _nu(X):
    if abs(X) < 1e-3:
        return 1.4 * abs(X) ** 1.04
    return 1.0 / 8.0 * (9.0 * X - 2.0 + 2 * math.log(1.0 + X) / X) * math.exp(
        1.0 / 4.0 * (1.0 / X + (1.0 - 1.0 / (X * X)) * math.log(1.0 + X)))


def _ffrpa(q, rg, rc, n, nagg):
    sig = nagg * rg * rg / (2.0 * (rc + rg)) ** 2
    return _ffdaniels(q * q * rg * rg / _ecorr(n), n) / (1.0 + _nu(sig) * _ffdebye(q * q * rg * rg))


def _vg(r, s):
    return 2.0 * math.pi * s * (4.0 * r * s + math.sqrt(2.0 * math.pi) * (r * r + s * s))


def _sg(q, r, s):
    q = np.asarray(q, float)
    den = q * r * (4.0 * r * s + math.sqrt(2.0 * math.pi) * (r * r + s * s))
    zero = den == 0.0
    d = np.where(zero, 1.0, den)
    num = (2.0 * r * s * np.sin(q * r)
           + math.sqrt(2.0 * math.pi) * np.exp(-0.5 * (q * s) ** 2) * (q * r * s * s * np.cos(q * r) + r * r * np.sin(q * r))
           + 2.0 * math.sqrt(2.0) * special.dawsn(q * s / math.sqrt(2.0)) * (r * r * np.cos(q * r) - q * r * s * s * np.sin(q * r)))  # fmt: skip
    return np.where(zero, 1.0, num / d)


def _rwbrush_w(q, rg):
    u = (np.asarray(q, float) * rg) ** 2
    small = np.abs(u) <= 1.0e-4
    us = np.where(small, 1.0, u)
    return np.where(small, (1 - u / 10.0 + u * u / 60.0) / (1.0 + 2.0 * u / 5 + u * u / 20.0), -np.expm1(-us) / us)


class _FF:
    """State of one ferrofluid evaluation (the C globals R_CORE, T_SH, NAGG, LAMBDA, ...)."""

    def __init__(self, p, model, pep=0, yaw=0.0):
        p = np.asarray(p, float)
        self.p, self.model, self.pep, self.yaw = p, model, int(pep), float(yaw)
        # p[0] = R_core is the core radius WITHOUT the solid shell (fixed 2026-12-10; the C code used to take p[0]
        # as the outer radius R_core + t_shell); chains are grafted at R_tot = R_core + t_shell.
        if p[0] < 0 or p[1] < 0:
            raise ValueError("ferrofluid: R_core and t_shell must be >= 0")
        self.rc, self.tsh = p[0], p[1]
        self.rtot = self.rc + self.tsh
        self.snagg, self.vbrush = p[2], p[3]
        self.rg = p[12]
        self.nagg = self.snagg * 4.0 * math.pi * (self.rc + self.tsh) ** 2
        self.bs1, self.bs2 = p[4] - p[7], p[5] - p[7]
        self.bm1, self.bm2 = p[8], p[9]
        self.bc = (p[6] - p[7]) * self.vbrush
        # Langevin statistics: xi = alpha V(R_core)/V(R_av) (moment ~ core volume)
        alpha, rav = p[11], p[10]
        xi = 0.0 if (alpha == 0.0 or rav == 0) else alpha * self.V(self.rc) / self.V(rav)
        if abs(xi) < 1.0e-5:
            self.S1 = xi / 3.0 - xi**3 / 45.0 + 2.0 / 945.0 * xi**5
            self.S2 = xi * xi / 15.0 - 2.0 / 315.0 * xi**4
        else:
            self.S1 = 1.0 / math.tanh(xi) - 1.0 / xi
            self.S2 = 1.0 - 3.0 * self.S1 / xi
        if model == "saw":
            self.tbc, self.sig_g, self.lb = p[15], p[16], p[17]
        if model == "parabolic":
            self._parabolic()

    # -------------------------------------------------- geometry
    def V(self, r):
        return (2 * r) ** 3 if self.pep else 4.0 / 3.0 * math.pi * r**3

    def phi(self, x, psi_rad=0.0):
        if self.pep == 0:
            return _phi_sph(x)
        da = self.yaw - psi_rad
        # cube with half edge R, Q in the plane at angle da to an edge (C fixed 2026-11-28: used Q R_core for every R)
        return _sinc(x * math.sin(da)) * _sinc(x * math.cos(da))

    # -------------------------------------------------- parabolic brush (Lagrange parameter of the profile)
    def _parabolic(self):
        p = self.p
        P, A, TAU = p[15], p[16], p[17]
        self.P, self.A, self.tau = P, A, TAU
        N = self.vbrush / A**3
        self.alpha_sh = 2.0 / (3 * math.pi)
        self.I = self.vbrush * self.snagg * 4 * math.pi * self.rtot**2 / (4 * math.pi)
        self.C = self.alpha_sh / (P * (A * N) ** 2)
        if self.rtot == 0.0:
            self.lam = None
            return
        lo, hi = 1e-6, 1e3
        flo, fhi = self._intphi(lo), self._intphi(hi)
        if not (np.isfinite(flo) and np.isfinite(fhi)) or flo * fhi > 0:
            raise ValueError("parabolic brush: no Lagrange parameter in [1e-6, 1e3]")
        self.lam = optimize.brentq(self._intphi, lo, hi, xtol=1e-14, rtol=1e-15, maxiter=500)
        lam, C, tau = self.lam, self.C, TAU
        self.zmax = math.sqrt((2 * lam + 3 * tau * tau) / (2 * C)) if tau < 0 else math.sqrt(lam / C)

    @staticmethod
    def _arg(x, y):
        if x > 0:
            return math.atan(y / x)
        if x < 0 and y >= 0:
            return math.pi + math.atan(y / x)
        if x < 0 and y < 0:
            return -math.pi + math.atan(y / x)
        return 0.0

    def _intphi(self, x):
        TAU, R, C, I = self.tau, self.rtot, self.C, self.I
        s2 = math.sqrt(2.0)
        if TAU < 0.0:
            Z = math.sqrt((2 * x + 3 * TAU**2) / (2 * C))
            return -(Z * (2 * (36 * R**2 * TAU * x**1.5 - 8 * R * (4 * TAU**3 * math.sqrt(x) - 3 * TAU * x**1.5
                     + 2 * s2 * TAU * TAU * math.sqrt(x * (2 * TAU * TAU + x)) + s2 * x * math.sqrt(x * (2 * TAU * TAU + x))) * Z
                     + TAU * math.sqrt(x) * (-6 * TAU * TAU + 11 * x) * Z**2)
                     + 3 * s2 * (2 * TAU * TAU + x) * (4 * R**2 * x + (2 * TAU * TAU + x) * Z**2)
                     * self._arg(-(s2 * TAU), -math.sqrt(x)))) / (24.0 * x**1.5) - I  # fmt: skip
        if TAU > 0.0:
            Z = math.sqrt(x / C)
            return -(Z * (2 * (12 * R**2 * TAU * x**1.5 - 8 * R * (-4 * TAU**3 * math.sqrt(x) - 3 * TAU * x**1.5
                     + 2 * s2 * TAU**2 * math.sqrt(x * (2 * TAU**2 + x)) + s2 * x * math.sqrt(x * (2 * TAU**2 + x))) * Z
                     + TAU * math.sqrt(x) * (6 * TAU**2 + 5 * x) * Z**2)
                     + 3 * s2 * (2 * TAU**2 + x) * (4 * R**2 * x + (2 * TAU**2 + x) * Z**2)
                     * self._arg(s2 * TAU, -math.sqrt(x)))) / (24.0 * x**1.5) - I  # fmt: skip
        Z = math.sqrt(x / C)
        return (math.sqrt(x) * Z * (32 * R * Z + 3 * math.pi * (4 * R**2 + Z**2))) / (24.0 * s2) - I

    def profile(self, r):
        """Volume fraction profile phi(r) of the parabolic brush (C function phi)."""
        r = np.asarray(r, float)
        z = r - self.rtot
        lam, C, tau = self.lam, self.C, self.tau
        zmax = math.sqrt((2 * lam + 3 * tau * tau) / (2 * C)) if tau < 0 else math.sqrt(lam / C)
        inside = (z >= 0) & (z <= zmax)
        arg = 2 * lam * (1.0 + 2.0 * tau**2 / lam - (np.where(inside, z, 0.0) / zmax) ** 2)
        return np.where(inside, -2 * tau + np.sqrt(np.maximum(arg, 0.0)), 0.0)

    def _fnorm(self):
        lam, Z, R, tau = self.lam, self.zmax, self.rtot, self.tau
        if tau == 0.0:
            return (math.sqrt(lam) * math.pi * Z * (32 * R * Z + 3 * math.pi * (4 * R**2 + Z**2))) / (6.0 * math.sqrt(2))
        s2 = math.sqrt(2)
        return (math.pi * Z * (-16 * (-(s2 * R * (2 * tau**2 * math.sqrt(lam * (lam + 2 * tau**2))
                + math.sqrt(lam**3 * (lam + 2 * tau**2))) * Z) + lam**1.5 * tau * (3 * R**2 + 3 * R * Z + Z**2))
                + 2 * math.sqrt(lam) * (-2 * tau**2 * Z * (16 * R + 3 * Z) + 3 * lam * (4 * R**2 + Z**2)) * abs(tau)
                + 3 * s2 * (lam + 2 * tau**2) * (4 * lam * R**2 + (lam + 2 * tau**2) * Z**2)
                * math.asin(math.sqrt(lam / (lam + 2 * tau**2))))) / (6.0 * lam**1.5)  # fmt: skip

    def _parabolic_acor(self, q):
        q = np.asarray(q, float)
        a, b = self.rtot, self.rtot + self.zmax
        # Gauss-Legendre on [R, R+zmax], graded towards the end point where phi has a square-root edge (tau > 0)
        x, w = _gl_graded(a, b)
        f = 4 * math.pi * x**2 * self.profile(x)
        out = (w * f)[None, :] * _sinc(np.outer(q, x))
        res = out.sum(axis=1) / self._fnorm()
        return np.where(q == 0, 1.0, res)

    # -------------------------------------------------- brush form factor amplitude
    def acor(self, q, psi_rad=0.0):
        q = np.asarray(q, float)
        if self.model == "saw":
            s, rco, rch = self.sig_g, self.rc + self.tsh, self.rc + self.tsh + self.tbc
            den = _vg(rch, s) + self.V(rch) - self.V(rco)
            if den == 0:
                return np.ones_like(q)
            v = (_vg(rch, s) * _sg(q, rch, s) + self.V(rch) * self.phi(q * rch, psi_rad)
                 - self.V(rco) * self.phi(q * rco, psi_rad)) / den  # fmt: skip
            return np.where(q == 0, 1.0, v)
        if self.model == "rw":
            # chains start at the grafting surface: centres at R_core + t_shell + Rg (C d = 1; fixed 2026-12-10,
            # the C code measured from R_core)
            return _rwbrush_w(q, self.rg) * _sinc(q * (self.rc + self.tsh + self.rg))
        return self._parabolic_acor(q)

    def amplitudes(self, q, psi_rad=0.0):
        """F_core-shell (nuclear), F_M (magnetic), brush amplitude A(q)."""
        q = np.asarray(q, float)
        rc, rs = self.rc, self.rc + self.tsh
        ph_c, ph_s = self.phi(q * rc, psi_rad), self.phi(q * rs, psi_rad)
        Fc = (self.bs1 - self.bs2) * self.V(rc) * ph_c + self.bs2 * self.V(rs) * ph_s
        FM = (self.bm1 - self.bm2) * self.V(rc) * ph_c + self.bm2 * self.V(rs) * ph_s
        return Fc, FM, self.acor(q, psi_rad)

    def terms(self, q, s2, s4, psi_rad=0.0):
        """Basis terms (NN, NM, MH, MSF, CH) of studio.polarisation (CH = 0)."""
        q = np.asarray(q, float)
        Fc, FM, A = self.amplitudes(q, psi_rad)
        nagg, bc = self.nagg, self.bc
        if self.model == "saw":
            chain = _ffrpa(q, self.rg, self.rc + self.tsh, self.lb, nagg)
        else:
            chain = _ffdebye(q * q * self.rg**2)
        NN = Fc**2 + (0.0 if nagg < 1.0 else nagg - 1.0) * nagg * (bc * A) ** 2 + 2.0 * nagg * bc * A * Fc + nagg * bc * bc * chain
        FN = Fc + bc * nagg * A
        S1, S2 = self.S1, self.S2
        NM = FM * FN * S1 * s2
        MH = FM**2 * (S2 * s4 + (1.0 - S2) / 3.0 * s2)
        MSF = FM**2 * (2.0 / 3.0 * (1.0 - S2) - S2 * s4 + (4.0 * S2 - 1.0) / 3.0 * s2)
        NN, NM, MH, MSF = np.broadcast_arrays(NN, NM, MH, MSF)
        return np.stack([NN, NM, MH, MSF, np.zeros_like(NN)])


_GL = {}


def _gl_graded(a, b, n=48):
    """Composite Gauss-Legendre nodes on [a, b], graded geometrically towards b."""
    key = (a, b, n)
    if key in _GL:
        return _GL[key]
    t, w = np.polynomial.legendre.leggauss(n)
    edges = [a] + [b - (b - a) * 10.0**-k for k in range(13)][1:] + [b]
    edges = np.array(sorted(set([a] + [a + (b - a) * f for f in (0.25, 0.5)] + edges)))
    xs, ws = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (hi - lo) * t + 0.5 * (hi + lo))
        ws.append(0.5 * (hi - lo) * w)
    out = (np.concatenate(xs), np.concatenate(ws))
    if len(_GL) > 64:
        _GL.clear()
    _GL[key] = out
    return out


# C channel combinations of the basis terms (SASfit moment labels)
_C_PP = np.array([1.0, -2.0, 1.0, 0.0, 0.0])
_C_MM = np.array([1.0, 2.0, 1.0, 0.0, 0.0])
_C_PM = np.array([0.0, 0.0, 0.0, 1.0, 0.0])


def _psi_moments(p, psi, radial, idx=13):
    cur = pol.current()
    if radial:
        return 0.5, 0.375, 0.0
    if psi is None:
        psi = p[idx]
    ps = np.asarray(psi, float)
    if cur is not None:
        if cur.average:
            return 0.5, 0.375, 0.0
        ps = ps - cur.psi_H
    s2, s4 = pol.angular_moments(ps)
    return s2, s4, np.radians(ps)


def _ff_terms(model, radial):
    def terms(q, p, psi=None):
        q = np.asarray(q, float)
        p = np.asarray(p, float)
        st = _FF(p, model)
        if model == "parabolic" and st.lam is None:
            return np.zeros((5,) + q.shape)
        s2, s4, _ = _psi_moments(p, psi, radial)
        return st.terms(q, s2, s4)

    return terms


def _ff_intensity_terms(terms_fn):
    def intensity(q, p, psi=None):
        T = terms_fn(q, p, psi)
        cur = pol.current()
        w = cur.weights() if cur is not None else pol.Polarisation.sasfit_pol_weights(p[14])
        return pol.combine(T, w)

    return intensity


def _ff_channel(model, w, radial=False):
    def intensity(q, p, psi=None):
        q = np.asarray(q, float)
        p = np.asarray(p, float)
        st = _FF(p, model)
        if model == "parabolic" and st.lam is None:
            return np.zeros_like(q)
        if radial:
            s2, s4 = 0.5, 0.375
        else:
            s2, s4 = pol.angular_moments(p[13] if psi is None else psi)
        return pol.combine(st.terms(q, s2, s4), w)

    return intensity


def _ff_magnetic(model):
    """aniso - iso: the magnetic part of the SASfit pol combination, MH + MSF - 2 pol NM."""

    def intensity(q, p, psi=None):
        q = np.asarray(q, float)
        p = np.asarray(p, float)
        st = _FF(p, model)
        if model == "parabolic" and st.lam is None:
            return np.zeros_like(q)
        s2, s4 = pol.angular_moments(p[13] if psi is None else psi)
        T = st.terms(q, s2, s4)
        P = p[14]
        return T[2] + T[3] - 2.0 * P * T[1]

    return intensity


def _ff_cross(model, radial):
    """pol (I_pp - I_mm) in C labels = -4 pol NM."""

    def intensity(q, p, psi=None):
        q = np.asarray(q, float)
        p = np.asarray(p, float)
        st = _FF(p, model)
        if model == "parabolic" and st.lam is None:
            return np.zeros_like(q)
        if radial:
            s2, s4 = 0.5, 0.375
        else:
            s2, s4 = pol.angular_moments(p[13] if psi is None else psi)
        return -4.0 * p[14] * st.terms(q, s2, s4)[1]

    return intensity


_YAW_W = np.exp(-0.5 * (np.arange(-6, 7) / 3.0) ** 2) / (3.0 * math.sqrt(2.0 * math.pi))


def _ff_polaris(model):
    """(1+pol)/2 (T+ I_pp + T- I_pm) + (1-pol)/2 (T- I_mm + T+ I_mp) (C labels); x = q, or x = ψ (deg) for psi < 0
    (then q = -psi). rw: pep = 1 selects cubes (edge 2R) with a Gaussian yaw distribution (13 points, +-2 sigma)."""

    def intensity(x, p, psi=None):
        x = np.asarray(x, float)
        p = np.asarray(p, float)
        if psi is not None:
            q, psis = x, np.asarray(psi, float) * np.ones_like(x)
        elif p[13] >= 0:
            q, psis = x, np.full_like(x, p[13])
        else:
            q, psis = np.full_like(x, -p[13]), x
        P, tp, tm = p[14], p[18], p[19]
        w = 0.5 * (1 + P) * (tp * _C_PP + tm * _C_PM) + 0.5 * (1 - P) * (tm * _C_MM + tp * _C_PM)
        pep = int(round(p[15])) if model == "rw" else 0
        s2, s4 = pol.angular_moments(psis)
        if pep == 0:
            st = _FF(p, model)
            if model == "parabolic" and st.lam is None:
                return np.zeros_like(x)
            return pol.combine(st.terms(q, s2, s4), w)
        siga, yaw0 = p[17] * math.pi / 180.0, p[16] * math.pi / 180.0
        out = np.zeros_like(x)
        prad = np.radians(psis)
        for i, wi in zip(range(-6, 7), _YAW_W):
            st = _FF(p, model, pep=1, yaw=yaw0 + i * siga / 3.0)
            out += wi * np.array([pol.combine(st.terms(np.array([qq]), a, b, pr), w)[0]
                                  for qq, a, b, pr in zip(q, s2 * np.ones_like(x), s4 * np.ones_like(x), prad)])
        return out

    return intensity


def _ff_profile(r, p, psi=None):
    st = _FF(np.asarray(p, float), "parabolic")
    if st.lam is None:
        return np.zeros_like(np.asarray(r, float))
    return st.profile(r)


def _ff_volume(x, p, dist=0):
    """C _v: V(R_core + t_shell + 2 sqrt(5/3) Rg) (sphere); x replaces p[dist]."""
    pp = np.array(p, float)
    x = np.asarray(x, float)
    r = np.where(dist == 0, x, pp[0]) + np.where(dist == 1, x, pp[1])
    rg = np.where(dist == 12, x, pp[12])
    return 4.0 / 3.0 * np.pi * (r + 2.0 * math.sqrt(5.0 / 3.0) * rg) ** 3


def _saw_volume(x, p, dist=0):
    pp = np.array(p, float)
    x = np.asarray(x, float)
    r = np.where(dist == 0, x, pp[0]) + np.where(dist == 1, x, pp[1])
    s = np.where(dist == 16, x, pp[16])
    return 4.0 / 3.0 * np.pi * r**3 + 2.0 * np.pi * s * (4.0 * r * s + math.sqrt(2.0 * math.pi) * (r * r + s * s))


_FFP = ["R_core", "t_shell", "nagg", "Vbrush", "eta_core", "eta_sh", "eta_brush", "eta_solv", "eta_mag_core",
        "eta_mag_shell", "R_av", "alpha", "Rg", "psi", "pol"]  # fmt: skip
_FFS = {0: (3.0, 8.0, "lin"), 1: (0.2, 1.5, "lin"), 2: (0.1, 1.0, "log"), 3: (0.2, 2.0, "log"),
        4: (1.0, 8.0, "lin"), 5: (-1.0, 3.0, "lin"), 6: (0.5, 2.0, "lin"), 7: (-0.5, 6.0, "lin"), 8: (0.5, 3.0, "lin"),
        9: (0.0, 1.0, "lin"), 10: (3.0, 8.0, "lin"), 11: (0.0, 20.0, "lin"), 12: (0.5, 3.0, "lin"),
        13: (0.0, 180.0, "lin"), 14: (-1.0, 1.0, "lin")}  # fmt: skip
_SAW_EXTRA = ["t_brush_const", "sigma_brush_Gaussian", "L_b"]
_SAW_S = {15: (0.0, 2.0, "lin"), 16: (0.1, 1.0, "lin"), 17: (3.0, 50.0, "log")}
_PAR_EXTRA = ["p", "a", "tau"]
_PAR_S = {15: (0.3, 1.0, "lin"), 16: (0.3, 0.8, "lin"), 17: (-0.05, 0.3, "lin")}


def _ffpars(model, kind):
    pars = list(_FFP)
    smp = dict(_FFS)
    if kind in ("channel",):
        pars[14] = "dummy"
        smp.pop(14)
    if kind in ("radial",):
        pars[13] = "dummy"
        smp.pop(13)
    if model == "saw":
        pars += _SAW_EXTRA
        smp.update(_SAW_S)
    elif model == "parabolic":
        pars += _PAR_EXTRA
        smp.update(_PAR_S)
    if kind == "polaris":
        if model == "rw":
            pars += ["pep", "yaw (deg)", "sigma"]
            smp.update({15: (0.0, 0.0, "lin"), 16: (0.0, 90.0, "lin"), 17: (1.0, 20.0, "lin")})
        pars += ["TPLUS", "TMINUS"]
        smp.update({18: (0.5, 1.0, "lin"), 19: (0.0, 0.5, "lin")})
    return pars, smp


def _ff_specs():
    specs = []
    src = _SRC + "ferrofluid/"
    labels = {"rw": "random walk chains", "saw": "self-avoiding chains", "parabolic": "parabolic brush profile"}
    for model in ("rw", "saw", "parabolic"):
        base = f"ff_ff_chain_{model}"
        tol = 1e-9 if model != "parabolic" else 1e-6
        notes = labels[model]

        def mk(name, inten, kind, terms=None, volume=None, psi=True, label=""):
            pars, smp = _ffpars(model, kind)
            d = make_spec(name, inten, pars, smp, volume=volume, source=src + f"sasfit_{name}.c", rtol=tol,
                          reduced=lambda q, p: q * abs(p[0]), reduced_label="q R", group="ferrofluid",
                          notes=notes, label=label, c_integrates=(model == "parabolic"))  # fmt: skip
            inner = inten

            def _int(q, p, psi=None, c_compat=False, _f=inner):
                return _f(np.asarray(q, float), np.asarray(p, float), psi)

            _int.__name__ = name
            d["intensity"] = _int
            if psi:
                d["psi_index"] = 13
            if terms is not None:
                d["terms"] = terms
            return d

        vol = _ff_volume if model != "saw" else None
        specs.append(mk(base + "_psi", _ff_intensity_terms(_ff_terms(model, False)), "psi",
                        terms=_ff_terms(model, False), volume=vol))
        specs.append(mk(base + "_radial", _ff_intensity_terms(_ff_terms(model, True)), "radial",
                        terms=_ff_terms(model, True), volume=vol, psi=False))
        for ch, w in (("pp", _C_PP), ("mm", _C_MM), ("pm", _C_PM), ("mp", _C_PM)):
            specs.append(mk(base + f"_psi_{ch}", _ff_channel(model, w), "channel", volume=vol))
        specs.append(mk(base + "_magnetic", _ff_magnetic(model), "psi",
                        volume=vol if model != "saw" else _saw_volume))
        specs.append(mk(base + "_cross_term", _ff_cross(model, False), "psi", volume=vol))
        specs.append(mk(base + "_cross_term_radial", _ff_cross(model, True), "radial", volume=vol, psi=False))
        specs.append(mk(base + "_psi_POLARIS", _ff_polaris(model), "polaris", volume=vol))
    pars, smp = _ffpars("parabolic", "radial")
    d = make_spec("ff_chain_parabolic_profile", lambda r, p: _ff_profile(r, p), pars, smp, volume=_ff_volume,
                  source=src + "sasfit_ff_chain_parabolic_profile.c", rtol=1e-6, group="ferrofluid",
                  reduced=lambda r, p: r / abs(p[0]), reduced_label="r / R",
                  notes="volume fraction profile phi(r) of the parabolic brush (x = r)")  # fmt: skip
    specs.append(d)
    return specs


# ====================================================================== langevin_polaris
def _langevin(x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1.0e-5
    xs = np.where(small, 1.0, x)
    return np.where(small, x / 3.0, 1.0 / np.tanh(xs) - 1.0 / xs)


def _lalpha(x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1.0e-5
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 / 3.0, _langevin(xs) / xs)


class _LP:
    """Settings of one langevin_polaris function (the C globals)."""

    def __init__(self, p, static, tau_mode, pol_override=None, tisane=False):
        p = np.asarray(p, float)
        self.B0, self.B1, self.NU, self.RHO0, self.PHASE = p[0], p[1], p[2], p[3], p[4]
        self.psi = p[5] * math.pi / 180.0
        self.SQA, self.SQP, self.SQS = p[6], p[7], p[8]
        self.FNF, self.MUKT = p[9], p[10]
        self.LAMC, self.DLL, self.SD = p[11], p[12], p[13]
        self.P = p[14]
        g = lambda i, d=0.0: p[i] if len(p) > i else d
        self.EPS, self.TP, self.TM = g(15), g(16), g(17)
        self.BST = g(18)
        if pol_override is not None:
            # C (fixed 2026-11-28: the caller's parameters are no longer overwritten): P -> -|P|, flipper eps, T+, T-
            eps, tp, tm = pol_override
            self.P, self.EPS, self.TP, self.TM = -abs(self.P), eps, tp, tm
        self.static = static
        if tau_mode:
            w = self.NU * 2 * math.pi * self.PHASE
            self.alpha_phase = -math.copysign(1.0, self.PHASE) * (math.asin(1.0 / math.sqrt(w * w + 1.0)) - math.pi / 2.0)
            if self.PHASE == 0:
                self.alpha_phase = -(math.asin(1.0) - math.pi / 2.0)
            self.damp = 1.0 / math.sqrt(w * w + 1.0)
        else:
            # C (fixed 2026-11-28): the polarised variants did not set ALPHA_PHASE (left over from the last call)
            self.alpha_phase = self.PHASE
            self.damp = 1.0
        self.fnuc = 1.0
        self.fmag = 1.0 / self.FNF
        self.tisane = tisane

    def phi(self, t, lam):
        return 2.0 * math.pi * self.NU * (t - self.SD * lam / 3956.034613) + self.RHO0

    def alpha(self, t, lam, phase):
        if self.static:
            return np.full_like(np.asarray(t, float), self.damp * self.BST * self.MUKT) + 0 * np.asarray(lam, float)
        return (self.B1 - self.damp * (self.B0 * np.cos(self.phi(t, lam) - phase))) * self.MUKT

    def kernel(self, t, lam):
        """Measured intensity at time t and wavelength lam (before the time/wavelength weighting)."""
        t = np.asarray(t, float)
        lam = np.asarray(lam, float)
        b = self.B1 - self.B0 * np.cos(self.phi(t, lam))
        a = self.alpha(t, lam, self.alpha_phase)
        sad0 = np.where(b * a >= 0, 1.0, -1.0)
        if self.static:
            aq = np.full_like(a, self.damp * self.BST * self.MUKT)
        else:
            aq = self.alpha(t, lam, self.SQP)
        sqt = (self.SQA - 1.0) * ((1 - self.SQS) * _langevin(aq) ** 2 + self.SQS) + 1.0
        S1 = _langevin(np.abs(a))
        S2 = 1.0 - 3.0 * _lalpha(np.abs(a))
        s = math.sin(self.psi)
        c = math.cos(self.psi)
        sin2, sin4 = s * s, s**4
        FN, FM = self.fnuc, self.fmag
        f_pp = FN - FM * S1 * sin2
        f_mm = FN + FM * S1 * sin2
        f_pm = FM * S1 * c * s
        f2_pp = FN * FN + FM * FM * (S2 * sin4 + (1 - S2) / 3.0 * sin2) - 2.0 * FN * FM * S1 * sin2
        f2_mm = FN * FN + FM * FM * (S2 * sin4 + (1 - S2) / 3.0 * sin2) + 2.0 * FN * FM * S1 * sin2
        f2_pm = FM * FM * (2.0 / 3.0 * (1.0 - S2) - S2 * sin4 + (4.0 * S2 - 1.0) / 3.0 * sin2)
        i_pp = f2_pp + f_pp**2 * (sqt - 1)
        i_mm = f2_mm + f_mm**2 * (sqt - 1)
        i_pm = f2_pm + f_pm**2 * (sqt - 1)
        P, e = self.P, self.EPS
        n_plus = e * (1.0 - P) / 2.0 + (1.0 - e) * (1.0 + P) / 2.0
        n_minus = e * (1.0 + P) / 2.0 + (1.0 - e) * (1.0 - P) / 2.0
        ia = np.where(sad0 > 0, i_pp, i_mm)
        ib = np.where(sad0 > 0, i_mm, i_pp)
        return n_plus * (ia * self.TP + i_pm * self.TM) + n_minus * (i_pm * self.TP + ib * self.TM)

    def measured(self, t):
        t = np.asarray(t, float)
        out = np.empty_like(t)
        for k, tk in enumerate(t.ravel()):
            out.flat[k] = self._measured1(float(tk))
        return out

    def _measured1(self, t):
        if self.tisane:
            db, dt = (self.LAMC, self.DLL) if self.LAMC > self.DLL else (self.DLL, self.LAMC)
            if db == 0.0 and dt == 0.0:
                # C (fixed 2026-11-28): the trapezoid of zero width returned inf; no time averaging
                return float(self.kernel_t(t, t))
            a, b = t - db / 2.0, t + db / 2.0
            pts = sorted(set([a, b, t - dt / 2.0, t + dt / 2.0] + self._sign_changes_t(a, b)))
            # 2026-12-22: composite Gauss-Legendre between the jumps (was scipy quad per piece, ~1e-12): the integrand
            # is smooth on every piece, the panels follow the phase 2 pi nu u (<= 1 rad per panel)
            tot = 0.0
            rate = 2.0 * math.pi * abs(self.NU) * self._sharpness()
            for lo, hi in zip(pts[:-1], pts[1:]):
                if hi > lo:
                    u, w = _gl_panels(lo, hi, rate * (hi - lo), 0.25)
                    tot += float(np.sum(w * self.kernel_t(u, t) * _trapezoid_vec(u, db, dt, t)))
            return tot
        if self.DLL == 0.0:
            # C (fixed 2026-11-28): monochromatic, lambda = lam_center (C used lambda = t and a zero-width triangle)
            return float(self.kernel(t, self.LAMC))
        lc, w = self.LAMC, self.LAMC * self.DLL
        lo, hi = lc - w, lc + w
        pts = sorted(set([lo, lc, hi] + self._sign_changes_l(t, lo, hi)))
        # 2026-12-22: composite Gauss-Legendre between the jumps (was scipy quad per piece), panels <= 1 rad of the
        # phase 2 pi nu SD lam / 3956
        rate = 2.0 * math.pi * abs(self.NU * self.SD) / 3956.034613 * self._sharpness()
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b > a:
                lam, wq = _gl_panels(a, b, rate * (b - a), 0.25)
                tot += float(np.sum(wq * self.kernel(t, lam) * _triangle_vec(lam, lc, w)))
        return tot

    def _sharpness(self):
        """Langevin argument per radian of the field phase: the kernel varies on a phase scale ~1 / (1 + this)."""
        return 1.0 + abs(self.MUKT) * (abs(self.B0) * self.damp + abs(self.B1))

    def kernel_t(self, u, t):
        # TISANE: lambda = 0 and the sample-detector distance replaced by t (C: SD = t)
        return self.kernel(u, 0.0)

    def _sign_changes_l(self, t, lo, hi):
        lam = np.linspace(lo, hi, 4001)
        b = self.B1 - self.B0 * np.cos(self.phi(t, lam))
        a = self.alpha(t, lam, self.alpha_phase)
        s = np.where(b * a >= 0, 1, -1)
        idx = np.nonzero(np.diff(s))[0]
        out = []
        for i in idx:
            f = lambda x: float((self.B1 - self.B0 * math.cos(self.phi(t, x))) * self.alpha(np.array(t), np.array(x), self.alpha_phase))
            try:
                out.append(optimize.brentq(f, lam[i], lam[i + 1], xtol=1e-15))
            except ValueError:
                pass
        return out

    def _sign_changes_t(self, a, b):
        u = np.linspace(a, b, 4001)
        bb = self.B1 - self.B0 * np.cos(self.phi(u, 0.0))
        al = self.alpha(u, 0.0, self.alpha_phase)
        s = np.where(bb * al >= 0, 1, -1)
        idx = np.nonzero(np.diff(s))[0]
        out = []
        for i in idx:
            f = lambda x: float((self.B1 - self.B0 * math.cos(self.phi(x, 0.0))) * self.alpha(np.array(x), np.array(0.0), self.alpha_phase))
            try:
                out.append(optimize.brentq(f, u[i], u[i + 1], xtol=1e-15))
            except ValueError:
                pass
        return out


_GL20 = np.polynomial.legendre.leggauss(20)


def _gl_panels(a, b, phase, max_phase=1.0):
    """Nodes and weights of composite 20-point Gauss-Legendre on [a, b] with panels of <= ``max_phase`` rad of an
    oscillation whose total phase on [a, b] is ``phase`` (exact to rounding for the smooth pieces of the kernels)."""
    m = max(1, int(math.ceil(abs(phase) / max_phase)))
    t, w = _GL20
    e = np.linspace(a, b, m + 1)
    h = 0.5 * np.diff(e)
    x = (e[:-1, None] + h[:, None] * (t[None, :] + 1.0)).ravel()
    return x, (h[:, None] * w[None, :]).ravel()


def _triangle_vec(x, c, w):
    x = np.asarray(x, float)
    return np.where(np.abs(x - c) <= w, (1.0 - np.abs(x - c) / w) / w, 0.0)


def _trapezoid_vec(x, bb, bt, c):
    x = np.asarray(x, float)
    y0 = 2.0 / (bb + bt)
    inside = np.abs(x - c) <= bb / 2.0
    flat = np.abs(c - x) <= bt / 2.0
    with np.errstate(divide="ignore", invalid="ignore"):
        rise = (x - (c - bb / 2.0)) * y0 * 2.0 / (bb - bt)
        fall = (x - (c + bb / 2.0)) * y0 * 2.0 / (bt - bb)
    return np.where(~inside, 0.0, np.where(flat, y0, np.where(x < c - bt / 2.0, rise, fall)))


def _triangle(x, c, w):
    if x < c - w or x > c + w:
        return 0.0
    return (1.0 - abs(x - c) / w) / w


def _trapezoid(x, bb, bt, c):
    y0 = 2.0 / (bb + bt)
    if x < c - bb / 2.0 or x > c + bb / 2.0:
        return 0.0
    if abs(c - x) <= bt / 2.0:
        return y0
    if x < c - bt / 2.0:
        return (x - (c - bb / 2.0)) * y0 * 2.0 / (bb - bt)
    return (x - (c + bb / 2.0)) * y0 * 2.0 / (bt - bb)


_LPP = ["B0", "B1", "NU", "RHO_0", "PHI_ALPHA", "PSI_DEG", "SQ_AMPL", "SQ_PHASE", "SQ_STATIC", "FNUC_FMAG", "MU_KT",
        "LAM_CENTER", "D_LAM_LAM", "SD", "P_POL", "Epsilon", "T_up", "T_down"]  # fmt: skip
_LPS = {0: (0.5, 2.0, "lin"), 1: (-0.5, 0.5, "lin"), 2: (100.0, 2000.0, "log"), 3: (-1.0, 1.0, "lin"),
        4: (0.0, 1.0e-4, "lin"), 5: (0.0, 90.0, "lin"), 6: (0.8, 1.5, "lin"), 7: (-0.5, 0.5, "lin"),
        8: (0.0, 1.0, "lin"), 9: (0.5, 3.0, "lin"), 10: (0.5, 5.0, "lin"), 11: (5.0, 10.0, "lin"),
        12: (0.05, 0.15, "lin"), 13: (5.0, 20.0, "lin"), 14: (0.8, 1.0, "lin"), 15: (0.0, 0.1, "lin"),
        16: (0.8, 1.0, "lin"), 17: (0.0, 0.2, "lin")}  # fmt: skip


def _lp_specs():
    specs = []
    src = _SRC + "langevin_polaris/"
    pol_set = {"up_up": (1.0, 1.0, 0.0), "down_down": (0.0, 0.0, 1.0), "up_down": (1.0, 0.0, 1.0),
               "down_up": (0.0, 1.0, 0.0), "up": (1.0, 1.0, 1.0), "down": (0.0, 1.0, 1.0)}

    def mk(name, static, tau, override=None, tisane=False, npar=18, label=""):
        pars = list(_LPP[:npar])
        smp = {k: v for k, v in _LPS.items() if k < npar}
        if static:
            for i in (4, 7, 8):
                pars[i] = "dummy"
                smp.pop(i, None)
            if npar == 18:
                pars.append("B_static")
                smp[18] = (0.2, 2.0, "lin")
        if tau:
            pars[4] = "TAU"
            smp[4] = (0.0, 1e-3, "lin")
        if tisane:
            pars[11], pars[12], pars[13] = "DELTA_T_(bottom)", "DELTA_T_(top)", "dummy"
            smp[11], smp[12] = (1e-4, 1e-3, "lin"), (0.0, 1e-4, "lin")
            smp.pop(13, None)

        def inten(t, p):
            return _LP(p, static, tau, override, tisane).measured(t)

        d = make_spec(name, inten, pars, smp, source=src + f"sasfit_{name}.c", rtol=5e-4, c_integrates=True,
                      group="langevin_polaris", label=label, reduced=lambda t, p: t * p[2], reduced_label="t nu",
                      notes="x = time t (s); stroboscopic SANSPOL of a ferrofluid in an oscillating field; the port integrates "
                            "between the jumps of the adiabatic sign (C: QAGS over them, ~1e-4)")  # fmt: skip
        return d

    specs.append(mk("ff_langevin", False, False))
    specs.append(mk("ff_langevin_static", True, False))
    specs.append(mk("ff_langevin_tau", False, True))
    specs.append(mk("ff_tisane", False, False, tisane=True))
    specs.append(mk("ff_tisane_static", True, False, tisane=True))
    specs.append(mk("ff_tisane_tau", False, True, tisane=True))
    for key, ov in pol_set.items():
        specs.append(mk(f"ff_langevin_{key}", False, False, ov, npar=15))
        specs.append(mk(f"ff_langevin_static_{key}", True, False, ov, npar=15))
    return specs


# ====================================================================== magnetic_correlation
def _cr_spin(r, p):
    """C(r) of the spin misalignment (closed forms of the C code, x = r)."""
    K, HI, lh, R = p[0], p[1], p[2], abs(p[3])
    r = np.asarray(r, float)
    if R == 0:
        return np.zeros_like(r)
    pi = math.pi
    out = np.empty_like(r)
    for k, x in enumerate(r.ravel()):
        if abs(x) <= 1e-5:
            Cr = math.exp(-2 / lh * R) * lh**-4 * R**-4 * (math.exp(2 / lh * R) * (160 * lh**4 * pi * R**3 + (lh * x**4 * pi
                 - 20 * lh**3 * x**2 * pi - 360 * lh**5 * pi) * R**2 + lh**3 * x**4 * pi + 60 * lh**5 * x**2 * pi + 600 * lh**7 * pi)
                 + (-2 * x**4 * pi - 40 * lh**2 * x**2 * pi - 240 * lh**4 * pi) * R**3 + (-3 * lh * x**4 * pi - 100 * lh**3 * x**2 * pi
                 - 840 * lh**5 * pi) * R**2 + (-2 * lh**2 * x**4 * pi - 120 * lh**4 * x**2 * pi - 1200 * lh**6 * pi) * R
                 - lh**3 * x**4 * pi - 60 * lh**5 * x**2 * pi - 600 * lh**7 * pi) / 960.0  # fmt: skip
        elif 2 * R > x:
            e = math.exp
            Cr = e(-2 / lh * R - x / lh) / x * R**-4 * (e(2 / lh * R) * (16 * e(x / lh) * x * pi * R**3
                 + (e(x / lh) * (-12 * x**2 * pi - 48 * lh**2 * pi) + 12 * lh * x * pi + 48 * lh**2 * pi) * R**2
                 + e(x / lh) * (x**4 * pi + 24 * lh**2 * x**2 * pi + 72 * lh**4 * pi) - 12 * lh**3 * x * pi - 72 * lh**4 * pi)
                 + (12 * lh * pi - 12 * e(2 / lh * x) * lh * pi) * R**3 + (e(2 / lh * x) * (6 * lh * x * pi - 48 * lh**2 * pi)
                 + 6 * lh * x * pi + 48 * lh**2 * pi) * R**2 + (e(2 / lh * x) * (12 * lh**2 * x * pi - 72 * lh**3 * pi)
                 + 12 * lh**2 * x * pi + 72 * lh**3 * pi) * R + e(2 / lh * x) * (6 * lh**3 * x * pi - 36 * lh**4 * pi)
                 + 6 * lh**3 * x * pi + 36 * lh**4 * pi) / 96.0  # fmt: skip
        elif 2 * R < x:
            e = math.exp
            Cr = -e(-2 / lh * R - x / lh) / x * R**-4 * (e(4 / lh * R) * (2 * lh * pi * R**3 + (-lh * x * pi - 8 * lh**2 * pi) * R**2
                 + (2 * lh**2 * x * pi + 12 * lh**3 * pi) * R - lh**3 * x * pi - 6 * lh**4 * pi) - 2 * lh * pi * R**3
                 + e(2 / lh * R) * ((-2 * lh * x * pi - 8 * lh**2 * pi) * R**2 + 2 * lh**3 * x * pi + 12 * lh**4 * pi)
                 + (-lh * x * pi - 8 * lh**2 * pi) * R**2 + (-2 * lh**2 * x * pi - 12 * lh**3 * pi) * R - lh**3 * x * pi
                 - 6 * lh**4 * pi) / 16.0  # fmt: skip
        elif 2 * R == x:
            e = math.exp
            Cr = e(-2 / lh * x) * x**-5 * (e(x / lh) * (lh * x**3 * pi + 4 * lh**2 * x**2 * pi - 4 * lh**3 * x * pi
                 - 24 * lh**4 * pi) + e(2 / lh * x) * (2 * lh**2 * x**2 * pi - 10 * lh**3 * x * pi + 12 * lh**4 * pi)
                 + lh * x**3 * pi + 6 * lh**2 * x**2 * pi + 14 * lh**3 * x * pi + 12 * lh**4 * pi) / 2.0  # fmt: skip
        else:
            Cr = 0.0
        out.flat[k] = K * R**4 / HI**2 * Cr
    return out


def _iq_spin(q, p):
    K, HI, lh, R = p[0], p[1], p[2], abs(p[3])
    q = np.asarray(q, float)
    if R == 0:
        return np.zeros_like(q)
    x = q * R
    small = np.abs(x) < 1e-3
    xs = np.where(small, 1.0, x)
    j1 = (np.sin(xs) / xs**2 - np.cos(xs) / xs)
    ser = 1.0 / 9.0 - x**2 / 45.0 + x**4 / 525.0 - 4 * x**6 / 42525.0
    core = np.where(small, ser, j1**2 / xs**2)
    return K * R**6 / HI**2 * (2 * math.pi**2) * core / (1.0 + (lh * q) ** 2) ** 2


# ====================================================================== mie
def _mie_sphere_S(x, m, mu):
    """Bohren-Huffman amplitudes S1, S2 of a homogeneous sphere (size parameter x, relative index m), cos θ = mu."""
    nstop = int(x + 4.0 * x ** (1.0 / 3.0) + 2.0)
    y = m * x
    nmx = int(max(nstop, abs(y)) + 16)
    D = np.zeros(nmx + 1, complex)
    for n in range(nmx, 0, -1):
        D[n - 1] = n / y - 1.0 / (D[n] + n / y)
    psi0, psi1 = math.cos(x), math.sin(x)
    chi0, chi1 = -math.sin(x), math.cos(x)
    xi1 = complex(psi1, -chi1)
    pi0, pi1 = 0.0, 1.0
    S1 = S2 = 0j
    for n in range(1, nstop + 1):
        fn = (2.0 * n + 1.0) / (n * (n + 1.0))
        psi = (2.0 * n - 1.0) * psi1 / x - psi0
        chi = (2.0 * n - 1.0) * chi1 / x - chi0
        xi = complex(psi, -chi)
        an = ((D[n] / m + n / x) * psi - psi1) / ((D[n] / m + n / x) * xi - xi1)
        bn = ((D[n] * m + n / x) * psi - psi1) / ((D[n] * m + n / x) * xi - xi1)
        tau = n * mu * pi1 - (n + 1.0) * pi0
        S1 += fn * (an * pi1 + bn * tau)
        S2 += fn * (an * tau + bn * pi1)
        psi0, psi1, chi0, chi1, xi1 = psi1, psi, chi1, chi, xi
        p_ = pi1
        pi1 = ((2.0 * n + 1.0) * mu * pi1 - (n + 1.0) * pi0) / n
        pi0 = p_
    return S1, S2


def _mie_coated_S(xc, xs, mc, ms, mu):
    """Bohren-Huffman BHCOAT amplitudes S1, S2 of a coated sphere (core size parameter xc, coating xs, indices
    mc, ms with Im >= 0 for absorption)."""
    x, y = xc, xs
    x1, x2, y2 = mc * x, ms * x, ms * y
    ystop = y + 4.0 * y ** (1.0 / 3.0) + 2.0
    refrel = ms / mc
    nstop = int(ystop)
    d0x1, d0x2, d0y2 = np.cos(x1) / np.sin(x1), np.cos(x2) / np.sin(x2), np.cos(y2) / np.sin(y2)
    psi0y, psi1y = math.cos(y), math.sin(y)
    chi0y, chi1y = -math.sin(y), math.cos(y)
    xi1y = complex(psi1y, -chi1y)
    chi0y2, chi1y2 = -np.sin(y2), np.cos(y2)
    chi0x2, chi1x2 = -np.sin(x2), np.cos(x2)
    iflag = False
    brack = crack = 0j
    S1 = S2 = 0j
    pi0, pi1 = 0.0, 1.0
    for n in range(1, nstop + 1):
        rn = float(n)
        psiy = (2 * rn - 1) * psi1y / y - psi0y
        chiy = (2 * rn - 1) * chi1y / y - chi0y
        xiy = complex(psiy, -chiy)
        d1y2 = 1.0 / (rn / y2 - d0y2) - rn / y2
        if not iflag:
            d1x1 = 1.0 / (rn / x1 - d0x1) - rn / x1
            d1x2 = 1.0 / (rn / x2 - d0x2) - rn / x2
            chix2 = (2 * rn - 1) * chi1x2 / x2 - chi0x2
            chiy2 = (2 * rn - 1) * chi1y2 / y2 - chi0y2
            chipx2 = chi1x2 - rn * chix2 / x2
            chipy2 = chi1y2 - rn * chiy2 / y2
            ancap = (refrel * d1x1 - d1x2) / (refrel * d1x1 * chix2 - chipx2) / (chix2 * d1x2 - chipx2)
            brack = ancap * (chiy2 * d1y2 - chipy2)
            bncap = (refrel * d1x2 - d1x1) / (refrel * chipx2 - d1x1 * chix2) / (chix2 * d1x2 - chipx2)
            crack = bncap * (chiy2 * d1y2 - chipy2)
            am = [abs(brack * chipy2), abs(brack * chiy2), abs(crack * chipy2), abs(crack * chiy2)]
            if max(am) < 1e-8 * abs(d1y2):
                brack = crack = 0j
                iflag = True
            chi0x2, chi1x2 = chi1x2, chix2
            chi0y2, chi1y2 = chi1y2, chiy2
            d0x1, d0x2 = d1x1, d1x2
        dnbar = (d1y2 - brack * chipy2) / (1.0 - brack * chiy2)
        gnbar = (d1y2 - crack * chipy2) / (1.0 - crack * chiy2)
        an = ((dnbar / ms + rn / y) * psiy - psi1y) / ((dnbar / ms + rn / y) * xiy - xi1y)
        bn = ((ms * gnbar + rn / y) * psiy - psi1y) / ((ms * gnbar + rn / y) * xiy - xi1y)
        fn = (2.0 * rn + 1.0) / (rn * (rn + 1.0))
        tau = rn * mu * pi1 - (rn + 1.0) * pi0
        S1 += fn * (an * pi1 + bn * tau)
        S2 += fn * (an * tau + bn * pi1)
        p_ = pi1
        pi1 = ((2.0 * rn + 1.0) * mu * pi1 - (rn + 1.0) * pi0) / rn
        pi0 = p_
        psi0y, psi1y = psi1y, psiy
        chi0y, chi1y = chi1y, chiy
        xi1y = complex(psi1y, -chi1y)
        d0y2 = d1y2
    return S1, S2


def _mie_weight(i1, i2, polz):
    a = (1.0 + polz) * math.pi / 4.0
    return (math.cos(a) * i2 + math.sin(a) * i1) / (math.cos(a) + math.sin(a))


def _miesphere(q, p):
    R, lam, mre, mim, polz = p[0], p[1], p[2], p[3], p[4]
    q = np.asarray(q, float)
    x = 2.0 * math.pi * R / lam
    m = complex(mre, abs(mim))  # MIEV0: absorbing whatever the sign of Im(m); Bohren-Huffman: Im(m) >= 0
    out = np.empty_like(q)
    for k, qq in enumerate(q.ravel()):
        th = 2.0 * math.asin(qq * lam / (4.0 * math.pi))
        S1, S2 = _mie_sphere_S(x, m, math.cos(th))
        out.flat[k] = _mie_weight(abs(S1) ** 2, abs(S2) ** 2, polz)
    return out


def _mieshell(q, p):
    R, dR, lam, mcr, mci, msr, msi, polz = (p[i] for i in range(8))
    q = np.asarray(q, float)
    k0 = 2.0 * math.pi / lam
    xc, xs = k0 * R, k0 * (R + dR)
    mc, ms = complex(mcr, -mci), complex(msr, -msi)  # DMiLay: Im(m) < 0 absorbs; Bohren-Huffman: Im(m) > 0
    out = np.empty_like(q)
    for k, qq in enumerate(q.ravel()):
        th = 2.0 * math.asin(qq * lam / (4.0 * math.pi))
        if xc <= 0:
            S1, S2 = _mie_sphere_S(xs, ms, math.cos(th))
        else:
            S1, S2 = _mie_coated_S(xc, xs, mc, ms, math.cos(th))
        out.flat[k] = _mie_weight(abs(S1) ** 2, abs(S2) ** 2, polz)
    return out


# ====================================================================== sesans G(z) - G(0)
def gz_sphere(z, p):
    R, eta = p[0], p[3]
    z = np.asarray(z, float)
    G0 = 2 * math.pi * R**4 * eta * eta
    xi = np.clip(z / (2 * R), 1e-300, 1.0) if R > 0 else np.ones_like(z)
    x2 = xi * xi
    sq = np.sqrt(np.maximum(1 - x2, 0.0))
    Gz = math.pi * R**4 * eta * eta * (sq * (2 + x2) + x2 * (4 - x2) * np.log(xi / (1 + sq)))
    out = Gz - G0
    out = np.where(z > 2 * R, -G0, out)
    return np.where(z == 0, 0.0, out)


def gz_dab(z, p):
    xi, eta = p[0], p[3]
    z = np.asarray(z, float)
    u = z / xi
    G0 = 16 * math.pi * xi**4 * eta * eta
    us = np.where(np.abs(u) < 1e-6, 1.0, u)
    big = G0 * us * special.k1(us)
    ul = np.where(u * u < 1e-20, 1.0, np.abs(u))
    smallv = np.where(u * u < 1e-20, G0, G0 * (1 + u * u / 4.0 * (2 * np.euler_gamma - 1 - math.log(4) + 2 * np.log(ul))))
    return np.where(np.abs(u) < 1e-6, smallv, big) - G0


def _gdab_V(A, H):
    return (2 * A) ** 3 * math.pi * math.sqrt(math.pi) * special.poch(H, 1.5)


def _gdab_taylor(u, HH, A, eta, V):
    return (eta * V) ** 2 / (2 * math.pi) * (u * ((-8 * u * (96 * (-4 + HH) * HH - 12 * HH * u**2 + u**4 + 30 * (12 + u**2)))
            / ((-5 + 2 * HH) * (-3 + 2 * HH) * (-1 + 2 * HH) * (1 + 2 * HH))
            + (3 * u ** (2 * HH) * (32 * HH * (4 + HH) + 8 * HH * u**2 + u**4 + 20 * (6 + u**2)) * special.gamma(-0.5 - HH))
            / (4**HH * special.gamma(3.5 + HH)))) / (384.0 * A**2)  # fmt: skip


def gz_generalized_dab(z, p):
    A, H, eta = p[0], p[1], p[3]
    z = np.asarray(z, float)
    V = _gdab_V(A, H)
    if V * eta == 0:
        return np.zeros_like(z)
    halfint = (0.5 + H) - round(0.5 + H) == 0
    G0 = V * V / (2 * math.pi * A**2 * (1 + 2 * H))
    u = z / A
    small = u < 1e-3
    us = np.where(small, 1.0, u)
    if halfint:
        KH = special.kn(int(round(H + 0.5)), us)
        ts = (_gdab_taylor(np.where(small, u, 0.0), H * (1 - 1e-6), A, eta, V)
              + _gdab_taylor(np.where(small, u, 0.0), H * (1 + 1e-6), A, eta, V)) / 2
    else:
        KH = special.kv(H + 0.5, us)  # = sqrt(pi) (2u)^(H+1/2) e^-u U(H+1, 2H+2, 2u)
        ts = _gdab_taylor(np.where(small, u, 0.0), H, A, eta, V)
    Gz = KH * V * V * (us / 2.0) ** (0.5 + H) / (special.gamma(1.5 + H) * 2 * math.pi * A * A)
    out = np.where(small, ts, eta * eta * (Gz - G0))
    return np.where(z == 0, 0.0, out)


def gz_ggc(z, p):
    Rg, nu, I0 = p[0], p[1], p[3]
    z = np.asarray(z, float)
    G0 = I0 * (3 * math.pi) / ((1 - 5 * nu**2 + 4 * nu**4) * Rg**2)
    zs = np.where(z == 0, 1.0, z)
    w = 3.0 / 4.0 * zs * zs / ((1 + 3 * nu + 2 * nu * nu) * Rg * Rg)
    Gz = I0 * (4 * math.pi) / (nu * zs * zs) * (w ** (0.5 / nu) * _gamma_inc(1.0 - 0.5 / nu, w)
                                               - w ** (1.0 / nu) * _gamma_inc(1.0 - 1.0 / nu, w))
    return np.where(z == 0, 0.0, (Gz - G0) / (2 * math.pi) ** 2)


def _gamma_inc(a, x):
    """Upper incomplete gamma Γ(a, x) for any real a (x > 0, vectorised over x), as gsl_sf_gamma_inc."""
    x = np.asarray(x, float)
    if a > 0:
        return special.gammaincc(a, x) * special.gamma(a)
    if a == 0:
        return special.exp1(x)
    # Γ(a, x) = (Γ(a+1, x) - x^a e^-x) / a
    return (_gamma_inc(a + 1.0, x) - x**a * np.exp(-x)) / a


def _gz_norm(name, p):
    if name == "sphere":
        return 2 * math.pi * p[0] ** 4 * p[3] ** 2
    if name == "dab":
        return 16 * math.pi * p[0] ** 4 * p[3] ** 2
    if name == "gdab":
        V = _gdab_V(p[0], p[1])
        return p[3] ** 2 * V * 2 * p[0] * math.sqrt(math.pi) * special.poch(p[1], 0.5)
    Rg, nu = p[0], p[1]
    return p[3] * (3 * math.pi) / ((1 - 5 * nu**2 + 4 * nu**4) * Rg**2) / (2 * math.pi) ** 2


# ====================================================================== msans
def _msas_imr(gfun, gname, r, p):
    """imr(r)/(2 pi t) of the C code: k0² (exp(tau (G(r)-G0)/G0 / k0²) - exp(-tau/k0²)), tau = Sigma_t t."""
    sig_t, t, lam = p[3], p[4], p[5]
    k02 = (2 * math.pi / lam) ** 2
    tau = sig_t * t
    g = gfun(r, p) / _gz_norm(gname, p)
    return k02 * (np.exp(tau * g / k02) - math.exp(-tau / k02)) / (2 * math.pi * t)


_GL20 = np.polynomial.legendre.leggauss(20)


def _hankel_nodes(rmax, h):
    t, w = _GL20
    first = min(h, rmax)
    edges = [0.0] + [first * 10.0**-j for j in range(12, 0, -1)] + list(np.arange(first, rmax, h)) + [rmax]
    edges = np.unique(np.clip(np.array(edges), 0.0, rmax))
    a, b = edges[:-1], edges[1:]
    xs = (0.5 * (b - a)[:, None] * t[None, :] + 0.5 * (b + a)[:, None]).ravel()
    ws = (0.5 * (b - a)[:, None] * w[None, :]).ravel()
    return xs, ws


def _hankel_compact(f_r, q, rmax, n=None, scale=None):
    """int_0^rmax f(r) J0(q r) r dr: Gauss-Legendre panels (20 points) no wider than a quarter period of J0 and
    than scale/2, graded geometrically towards r = 0 (f may have a weak singularity there).

    2026-12-22: the q values are grouped in octaves; every group shares the node set of its largest q (f is
    evaluated once per group instead of once per q) and its transforms are one matrix product."""
    q = np.atleast_1d(np.asarray(q, float))
    scale = rmax / 8.0 if scale is None else scale
    flat = q.ravel()
    out = np.empty(flat.size)
    order = np.argsort(flat)
    i = 0
    while i < order.size:
        q0 = flat[order[i]]
        j = i + 1
        while j < order.size and flat[order[j]] <= max(2.0 * q0, 0.0) and q0 > 0:
            j += 1
        if q0 <= 0:
            j = i + 1
        idx = order[i:j]
        qg = float(flat[idx].max())
        h = min(scale / 2.0, math.pi / (2.0 * qg) if qg > 0 else scale / 2.0)
        xs, ws = _hankel_nodes(rmax, h)
        fx = ws * f_r(xs) * xs
        step = max(1, int(4e6 // max(xs.size, 1)))
        for k in range(0, idx.size, step):
            sel = idx[k:k + step]
            out[sel] = special.j0(flat[sel, None] * xs[None, :]) @ fx
        i = j
    return out.reshape(q.shape)


def _msas_spheres(q, p):
    R = p[0]
    pg = np.array([R, 0, 0, p[3]], float)
    f = lambda r: _msas_imr(gz_sphere, "sphere", r, np.r_[pg, p[4:6]])
    return _hankel_compact(f, q, 2 * R, scale=R)


def _lognorm_range(mu, sigma, dim=4):
    a2 = abs(sigma)
    X0 = abs(mu) * math.exp(-a2 * a2 * (1.0 - 2.0 * dim))
    Xn = abs(mu) * math.exp(-a2 * a2 * (1.0 - 2.0 * dim) + math.sqrt(2.0 * a2 * a2 * math.log(100.0 / 0.1)))
    lo, hi = 0.0, Xn
    if (Xn - X0) < X0:
        lo = 2.0 * X0 - Xn
    return lo, hi


def _msas_polydisp(q, p):
    mu, sigma = p[0], p[1]
    lo, hi = _lognorm_range(mu, sigma)
    t, w = np.polynomial.legendre.leggauss(64)
    edges = np.linspace(lo, hi, 33)
    R = (0.5 * (edges[1:] - edges[:-1])[:, None] * t[None, :] + 0.5 * (edges[1:] + edges[:-1])[:, None]).ravel()
    W = (0.5 * (edges[1:] - edges[:-1])[:, None] * w[None, :]).ravel()
    ln = np.where(R > 0, 1.0 / (math.sqrt(2 * math.pi) * sigma * np.maximum(R, 1e-300))
                  * np.exp(-np.log(np.maximum(R, 1e-300) / mu) ** 2 / (2 * sigma * sigma)), 0.0)  # fmt: skip
    eta = p[3]
    g0 = 2 * math.pi * R**4 * eta * eta
    norm = np.sum(W * ln * g0)
    sig_t, tt, lam = p[3], p[4], p[5]
    k02 = (2 * math.pi / lam) ** 2
    tau = sig_t * tt

    wl = W * ln

    def f(r):
        r = np.asarray(r, float)
        out = np.zeros_like(r)
        inside = np.nonzero(r <= 2 * hi)[0]
        step = max(1, int(2e6 // max(R.size, 1)))           # blocks of r x R (vectorised, was a loop over r)
        for i in range(0, inside.size, step):
            idx = inside[i:i + step]
            out[idx] = _gz_sphere_mat(r[idx], R, eta) @ wl
        g = out / norm
        return np.where(r > 2 * hi, 0.0, k02 * (np.exp(tau * g / k02) - math.exp(-tau / k02)) / (2 * math.pi * tt))

    return _hankel_compact(f, q, 2 * hi, scale=mu)


def _gz_sphere_mat(z, R, eta):
    """gz_sphere for an array of z (rows) and radii R (columns); the same expression as :func:`_gz_sphere_vec`."""
    z = np.asarray(z, float)[:, None]
    R = np.asarray(R, float)[None, :]
    G0 = 2 * math.pi * R**4 * eta * eta
    Rs = np.where(R > 0, R, 1.0)
    xi = np.clip(z / (2 * Rs), 1e-300, 1.0)
    x2 = xi * xi
    sq = np.sqrt(np.maximum(1 - x2, 0.0))
    Gz = math.pi * R**4 * eta * eta * (sq * (2 + x2) + x2 * (4 - x2) * np.log(xi / (1 + sq)))
    out = np.where(z > 2 * R, -G0, Gz - G0)
    return np.where(z == 0, 0.0, out)


def _gz_sphere_vec(z, R, eta):
    """gz_sphere at fixed z for an array of radii R."""
    R = np.asarray(R, float)
    G0 = 2 * math.pi * R**4 * eta * eta
    if z == 0:
        return np.zeros_like(R)
    Rs = np.where(R > 0, R, 1.0)
    xi = np.clip(z / (2 * Rs), 1e-300, 1.0)
    x2 = xi * xi
    sq = np.sqrt(np.maximum(1 - x2, 0.0))
    Gz = math.pi * R**4 * eta * eta * (sq * (2 + x2) + x2 * (4 - x2) * np.log(xi / (1 + sq)))
    return np.where(z > 2 * R, -G0, Gz - G0)


def _msas_inf(gfun, gname, q, p, scale):
    """Hankel transform over [0, inf) of an integrand that decays like G(z) (finite effective range)."""
    sig_t, t, lam = p[3], p[4], p[5]
    k02 = (2 * math.pi / lam) ** 2
    tau = sig_t * t
    pg = np.array([p[0], p[1], 0.0, p[3]], float)
    G0 = _gz_norm(gname, pg)
    # range: until |G(z)/G0| < 1e-15 (2026-12-22: was 1e-17, below the rounding floor ~1.1e-16 of g, so the loop ran to
    # the cap 1e4 scale and the transform used ~1000x more nodes than needed; the omitted tail is < 1e-15 relative)
    rmax = scale
    while True:
        g = gfun(np.array([rmax]), pg)[0] / G0 + 1.0
        if abs(g) < 1e-15 or rmax > 1e4 * scale:
            break
        rmax *= 1.5
    f = lambda r: k02 * (np.exp(tau * (gfun(r, pg) / G0) / k02) - math.exp(-tau / k02)) / (2 * math.pi * t)
    return _hankel_compact(f, q, rmax, scale=scale)


def _msas_gdab(q, p):
    return _msas_inf(gz_generalized_dab, "gdab", q, p, p[0])


def _msas_ggc(q, p):
    return _msas_inf(gz_ggc, "ggc", q, p, p[0])


# ====================================================================== specs
def _simple(name, f, pars, smp, src, rtol=1e-10, notes="", label="", group="", **kw):
    d = make_spec(name, f, pars, smp, source=_SRC + src, rtol=rtol, notes=notes, label=label, group=group, **kw)
    return d


def _other_specs():
    S = []
    S.append(_simple("ff_c_r__for_spin_misalignment", _cr_spin, ["K", "Hi", "l_H", "R"],
                     {0: (0.5, 2.0, "lin"), 1: (0.5, 2.0, "lin"), 2: (2.0, 20.0, "log"), 3: (2.0, 20.0, "log")},
                     "magnetic_correlation/sasfit_ff_c_r__for_spin_misalignment.c", rtol=1e-9, group="magnetic",
                     notes="x = r; closed forms of the C code (cancellation near r = 0 handled by the C series)",
                     reduced=lambda r, p: r / abs(p[3]), reduced_label="r/R"))
    S.append(_simple("ff_i_q__for_spin_misalignment", _iq_spin, ["K", "Hi", "l_H", "R"],
                     {0: (0.5, 2.0, "lin"), 1: (0.5, 2.0, "lin"), 2: (2.0, 20.0, "log"), 3: (2.0, 20.0, "log")},
                     "magnetic_correlation/sasfit_ff_i_q__for_spin_misalignment.c", rtol=1e-12, group="magnetic",
                     reduced=lambda q, p: q * abs(p[3])))
    S.append(_simple("ff_miesphere", _miesphere, ["R", "lam_sol", "m_re", "m_im", "pol"],
                     {0: (50.0, 500.0, "log"), 1: (400.0, 700.0, "lin"), 2: (1.05, 1.6, "lin"), 3: (0.0, 0.1, "lin"),
                      4: (-1.0, 1.0, "lin")}, "mie/sasfit_ff_miesphere.c", rtol=1e-4, group="mie",
                     notes="Mie (light) scattering |S1|², |S2|² (Bohren-Huffman); C single precision (MIEV0, f2c)",
                     reduced=lambda q, p: q * p[0]))
    S.append(_simple("ff_mieshell", _mieshell, ["R", "dR", "lam_sol", "mc_re", "mc_im", "ms_re", "ms_im", "pol"],
                     {0: (50.0, 300.0, "log"), 1: (10.0, 100.0, "lin"), 2: (400.0, 700.0, "lin"), 3: (1.05, 1.6, "lin"),
                      4: (-0.05, 0.0, "lin"), 5: (1.05, 1.6, "lin"), 6: (-0.05, 0.0, "lin"), 7: (-1.0, 1.0, "lin")},
                     "mie/sasfit_ff_mieshell.c", rtol=1e-4, group="mie",
                     notes="coated sphere (Bohren-Huffman BHCOAT); C: DMiLay (Toon & Ackerman, f2c, single precision)",
                     reduced=lambda q, p: q * (p[0] + p[1])))
    msp = {3: (0.001, 0.05, "log"), 4: (0.1, 2.0, "lin"), 5: (4.0, 12.0, "lin")}
    S.append(_simple("ff_msas_spheres", _msas_spheres, ["R", "dummy", "dummy", "Sigma_t", "t", "lambda"],
                     {0: (100.0, 2000.0, "log"), **msp}, "msans/sasfit_ff_msas_spheres.c", rtol=1e-8, group="msans",
                     c_integrates=True, reduced=lambda q, p: q * p[0]))
    S.append(_simple("ff_msas_polydisp_spheres", _msas_polydisp, ["mu", "sigma", "dummy", "Sigma_t", "t", "lambda"],
                     {0: (100.0, 1000.0, "log"), 1: (0.05, 0.3, "lin"), **msp}, "msans/sasfit_ff_msas_polydisp_spheres.c",
                     rtol=1e-6, group="msans", c_integrates=True, reduced=lambda q, p: q * p[0],
                     notes="log-normal radii on the range of find_LogNorm_int_range(4, mu, sigma) as in C"))
    S.append(_simple("ff_msas_gdab", _msas_gdab, ["xi", "H", "dummy", "Sigma_t", "t", "lambda"],
                     {0: (100.0, 1000.0, "log"), 1: (0.1, 1.2, "lin"), **msp}, "msans/sasfit_ff_msas_gdab.c",
                     rtol=1e-6, group="msans", c_integrates=True, reduced=lambda q, p: q * p[0]))
    S.append(_simple("ff_msas_ggc", _msas_ggc, ["Rg", "nu", "dummy", "Sigma_t", "t", "lambda"],
                     {0: (100.0, 1000.0, "log"), 1: (0.3, 0.45, "lin"), **msp}, "msans/sasfit_ff_msas_ggc.c",
                     rtol=3e-3, notes="C: G(z) - G(0) of gz_ggc cancels at small z (gsl_sf_gamma_inc), ~1e-3 in I(q)", group="msans", c_integrates=True, reduced=lambda q, p: q * p[0]))
    S.append(_simple("ff_gz_sphere", gz_sphere, ["R", "dummy", "dummy", "eta"],
                     {0: (10.0, 200.0, "log"), 3: (0.5, 2.0, "lin")}, "sesans/sasfit_ff_gz_sphere.c", rtol=1e-12,
                     group="sesans", notes="x = spin-echo length z; G(z) - G(0)", reduced=lambda z, p: z / p[0],
                     reduced_label="z/R"))
    S.append(_simple("ff_gz_dab", gz_dab, ["xi", "dummy", "dummy", "eta"],
                     {0: (10.0, 200.0, "log"), 3: (0.5, 2.0, "lin")}, "sesans/sasfit_ff_gz_dab.c", rtol=1e-12,
                     group="sesans", notes="x = z; G(z) - G(0)", reduced=lambda z, p: z / p[0], reduced_label="z/xi"))
    S.append(_simple("ff_gz_generalized_dab", gz_generalized_dab, ["a", "H", "dummy", "eta"],
                     {0: (10.0, 200.0, "log"), 1: (0.1, 1.3, "lin"), 3: (0.5, 2.0, "lin")},
                     "sesans/sasfit_ff_gz_generalized_dab.c", rtol=1e-9, group="sesans", notes="x = z; G(z) - G(0)",
                     reduced=lambda z, p: z / p[0], reduced_label="z/a"))
    S.append(_simple("ff_gz_ggc", gz_ggc, ["Rg", "nu", "dummy", "beta^2"],
                     {0: (10.0, 200.0, "log"), 1: (0.3, 0.45, "lin"), 3: (0.5, 2.0, "lin")},
                     "sesans/sasfit_ff_gz_ggc.c", rtol=1e-4, group="sesans",
                     notes="x = z; G(z) - G(0); C cancels for z << Rg (gsl_sf_gamma_inc with a < 0), the port agrees with mpmath",
                     reduced=lambda z, p: z / p[0], reduced_label="z/Rg"))
    return S


SPECS = _ff_specs() + _lp_specs() + _other_specs()
