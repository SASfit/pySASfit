"""Models of Jscatter (R. Biehl, https://jscatter.de) that SASfit has no counterpart for: polymers, micelles with a
polymer corona and the weak polyelectrolyte (2026-12-23).

Python-only ports (no SASfit C plugin, ``c_reference=False``), written from the literature; Jscatter 1.9 serves as
regression reference in ``tests/studio/test_jscatter_models.py``. Where Jscatter deviates from the literature, the
port follows the literature and the sheet says how to convert (see the notes of each spec):

* ``ff_js_linear_chain_orz``: p = [N, l, cos_theta, I0], Gaussian bead chain with freely-rotating-chain bond
  correlations <l_i.l_j> = l^2 g^|i-j| (g = cos_theta), I = I0 S(q)/N^2, S = Σ_ij exp(-q^2 <r_ij^2>/6) (exact sum,
  no truncation of the correlations). Jscatter's linearChainORZ omits the 1/6: its I(q) equals this one at q sqrt 6.
* ``ff_js_star_orz``: p = [f, n, l, cos_theta, I0], f arms of n beads on a central bead; bonds of different arms
  <l_a,k . l_b,m> = -l^2 g^(k+m-1)/(f-1) (Guenza & Perico 1993, a = 1/(1-f); k, m counted from the centre), so that
  f = 2 is the linear chain of 2n+1 beads. Jscatter's multiArmStarORZ uses +g^(k+m-2)/(f-1) (agrees for g = 0).
* ``ff_js_ring_orz``: p = [N, l, I0], Gaussian ring <r^2(n)> = l^2 n (N-n)/N.
* ``ff_js_alternating_copolymer``: p = [N, n_a, n_b, b_a, b_b, l_a, l_b, nu_a, nu_b], (AB)... chain of N blocks
  (Hammouda 1993), absolute: I(0) = (N_a n_a b_a + N_b n_b b_b)^2.
* ``ff_js_polymer_cor_length``: p = [xi, m, I0], I0/(1 + (q xi)^m).
* ``ff_js_core_shell_gaussian_corona``: p = [R_c, R_s, N_agg, N_mon, V_mon, a, nu, eta_core, eta_shell, eta_coil,
  eta_solv, d, mode], core-shell sphere with N_agg chains (Pedersen & Gerstenberg 1996; chains with Flory exponent
  nu); mode 0: amplitude of a chain about its grafted end at R_s + d Rg, mode 1: Jscatter's sqrt(P) about a chain
  centre at R_s + d Rg. Chain volume N_mon V_mon (Jscatter: N_agg V_mon).
* ``ff_js_flowerlike_micelle``: p = [R, N_ring, N_mon, V_mon, a, nu, eta_sphere, eta_ring, eta_solv, d, mode], sphere
  with N_ring loops (both ends on the surface); mode 0: amplitude of a loop about its anchor = ring form factor,
  mode 1: Jscatter's sqrt(P_ring) about the loop centre.
* ``ff_js_weak_polyelectrolyte``: p = [c_p, l, f, c_s, h, eps_r, T, Delta_eta, V_mon], Borue & Erukhimovich (1988)
  RPA scattering of a semidilute weakly charged polyelectrolyte; q in nm^-1 (Bjerrum length in nm).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import constants, special

from .common import make_spec
from .quadrature import integrate_01

__all__ = ["SPECS"]

SPECS = []
_JS = "Jscatter"
_MENU = "menu:Jscatter models/"
_SRC = ""  # no C source: Python-only models


def _add(name, f, pars, sample, *, sub, label, notes="", amplitude=None, volume=None, rtol=1e-9, reduced=None,
         reduced_label="q Rg"):  # fmt: skip
    d = make_spec(name, f, pars, sample, amplitude=amplitude, volume=volume, rtol=rtol, source=_SRC, notes=notes,
                  label=label, group=_MENU + sub, c_reference=False, reduced=reduced, reduced_label=reduced_label)  # fmt: skip
    d["origin"] = _JS
    SPECS.append(d)


def _count(x, name, lo=1):
    n = round(float(x))
    if n < lo:
        raise ValueError(f"{name} must be >= {lo}")
    return n


# ------------------------------------------------------------------------------------- Gaussian bead chains (ORZ)
def frc_r2(n, g):
    """<r^2>/l^2 between beads n bonds apart in a freely rotating chain, <l_i.l_j> = l^2 g^|i-j| (|g| < 1)."""
    n = np.asarray(n, float)
    if g == 0.0:
        return n
    return n * (1.0 + g) / (1.0 - g) - 2.0 * g * (1.0 - g**n) / (1.0 - g) ** 2


def _gauss_sum(q, r2, w):
    """Σ_k w_k exp(-q^2 r2_k / 6) for all q (chunked over q)."""
    q = np.asarray(q, float)
    out = np.empty(q.shape)
    qf, of = q.ravel(), out.reshape(-1)
    step = max(1, 4_000_000 // max(r2.size, 1))
    for i in range(0, qf.size, step):
        qq = qf[i : i + step, None]
        of[i : i + step] = np.exp(-(qq * qq) * r2[None, :] / 6.0) @ w
    return out


def linear_chain_S(q, N, l, g):
    """Σ_ij exp(-q^2 <r_ij^2>/6) of a chain of N beads (S(0) = N^2)."""
    n = np.arange(N)
    w = np.where(n == 0, float(N), 2.0 * (N - n))
    return _gauss_sum(q, l * l * frc_r2(n, g), w)


def _orz_lin(q, p):
    N, l, g, I0 = _count(p[0], "N"), float(p[1]), float(p[2]), float(p[3])
    return I0 * linear_chain_S(q, N, l, g) / float(N * N)


def star_S(q, f, n, l, g):
    """Σ_ij exp(-q^2 <r_ij^2>/6) of a star of f arms with n beads each on a central bead (S(0) = (fn+1)^2)."""
    i = np.arange(1, n + 1)
    r2 = l * l * frc_r2(i, g)
    to_centre = _gauss_sum(q, r2, np.ones(n))
    d = np.arange(n)
    same = _gauss_sum(q, l * l * frc_r2(d, g), np.where(d == 0, float(n), 2.0 * (n - d)))
    out = 1.0 + 2.0 * f * to_centre + f * same
    if f > 1:
        h = (1.0 - g**i) / (1.0 - g) if g != 0.0 else np.zeros(n)
        cross = (r2[:, None] + r2[None, :] + 2.0 * l * l * g / (f - 1) * h[:, None] * h[None, :]).ravel()
        out = out + f * (f - 1) * _gauss_sum(q, cross, np.ones(cross.size))
    return out


def _orz_star(q, p):
    f, n, l, g, I0 = _count(p[0], "f"), _count(p[1], "n"), float(p[2]), float(p[3]), float(p[4])
    N = f * n + 1
    return I0 * star_S(q, f, n, l, g) / float(N * N)


def ring_S(q, N, l):
    n = np.arange(N)
    return _gauss_sum(q, l * l * n * (N - n) / N, np.full(N, float(N)))


def _orz_ring(q, p):
    N, l, I0 = _count(p[0], "N", 3), float(p[1]), float(p[2])
    return I0 * ring_S(q, N, l) / float(N * N)


def orz_rg2(kind, p):
    """Radius of gyration squared of the bead chain, star or ring (for the sheets and tests)."""
    if kind == "ring":
        N, l = _count(p[0], "N", 3), float(p[1])
        return l * l * (N * N - 1) / (12.0 * N)
    if kind == "lin":
        N, l, g = _count(p[0], "N"), float(p[1]), float(p[2])
        n = np.arange(1, N)
        return float(l * l * np.sum((N - n) * frc_r2(n, g)) / (N * N))
    f, n, l, g = _count(p[0], "f"), _count(p[1], "n"), float(p[2]), float(p[3])
    N = f * n + 1
    i = np.arange(1, n + 1)
    r2 = frc_r2(i, g)
    d = np.arange(1, n)
    tot = f * np.sum(r2) + f * np.sum((n - d) * frc_r2(d, g))
    if f > 1:
        h = (1.0 - g**i) / (1.0 - g) if g != 0.0 else np.zeros(n)
        tot += 0.5 * f * (f - 1) * np.sum(r2[:, None] + r2[None, :] + 2.0 * g / (f - 1) * h[:, None] * h[None, :])
    return float(l * l * tot / (N * N))


_add("ff_js_linear_chain_orz", _orz_lin, ["N", "l", "cos_theta", "I0"],
     {0: (5, 80, "lin"), 1: (0.2, 2.0, "lin"), 2: (0.0, 0.8, "lin")}, sub="Polymers",
     label="Linear bead chain (FRC, ORZ statics)",
     notes="Gaussian bead chain with freely rotating chain correlations; I(0) = I0. Jscatter linearChainORZ(q) "
           "equals this function at q*sqrt(6) (Jscatter omits the 1/6 in the Gaussian).",
     reduced=lambda q, p: q * math.sqrt(orz_rg2("lin", p)))  # fmt: skip
_add("ff_js_star_orz", _orz_star, ["f", "n", "l", "cos_theta", "I0"],
     {0: (2, 8, "lin"), 1: (2, 30, "lin"), 2: (0.2, 2.0, "lin"), 3: (0.0, 0.8, "lin")}, sub="Polymers",
     label="Star of bead chains (FRC, ORZ statics)",
     notes="f arms of n beads on a central bead; inter-arm bond correlations -g^(k+m-1)/(f-1) (Guenza & Perico 1993). "
           "Jscatter multiArmStarORZ(q) equals this function at q*sqrt(6) for cos_theta = 0 only.",
     reduced=lambda q, p: q * math.sqrt(orz_rg2("star", p)))  # fmt: skip
_add("ff_js_ring_orz", _orz_ring, ["N", "l", "I0"], {0: (3, 80, "lin"), 1: (0.2, 2.0, "lin")}, sub="Polymers",
     label="Ring of beads (Gaussian, ORZ statics)",
     notes="Gaussian ring of N beads, <r^2(n)> = l^2 n(N-n)/N; Jscatter ringORZ(q) equals this function at q*sqrt(6).",
     reduced=lambda q, p: q * math.sqrt(orz_rg2("ring", p)))  # fmt: skip


# ------------------------------------------------------------------------------- alternating copolymer (Hammouda)
def _alt_copolymer(q, p):
    N = _count(p[0], "N")
    na, nb = _count(p[1], "n_a"), _count(p[2], "n_b")
    ba, bb, la, lb, nua, nub = (float(v) for v in p[3:9])
    q = np.asarray(q, float)
    aa, ab = (q * la) ** 2 / 6.0, (q * lb) ** 2 / 6.0

    def E(a, n, nu):  # Hammouda eq. 2.13: across a whole block
        return np.exp(-a * (n - 1) ** (2.0 * nu))

    def F(a, n, nu):  # eq. 2.14: from a monomer to the block end
        i = np.arange(n, dtype=float)
        return np.exp(-a[..., None] * i ** (2.0 * nu)).mean(-1)

    def P(a, n, nu):  # eq. 2.15: within a block
        d = np.arange(n, dtype=float)
        w = np.where(d == 0, float(n), 2.0 * (n - d)) / float(n * n)
        return np.exp(-a[..., None] * d ** (2.0 * nu)) @ w

    Na = (N + 1) // 2  # A blocks first (and last for odd N)
    Nb = N // 2
    Ea, Eb, Fa, Fb = E(aa, na, nua), E(ab, nb, nub), F(aa, na, nua), F(ab, nb, nub)
    S = Na * (ba * na) ** 2 * P(aa, na, nua) + Nb * (bb * nb) ** 2 * P(ab, nb, nub)  # eq. 3.10

    # eq. 3.11: same-type blocks k apart
    k = np.arange(1, Na, dtype=float)
    if k.size:
        S = S + 2.0 * (ba * na) ** 2 * Fa**2 * ((Na - k) * Ea[..., None] ** (k - 1) * Eb[..., None] ** k).sum(-1)
    k = np.arange(1, Nb, dtype=float)
    if k.size:
        S = S + 2.0 * (bb * nb) ** 2 * Fb**2 * ((Nb - k) * Ea[..., None] ** k * Eb[..., None] ** (k - 1)).sum(-1)
    # eq. 3.13: A-B pairs, k - 1 blocks of each type between them
    k = np.arange(1, Na + 1, dtype=float)
    cnt = np.clip(Na - k, 0.0, None) + np.clip(Nb - k + 1.0, 0.0, None)
    S = S + 2.0 * ba * bb * na * nb * Fa * Fb * (cnt * (Ea * Eb)[..., None] ** (k - 1)).sum(-1)
    return S


_add("ff_js_alternating_copolymer", _alt_copolymer, ["N", "n_a", "n_b", "b_a", "b_b", "l_a", "l_b", "nu_a", "nu_b"],
     {0: (1, 20, "lin"), 1: (2, 40, "lin"), 2: (2, 40, "lin"), 3: (0.5, 2.0, "lin"), 4: (-1.0, 2.0, "lin"),
      5: (0.1, 1.0, "lin"), 6: (0.1, 1.0, "lin"), 7: (0.35, 0.6, "lin"), 8: (0.35, 0.6, "lin")}, sub="Polymers",
     label="Alternating (AB)n copolymer (Hammouda)",
     notes="Absolute scale: I(0) = (N_a n_a b_a + N_b n_b b_b)^2 per chain. Identical to Jscatter alternatingCoPolymer.")  # fmt: skip


def _cor_length(q, p):
    xi, m, I0 = (float(v) for v in p[:3])
    return I0 / (1.0 + np.abs(np.asarray(q, float) * xi) ** m)


_add("ff_js_polymer_cor_length", _cor_length, ["xi", "m", "I0"], {0: (0.5, 20.0, "log"), 1: (1.0, 4.0, "lin")},
     sub="Polymers", label="Polymer correlation length (generalized Lorentzian)",
     notes="I0/(1 + (q xi)^m); m = 2 is the Ornstein-Zernike Lorentzian (ff_ornstein_zernike).",
     reduced=lambda q, p: q * p[0], reduced_label="q ξ")  # fmt: skip


# ------------------------------------------------------------------------------------------- chains with exponent ν
def _series(x, coef, kmax=12):
    """Σ_k (-x)^k / k! * coef(k) for small x."""
    out = np.zeros(np.shape(x))
    term = np.ones(np.shape(x))
    for k in range(kmax):
        out = out + term * coef(k)
        term = term * (-x) / (k + 1)
    return out


def _lower_gamma(a, x):
    return special.gammainc(a, x) * special.gamma(a)


def chain_P(x, nu):
    """Form factor 2∫_0^1 (1-t) exp(-x t^(2ν)) dt of a chain with <r^2(n)> ∝ n^(2ν), x = q^2 a^2 N^(2ν)/6."""
    x = np.asarray(x, float)
    small = x < 1e-3
    xs = np.where(small, 1.0, x)
    big = (_lower_gamma(1.0 / (2 * nu), xs) / xs ** (1.0 / (2 * nu)) - _lower_gamma(1.0 / nu, xs) / xs ** (1.0 / nu)) / nu
    return np.where(small, _series(x, lambda k: 2.0 / ((2 * nu * k + 1) * (2 * nu * k + 2))), big)


def chain_psi(x, nu):
    """Amplitude ∫_0^1 exp(-x t^(2ν)) dt of a chain about one of its ends (Pedersen & Gerstenberg 1996)."""
    x = np.asarray(x, float)
    small = x < 1e-3
    xs = np.where(small, 1.0, x)
    big = _lower_gamma(1.0 / (2 * nu), xs) / (2 * nu * xs ** (1.0 / (2 * nu)))
    return np.where(small, _series(x, lambda k: 1.0 / (2 * nu * k + 1)), big)


def ring_P(x, nu):
    """∫_0^1 exp(-x (t(1-t))^(2ν)) dt: form factor of a ring with <r^2> = a^2 (N t(1-t))^(2ν), and amplitude of the
    ring about one of its monomers (both the same by the symmetry of the ring)."""
    x = np.asarray(x, float)
    return integrate_01(lambda t, tc: np.exp(-x[..., None] * (t * tc) ** (2.0 * nu)))


def _sphere_amp(q, R):
    x = np.asarray(q, float) * R
    small = np.abs(x) < 1e-3
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x * x / 10.0, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)


def _sinc(x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-4
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x * x / 6.0, np.sin(xs) / xs)


def coil_rg(a, N, nu):
    return a * N**nu / math.sqrt((2 * nu + 1) * (2 * nu + 2))


def ring_rg(a, N, nu):
    return math.sqrt(0.5 * a * a * N ** (2 * nu) * special.beta(2 * nu + 1, 2 * nu + 1))


def _corona_terms(q, A0, Fc, P, psi, Nc, Rd):
    s = _sinc(np.asarray(q, float) * Rd)
    return A0**2 + Nc * Fc**2 * P + 2.0 * Nc * A0 * Fc * psi * s + Nc * (Nc - 1.0) * Fc**2 * (psi * s) ** 2


def _cs_corona_parts(q, p):
    Rc, Rs, Nc, Nm, Vm, a, nu, ec, es, ech, esol, d, mode = (float(v) for v in p[:13])
    if not 0.0 < nu < 1.0:
        raise ValueError("nu must be in (0, 1)")
    if Rs < Rc:
        raise ValueError("R_s >= R_c required")
    q = np.asarray(q, float)
    A0 = (4.0 * math.pi / 3.0) * ((ec - es) * Rc**3 * _sphere_amp(q, Rc) + (es - esol) * Rs**3 * _sphere_amp(q, Rs))
    rg = coil_rg(a, Nm, nu)
    x = (q * a) ** 2 * Nm ** (2 * nu) / 6.0
    P = chain_P(x, nu)
    psi = np.sqrt(P) if round(mode) == 1 else chain_psi(x, nu)
    return A0, Nm * Vm * (ech - esol), P, psi, Nc, Rs + d * rg


def _cs_corona(q, p):
    return _corona_terms(q, *_cs_corona_parts(q, p))


def _cs_corona_f(q, p):
    A0, Fc, _P, psi, Nc, Rd = _cs_corona_parts(q, p)
    return A0 + Nc * Fc * psi * _sinc(np.asarray(q, float) * Rd)


_CS_PARS = ["R_c", "R_s", "N_agg", "N_mon", "V_mon", "a", "nu", "eta_core", "eta_shell", "eta_coil", "eta_solv", "d",
            "mode"]  # fmt: skip
_add("ff_js_core_shell_gaussian_corona", _cs_corona, _CS_PARS,
     {0: (2.0, 10.0, "lin"), 1: (10.0, 14.0, "lin"), 2: (5, 60, "lin"), 3: (20, 200, "lin"), 4: (0.05, 0.2, "lin"),
      5: (0.3, 0.6, "lin"), 6: (0.4, 0.6, "lin"), 7: (1.0, 3.0, "lin"), 8: (0.0, 2.0, "lin"), 9: (0.5, 1.5, "lin"),
      10: (0.0, 0.5, "lin"), 11: (0.5, 1.5, "lin")}, amplitude=_cs_corona_f, sub="Micelles",
     label="Core-shell sphere with polymer corona",
     notes="mode 0: chain amplitude about its grafted end (Pedersen-Gerstenberg), mode 1: sqrt(P) about a chain "
           "centre (Jscatter sphereCoreShellGaussianCorona). Chain volume N_mon*V_mon (Jscatter: N_agg*V_mon).")  # fmt: skip


def _flower_parts(q, p):
    R, Nr, Nm, Vm, a, nu, es, er, esol, d, mode = (float(v) for v in p[:11])
    if not 0.0 < nu < 1.0:
        raise ValueError("nu must be in (0, 1)")
    q = np.asarray(q, float)
    A0 = (4.0 * math.pi / 3.0) * R**3 * (es - esol) * _sphere_amp(q, R)
    x = (q * a) ** 2 * Nm ** (2 * nu) / 6.0
    P = ring_P(x, nu)
    psi = np.sqrt(P) if round(mode) == 1 else P
    return A0, Nm * Vm * (er - esol), P, psi, Nr, R + d * ring_rg(a, Nm, nu)


def _flower(q, p):
    return _corona_terms(q, *_flower_parts(q, p))


def _flower_f(q, p):
    A0, Fc, _P, psi, Nc, Rd = _flower_parts(q, p)
    return A0 + Nc * Fc * psi * _sinc(np.asarray(q, float) * Rd)


_add("ff_js_flowerlike_micelle", _flower, ["R", "N_ring", "N_mon", "V_mon", "a", "nu", "eta_sphere", "eta_ring",
                                           "eta_solv", "d", "mode"],
     {0: (2.0, 10.0, "lin"), 1: (5, 60, "lin"), 2: (20, 200, "lin"), 3: (0.05, 0.2, "lin"), 4: (0.3, 0.6, "lin"),
      5: (0.4, 0.6, "lin"), 6: (1.0, 3.0, "lin"), 7: (0.5, 1.5, "lin"), 8: (0.0, 0.5, "lin"), 9: (0.0, 1.5, "lin")},
     amplitude=_flower_f, sub="Micelles", label="Flower-like micelle (sphere with polymer loops)",
     notes="mode 0: loop amplitude about its anchor = ring form factor, mode 1: sqrt(P_ring) about the loop centre "
           "(Jscatter flowerlikeMicelle). Ring statistics <r^2> = a^2 (N t(1-t))^(2nu); for nu = 1/2 identical to "
           "Jscatter's ringPolymer.")  # fmt: skip


# -------------------------------------------------------------------------- weak polyelectrolyte (Borue-Erukhimovich)
_NA_NM3 = constants.N_A / 1e24  # mol/l -> 1/nm^3


def bjerrum_length(eps_r, T):
    """Bjerrum length e^2/(4π ε_r ε_0 k_B T) in nm."""
    return constants.e**2 / (4.0 * math.pi * eps_r * constants.epsilon_0 * constants.k * T) * 1e9


def weak_polyelectrolyte_terms(p):
    """(l_B, kappa^2, r_0^2) in nm units for p = [c_p, l, f, c_s, h, eps_r, T, ...]."""
    cp, l, f, cs, _h, eps, T = (float(v) for v in p[:7])
    f = abs(f)
    cpn, csn = cp * _NA_NM3, cs * _NA_NM3
    lb = bjerrum_length(eps, T)
    k2 = 4.0 * math.pi * lb * (2.0 * csn + f * cpn)
    r02 = l / f / math.sqrt(48.0 * math.pi * lb * cpn)
    return lb, k2, r02


def _weak_pe(q, p):
    cp, l, f, _cs, h = (float(v) for v in p[:5])
    de, V = float(p[7]), float(p[8])
    if cp <= 0 or f == 0 or l <= 0:
        raise ValueError("c_p > 0, l > 0 and f != 0 required")
    lb, k2, r02 = weak_polyelectrolyte_terms(p)
    q2 = np.asarray(q, float) ** 2
    S = (q2 + k2) / (4.0 * math.pi * lb * f * f) / (1.0 + r02 * r02 * (q2 + k2) * (q2 - 12.0 * h * cp * _NA_NM3 / l**2))
    c = de * V
    return S * c * c if c != 0.0 else S


_add("ff_js_weak_polyelectrolyte", _weak_pe, ["c_p", "l", "f", "c_s", "h", "eps_r", "T", "Delta_eta", "V_mon"],
     {0: (0.01, 0.5, "log"), 1: (0.2, 0.6, "lin"), 2: (0.05, 0.5, "lin"), 3: (1e-4, 0.05, "log"),
      4: (-0.05, 0.05, "lin"), 5: (70.0, 85.0, "lin"), 6: (280.0, 320.0, "lin"), 7: (0.5, 2.0, "lin"),
      8: (0.05, 0.2, "lin")}, sub="Polymers", label="Weak polyelectrolyte (Borue-Erukhimovich)",
     notes="q in nm^-1, c_p and c_s in mol/l, V_mon in nm^3, Delta_eta in nm^-2: I(q) in nm^-1 (x 1e7 for cm^-1). "
           "Delta_eta*V_mon = 0 returns the monomer structure factor S(q) itself. Identical to Jscatter "
           "weakPolyelectrolyte.")  # fmt: skip
