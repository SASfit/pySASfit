"""Gaussian random fields with a prescribed correlation function g(r), and the level cut.

Two generators:

``"fft"`` (default)
    Spectral synthesis on the periodic N^3 grid: the correlation g(|r|) is
    sampled on the grid (minimum-image distances), its discrete Fourier transform
    gives the power spectrum S(k) on exactly the grid wave vectors, and the field
    is IFFT( sqrt(S) * FFT(white noise) ). Cost O(N^3 log N); the field is
    periodic, so the box should be several correlation lengths wide.

``"cosine"``
    Berk's construction used by SAXSMorph: psi(r) = sqrt(2/N_w) sum cos(k_i.r + phi_i)
    with |k_i| drawn from P(k) = k^2 f(k)/(2 pi^2) (here by inverse CDF instead of
    rejection), isotropic directions and random phases. Not periodic, but cost
    O(N_w N^3) -- use a few thousand waves.

2026-12-22: the transforms use scipy.fft on all cores (was numpy.fft) and run on the GPU (CuPy) for large grids when
the preference numerics.gpu.backend allows it (see :mod:`pysasfit.core.gpu`); the random numbers are still drawn
with NumPy on the CPU, so a seed gives the same field on CPU and GPU (to rounding).
"""

from __future__ import annotations

import numpy as np

from ..core import gpu as _gpu
from .correlation import spectral_function, wavevector_distribution

__all__ = ["grid_distances", "field_fft", "field_cosine", "level_cut", "cut_level", "power_spectrum_on_grid"]


def _signed_coords(n, a, xp=None):
    xp = np if xp is None else xp
    i = xp.arange(n)
    return a * xp.where(i <= n // 2, i, i - n)


def grid_distances(n, a, xp=None):
    """Minimum-image distance of every voxel of a periodic n^3 grid (spacing a) to the origin.

    ``xp``: array module (numpy, the default, or cupy)."""
    xp = np if xp is None else xp
    x = _signed_coords(n, a, xp)
    return xp.sqrt(x[:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2)


def _ops(n):
    """CPU or GPU operations for an n^3 grid (preference numerics.gpu.backend)."""
    return _gpu.ops(_gpu.use_gpu(work=int(n) ** 3))


def power_spectrum_on_grid(r, g, n, a, o=None):
    """Power spectrum of the periodised g on the grid (rfftn layout) and the share of
    negative power that had to be set to zero (a diagnostic of the r range / box).
    With ``o`` (:func:`pysasfit.core.gpu.ops`) the spectrum stays on its device."""
    keep = o is not None
    o = o or _gpu.ops(False)
    xp = o.xp
    gg = xp.interp(grid_distances(n, a, xp), o.asarray(r, float), o.asarray(g, float), right=0.0)
    S = o.rfftn(gg).real
    neg_mask = S < 0
    neg = float(-S[neg_mask].sum() / xp.abs(S).sum()) if bool(neg_mask.any()) else 0.0
    S = xp.clip(S, 0.0, None)
    return (S if keep else o.asnumpy(S)), neg


def field_fft(r, g, n, a, rng=None, dtype=np.float32):
    """Unit-variance periodic Gaussian field on n^3 voxels (spacing a) with correlation g(r).

    Returns (field, info) with info['negative_power'] the share of negative spectral power
    that was discarded.
    """
    rng = np.random.default_rng(rng)
    o = _ops(n)
    xp = o.xp
    S, neg = power_spectrum_on_grid(r, g, n, a, o)
    w = o.rfftn(o.asarray(rng.standard_normal((n, n, n))))
    psi = o.irfftn(w * xp.sqrt(S), s=(n, n, n), axes=(0, 1, 2))
    psi -= psi.mean()
    psi /= psi.std()
    return o.asnumpy(psi.astype(dtype)), {"negative_power": neg, "device": o.name}


def field_cosine(r, g, n, a, n_waves=2000, rng=None, k=None, dtype=np.float32, chunk=64, progress=None):
    """Berk's random-wave field on an n^3 grid (not periodic). Returns (field, info)."""
    rng = np.random.default_rng(rng)
    if k is None:
        k = np.linspace(0, np.pi / a * 2, 4000)[1:]
    P = wavevector_distribution(k, spectral_function(r, g, k))
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (P[1:] + P[:-1]) * np.diff(k))])
    if cdf[-1] <= 0:
        raise ValueError("spectral function has no positive weight")
    kmag = np.interp(rng.random(n_waves) * cdf[-1], cdf, np.concatenate([[k[0]], k[1:]]))
    cz = rng.uniform(-1, 1, n_waves)
    ph = rng.uniform(0, 2 * np.pi, n_waves)
    st = np.sqrt(1 - cz ** 2)
    kv = kmag[:, None] * np.column_stack([st * np.cos(ph), st * np.sin(ph), cz])
    phase = rng.uniform(0, 2 * np.pi, n_waves)
    o = _ops(n)
    xp = o.xp
    x = o.asarray(a * np.arange(n))
    kv, phase = o.asarray(kv), o.asarray(phase)
    psi = xp.zeros((n, n, n), xp.complex128)
    for i0 in range(0, n_waves, chunk):
        sl = slice(i0, i0 + chunk)
        ex = xp.exp(1j * (kv[sl, 0:1] * x + phase[sl, None]))    # (c, n)
        ey = xp.exp(1j * kv[sl, 1:2] * x)
        ez = xp.exp(1j * kv[sl, 2:3] * x)
        psi += xp.einsum("ci,cj,ck->ijk", ex, ey, ez, optimize=True)
        if progress is not None:
            progress(min(1.0, (i0 + chunk) / n_waves))
    out = float(np.sqrt(2.0 / n_waves)) * psi.real
    out -= out.mean()
    out /= out.std()
    return o.asnumpy(out.astype(dtype)), {"n_waves": n_waves, "fraction_beyond_nyquist":
                                          float(np.mean(kmag > np.pi / a)), "device": o.name}


def cut_level(psi, porosity, mode="quantile", alpha=None):
    """Level of the cut: the empirical (1 - porosity) quantile of psi, or alpha."""
    if mode == "alpha":
        if alpha is None:
            from scipy.special import erfcinv
            alpha = np.sqrt(2.0) * erfcinv(2.0 * porosity)
        return float(alpha)
    return float(np.quantile(psi, 1.0 - porosity))


def level_cut(psi, porosity, mode="quantile", alpha=None):
    """Binary matrix, True = phase 2 ('pore', volume fraction ``porosity``).

    mode 'quantile' cuts at the empirical quantile, so the voxel fraction equals the
    porosity exactly; 'alpha' cuts at the theoretical level alpha (fraction fluctuates).
    """
    return psi > cut_level(psi, porosity, mode, alpha)
