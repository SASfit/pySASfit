"""The Hankel transforms used by all tools (pysasfit.core.hankel): every order and every strategy against closed forms."""
import numpy as np
import pytest
from scipy.special import gamma

from pysasfit.core import hankel

A = 30.0                                                       # nm
Q = np.geomspace(0.002, 0.3, 40)


@pytest.mark.parametrize("method", hankel.METHODS)
@pytest.mark.parametrize("n", [0, 1, 2, 4, 10])
def test_orders(method, n):
    """int x^n exp(-x^2/2a^2) J_n(qx) x dx = a^2 (a^2 q)^n exp(-a^2 q^2/2)."""
    x, W = hankel.rule(Q, 1e-3 * A, 12 * A, n, method)
    y = W @ ((x / A) ** n * np.exp(-((x / A) ** 2) / 2))
    true = A**2 * (A * Q) ** n * np.exp(-((A * Q) ** 2) / 2)
    assert np.abs(y - true).max() < 3e-3 * true.max()


def test_grid_of_harmonics():
    """x^n/(1 + x^2)^(n + 3/2) and its transform of order n: 2^-(n + 1/2) sqrt(pi)/Gamma(n + 3/2) r^n exp(-r)."""
    k = np.exp(np.linspace(np.log(1e-5), np.log(1e4), 2048))
    orders = np.array([0, 2, 4])
    f = np.array([k**n / (1 + k**2) ** (n + 1.5) for n in orders])
    r, F = hankel.on_grid(k, f, orders)
    m = (r > 1e-2) & (r < 20)
    for j, n in enumerate(orders):
        true = np.sqrt(np.pi) / (2 ** (n + 1) * gamma(n + 1.5)) * r[m] ** n * np.exp(-r[m])
        assert np.abs(F[j, m] - true).max() < 1e-4 * true.max()


def test_multiple_scattering_over_many_decades():
    """Coarse pores: at large q the double scattering is tau times the single one, although the curve has fallen by 10 decades."""
    lam, t, a = 0.5, 0.02, 400.0
    q = np.geomspace(0.004, 1, 40)
    m = hankel.MSASTransform(t, lam, "incident", method="fftlog")
    k = m.weights(q)[0]
    tau = 0.02                                                 # so weak that three events do not count
    c = tau / (lam**2 * t)

    def I(x):
        return c * 4 * np.pi * a**2 / (1 + (x * a) ** 2) ** 2

    y = m.multiple(q, I(k), I(q))
    far = q * a > 100                                          # one large and one small deflection: two orders, 2 tau/2 of the single
    assert np.allclose(y[far] / I(q[far]), np.exp(-tau) * (1 + tau), rtol=2e-3)


def test_one_module_for_all_tools():
    from pysasfit.core import ms2d
    from pysasfit.pore import projection, sesans
    from pysasfit.studio import hankel as studio

    assert studio is hankel                                    # the settings of pySASstudio are those of every tool
    assert ms2d.on_grid is hankel.on_grid and projection.hankel is hankel and sesans.hankel is hankel


def test_settings_saved_with_the_narrow_grid(monkeypatch):
    from pysasfit.studio import paths

    store = {"hankel": {"method": "fftlog", "fft_low": 1e-5, "msas_fft_high": 1000.0, "sesans_fft_high": 500.0}}
    monkeypatch.setattr(paths, "get_setting", lambda key, *a: store.get(key))
    monkeypatch.setattr(paths, "set_setting", lambda key, v: store.__setitem__(key, v))
    s = hankel.load_settings()
    assert (s["method"], s["fft_low"], s["msas_fft_high"], s["sesans_fft_high"]) == ("fftlog", 1e-8, 1e5, 500.0)
    hankel.save_settings({**s, "fft_low": 1e-5})               # now it is a choice
    assert hankel.load_settings()["fft_low"] == 1e-5
