"""Physical limits of the deformed-polymer ports (deformed_polymers, deformed_polymer_network, reptating_chain),
checked for the plugin sheets on 2026-12-18."""

import math

import mpmath as mp
import numpy as np
import pytest

from pysasfit.studio.ports import micelles_b10 as M
from pysasfit.studio.ports import networks as N
from pysasfit.studio.ports import reptation as R

Q = np.array([0.01, 0.1, 0.3, 1.0])
RG = 10.0


def _affine(lam, psi):
    d = math.radians(psi)
    return R.debye((Q * RG) ** 2 * ((lam * math.cos(d)) ** 2 + math.sin(d) ** 2 / lam))


@pytest.mark.parametrize("f", [N.ff_we__deformed_polym__netw_, N.ff_hsh__deformed_polym__netw_])
@pytest.mark.parametrize("psi", [0.0, 30.0, 90.0])
def test_network_tube_limits(f, psi):
    lam = 2.0
    # thin tube: affine deformation of the Gaussian chain; wide tube: undeformed Debye function
    np.testing.assert_allclose(f(Q, [1.0, RG, 1e-6, 0.5, lam, 1.0, psi, 0.0]), _affine(lam, psi), rtol=1e-9)
    np.testing.assert_allclose(f(Q, [1.0, RG, 1e6, 0.5, lam, 1.0, psi, 0.0]), R.debye((Q * RG) ** 2), rtol=1e-8)
    # no stretch
    np.testing.assert_allclose(f(Q, [1.0, RG, 5.0, 0.5, 1.0, 1.0, psi, 0.0]), R.debye((Q * RG) ** 2), rtol=1e-10)


def test_network_ring_is_casassa_of_half_rg2():
    # Rg of the ring functions is that of the linear chain; the undeformed ring is the Casassa ring with Rg/sqrt(2)
    for f in (N.ff_we__deformed_ringpolym__netw_, N.ff_hsh__deformed_ringpolym__netw_):
        a = f(Q, [1.0, RG, 1e6, 0.5, 1.0, 1.0, 0.0, 0.0])
        np.testing.assert_allclose(a, M.ringpolymer_casassa(Q, [RG / math.sqrt(2), 0, 0, 1]), rtol=1e-10)


@pytest.mark.parametrize("psi", [0.0, 30.0, 90.0])
def test_reptating_chain_limits(psi):
    lam = 3.0
    l3 = math.sqrt(lam**3 - 1)
    e = 0.5 * (lam + math.asinh(l3) / math.sqrt(lam) / l3)
    d = math.radians(psi)
    q = np.array([0.01, 0.1, 0.3, 1.0, 3.0])
    beta = ((lam * q * math.cos(d)) ** 2 + (q * math.sin(d)) ** 2 / lam) * RG**2 / e
    # t = 0: Debye function of the affinely deformed, retracted chain (exact since the series tail is included)
    np.testing.assert_allclose(R.ff_reptating_chain(q, [1, RG, lam, 0.0, 0.0, psi]), R.debye(beta), rtol=1e-12)
    # t >> tau: the isotropic coil
    np.testing.assert_allclose(R.ff_reptating_chain(q, [1, RG, lam, 50.0, 0.0, psi]), R.debye((q * RG) ** 2),
                               rtol=1e-12)


def test_reptation_h_series_tail():
    for t in (0.0, 1e-5, 1e-3):
        for x, y in ((3.0, 1.0), (30.0, 0.5), (0.3, 0.2)):
            ex = 96 / mp.pi**2 * mp.nsum(lambda k: mp.exp(-((2 * k + 1) / y) ** 2 * t)  # noqa: B023
                                         / ((2 * k + 1) ** 2 * ((2 * k + 1) ** 2 * mp.pi**2 + (x * y) ** 2)),
                                         [0, mp.inf])
            assert float(R._h(np.array([x]), np.array([y]), t)[0]) == pytest.approx(float(ex), rel=2e-6)
