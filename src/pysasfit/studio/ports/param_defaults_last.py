"""Defaults and domains of the batch-10 'last' ports (ff_mlv_frielinghaus, sq_s_pp_mc_pickering), 2026-12-10."""

INF = float("inf")


def _d(default, lower=-INF, upper=INF, **kw):
    out = {"default": default, "lower": lower, "upper": upper}
    out.update(kw)
    return out


OVERRIDES = {
    # bilayer stack: n layers at distance Rmain, Gaussian layer profiles sig1/sig2; zz <= -0.99: no Schulz
    # distribution of Rmain (and no lower limit Rmain/2 for Rshift)
    "ff_mlv_frielinghaus": {"n": _d(5.0, 1.0), "nw": _d(0.0, 0.0), "rhoW": _d(6.36e10), "rho1": _d(-0.3e10),
                            "rho2": _d(1.5e10), "sig1": _d(10.0, 0.0), "sig2": _d(5.0, 0.0),
                            "Rmain": _d(300.0, 0.0, lower_open=True), "zz": _d(20.0, -1.0),
                            "Rshift": _d(150.0, 0.0)},
    "sq_s_pp_mc_pickering": {"R_o": _d(500.0, 0.0), "R_p": _d(20.0, 0.0), "delta": _d(0.5, 0.0),
                             "n": _d(50.0, 1.0, 1000.0), "exvol": _d(0.0, 0.0, 1.0)},
}

RULES = {}
