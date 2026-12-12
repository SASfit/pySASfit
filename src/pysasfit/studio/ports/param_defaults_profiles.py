"""Defaults and domains of the metalog and t_r_y form factors (batch 10 / profiles, 2026-11-28).

Lengths (bl, bu, r) >= 0 (bu > 0: C rejects bu <= 0), the weighting exponent alpha / dim in [0; 6] (C: <= 6),
shape parameters as in the size distributions (sd_*): beta, k, c, lambda, theta, sigma > 0, kappa >= 0.
The metalog coefficients are unrestricted (a valid metalog needs a monotone quantile function; not checked).
"""

# ruff: noqa
INF = float("inf")

_LEN0 = {"lower": 0.0, "lower_open": False}
_POS = {"lower": 0.0, "lower_open": True}
_EXPO = {"lower": 0.0, "lower_open": False, "upper": 6.0, "upper_open": False}


def _a(*vals):
    return {f"a{i + 1}": {"default": float(v)} for i, v in enumerate(vals)}


_M_PLAIN = _a(10.0, 1.0)
_M_LOG = _a(2.0, 0.1)  # metaloglog_sphere: R^(6-alpha) moment of the power-law tail exists for a2 (6-alpha) < 1
_M_LOGIT = _a(0.0, 0.3)

OVERRIDES = {
    "ff_metalog_sphere": {"N": {"default": 1.0}, "bl": {"default": 0.0, **_LEN0}, "bu": {"default": 30.0, **_POS},
                          "alpha": {"default": 0.0, **_EXPO}, **_M_PLAIN},
    "ff_metaloglog_sphere": {"N": {"default": 1.0}, "bl": {"default": 0.0, **_LEN0}, "alpha": {"default": 0.0, **_EXPO},
                             **_M_LOG},
    "ff_metaloglogit_sphere": {"N": {"default": 1.0}, "bl": {"default": 0.0, **_LEN0}, "bu": {"default": 30.0, **_POS},
                               "alpha": {"default": 0.0, **_EXPO}, **_M_LOGIT},
}
for _kind, _a_def in (("clipped", _M_PLAIN), ("log", _M_LOG), ("logit", _M_LOGIT)):
    for _suf in ("", "_sphere", "_PcsCyl", "_PcsPlanar"):
        OVERRIDES[f"ff_metalog_{_kind}_profile{_suf}"] = {"N": {"default": 1.0}, "bu": {"default": 30.0, **_POS},
                                                         **_a_def}

_TRY = {
    "fgld": {"kappa": {"default": 1.0, **_LEN0}, "alpha": {"default": 10.0}, "beta": {"default": 1.0, **_POS},
             "delta": {"default": 0.0}},
    "egu_w_l": {"k": {"default": 1.0, **_POS}, "alpha": {"default": 2.0, **_POS}, "beta": {"default": 1.0, **_POS},
                "c": {"default": 1.0, **_POS}, "lambda": {"default": 5.0, **_POS}},
    "w_l_e": {"theta": {"default": 1.0, **_POS}, "alpha": {"default": 1.0, **_POS}, "beta": {"default": 1.0, **_POS}},
    "n_l_c": {"theta": {"default": 1.0, **_POS}, "mu": {"default": 0.0}, "sigma": {"default": 1.0, **_POS}},
}
for _base, _sh in _TRY.items():
    for _suf in ("_sphere", "_profile", "_profile_sphere", "_profile_PcsCyl", "_profile_PcsPlanar"):
        _o = {"N": {"default": 1.0}, "bu": {"default": 30.0, **_POS}, **_sh}
        if _base != "egu_w_l":
            _o["bl"] = {"default": 0.0, **_LEN0}
        if _suf == "_sphere":
            _o["dim"] = {"default": 0.0, **_EXPO}
        elif _suf != "_profile":
            _o["r"] = {"default": 1.0, **_LEN0}
        OVERRIDES[f"ff_{_base}{_suf}"] = _o

RULES = {}
