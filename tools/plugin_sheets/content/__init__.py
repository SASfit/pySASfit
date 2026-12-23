"""Hand-written sheet content, one module per plugin collection (``SHEETS`` = list of :class:`..model.Sheet`)."""

from __future__ import annotations

import importlib
import pkgutil

from . import _illustrations


def all_sheets():
    """Dict name -> Sheet of every content module of this package."""
    out = {}
    for m in pkgutil.iter_modules(__path__):
        if m.name.startswith("_") or m.name == "common":
            continue
        mod = importlib.import_module(f"{__name__}.{m.name}")
        for s in getattr(mod, "SHEETS", ()):
            if s.name in out:
                raise ValueError(f"sheet {s.name} defined twice")
            out[s.name] = s
    return _illustrations.apply(out)  # sketches and SASfit-manual figures for sheets without one (2026-12-23)
