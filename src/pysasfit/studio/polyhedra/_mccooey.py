# SPDX-License-Identifier: GPL-3.0-or-later
"""Solids from D. McCooey's "Visual Polyhedra" (https://dmccooey.com/polyhedra/, (c) D. McCooey, all rights reserved).

Nothing of these pages is part of this package. The user downloads them once into a cache folder of their own
(``_mccooey_fetch.py``: ``python -m pysasfit.studio.polyhedra._mccooey_fetch``), from which ``mccooey_index.json``
(id, name, category) and ``mccooey_data.json.gz`` (constants, vertices and faces in the notation of the pages) are
built. Without the cache ``INDEX`` is empty and the package works without these ~670 solids (self-intersecting uniform
polyhedra and duals, truncated / rectified / chamfered / biscribed / canonical solids, geodesic polyhedra, toroids, ...).

The size parameter of every solid is its **shortest edge**. Faces are used as given (star-shaped and non-convex faces
and self-intersecting solids are fine: the amplitude is the winding-number weighted one, see ``_core``).
"""

from __future__ import annotations

import functools
import gzip
import json
import os
import sys

import numpy as np

from ._catalog import _Proto, _check_edge

__all__ = ["INDEX", "mccooey", "geometry", "cache_dir", "data_dir", "reload"]

_INDEX_FILE = "mccooey_index.json"
_DATA_FILE = "mccooey_data.json.gz"


def cache_dir():
    """Folder of the downloaded pages and the data built from them: ``$PYSASFIT_MCCOOEY_DIR``, else the user's
    data folder (``%LOCALAPPDATA%\\pysasfit\\mccooey``, ``~/Library/Application Support/pysasfit/mccooey`` or
    ``~/.local/share/pysasfit/mccooey``)."""
    env = os.environ.get("PYSASFIT_MCCOOEY_DIR")
    if env:
        return env
    if sys.platform.startswith("win"):
        base = os.environ.get("LOCALAPPDATA") or os.path.join(os.path.expanduser("~"), "AppData", "Local")
    elif sys.platform == "darwin":
        base = os.path.join(os.path.expanduser("~"), "Library", "Application Support")
    else:
        base = os.environ.get("XDG_DATA_HOME") or os.path.join(os.path.expanduser("~"), ".local", "share")
    return os.path.join(base, "pysasfit", "mccooey")


def data_dir():
    """The folder holding the built data (``cache_dir()``), or None if it has not been built."""
    d = cache_dir()
    return d if os.path.isfile(os.path.join(d, _INDEX_FILE)) and os.path.isfile(os.path.join(d, _DATA_FILE)) else None


INDEX: list = []  # (id, name, category); filled by reload()
_IDS: set = set()
_DIR = None


def reload(directory=None):
    """(Re)read the index from ``directory`` (default: the cache folder). ``INDEX`` is changed in place; the solids
    that were registered as functions at start-up only change after a restart. Returns the number of solids."""
    global _DIR
    d = directory or data_dir()
    items = []
    if d:
        try:
            with open(os.path.join(d, _INDEX_FILE), encoding="utf-8") as fh:
                items = [tuple(x) for x in json.load(fh)]
        except (OSError, ValueError):
            items, d = [], None
    INDEX[:] = items
    _IDS.clear()
    _IDS.update(r[0] for r in items)
    _DIR = d
    _data.cache_clear()
    _proto.cache_clear()
    return len(items)


@functools.lru_cache(maxsize=1)
def _data():
    with gzip.open(os.path.join(_DIR, _DATA_FILE), "rt", encoding="utf-8") as fh:
        return json.load(fh)


def geometry(sid):
    """(vertices, faces) of solid ``sid`` as given on the page (consistently oriented faces, outward for the
    positive signed volume); the length unit of the page."""
    if sid not in _IDS:
        raise ValueError(f"McCooey solid: unknown id {sid!r}")
    rec = _data()[sid]
    cons = [float(x) for x in rec["C"]]

    def num(w):
        sgn = -1.0 if w.startswith("-") else 1.0
        w = w.lstrip("-")
        return sgn * (cons[int(w[1:])] if w.startswith("C") else float(w))

    V = np.array([[num(w) for w in tri.split()] for tri in rec["V"].split(",") if tri.strip()])
    F = [tuple(int(x) for x in f.split()) for f in rec["F"].split(",") if f.strip()]
    return V, F


@functools.lru_cache(maxsize=None)
def _proto(sid):
    V, F = geometry(sid)
    shortest = min(np.linalg.norm(V[f[k]] - V[f[(k + 1) % len(f)]]) for f in F for k in range(len(f)))
    return _Proto(V / shortest, F, convex=False)


def mccooey(sid, edge):
    """Solid ``sid`` (see INDEX) with the shortest edge ``edge``."""
    if sid not in _IDS:
        raise ValueError(f"McCooey solid: unknown id {sid!r}")
    _check_edge(edge, "McCooey solid")
    return _proto(sid)(edge)


reload()
