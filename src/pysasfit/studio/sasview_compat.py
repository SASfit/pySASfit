"""C sources for SasView plugin models written for another sasmodels version (2026-12-23).

sasmodels looks for the C files of a model (its ``source = [...]``) next to the model file and in its own
``models`` folder. Some models of the SasView marketplace need files that the installed sasmodels does not have:

* ``lib/kron.c``, ``lib/lookup_sin.c``, ``lib/lookup_cos.c``: the integration tables of the ``*_high_res`` models
  (cylinder, core-shell cylinder, ellipsoid, core-shell ellipsoid, hollow cylinder, core-shell bicelle, flexible
  elliptical cylinder; sasmodels pull request #608, in no released sasmodels). They are generated here:
  ``get_gauss_points(n, &x, &w)`` gives the Gauss–Legendre rule of n = 2^k points (k = 1 … 15) on [−1, 1] and
  ``get_sin_x(n, i, &s)`` / ``get_cos_x(n, i, &c)`` the sine and cosine of node i mapped to θ = π/4 (xᵢ + 1) ∈
  [0, π/2], the orientation range all these models integrate over.
* ``lib/sph_j1c.c`` (sasmodels < 0.98, now ``lib/sas_3j1x_x.c``), ``libsas_gamma.c`` (now ``lib/sas_gamma.c``) and
  ``magnetic_functions.c`` (now ``lib/magnetic_functions.c``): old names, written as copies of the files of the
  installed sasmodels, with ``sph_j1c`` as an alias of ``sas_3j1x_x`` and ``MAG_VEC(x, y, z)`` (older sasmodels)
  next to the current ``MAG_VEC(v)``.
* ``integration/<name>.c`` and the like: the marketplace download puts all files of a model into one folder, so a
  source that is not found under its subfolder is looked for by its file name.

:func:`install` (called by :mod:`.sasmodels_bridge` before a plugin model is loaded) makes sasmodels search, after
its own places, the model folder by file name and then the compatibility folder (``~/.pysasfit/sasview_compat`` or
``PYSASFIT_SASVIEW_COMPAT``), where the files are written on first use. Models that use the generated tables run
on the CPU (DLL) only: the tables are not in OpenCL's constant memory.
"""

from __future__ import annotations

import os
import threading

import numpy as np

__all__ = ["DLL_ONLY", "compat_dir", "gauss_legendre", "install", "provide"]

VERSION = 2
KMAX = 15  # rules of 2, 4, ..., 2^15 points (the *_high_res models use n = 2^min(15, ...))
_HEADER = f"/* pySASfit sasview_compat version {VERSION} (pysasfit.studio.sasview_compat). Do not edit. */\n"

# older sasmodels had MAG_VEC(x, y, z) for |(x, y, z)|, now MAG_VEC(double *v): accept both
_MAG_VEC3 = """
#define PYSASFIT_MAG_VEC3(x, y, z) sqrt((x) * (x) + (y) * (y) + (z) * (z))
#define PYSASFIT_MAG_VEC1(v) (MAG_VEC)(v)
#define PYSASFIT_ARG4(a, b, c, d, ...) d
#define MAG_VEC(...) PYSASFIT_ARG4(__VA_ARGS__, PYSASFIT_MAG_VEC3, , PYSASFIT_MAG_VEC1, )(__VA_ARGS__)
"""

# old name -> (file of the installed sasmodels, lines appended)
ALIASES = {
    "lib/sph_j1c.c": ("lib/sas_3j1x_x.c", "#define sph_j1c(x) sas_3j1x_x(x)\n"),
    "libsas_gamma.c": ("lib/sas_gamma.c", ""),
    "magnetic_functions.c": ("lib/magnetic_functions.c", _MAG_VEC3),
}
GENERATED = ("lib/kron.c", "lib/lookup_sin.c", "lib/lookup_cos.c")
DLL_ONLY = {os.path.basename(f) for f in GENERATED}  # models using these are compiled for the CPU only
_lock = threading.Lock()


def compat_dir(create=False):
    """Folder of the compatibility sources (``PYSASFIT_SASVIEW_COMPAT`` or ``~/.pysasfit/sasview_compat``)."""
    d = os.environ.get("PYSASFIT_SASVIEW_COMPAT") or os.path.join(os.path.expanduser("~"), ".pysasfit",
                                                                  "sasview_compat")
    if create:
        os.makedirs(os.path.join(d, "lib"), exist_ok=True)
    return d


# --------------------------------------------------------------------------------------- Gauss-Legendre tables
def gauss_legendre(n):
    """Nodes (ascending) and weights of the n-point Gauss–Legendre rule on [−1, 1], n even: Newton's method on
    P_n (three-term recurrence) from Tricomi's approximation, vectorised over the nodes."""
    if n < 2 or n % 2:
        raise ValueError("n must be even and >= 2")
    k = np.arange(1, n // 2 + 1)
    theta = np.pi * (4 * k - 1) / (4 * n + 2)
    x = (1 - (n - 1) / (8.0 * n**3)) * np.cos(theta)  # positive roots, descending
    for _ in range(20):
        p0, p1 = np.ones_like(x), x.copy()
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        dp = n * (x * p1 - p0) / (x * x - 1)
        dx = p1 / dp
        x = x - dx
        if np.max(np.abs(dx)) < 4e-16:
            break
    p0, p1 = np.ones_like(x), x.copy()
    for j in range(2, n + 1):
        p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
    dp = n * (x * p1 - p0) / (x * x - 1)
    w = 2 / ((1 - x * x) * dp * dp)
    return np.concatenate([-x, x[::-1]]), np.concatenate([w, w[::-1]])


def _table(name, values):
    body = ",\n".join(", ".join(repr(float(v)) for v in values[i:i + 4]) for i in range(0, len(values), 4))
    return f"static const double {name}[{len(values)}] = {{\n{body}\n}};\n"


def _kron_source():
    xs, ws = [], []
    for k in range(1, KMAX + 1):
        x, w = gauss_legendre(2**k)
        xs.append(x)
        ws.append(w)
    x, w = np.concatenate(xs), np.concatenate(ws)
    return (_HEADER + f"""/* Gauss-Legendre rules with n = 2^k points, k = 1..{KMAX}, for the *_high_res SasView models (sasmodels pull
   request #608): get_gauss_points(n, &x, &w) sets x, w to the nodes on [-1, 1] (ascending) and the weights (sum 2).
   n must be a power of two between 2 and {2**KMAX}. */
#ifndef PYSASFIT_KRON
#define PYSASFIT_KRON
""" + _table("pysasfit_gl_x", x) + _table("pysasfit_gl_w", w) + f"""
static int pysasfit_gl_offset(int n)
{{
    int off = 0, m = 2;
    while (m < n && m < {2**KMAX}) {{
        off += m;
        m *= 2;
    }}
    return off;
}}

void get_gauss_points(int n, double **x, double **w)
{{
    const int off = pysasfit_gl_offset(n);
    *x = (double *)(pysasfit_gl_x + off);
    *w = (double *)(pysasfit_gl_w + off);
}}
#endif
""")


def _lookup_source(fn):
    return _HEADER + f"""/* {fn}(theta) of node i of the n-point Gauss-Legendre rule of lib/kron.c mapped to theta = pi/4 (x_i + 1) in
   [0, pi/2] (the lookup table of sasmodels pull request #608, computed). Needs lib/kron.c before it. */
void get_{fn}_x(int n, int i, double *out)
{{
    *out = {fn}(M_PI_4 * (pysasfit_gl_x[pysasfit_gl_offset(n) + i] + 1.0));
}}
"""


def _alias_source(name):
    from sasmodels.generate import MODEL_PATH

    src, extra = ALIASES[name]
    with open(os.path.join(MODEL_PATH, src), encoding="utf-8") as fh:
        text = fh.read()
    return _HEADER + f"/* {name}: old name of {src} of sasmodels (copy of the installed file). */\n" + text + "\n" + extra


def _source(name):
    if name == "lib/kron.c":
        return _kron_source()
    if name == "lib/lookup_sin.c":
        return _lookup_source("sin")
    if name == "lib/lookup_cos.c":
        return _lookup_source("cos")
    return _alias_source(name)


def _known(filename):
    """The compatibility file meant by a source name of a model ('lib/kron.c', 'kron.c', ...), or None."""
    f = filename.replace("\\", "/")
    names = list(GENERATED) + list(ALIASES)
    if f in names:
        return f
    base = os.path.basename(f)
    hits = [n for n in names if os.path.basename(n) == base]
    return hits[0] if len(hits) == 1 else None


def provide(filename):
    """Path of the compatibility file for the source name ``filename`` of a model, written on first use (and again
    after a new version of this module); None if there is none."""
    name = _known(filename)
    if name is None:
        return None
    path = os.path.join(compat_dir(create=True), *name.split("/"))
    with _lock:
        try:
            with open(path, encoding="utf-8") as fh:
                if fh.readline() == _HEADER:
                    return path
        except OSError:
            pass
        text = _source(name)
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    return path


# ----------------------------------------------------------------------------------------- sasmodels search path
def install():
    """Extend sasmodels' search for model sources (once): first its own places, then the folders of its search path
    by file name, then the compatibility folder. Returns False without sasmodels."""
    try:
        from sasmodels import generate
    except Exception:  # noqa: BLE001 -- not installed
        return False
    if getattr(generate, "_pysasfit_compat", False):
        return True
    original = generate._search

    def _search(search_path, filename):
        try:
            return original(search_path, filename)
        except ValueError:
            base = os.path.basename(filename)
            if base != filename:
                for folder in search_path:
                    target = os.path.join(folder, base)
                    if os.path.exists(target):
                        return target
            target = provide(filename)
            if target is not None:
                return target
            raise

    generate._search = _search
    generate._pysasfit_compat = True
    return True
