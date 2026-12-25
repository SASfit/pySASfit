# -*- coding: utf-8 -*-
"""Backend selection for the analytic reference solvers of pyOZsolver.

rmsaWrapper (Hayter-Penfold RMSA), oneYukawaWrapper (one-Yukawa MSA),
rfaWrapper (RFA for piecewise-constant potentials) and orpaWrapper (nonlinear
ORPA for the square well) each have two implementations:

``"python"`` (default)
    The Python ports of the SASfit plugins in ``pysasfit.studio.ports.sqliquid``.
    They need no compiled code and run on every platform; each was checked
    against the C code (agreement to 1e-9 or better, see
    ``tests/oz/test_reference_backends.py``).
``"c"``
    The stand-alone C libraries librmsa, liboneyukawa, librfa and liborpa,
    built from ``extern/oz`` of the repository (``build_linux.sh`` or the
    ``build_windows.bat`` files). Kept as an optional cross-check.
``"auto"``
    The C library when it can be loaded, otherwise Python.

Every public function of the four wrappers takes ``backend=None``, which means
the default set by the environment variable ``PYSASFIT_OZ_BACKEND``
(``python``, ``c`` or ``auto``; unset = ``python``).

The C libraries are looked for in the folders of ``PYSASFIT_OZ_LIB_DIR``
(several separated by ``os.pathsep``) and then next to the wrapper modules,
with the name of this system only: lib<stem>.dll on Windows, .dylib or .so on
macOS, .so elsewhere. On Windows a file that is not a valid DLL gives an
error message, not the loader's "Bad Image" box (which waits for OK).
"""
import ctypes
import os
import sys

ENV_BACKEND = "PYSASFIT_OZ_BACKEND"
ENV_LIB_DIR = "PYSASFIT_OZ_LIB_DIR"
BACKENDS = ("python", "c", "auto")
# a library of another system (a .so on Windows) is not tried: Windows would show its "Bad Image" box
_EXTENSIONS = (".dll",) if os.name == "nt" else (".dylib", ".so") if sys.platform == "darwin" else (".so",)
_HERE = os.path.dirname(os.path.abspath(__file__))


def default_backend():
    """The backend used when a wrapper function is called with backend=None."""
    value = os.environ.get(ENV_BACKEND, "").strip().lower() or "python"
    if value not in BACKENDS:
        raise ValueError(f"{ENV_BACKEND}={value!r}: use one of {', '.join(BACKENDS)}")
    return value


def library_dirs():
    """Folders searched for the C libraries, in order."""
    dirs = [d for d in os.environ.get(ENV_LIB_DIR, "").split(os.pathsep) if d.strip()]
    return dirs + [_HERE]


def find_library(stem):
    """Path of lib<stem> with this system's extension (_EXTENSIONS) in library_dirs(), or None."""
    for folder in library_dirs():
        for ext in _EXTENSIONS:
            path = os.path.join(folder, f"lib{stem}{ext}")
            if os.path.isfile(path):
                return path
    return None


def load_library(stem):
    """(ctypes.CDLL or None, error message or None)."""
    path = find_library(stem)
    if path is None:
        where = ", ".join(library_dirs())
        names = "/".join(f"lib{stem}{e}" for e in _EXTENSIONS)
        return None, (f"{names} not found (searched {where}); build it from extern/oz of the "
                      f"repository or use the Python backend")
    try:
        return _cdll(path), None
    except OSError as exc:
        return None, f"{path}: {exc}"


def _cdll(path):
    """ctypes.CDLL(path). On Windows the loader shows a message box for a file that is not a valid DLL ("Bad
    Image", status 0xc000012f) and waits until OK is pressed; with SEM_FAILCRITICALERRORS for this thread it
    raises OSError instead (2026-12-24)."""
    if os.name != "nt":
        return ctypes.CDLL(path)
    from ctypes import wintypes
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.SetThreadErrorMode.argtypes = (wintypes.DWORD, ctypes.POINTER(wintypes.DWORD))
    k32.SetThreadErrorMode.restype = wintypes.BOOL
    old = wintypes.DWORD(0)
    sem_failcriticalerrors, sem_noopenfileerrorbox = 0x0001, 0x8000
    changed = k32.SetThreadErrorMode(sem_failcriticalerrors | sem_noopenfileerrorbox, ctypes.byref(old))
    try:
        return ctypes.CDLL(path)
    finally:
        if changed:
            k32.SetThreadErrorMode(old.value, None)


def resolve(backend, c_available):
    """'python' or 'c' for the requested backend; c_available() tells whether the C library loads."""
    b = (backend or default_backend()).lower()
    if b == "auto":
        return "c" if c_available() else "python"
    if b not in ("python", "c"):
        raise ValueError(f"backend {backend!r}: use one of {', '.join(BACKENDS)}")
    return b
