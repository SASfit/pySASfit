"""Calling SASfit model functions from Python.

    from pysasfit import studio
    sphere = studio.function("ff_sphere")
    I = sphere(q, R=50.0, eta=1.0)            # vectorised over q, named or positional parameters
    F = sphere.amplitude(q, R=50.0, eta=1.0)  # the '_f' function (non-squared amplitude)
    V = sphere.volume(50.0, R=50.0, dist=0)   # the '_v' function

A function is either a compiled SASfit plugin (described by the plugin
headers, see :mod:`pysasfit.studio.headers`) or a Python plugin:

* a file ``sasstudio_<name>.py`` in one of :func:`pysasfit.studio.paths.python_plugin_dirs`
  (format: ``templates/python_plugin.py``), or
* functions registered at run time with :func:`register_python_function`, among them the SasView models of the
  ``sasmodels`` package (``ff_sv_<name>``, ``sq_sv_<name>``, :mod:`pysasfit.studio.sasmodels_bridge`).

A Python callable with the attribute ``vectorized = True`` gets the whole x array at once.

Python plugins take precedence, so a C plugin can be overridden for testing.
"""

from __future__ import annotations

import importlib.util
import os
import warnings

import numpy as np

from . import headers, paths
from ._ctypes import FUNC_ONE, FUNC_VOL, MAXPAR, SasfitParam

__all__ = [
    "SASfitError",
    "SASfitFunction",
    "function",
    "register_python_function",
    "unregister_python_function",
]


class SASfitError(RuntimeError):
    """Raised when a SASfit function sets ``param->errStatus``."""


_PYTHON_FUNCTIONS = {}


def register_python_function(
    name, intensity, amplitude=None, volume=None, parameters=(), label=None, defaults=None, group=""
):
    """Make a Python function available as SASfit function ``name``.

    ``name`` carries the type prefix: ``ff_...``, ``sq_...`` or ``sd_...``. The
    callables are ``intensity(x, p)``, ``amplitude(x, p)`` and
    ``volume(x, p, dist)`` with ``p`` the parameter vector (length MAXPAR).
    ``group`` is the menu group of the function, the name of a group defined in a ``*.def`` file
    (see :mod:`pysasfit.studio.groups`).
    """
    defaults = list(defaults) if defaults is not None else [0.0] * len(parameters)
    pinfo = [headers.ParameterInfo(n, "", d) for n, d in zip(parameters, defaults)]
    info = headers.PluginInfo(name=name, label=label or name, collection="python", parameters=pinfo, group=group)
    _PYTHON_FUNCTIONS[name] = (info, intensity, amplitude, volume)
    return info


def unregister_python_function(name):
    _PYTHON_FUNCTIONS.pop(name, None)


def _plugin_parameters(pars):
    """ParameterInfo list of a plugin's PARAMETERS: entries ``(name, description, default, (lo, hi), [choice names])``.
    With choice names the parameter is discrete: its value is the index of the name (combo box in the model explorer)."""
    out = []
    for p in pars:
        if not isinstance(p, (tuple, list)):
            out.append(headers.ParameterInfo(str(p), "", 0.0))
            continue
        desc = p[1] if len(p) > 1 else ""
        default = float(p[2]) if len(p) > 2 else 0.0
        bounds = tuple(p[3]) if len(p) > 3 and p[3] else (float("-inf"), float("inf"))
        info = headers.ParameterInfo(p[0], desc, default, bounds)
        info.choices = tuple(p[4]) if len(p) > 4 and p[4] else ()
        out.append(info)
    return out


def _load_python_plugin(name, short):
    for d in paths.python_plugin_dirs():
        for stem in (name, short):
            fn = os.path.join(d, f"sasstudio_{stem}.py")
            if os.path.isfile(fn):
                spec = importlib.util.spec_from_file_location(f"pysasfit_studio_plugin_{stem}", fn)
                mod = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(mod)

                def get(kind):
                    return getattr(mod, f"{kind}_{stem}", None) or getattr(mod, kind, None)

                pars = getattr(mod, "PARAMETERS", [])
                names = [p[0] if isinstance(p, (tuple, list)) else p for p in pars]
                defs = [float(p[2]) if isinstance(p, (tuple, list)) and len(p) > 2 else 0.0 for p in pars]
                full = name if "_" in name and name.split("_", 1)[0] in headers.PLUGIN_TYPES else f"ff_{name}"
                info = headers.PluginInfo(
                    name=full,
                    label=getattr(mod, "LABEL", full),
                    collection=os.path.basename(fn),
                    parameters=_plugin_parameters(pars),
                    header=fn,
                    group=getattr(mod, "GROUP", ""),
                )
                return (
                    info,
                    get("scattering_intensity") or get("intensity"),
                    get("scattering_amplitude") or get("amplitude"),
                    get("volume"),
                )
    return None


_PLUGIN_FILES = {}  # plugin file -> names it registered (for reload_plugin_files)


def _load_module(fn):
    stem = os.path.basename(fn)[:-3]
    spec = importlib.util.spec_from_file_location(f"pysasfit_studio_plugin_{stem}", fn)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def multi_function_entries(mod, fn):
    """Catalogue entries ``name -> (info, intensity, amplitude, volume)`` of a multi-function plugin file: a module
    with a list ``FUNCTIONS`` of dicts (format: ``templates/python_plugin_multi.py``, written by the plugin wizard
    :mod:`pysasfit.studio.plugin_template`). Each dict has ``name`` (with the prefix ff_ / sq_ / sd_), ``intensity``
    and optionally ``label``, ``brief``, ``group``, ``parameters`` (as ``PARAMETERS`` of a single-function file, a
    5th entry is the unit), ``amplitude``, ``volume``. The menu group defaults to the module's ``GROUP`` or to
    ``menu:Python plugins/<PLUGIN label>``."""
    plugin = getattr(mod, "PLUGIN", {}) or {}
    stem = os.path.basename(fn)[len("sasstudio_"):-3]
    default_group = getattr(mod, "GROUP", "") or f"menu:Python plugins/{plugin.get('label') or stem}"
    out = {}
    for entry in mod.FUNCTIONS:
        name = entry["name"]
        if name.split("_", 1)[0] not in headers.PLUGIN_TYPES:
            raise ValueError(f"{fn}: function name '{name}' has no type prefix (ff_, sq_, sd_)")
        pars = []
        for p in entry.get("parameters", []):
            if isinstance(p, (tuple, list)) and len(p) > 4 and p[4]:  # unit: shown with the description
                p = (p[0], f"{p[1]} [{p[4]}]" if p[1] else f"[{p[4]}]", *p[2:4])
            pars.append(p)
        info = headers.PluginInfo(
            name=name,
            label=entry.get("label") or name,
            collection=os.path.basename(fn),
            parameters=_plugin_parameters(pars),
            header=fn,
            group=entry.get("group") or default_group,
            brief=entry.get("brief", ""),
        )
        out[name] = (info, entry["intensity"], entry.get("amplitude"), entry.get("volume"))
    return out


def _single_function_name(fn):
    import re

    stem = os.path.basename(fn)[len("sasstudio_"):-3]
    role = stem.split("_", 1)[0] if stem.split("_", 1)[0] in headers.PLUGIN_TYPES else None
    if role is None:
        with open(fn, encoding="utf-8") as fh:
            m = re.search(r"Plugin type[^\n]*:\s*(ff|sq|sd)\b", fh.read(4000))
        role = m.group(1) if m else "ff"
    return stem, (stem if stem.split("_", 1)[0] in headers.PLUGIN_TYPES else f"{role}_{stem}")


def _is_multi(fn):
    try:
        with open(fn, encoding="utf-8") as fh:
            text = fh.read()
    except OSError:
        return False
    return "\nFUNCTIONS = [" in text or "\nFUNCTIONS=[" in text


def register_plugin_files(reload=False, errors=None):
    """Register the Python plugin files ``sasstudio_<name>.py`` of the plugin folders
    (:func:`pysasfit.studio.paths.python_plugin_dirs`) as run-time functions, so that the menus of the model explorer
    list them.

    * A single-function file (``templates/python_plugin.py``): the role (ff / sq / sd) is read from the line
      ``Plugin type ...: sq`` of the file's docstring (a file name already starting with ``ff_`` / ``sq_`` / ``sd_``
      also names it).
    * A multi-function file (a list ``FUNCTIONS``, see :func:`multi_function_entries`) registers every function of
      the list.

    Functions that exist as compiled SASfit plugins or were registered before by another file are left alone.
    ``reload``: read every file again (after editing it), replacing the functions it registered before.
    ``errors``: a list that receives ``(file, message)`` of the files that could not be loaded.
    Returns the names registered."""
    import glob

    done = []
    try:
        known = set(headers.catalogue())
    except Exception:  # noqa: BLE001 -- no headers: only the Python functions
        known = set()
    if reload:
        for names in _PLUGIN_FILES.values():
            for name in names:
                _PYTHON_FUNCTIONS.pop(name, None)
        _PLUGIN_FILES.clear()
    for d in paths.python_plugin_dirs():
        for fn in sorted(glob.glob(os.path.join(d, "sasstudio_*.py"))):
            if fn in _PLUGIN_FILES:
                continue
            try:
                if _is_multi(fn):
                    entries = multi_function_entries(_load_module(fn), fn)
                else:
                    stem, name = _single_function_name(fn)
                    if name in known or name in _PYTHON_FUNCTIONS:
                        continue
                    impl = _load_python_plugin(name, stem)
                    entries = {name: impl} if impl is not None and impl[1] is not None else {}
            except Exception as exc:  # noqa: BLE001 -- a broken plugin must not break the menus
                if errors is not None:
                    errors.append((fn, f"{type(exc).__name__}: {exc}"))
                continue
            mine = []
            for name, impl in entries.items():
                if name in known or name in _PYTHON_FUNCTIONS:
                    if errors is not None:
                        errors.append((fn, f"{name}: the name is already used by another function"))
                    continue
                _PYTHON_FUNCTIONS[name] = impl
                mine.append(name)
            _PLUGIN_FILES[fn] = mine
            done += mine
    return done


def plugin_files():
    """``{plugin file: [function names]}`` of the Python plugin files registered so far."""
    return {k: list(v) for k, v in _PLUGIN_FILES.items()}


#: functions renamed in SASfit, old name -> new name (projects with the old name still load; with a SASfit library
#: built before the renaming the old name is kept)
RENAMED = {
    "peaks_ribbon_w_sd": "ff_ribbon_w_sd",  # 2026-12-24: a form factor; the prefix filed it among the peaks
}


#: parameters renamed, {SASfit name of the function: {old name: new name}}: projects and scripts with the old name
#: still work (:func:`renamed_parameters`)
RENAMED_PARAMETERS = {
    # 2026-12-24: the oriented pyramids also have the Euler angle alpha_deg, so the dihedral angle got its own name
    name: {"alpha_deg": "dihedral_deg"}
    for name in ("ff_ba_pyramid3", "ff_ba_pyramid4", "ff_ba_pyramid6", "ff_ba_bipyramid4")
}


def renamed_parameters(name):
    """``{old name: new name}`` of the parameters of function ``name`` (``ff_x`` or ``ff_py_x``) that were renamed."""
    kind, _, rest = str(name).partition("_")
    return RENAMED_PARAMETERS.get(f"{kind}_{rest[3:]}" if rest.startswith("py_") else name, {})


def _current_name(name):
    """The new name of a renamed function (also ``peaks_py_x`` -> ``ff_py_x``), if the new one is known."""
    kind, _, rest = name.partition("_")
    py = rest.startswith("py_")
    old = f"{kind}_{rest[3:]}" if py else name
    new = RENAMED.get(old)
    if new is None:
        return name
    if py:
        nkind, _, nrest = new.partition("_")
        return f"{nkind}_py_{nrest}"
    try:
        headers.info(new)
    except KeyError:
        try:
            headers.info(old)
        except KeyError:
            return new  # neither in the headers: the Python port has the new name
        return old  # SASfit library built before the renaming
    return new


class SASfitFunction:
    """One SASfit model function (form factor, structure factor, size distribution or peak)."""

    def __init__(self, name, library=None, errors="raise", language=None):
        """``language``: None (Python plugins and enabled ports first, then C), "c" (the compiled plugin only, e.g.
        as reference for a Python port) or "python"."""
        if language not in (None, "c", "python"):
            raise ValueError(f"language must be None, 'c' or 'python', not {language!r}")
        name = _current_name(name)
        if name not in _PYTHON_FUNCTIONS and name.startswith(("ff_py_", "sq_py_", "sd_py_", "peak_py_")):
            from . import ports  # Python ports of the SASfit plugins

            ports.register_aliases()
        if language != "c" and name not in _PYTHON_FUNCTIONS and name.startswith(("ff_sv_", "sq_sv_", "sd_sv_")):
            from . import sasmodels_bridge  # SasView (sasmodels)

            sasmodels_bridge.register_all()
        if language != "c" and name in _PYTHON_FUNCTIONS:
            impl = _PYTHON_FUNCTIONS[name]
        else:
            try:
                cinfo = headers.info(name)
            except KeyError:
                cinfo = None
            short = cinfo.short_name if cinfo else name.split("_", 1)[-1]
            impl = None if language == "c" else _load_python_plugin(cinfo.name if cinfo else name, short)
            if impl is None and cinfo is None and language != "c":
                register_plugin_files()  # a function of a multi-function plugin file not read yet
                impl = _PYTHON_FUNCTIONS.get(name)
            if impl is None and cinfo is None:
                raise KeyError(f"no SASfit function '{name}' (try pysasfit.studio.search('{name}'))")
            if impl is None and language == "python":
                raise KeyError(f"no Python implementation of '{name}'")
        self.errors = errors
        if impl is not None:
            self.info, self._py_i, self._py_f, self._py_v = impl
            self.language = "python"
        else:
            self.info = cinfo
            self.language = "c"
            from .library import get_library

            lib = library or get_library()
            fi, ff, fv = lib.pointers(getattr(cinfo, "c_name", "") or cinfo.name, cinfo.collection)
            self._kernel = getattr(cinfo, "kernel", -1)  # built-in variants: kernelSelector as set by the SASfit GUI
            self._c_i = FUNC_ONE(fi) if fi else None
            self._c_f = FUNC_ONE(ff) if ff else None
            self._c_v = FUNC_VOL(fv) if fv else None

    # -------------------------------------------------------------- params
    @property
    def name(self):
        return self.info.name

    @property
    def parameter_names(self):
        return self.info.parameter_names

    def parameter_vector(self, *values, **named):
        """Full parameter vector p[0..MAXPAR-1]: defaults, then positional values, then named ones."""
        p = np.zeros(MAXPAR)
        d = self.info.defaults
        p[: len(d)] = d
        if len(values) == 1 and np.ndim(values[0]) == 1:
            values = tuple(values[0])
        if len(values) > MAXPAR:
            raise ValueError(f"at most {MAXPAR} parameters")
        p[: len(values)] = values
        names = self.parameter_names
        renamed = renamed_parameters(self.name)
        for k, v in named.items():
            if k not in names:
                k = renamed.get(k, k)
            if k in names:
                p[names.index(k)] = v
            elif k.startswith("p") and k[1:].isdigit():
                p[int(k[1:])] = v
            else:
                raise KeyError(f"{self.name} has no parameter '{k}' (parameters: {', '.join(names)})")
        return p

    def _param(self, p):
        """sasfit_param for a C call: p[] and, for the built-in functions with variants, the kernelSelector."""
        s = SasfitParam.from_values(p)
        k = getattr(self, "_kernel", -1)
        if k is not None and k >= 0:
            s.kernelSelector = int(k)
        return s

    def _check(self, s):
        err = s.error
        if err:
            s.clear_error()
            if self.errors == "raise":
                raise SASfitError(f"{self.name}: {err}")
            if self.errors == "warn":
                warnings.warn(f"{self.name}: {err}", RuntimeWarning, stacklevel=3)

    def _eval(self, cfunc, pyfunc, x, p, kind):
        x = np.asarray(x, dtype=float)
        out = np.empty(x.shape)
        if self.language == "python":
            if pyfunc is None:
                raise NotImplementedError(f"{self.name} has no {kind} function")
            if getattr(pyfunc, "vectorized", False):  # e.g. the SasView models: one call for all x
                v = np.asarray(pyfunc(x, p))
                if kind == "amplitude" and np.iscomplexobj(v):  # complex scattering amplitudes stay complex
                    return v if v.ndim else complex(v)
                v = v.astype(float)
                return v if v.ndim else float(v)
            for i, xi in np.ndenumerate(x):
                out[i] = pyfunc(float(xi), p)
            return out if out.ndim else float(out)
        if cfunc is None:
            raise NotImplementedError(f"{self.name} has no {kind} function")
        s = self._param(p)
        for i, xi in np.ndenumerate(x):
            out[i] = cfunc(float(xi), s)
            if s.errStatus:
                self._check(s)
        return out if out.ndim else float(out)

    # ------------------------------------------------------------- evaluate
    def __call__(self, x, *values, **named):
        """Intensity I(q) (form factor, structure factor, peak) or weight N(x) (size distribution)."""
        p = self.parameter_vector(*values, **named)
        return self._eval(getattr(self, "_c_i", None), getattr(self, "_py_i", None), x, p, "intensity")

    intensity = __call__

    def amplitude(self, q, *values, **named):
        p = self.parameter_vector(*values, **named)
        return self._eval(getattr(self, "_c_f", None), getattr(self, "_py_f", None), q, p, "amplitude")

    def volume(self, x, *values, dist=0, **named):
        """Volume with parameter ``dist`` replaced by ``x`` (SASfit ``_v`` convention)."""
        p = self.parameter_vector(*values, **named)
        x = np.asarray(x, dtype=float)
        out = np.empty(x.shape)
        if self.language == "python":
            if self._py_v is None:
                raise NotImplementedError(f"{self.name} has no volume function")
            if getattr(self._py_v, "vectorized", False):
                v = np.asarray(self._py_v(x, p, int(dist)), dtype=float).reshape(x.shape)
                return v if v.ndim else float(v)
            for i, xi in np.ndenumerate(x):
                out[i] = self._py_v(float(xi), p, int(dist))
        else:
            if self._c_v is None:
                raise NotImplementedError(f"{self.name} has no volume function")
            s = self._param(p)
            for i, xi in np.ndenumerate(x):
                out[i] = self._c_v(float(xi), s, int(dist))
                if s.errStatus:
                    self._check(s)
        return out if out.ndim else float(out)

    def evaluate_p(self, x, p, kind="intensity"):
        """Evaluate with a ready parameter vector ``p`` (used by the model classes)."""
        if kind == "intensity":
            return self._eval(getattr(self, "_c_i", None), getattr(self, "_py_i", None), x, p, kind)
        if kind == "amplitude":
            return self._eval(getattr(self, "_c_f", None), getattr(self, "_py_f", None), x, p, kind)
        raise ValueError(kind)

    def __repr__(self):
        return f"<SASfitFunction {self.name} ({self.language}): {', '.join(self.parameter_names)}>"

    def __str__(self):
        return str(self.info)


def function(name, errors="raise"):
    """Shorthand for :class:`SASfitFunction` (``errors``: 'raise', 'warn' or 'ignore')."""
    return SASfitFunction(name, errors=errors)
