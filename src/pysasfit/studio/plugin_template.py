"""Generator of pySASstudio Python plugins with one or several functions (the engine of the plugin wizard).

A plugin is described by a :class:`Plugin` (name, author, menu group, references) with a list of :class:`Function`
(form factor ``ff``, structure factor ``sq`` or size distribution ``sd``), each with its :class:`Parameter` list.
The body of a function is either a formula (a numpy expression in ``q`` — ``x`` for a size distribution — and the
parameter names) or left empty, which writes a commented skeleton to be filled in an editor. :func:`write` creates

* ``sasstudio_<plugin>.py``: the plugin, a multi-function file (``FUNCTIONS`` list, read by
  :func:`pysasfit.studio.functions.register_plugin_files`) in a folder of
  :func:`pysasfit.studio.paths.python_plugin_dirs`;
* ``sasstudio_<plugin>.wizard.json``: the description, so the wizard can open the plugin again;
* ``tests/test_<plugin>.py``: pytest checks (finite values, signs, S(q→∞) = 1, normalisation of distributions);
* ``docs/<plugin>.md`` (+ ``docs/fig/*.png``): a data sheet per function with parameter table, formula and plot.

::

    from pysasfit.studio import plugin_template as pt
    P = pt.Parameter
    plugin = pt.Plugin("my_models", label="My models", functions=[
        pt.Function("ff", "gauss_coil", label="Gaussian coil",
                    parameters=[P("I0", "forward scattering", "cm^-1", 1.0, 0.0),
                                P("Rg", "radius of gyration", "nm", 10.0, 0.0)],
                    intensity="I0 * 2*(exp(-(q*Rg)**2) + (q*Rg)**2 - 1) / (q*Rg)**4"),
    ])
    pt.write(plugin)                    # into ~/.pysasfit/studio_plugins
"""

from __future__ import annotations

import ast
import datetime
import hashlib
import json
import keyword
import math
import os
import re
import types
from dataclasses import asdict, dataclass, field

import numpy as np

__all__ = ["KINDS", "Function", "Parameter", "Plugin", "Uses", "describe_function", "function_catalogue",
           "suggest_alias", "check_formula", "evaluate", "load", "load_module",
           "render_plugin", "render_sheet", "render_test", "write"]  # fmt: skip

KINDS = {"ff": "form factor", "sq": "structure factor", "sd": "size distribution"}
VARIABLE = {"ff": "q", "sq": "q", "sd": "x"}
WIZARD_VERSION = 1

# names a formula may use: numpy functions/constants, scipy.special functions, helpers written into the plugin
NUMPY_NAMES = ("sin", "cos", "tan", "arcsin", "arccos", "arctan", "arctan2", "sinh", "cosh", "tanh", "arcsinh",
               "arccosh", "arctanh", "exp", "expm1", "log", "log10", "log1p", "sqrt", "cbrt", "abs", "sign", "where",
               "maximum", "minimum", "clip", "power", "heaviside", "floor", "ceil", "hypot", "radians", "degrees",
               "pi", "inf", "e")  # fmt: skip
SPECIAL_NAMES = ("j0", "j1", "jv", "spherical_jn", "erf", "erfc", "gamma", "gammaln", "beta", "dawsn", "expit",
                 "sici", "struve", "i0", "i1", "kv", "hyp1f1")  # fmt: skip
HELPERS = {
    "sinx_x": ("sin(x)/x, = 1 at x = 0",
               "def sinx_x(x):\n    \"\"\"sin(x)/x, 1 at x = 0.\"\"\"\n    x = np.asarray(x, float)\n"
               "    return np.sinc(x / np.pi)\n"),
    "sph_amp": ("3 (sin x - x cos x)/x³, the sphere amplitude (1 at x = 0)",
                "def sph_amp(x):\n    \"\"\"3 (sin x - x cos x) / x^3: amplitude of a homogeneous sphere, 1 at x = 0.\"\"\"\n"
                "    x = np.asarray(x, float)\n    small = np.abs(x) < 1e-3\n    xs = np.where(small, 1.0, x)\n"
                "    return np.where(small, 1.0 - x**2 / 10.0, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)\n"),
    "cyl_amp": ("2 J1(x)/x, the cross-section amplitude of a cylinder (1 at x = 0)",
                "def cyl_amp(x):\n    \"\"\"2 J1(x) / x, 1 at x = 0.\"\"\"\n    x = np.asarray(x, float)\n"
                "    small = np.abs(x) < 1e-6\n    xs = np.where(small, 1.0, x)\n"
                "    return np.where(small, 1.0, 2.0 * special.j1(xs) / xs)\n"),
    "debye": ("2 (exp(-u) + u - 1)/u², the Debye function of a Gaussian coil, u = (q Rg)² (1 at u = 0)",
              "def debye(u):\n    \"\"\"2 (exp(-u) + u - 1) / u^2 with u = (q Rg)^2: Gaussian coil, 1 at u = 0.\"\"\"\n"
              "    u = np.asarray(u, float)\n    small = np.abs(u) < 1e-4\n    us = np.where(small, 1.0, u)\n"
              "    return np.where(small, 1.0 - u / 3.0 + u**2 / 12.0, 2.0 * (np.expm1(-us) + us) / us**2)\n"),
}
_ALLOWED_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Call, ast.Name, ast.Load, ast.Constant, ast.Attribute,
                  ast.Compare, ast.IfExp, ast.BoolOp, ast.Tuple, ast.keyword, ast.Subscript, ast.Slice,
                  ast.operator, ast.unaryop, ast.cmpop, ast.boolop)  # fmt: skip


# ------------------------------------------------------------------------------------------------ description
@dataclass
class Parameter:
    """One parameter p[i]: name (a Python identifier), meaning, unit, default and domain [lower, upper]."""

    name: str
    description: str = ""
    unit: str = ""
    default: float = 1.0
    lower: float = -math.inf
    upper: float = math.inf


@dataclass
class Uses:
    """An existing pySASstudio function (SASfit plugin, built-in, Python port, SasView model, another plugin) that
    the formulas of the plugin call by the short name ``alias``: ``alias(q, R=..., eta=...)``,
    ``alias.amplitude(q, ...)``, ``alias.volume(x, ..., dist=0)``. Parameters are given by name (those of the
    existing function) or in order; parameters not given keep their defaults. ``parameters`` (names) and ``label``
    are kept for the code comments and the data sheet."""

    alias: str
    name: str
    label: str = ""
    parameters: list = field(default_factory=list)

    def call(self, variable="q", what=""):
        """A call with every parameter given by name, as starting point of a formula."""
        args = ", ".join(f"{n}={n}" for n in self.parameters)
        head = f"{self.alias}.{what}" if what else self.alias
        if what == "volume":
            return f"{head}(x{', ' + args if args else ''}, dist=0)"
        return f"{head}({variable}{', ' + args if args else ''})"


@dataclass
class Function:
    """One function of a plugin.

    ``kind``: "ff", "sq" or "sd". ``name`` without or with the prefix (``ff_<name>`` is used). ``intensity``,
    ``amplitude``, ``volume``: formulas, "" for a skeleton; ``amplitude`` / ``volume`` = None: not provided (form
    factors only). ``volume`` is a formula in the parameter names; with a size distribution over parameter i, that
    parameter takes the distributed value. ``anisotropic``: the function depends on the direction of Q on the
    detector; a parameter ``psi`` (deg) is added, and the formula may use ``psi`` (rad), ``qx`` and ``qy``.
    """

    kind: str
    name: str
    label: str = ""
    brief: str = ""
    parameters: list = field(default_factory=list)
    intensity: str = ""
    amplitude: str | None = None
    volume: str | None = None
    anisotropic: bool = False
    description: str = ""  # longer text for the data sheet

    @property
    def full_name(self):
        n = self.name.strip()
        return n if n.startswith(f"{self.kind}_") else f"{self.kind}_{n}"

    @property
    def variable(self):
        return VARIABLE[self.kind]

    def all_parameters(self):
        """The parameters including ψ for anisotropic functions (added at the end if missing)."""
        pars = list(self.parameters)
        if self.anisotropic and not any(p.name == "psi" for p in pars):
            pars.append(Parameter("psi", "direction of Q on the detector, from q_x towards q_y", "deg", 0.0))
        return pars


@dataclass
class Plugin:
    """A plugin file with one or several functions."""

    name: str
    label: str = ""
    author: str = ""
    description: str = ""
    group: str = ""  # menu path "Top/Sub" (default "Python plugins/<label>")
    references: list = field(default_factory=list)
    functions: list = field(default_factory=list)
    version: str = "0.1"
    uses: list = field(default_factory=list)  # Uses: existing functions the formulas call

    @property
    def aliases(self):
        return [u.alias for u in self.uses]

    @property
    def menu_group(self):
        path = self.group.strip().strip("/") or f"Python plugins/{self.label or self.name}"
        return "menu:" + path

    @property
    def file_name(self):
        return f"sasstudio_{self.name}.py"

    def to_dict(self):
        d = asdict(self)
        d["wizard_version"] = WIZARD_VERSION
        return d

    @classmethod
    def from_dict(cls, d):
        d = dict(d)
        d.pop("wizard_version", None)
        funcs = []
        for f in d.pop("functions", []):
            f = dict(f)
            f["parameters"] = [Parameter(**p) for p in f.get("parameters", [])]
            funcs.append(Function(**f))
        uses = [Uses(**u) for u in d.pop("uses", [])]
        return cls(functions=funcs, uses=uses, **d)


# ------------------------------------------------------------------------------------- existing functions
def function_catalogue(sasview=None):
    """``{name: PluginInfo}`` of the functions a plugin can use: SASfit plugins and built-ins (headers), Python ports,
    SasView models (``sasview``: default the explorer's setting ``sasmodels``), Python plugins. Hidden built-ins are
    left out."""
    from . import functions, headers, paths

    cat = {}
    try:
        cat.update(headers.catalogue())
    except Exception:  # noqa: BLE001 -- no SASfit headers
        pass
    try:
        from . import ports

        ports.register_aliases()
    except Exception:  # noqa: BLE001
        pass
    if sasview is None:
        v = paths.get_setting("sasmodels")
        sasview = True if v is None else bool(v)
    if sasview:
        try:
            from . import sasmodels_bridge

            if sasmodels_bridge.available() and not any(n.startswith("ff_sv_") for n in functions._PYTHON_FUNCTIONS):
                sasmodels_bridge.register_all()
        except Exception:  # noqa: BLE001
            pass
    try:
        functions.register_plugin_files()
    except Exception:  # noqa: BLE001
        pass
    for name, impl in functions._PYTHON_FUNCTIONS.items():
        cat[name] = impl[0]
    return {n: i for n, i in cat.items() if not getattr(i, "hidden", False)}


def suggest_alias(name, taken=()):
    """A short name for an existing function: 'ff_sphere' -> 'sphere', 'ff_py_x' -> 'py_x', made unique."""
    kind, _, rest = name.partition("_")
    base = suggest_name(rest or name)
    if base in _RESERVED_ALIASES or keyword.iskeyword(base):
        base = f"{kind}_{base}"
    alias, i = base, 2
    while alias in taken:
        alias, i = f"{base}_{i}", i + 1
    return alias


def describe_function(name, catalogue=None, taken=()):
    """:class:`Uses` of the function ``name`` with a suggested short name, its label and parameter names."""
    from . import headers

    info = (catalogue or {}).get(name)
    if info is None:
        from . import functions

        impl = functions._PYTHON_FUNCTIONS.get(name)
        if impl is not None:
            info = impl[0]
        else:
            try:
                info = headers.info(name)
            except KeyError:  # a run-time function not registered yet (SasView, port alias, plugin)
                info = functions.function(name).info
    return Uses(suggest_alias(name, taken), name, info.label or "", [p.name for p in info.parameters])


# ---------------------------------------------------------------------------------------------- validation
_RESERVED_ALIASES = {"p", "np", "special", "x", "q", "dist", "qx", "qy", "pp", "inf", "psi", "e", "function"} | set(
    NUMPY_NAMES) | set(SPECIAL_NAMES) | set(HELPERS)


def _identifier_problem(name, what):
    if not name:
        return f"{what}: empty name"
    if not name.isidentifier() or keyword.iskeyword(name):
        return f"{what}: '{name}' is not a valid Python name (letters, digits, _; not starting with a digit)"
    return None


def check_formula(expr, names, variable="q", extra=(), uses=()):
    """Check a formula. Returns ``(problems, used)``: the list of problems (empty: fine) and the set of names the
    formula uses (numpy, scipy.special and helper names are recognised; ``np.<name>`` is allowed too). ``uses``: the
    aliases of existing functions (:class:`Uses`), callable as ``alias(...)``, ``alias.amplitude(...)``,
    ``alias.volume(...)``."""
    problems, used = [], set()
    if not expr.strip():
        return problems, used
    try:
        tree = ast.parse(expr.strip(), mode="eval")
    except SyntaxError as exc:
        return [f"syntax error: {exc.msg} (column {exc.offset})"], used
    known = (set(names) | {variable} | set(extra) | set(NUMPY_NAMES) | set(SPECIAL_NAMES) | set(HELPERS)
             | set(uses))  # fmt: skip
    for node in ast.walk(tree):
        if not isinstance(node, _ALLOWED_NODES):
            problems.append(f"'{type(node).__name__}' is not allowed in a formula")
        if isinstance(node, ast.Attribute):
            base = node.value.id if isinstance(node.value, ast.Name) else None
            if base in uses:
                if node.attr not in ("amplitude", "volume"):
                    problems.append(f"{base}.{node.attr}: only {base}.amplitude and {base}.volume exist")
            elif base not in ("np", "special"):
                problems.append("only np.<name>, special.<name> and <function>.amplitude/.volume attributes are "
                                "allowed")  # fmt: skip
        if isinstance(node, ast.Name):
            if node.id in ("np", "special"):
                continue
            used.add(node.id)
            if node.id not in known:
                problems.append(f"unknown name '{node.id}'")
    if "^" in expr:
        problems.append("'^' is XOR in Python: write a power as **")
    return list(dict.fromkeys(problems)), used


def problems(plugin):
    """All problems of a plugin description (empty list: it can be written)."""
    out = []
    p = _identifier_problem(plugin.name, "plugin")
    if p:
        out.append(p)
    if not plugin.functions:
        out.append("the plugin has no function")
    fnames = {f.full_name for f in plugin.functions}
    pnames = {p.name for f in plugin.functions for p in f.all_parameters()}
    reserved = _RESERVED_ALIASES
    seen_alias = set()
    for u in plugin.uses:
        where = f"used function {u.name or '?'}"
        p = _identifier_problem(u.alias, where)
        if p:
            out.append(p)
        if not u.name:
            out.append(f"{where}: no function chosen")
        if u.alias in seen_alias:
            out.append(f"{where}: the short name '{u.alias}' is used twice")
        if u.alias in reserved or u.alias in pnames or u.alias in fnames or u.alias.startswith("_"):
            out.append(f"{where}: the short name '{u.alias}' clashes with a reserved, parameter or function name")
        if u.name in fnames:
            out.append(f"{where}: a function of this plugin cannot use itself")
        seen_alias.add(u.alias)
    seen = set()
    for f in plugin.functions:
        where = f.full_name
        if f.kind not in KINDS:
            out.append(f"{where}: kind must be one of {', '.join(KINDS)}")
            continue
        p = _identifier_problem(f.full_name, "function")
        if p:
            out.append(p)
        if f.full_name in seen:
            out.append(f"{where}: two functions with this name")
        seen.add(f.full_name)
        pars = f.all_parameters()
        if not pars:
            out.append(f"{where}: no parameters")
        if len(pars) > 50:
            out.append(f"{where}: more than 50 parameters")
        pn = set()
        for prm in pars:
            p = _identifier_problem(prm.name, f"{where} parameter")
            if p:
                out.append(p)
            if prm.name in pn:
                out.append(f"{where}: parameter '{prm.name}' twice")
            reserved = {"p", "np", "special", "x", "q", "dist", "qx", "qy", "pp", "inf"} | set(NUMPY_NAMES) | set(
                SPECIAL_NAMES) | set(HELPERS)
            if prm.name in reserved:
                out.append(f"{where}: parameter name '{prm.name}' is reserved")
            pn.add(prm.name)
            if not (prm.lower <= prm.default <= prm.upper):
                out.append(f"{where}: default of '{prm.name}' outside [{prm.lower}, {prm.upper}]")
        extra = ("qx", "qy") if f.anisotropic else ()
        for what, expr, var in (("I", f.intensity, f.variable), ("amplitude", f.amplitude, f.variable),
                                ("volume", f.volume, None)):  # fmt: skip
            if expr:
                names = [x.name for x in pars]
                probs, _ = check_formula(expr, names, var or "x", extra if var else (), plugin.aliases)
                out += [f"{where} {what}: {m}" for m in probs]
        if f.kind != "ff" and (f.amplitude is not None or f.volume is not None):
            out.append(f"{where}: amplitude and volume are only for form factors")
    return out


# ------------------------------------------------------------------------------------------------ rendering
def _py(v):
    if isinstance(v, float):
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return repr(v)
    return repr(v)


def _doc(text, indent=""):
    return text.replace('"""', "'''").replace("\\", "\\\\")


def _used_names(plugin):
    used = set()
    for f in plugin.functions:
        names = [x.name for x in f.all_parameters()]
        for expr, var in ((f.intensity, f.variable), (f.amplitude, f.variable), (f.volume, None)):
            if expr:
                used |= check_formula(expr, names, var or "x", ("qx", "qy"), plugin.aliases)[1]
    return used


def _unpack(pars, src="p"):
    names = [x.name for x in pars]
    if len(names) == 1:
        return f"    {names[0]} = {src}[0]\n"
    return f"    {', '.join(names)} = ({', '.join(f'{src}[{i}]' for i in range(len(names)))})\n"


_GUIDE = {
    "ff": ("P(q) of one particle in the SASfit convention, P = (Δρ V F(q))², so that a number density N\n"
           "    # gives I = N P. Vectorised: q is an array."),
    "sq": "S(q); S(q → ∞) = 1. Vectorised: q is an array.",
    "sd": "N(x), the number of particles of size x per volume: ∫ N(x) dx = N. Vectorised: x is an array.",
}


def _body(f, expr, what):
    """Function body (indented) for a formula or a skeleton."""
    pars = f.all_parameters()
    var = f.variable
    lines = _unpack(pars)
    if f.anisotropic:
        lines += "    psi = np.radians(psi)  # direction of Q: Q = q (cos ψ, sin ψ, 0)\n"
        lines += f"    qx, qy = {var} * np.cos(psi), {var} * np.sin(psi)\n"
    if expr:
        return lines + f"    return _shaped({expr.strip()}, {var})\n"
    guide = {"I": _GUIDE[f.kind], "amplitude": "the amplitude Δρ V F(q), with P = <amplitude²> for oriented "
             "particles (decoupling approximation). Vectorised."}[what]  # fmt: skip
    return (lines + f"    # TODO: return {guide}\n"
            f"    raise NotImplementedError(\"{f.full_name}: {what} not written yet\")\n")  # fmt: skip


def _volume_body(f):
    pars = f.all_parameters()
    s = ("    pp = list(p[: %d])\n    if 0 <= dist < %d:\n        pp[dist] = np.asarray(x, float)\n" % (len(pars), len(pars)))
    s += _unpack(pars, "pp")
    if f.volume:
        return s + f"    return _shaped({f.volume.strip()}, x)\n"
    return s + ("    # TODO: return the particle volume (used for the local monodisperse approximation and volume\n"
                "    # weighting); the distributed parameter (index dist) has the value x\n"
                f"    raise NotImplementedError(\"{f.full_name}: volume not written yet\")\n")  # fmt: skip


_USES_CLASS = '''class _Uses:
    """An existing pySASstudio function, loaded on first use (not when the menus read this file)."""

    def __init__(self, name):
        self.name, self._f = name, None

    def _get(self):
        if self._f is None:
            from pysasfit.studio import function

            self._f = function(self.name)
        return self._f

    def __call__(self, x, *values, **named):
        """I(q) (form/structure factor) or N(x) (size distribution) of the existing function."""
        return np.asarray(self._get()(np.asarray(x, float), *values, **named), float)

    def amplitude(self, q, *values, **named):
        return np.asarray(self._get().amplitude(np.asarray(q, float), *values, **named), float)

    def volume(self, x, *values, dist=0, **named):
        return np.asarray(self._get().volume(np.asarray(x, float), *values, dist=dist, **named), float)
'''


def render_plugin(plugin, date=None):
    """Source of ``sasstudio_<plugin>.py``."""
    used = _used_names(plugin)
    numpy_names = sorted(n for n in used if n in NUMPY_NAMES and n not in ("pi", "inf", "e"))
    consts = [n for n in ("pi", "e") if n in used]
    special_names = sorted(n for n in used if n in SPECIAL_NAMES)
    helpers = [n for n in HELPERS if n in used]
    need_special = bool(special_names) or "cyl_amp" in helpers
    date = date or datetime.date.today().isoformat()
    names = ", ".join(f.full_name for f in plugin.functions)
    out = ['"""pySASstudio plugin: ' + _doc(plugin.label or plugin.name), ""]
    if plugin.description:
        out += [_doc(plugin.description), ""]
    out += [f"Author: {_doc(plugin.author)}" if plugin.author else "Author:",
            f"Functions: {names}", ""]
    if plugin.references:
        out += ["References:", ""] + [f"* {_doc(r)}" for r in plugin.references] + [""]
    out += [f"Written by the pySASstudio plugin wizard on {date}. Edit it freely; the wizard reads the description from",
            f"sasstudio_{plugin.name}.wizard.json next to this file and warns before it overwrites a file edited by hand.",
            "Location: a folder of pysasfit.studio.paths.python_plugin_dirs(), e.g. ~/.pysasfit/studio_plugins.",
            '"""', "", "import numpy as np"]  # fmt: skip
    if numpy_names:
        out.append(f"from numpy import {', '.join(numpy_names)}  # noqa: F401")
    if need_special:
        out.append("from scipy import special  # noqa: F401")
    if special_names:
        out.append(f"from scipy.special import {', '.join(special_names)}  # noqa: F401")
    out += ["", "inf = np.inf"]
    out += [f"{c} = np.{c}" for c in consts]
    plugin_dict = {"name": plugin.name, "label": plugin.label or plugin.name, "author": plugin.author,
                   "version": plugin.version, "references": list(plugin.references)}  # fmt: skip
    out += ["", f"PLUGIN = {plugin_dict!r}", f"GROUP = {plugin.menu_group!r}  # menu place: 'menu:Top/Sub'", "", "",
            "def _shaped(value, x):",
            '    """``value`` as a float array of the shape of ``x`` (a formula may not depend on x)."""',
            "    x = np.asarray(x, float)",
            "    return np.broadcast_to(np.asarray(value, float), np.broadcast(x, value).shape).astype(float)", ""]  # fmt: skip
    for h in helpers:
        out += ["", HELPERS[h][1].rstrip(), ""]
    if plugin.uses:
        out += ["", _USES_CLASS.rstrip(), "", "",
                "# existing functions the formulas call (parameters by name or in order; omitted ones keep their defaults)"]
        for u in plugin.uses:
            sig = f"  # {u.label + ': ' if u.label else ''}{', '.join(u.parameters)}" if (u.label or u.parameters) else ""
            out.append(f"{u.alias} = _Uses({u.name!r}){sig}")
        out.append("")
    entries = []
    for f in plugin.functions:
        n = f.full_name
        pars = f.all_parameters()
        out += ["", f"# {'-' * 100}"[:110], f"# {n}: {f.label or n} ({KINDS[f.kind]})"]
        out.append(f"PARAMETERS_{n} = [  # (name, meaning, default, (lower, upper), unit) of p[0], p[1], ...")
        for prm in pars:
            out.append(f"    ({prm.name!r}, {prm.description!r}, {_py(float(prm.default))}, "
                       f"({_py(float(prm.lower))}, {_py(float(prm.upper))}), {prm.unit!r}),")  # fmt: skip
        out += ["]", "", ""]
        var = f.variable
        what = {"ff": "P(q)", "sq": "S(q)", "sd": "N(x)"}[f.kind]
        out += [f"def {n}({var}, p):", f'    """{what} of {_doc(f.label or n)}.{(" " + _doc(f.brief)) if f.brief else ""}"""']
        out.append(_body(f, f.intensity, "I").rstrip("\n"))
        out += ["", "", f"{n}.vectorized = True", ""]
        entry = {"name": n, "label": f.label or n, "brief": f.brief}
        amp = vol = None
        if f.kind == "ff" and f.amplitude is not None:
            amp = f"{n}_amplitude"
            out += ["", f"def {amp}({var}, p):", f'    """Amplitude of {_doc(f.label or n)} (decoupling approximation)."""',
                    _body(f, f.amplitude, "amplitude").rstrip("\n"), "", "", f"{amp}.vectorized = True", ""]  # fmt: skip
        if f.kind == "ff" and f.volume is not None:
            vol = f"{n}_volume"
            out += ["", f"def {vol}(x, p, dist):",
                    f'    """Particle volume of {_doc(f.label or n)}; parameter number ``dist`` set to x."""',
                    _volume_body(f).rstrip("\n"), ""]  # fmt: skip
        entries.append((entry, n, amp, vol))
    out += ["", "FUNCTIONS = ["]
    for entry, n, amp, vol in entries:
        out += ["    {", f"        \"name\": {entry['name']!r},", f"        \"label\": {entry['label']!r},",
                f"        \"brief\": {entry['brief']!r},", f"        \"parameters\": PARAMETERS_{n},",
                f"        \"intensity\": {n},", f"        \"amplitude\": {amp or 'None'},",
                f"        \"volume\": {vol or 'None'},", "    },"]  # fmt: skip
    out += ["]", ""]
    return "\n".join(out)


def render_test(plugin):
    """Source of ``tests/test_<plugin>.py`` (pytest)."""
    out = [f'"""Checks of the pySASstudio plugin {plugin.name} (written by the plugin wizard; extend them).',
           "", "Run with:  pytest tests/test_" + plugin.name + '.py', '"""', "",
           "import importlib.util", "import os", "", "import numpy as np", "import pytest", "",
           f"_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, {plugin.file_name!r})",
           "_spec = importlib.util.spec_from_file_location('plugin_under_test', _FILE)",
           "plugin = importlib.util.module_from_spec(_spec)", "_spec.loader.exec_module(plugin)",
           "FUNCTIONS = {f['name']: f for f in plugin.FUNCTIONS}",
           "_trapz = getattr(np, 'trapezoid', None) or np.trapz", "", "",
           "def defaults(name):", "    p = np.zeros(50)",
           "    d = [prm[2] for prm in FUNCTIONS[name]['parameters']]", "    p[: len(d)] = d", "    return p", "", "",
           "def test_registered_names():",
           "    for name in FUNCTIONS:", "        assert name.split('_', 1)[0] in ('ff', 'sq', 'sd')", ""]  # fmt: skip
    for f in plugin.functions:
        n = f.full_name
        grid = "np.geomspace(1e-3, 10.0, 200)" if f.kind != "sd" else "None"
        out += ["", f"# {n}"]
        if f.kind == "sd":
            pars = [p.name for p in f.all_parameters()]
            ix = next((i for i, p in enumerate(f.all_parameters()) if p.name not in ("N",)), 0)
            out += [f"def _x_{n}():", f"    p = defaults({n!r})",
                    f"    c = abs(p[{ix}]) or 1.0  # scale of x: the first parameter that is not N",
                    "    return np.concatenate([np.linspace(0.0, 1.0, 400)[1:] * c, np.geomspace(c, 1e3 * c, 4000)])", "", ""]  # fmt: skip
            out += ["", f"def test_{n}_finite():", f"    x = _x_{n}()",
                    f"    v = plugin.{n}(x, defaults({n!r}))", "    assert np.shape(v) == x.shape",
                    "    assert np.all(np.isfinite(v))", "    assert np.all(v >= 0), 'a distribution is never negative'", ""]  # fmt: skip
            if "N" in pars:
                iN = pars.index("N")
                out += ["", f"def test_{n}_normalised():", '    """∫ N(x) dx = N (the SASfit convention)."""',
                        f"    p = defaults({n!r})", f"    x = _x_{n}()",
                        f"    assert _trapz(plugin.{n}(x, p), x) == pytest.approx(p[{iN}], rel=1e-2)", ""]  # fmt: skip
            continue
        out += ["", f"def test_{n}_finite():", f"    q = {grid}", f"    v = plugin.{n}(q, defaults({n!r}))",
                "    assert np.shape(v) == q.shape", "    assert np.all(np.isfinite(v))"]  # fmt: skip
        if f.kind == "ff":
            out.append("    assert np.all(v >= 0), 'P(q) = (Δρ V F)² is never negative'")
        out.append("")
        if f.kind == "sq":
            out += ["", f"def test_{n}_large_q():", '    """S(q) → 1 for q → ∞ (adjust q if the structure is large)."""',
                    f"    v = plugin.{n}(np.array([1e3]), defaults({n!r}))",
                    "    assert v[0] == pytest.approx(1.0, abs=0.05)", ""]  # fmt: skip
        if f.anisotropic:
            ip = [p.name for p in f.all_parameters()].index("psi")
            out += ["", f"def test_{n}_psi():", f"    q = {grid}", f"    p = defaults({n!r})",
                    "    for psi in (0.0, 45.0, 90.0):", f"        p[{ip}] = psi",
                    f"        assert np.all(np.isfinite(plugin.{n}(q, p)))", ""]  # fmt: skip
        if f.kind == "ff" and f.volume is not None:
            out += ["", f"def test_{n}_volume():", f"    p = defaults({n!r})",
                    f"    v = plugin.{n}_volume(np.array([p[0]]), p, 0)",
                    "    assert np.all(np.isfinite(v)) and np.all(v > 0)", ""]  # fmt: skip
        if f.kind == "ff" and f.amplitude is not None and not f.anisotropic:
            out += ["", f"def test_{n}_amplitude():", f"    q = {grid}",
                    f"    F = plugin.{n}_amplitude(q, defaults({n!r}))", "    assert np.all(np.isfinite(F))",
                    "    # for an isotropic particle P = F²; delete the next line if the function is an orientation average",
                    f"    assert np.allclose(F**2, plugin.{n}(q, defaults({n!r})), rtol=1e-6)", ""]  # fmt: skip
    return "\n".join(out)


def _latex(expr, names, var):
    """LaTeX of a formula via sympy (None if sympy is missing or cannot read it)."""
    try:
        import sympy
    except ImportError:
        return None
    try:
        local = {n: sympy.Symbol(n) for n in list(names) + [var, "qx", "qy"]}
        local.update({"sph_amp": sympy.Function(r"\Phi_{\mathrm{sph}}"), "cyl_amp": sympy.Function(r"\Phi_{\mathrm{cyl}}"),
                      "debye": sympy.Function(r"D"), "sinx_x": sympy.Function(r"\operatorname{sinc}")})
        local.update({"arctan": sympy.atan, "arcsin": sympy.asin, "arccos": sympy.acos, "abs": sympy.Abs,
                      "pi": sympy.pi, "inf": sympy.oo, "e": sympy.E})  # fmt: skip
        return sympy.latex(sympy.sympify(expr.replace("np.", ""), locals=local))
    except Exception:  # noqa: BLE001
        return None


def render_sheet(plugin, figures=None):
    """Data sheets of the plugin (one Markdown/MyST file; ``figures``: ``{function name: relative png path}``)."""
    figures = figures or {}
    out = [f"# {plugin.label or plugin.name}", ""]
    if plugin.description:
        out += [plugin.description, ""]
    out += ["| | |", "|---|---|", f"| Plugin file | `{plugin.file_name}` |",
            f"| Functions | {', '.join(f'`{f.full_name}`' for f in plugin.functions)} |",
            f"| Author | {plugin.author or '–'} |", f"| Version | {plugin.version} |",
            f"| Menu | {plugin.menu_group[5:].replace('/', ' › ')} |", ""]  # fmt: skip
    for f in plugin.functions:
        pars = f.all_parameters()
        var = f.variable
        out += [f'<a id="{f.full_name.replace("_", "-")}"></a>', "", f"## {f.label or f.full_name} (`{f.full_name}`)", "", f"*{KINDS[f.kind]}*" + ("" if not f.brief else f": {f.brief}"), ""]
        if f.description:
            out += [f.description, ""]
        out += ["### Mathematics", ""]
        sym = {"ff": "P(q)", "sq": "S(q)", "sd": "N(x)"}[f.kind]
        for label, expr, v in ((sym, f.intensity, var), ("F(q)", f.amplitude, var), ("V", f.volume, "x")):
            if expr is None:
                continue
            if not expr:
                out += [f"{label}: *to be written (skeleton)*", ""]
                continue
            tex = _latex(expr, [p.name for p in pars], v)
            out += ([f"$$ {label} = {tex} $$", ""] if tex else [f"{label} =", "", "```python", expr.strip(), "```", ""])
        names = [p.name for p in pars]
        used = set()
        for expr, v in ((f.intensity, var), (f.amplitude, var), (f.volume, "x")):
            if expr:
                used |= check_formula(expr, names, v, ("qx", "qy"), plugin.aliases)[1]
        for h, sym in (("sph_amp", "Φ_sph(x)"), ("cyl_amp", "Φ_cyl(x)"), ("debye", "D(u)"), ("sinx_x", "sinc(x)")):
            if h in used:
                out += [f"{sym} = {HELPERS[h][0]}.", ""]
        if f.anisotropic:
            out += ["ψ is the direction of Q on the detector, Q = q (cos ψ, sin ψ, 0); q_x = q cos ψ, q_y = q sin ψ.", ""]
        out += ["### Parameters", "", "| p[i] | name | meaning | unit | default | domain |", "|---|---|---|---|---|---|"]
        for i, p in enumerate(pars):
            dom = f"[{_fmt(p.lower)}, {_fmt(p.upper)}]"
            out.append(f"| {i} | `{p.name}` | {p.description} | {p.unit} | {_fmt(p.default)} | {dom} |")
        out.append("")
        if f.full_name in figures:
            out += ["### Plot for the default parameters", "", f"![{f.full_name}]({figures[f.full_name]})", ""]
        out += ["### Python", "", "```python", "from pysasfit import studio", f"f = studio.function({f.full_name!r})",
                f"y = f({var}{''.join(f', {p.name}={_fmt(p.default)}' for p in pars[:3])})", "```", ""]  # fmt: skip
    if plugin.uses:
        out += ["## Existing functions used", "", "| short name | function | parameters |", "|---|---|---|"]
        out += [f"| `{u.alias}` | `{u.name}`{' – ' + u.label if u.label else ''} | {', '.join(u.parameters)} |"
                for u in plugin.uses]  # fmt: skip
        out.append("")
    if plugin.references:
        out += ["## References", ""] + [f"* {r}" for r in plugin.references] + [""]
    return "\n".join(out)


def markdown_to_html(text, title=""):
    """A stand-alone HTML page of a data sheet (markdown-it or markdown if installed, else preformatted text;
    MathJax for the $$ … $$ formulas)."""
    import html as _html

    maths = []

    def keep(m):  # formulas are kept out of the Markdown conversion (backslashes, underscores)
        maths.append(_html.escape(m.group(0)))
        return f"@@MATH{len(maths) - 1}@@"

    text = re.sub(r"\$\$.+?\$\$", keep, text, flags=re.S)
    body = None
    try:
        from markdown_it import MarkdownIt

        body = MarkdownIt("commonmark", {"html": True}).enable("table").render(text)
    except ImportError:
        try:
            import markdown

            body = markdown.markdown(text, extensions=["tables", "fenced_code"])
        except ImportError:
            body = f"<pre>{_html.escape(text)}</pre>"
    body = re.sub(r"@@MATH(\d+)@@", lambda m: maths[int(m.group(1))], body)
    return ("<!DOCTYPE html>\n<html><head><meta charset='utf-8'><title>" + _html.escape(title) + "</title>\n"
            "<script>window.MathJax = {tex: {inlineMath: [['$', '$']], displayMath: [['$$', '$$']]}};</script>\n"
            "<script async src='https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js'></script>\n"
            "<style>body{font-family:sans-serif;max-width:900px;margin:2em auto;line-height:1.45}"
            "table{border-collapse:collapse}td,th{border:1px solid #ccc;padding:3px 8px}"
            "pre{background:#f6f6f6;padding:8px}img{max-width:100%}</style></head><body>\n" + body + "</body></html>\n")


def _fmt(v):
    v = float(v)
    if math.isinf(v):
        return "∞" if v > 0 else "−∞"
    return f"{v:g}"


# --------------------------------------------------------------------------------------------- evaluation
def load_module(source, name="plugin_preview"):
    """Execute plugin source text as a module (preview in the wizard, tests)."""
    mod = types.ModuleType(name)
    mod.__file__ = f"<{name}>"
    exec(compile(source, mod.__file__, "exec"), mod.__dict__)  # noqa: S102 -- the user's own plugin
    return mod


def defaults_vector(function):
    p = np.zeros(50)
    d = [float(x.default) for x in function.all_parameters()]
    p[: len(d)] = d
    return p


def evaluate(plugin, index, x, p=None, module=None):
    """Values of function ``index`` of ``plugin`` at ``x`` (default parameters unless ``p``)."""
    mod = module or load_module(render_plugin(plugin))
    f = plugin.functions[index]
    return getattr(mod, f.full_name)(np.asarray(x, float), defaults_vector(f) if p is None else p)


def default_grid(function, n=300):
    """x values for a preview plot: q from 1e-3 to 10 (log), x from 0 to 4·(first size parameter)."""
    if function.kind != "sd":
        return np.geomspace(1e-3, 10.0, n)
    pars = function.all_parameters()
    c = next((abs(p.default) for p in pars if p.name != "N" and p.default), 1.0)
    return np.linspace(0.0, 4.0 * c, n)[1:]


def plot_function(plugin, index, filename, module=None):
    """PNG of function ``index`` for the default parameters (log-log for form factors, linear otherwise)."""
    import matplotlib

    matplotlib.use("Agg", force=False)
    from matplotlib.figure import Figure

    f = plugin.functions[index]
    x = default_grid(f)
    y = evaluate(plugin, index, x, module=module)
    fig = Figure(figsize=(5.0, 3.4), dpi=110)
    ax = fig.add_subplot(111)
    ax.plot(x, y, color="black", lw=1.6)
    if f.kind == "ff" and np.all(y > 0):
        ax.set_xscale("log")
        ax.set_yscale("log")
    elif f.kind == "sq":
        ax.set_xscale("log")
    ax.set_xlabel({"ff": "q", "sq": "q", "sd": "x"}[f.kind])
    ax.set_ylabel({"ff": "P(q)", "sq": "S(q)", "sd": "N(x)"}[f.kind])
    ax.set_title(f.label or f.full_name, fontsize=10)
    ax.grid(True, which="major", color="#ddd", lw=0.6)
    fig.tight_layout()
    fig.savefig(filename)
    return filename


# -------------------------------------------------------------------------------------------- files
def _sha(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def paths_of(plugin, folder):
    """The files :func:`write` creates: dict with keys plugin, wizard, test, sheet, fig (folder)."""
    return {
        "plugin": os.path.join(folder, plugin.file_name),
        "wizard": os.path.join(folder, f"sasstudio_{plugin.name}.wizard.json"),
        "test": os.path.join(folder, "tests", f"test_{plugin.name}.py"),
        "sheet": os.path.join(folder, "docs", f"{plugin.name}.md"),
        "fig": os.path.join(folder, "docs", "fig"),
    }


def edited_by_hand(plugin, folder):
    """True if the plugin file exists and differs from what the wizard wrote last time (or was not written by it)."""
    p = paths_of(plugin, folder)
    if not os.path.exists(p["plugin"]):
        return False
    with open(p["plugin"], encoding="utf-8") as fh:
        current = _sha(fh.read())
    try:
        with open(p["wizard"], encoding="utf-8") as fh:
            stored = json.load(fh).get("sha256_plugin")
    except (OSError, ValueError):
        return True
    return stored != current


def write(plugin, folder=None, tests=True, sheet=True, figures=True, overwrite=True):
    """Write the plugin (and its wizard description, tests, data sheet) to ``folder`` (default
    :func:`pysasfit.studio.paths.user_plugin_dir`). Returns the dict of :func:`paths_of` with the files written.
    Raises ValueError with the problems of the description, FileExistsError if ``overwrite`` is False and the
    plugin file exists."""
    from . import paths

    probs = problems(plugin)
    if probs:
        raise ValueError("; ".join(probs))
    folder = os.path.abspath(os.path.expanduser(folder)) if folder else paths.user_plugin_dir(create=True)
    p = paths_of(plugin, folder)
    if not overwrite and os.path.exists(p["plugin"]):
        raise FileExistsError(p["plugin"])
    os.makedirs(folder, exist_ok=True)
    src = render_plugin(plugin)
    compile(src, p["plugin"], "exec")  # a generator error must not leave a broken file
    with open(p["plugin"], "w", encoding="utf-8", newline="\n") as fh:
        fh.write(src)
    written = {"plugin": p["plugin"]}
    meta = plugin.to_dict()
    meta["sha256_plugin"] = _sha(src)
    with open(p["wizard"], "w", encoding="utf-8", newline="\n") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False)
    written["wizard"] = p["wizard"]
    if tests:
        os.makedirs(os.path.dirname(p["test"]), exist_ok=True)
        with open(p["test"], "w", encoding="utf-8", newline="\n") as fh:
            fh.write(render_test(plugin))
        written["test"] = p["test"]
    if sheet:
        figs = {}
        if figures:
            mod = load_module(src)
            for i, f in enumerate(plugin.functions):
                if not f.intensity:
                    continue  # skeleton: nothing to plot yet
                fn = os.path.join(p["fig"], f"{f.full_name}.png")
                try:
                    os.makedirs(p["fig"], exist_ok=True)
                    plot_function(plugin, i, fn, module=mod)
                except Exception:  # noqa: BLE001 -- the sheet is written without the plot
                    continue
                figs[f.full_name] = f"fig/{f.full_name}.png"
        os.makedirs(os.path.dirname(p["sheet"]), exist_ok=True)
        md = render_sheet(plugin, figs)
        with open(p["sheet"], "w", encoding="utf-8", newline="\n") as fh:
            fh.write(md)
        written["sheet"] = p["sheet"]
        html_file = p["sheet"][:-3] + ".html"
        with open(html_file, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(markdown_to_html(md, plugin.label or plugin.name))
        written["sheet_html"] = html_file
    return written


def load(path):
    """The :class:`Plugin` of a wizard description (``sasstudio_<name>.wizard.json``, or the plugin ``.py`` next
    to it)."""
    if path.endswith(".py"):
        path = path[:-3] + ".wizard.json"
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    d.pop("sha256_plugin", None)
    return Plugin.from_dict(d)


def suggest_name(text):
    """A valid Python name from a label: 'My Sphere 2' -> 'my_sphere_2'."""
    s = re.sub(r"\W+", "_", text.strip().lower()).strip("_")
    if not s:
        return "plugin"
    return ("_" + s) if s[0].isdigit() else s
