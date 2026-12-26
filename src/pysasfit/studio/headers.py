"""Plugin catalogue from the Doxygen comments of the SASfit plugin headers.

Every SASfit plugin header ``sasfit_<collection>.h`` documents each model
function in a block::

    /* ################ start ff_profile__power_law ################ */
    /**
     * \\defgroup ff_profile__power_law profile: power law Sphere
     * \\ingroup ff_plugins_fuzzy_sph
     * \\brief ...
     * \\par Required parameters:
     *      <table border="0"><tr>
     *       <td>\\b R</td>
     *       <td>radius</td>
     *      </tr> ... </table>
     */

The block gives the function name (``ff_profile__power_law``, exported by the
plugin library ``libsasfit_<collection>`` as ``sasfit_ff_profile__power_law``
plus ``_f`` and ``_v``), the label shown in the SASfit GUI, the menu group,
a brief description and the ordered parameter list. Optional third and fourth
table cells are read as default value and bounds.

No library is loaded here, so the catalogue works on every platform.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from functools import lru_cache

from . import paths

__all__ = [
    "ParameterInfo",
    "PluginInfo",
    "parse_header",
    "catalogue",
    "search",
    "info",
    "PLUGIN_TYPES",
    "write_profiles",
    "core_infos",
]

PLUGIN_TYPES = {
    "ff": "form factor",
    "sq": "structure factor",
    "sd": "size distribution",
    "peak": "peak",
    "peaks": "peak",
}

_SECTION = re.compile(r"/\*\s*#+\s*start\s+(\S+)\s*#+\s*\*/")
_DEFGROUP = re.compile(r"\\defgroup\s+(\S+)[ \t]*([^\n]*)")
_INGROUP = re.compile(r"\\ingroup\s+(\S+)")
_BRIEF = re.compile(r"\\brief\s+(.*?)(?:\n\s*\*\s*\n|\n\s*\*\s*\\)", re.S)
_PARAMS = re.compile(r"\\par\s+Required parameters:(.*?)(?:</table>|\*/)", re.S)
_CELL = re.compile(r"<td[^>]*>(.*?)</td>", re.S)
_DEFAULTS = re.compile(r"\\par\s+Default values and domains:\s*(.*?)(?=\n\s*\*\s*(?:\\|\n)|\n\s*\*\s*$|\*/)", re.S | re.M)
_DEFAULT_ENTRY = re.compile(
    r"^\s*(.+?)\s*=\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[-+]?inf)\s*(?:([\[(])\s*([^,\])]+?)\s*,\s*([^\])]+?)\s*([\])]))?\s*$"
)


def _apply_defaults(params, text):
    """Defaults and bounds of the paragraph "\\par Default values and domains:" (written by
    tools/write_header_defaults.py): ``name = value [lo, hi)`` per parameter, in table order, separated by ';'."""
    body = re.sub(r"\n\s*\*", " ", text)
    entries = [e for e in body.split(";") if e.strip()]
    if len(entries) != len(params):
        return params
    out = []
    for prm, e in zip(params, entries):
        m = _DEFAULT_ENTRY.match(e)
        if not m:
            out.append(prm)
            continue
        default = float(m.group(2))
        bounds = prm.bounds
        if m.group(3):
            bounds = (float(m.group(4)), float(m.group(5)))
        out.append(ParameterInfo(prm.name, prm.description, default, bounds))
    return out
_TAG = re.compile(r"<[^>]+>")


def _clean(s):
    s = re.sub(r"\n\s*\*", " ", s)
    s = s.replace("\\<", "\x00lt").replace("\\>", "\x00gt")  # escaped < > are text, not tags
    s = _TAG.sub("", s)
    s = s.replace("\x00lt", "<").replace("\x00gt", ">")
    return " ".join(s.split())


@dataclass
class ParameterInfo:
    name: str
    description: str = ""
    default: float = 0.0
    bounds: tuple = (float("-inf"), float("inf"))
    choices: tuple = ()  # names of a discrete parameter: the value is the index (combo box in the model explorer)

    def __str__(self):
        return f"{self.name}: {self.description} [default {self.default:g}]"


@dataclass
class PluginInfo:
    """Description of one SASfit model function."""

    name: str  # e.g. 'ff_profile__power_law' (export name without 'sasfit_')
    label: str  # GUI label, e.g. 'profile: power law Sphere'
    collection: str  # header/library stem, e.g. 'sasfit_powerlaw'
    group: str = ""
    brief: str = ""
    parameters: list = field(default_factory=list)
    header: str = ""
    hidden: bool = False  # built-in function the SASfit GUI no longer offers (kept addressable by name, not in menus)
    menu_path: tuple = ()  # built-in functions: submenus of the SASfit GUI below the built-in node
    c_name: str = ""  # built-in variants: the exported C function (default: name)
    kernel: int = -1  # built-in functions: kernelSelector the SASfit GUI sets for this entry (-1: none)

    @property
    def type(self):
        return self.name.split("_", 1)[0]

    @property
    def type_name(self):
        return PLUGIN_TYPES.get(self.type, "unspecified plugin type")

    @property
    def short_name(self):
        """Name without the type prefix (the name SASstudio used: 'profile__power_law')."""
        return self.name.split("_", 1)[1] if "_" in self.name else self.name

    @property
    def symbol(self):
        return "sasfit_" + self.name

    @property
    def library(self):
        return self.collection if self.collection == "libsasfit" else "lib" + self.collection

    @property
    def builtin(self):
        """True for functions compiled into libsasfit itself (no plugin header)."""
        return self.collection == "libsasfit"

    @property
    def parameter_names(self):
        return [p.name for p in self.parameters]

    @property
    def defaults(self):
        return [p.default for p in self.parameters]

    def __str__(self):
        lines = [f"{self.name}  ({self.type_name}: {self.label})", f"  library: {self.library}, group: {self.group}"]
        if self.brief:
            lines.append(f"  {self.brief}")
        for i, p in enumerate(self.parameters):
            lines.append(f"  p[{i}] {p}")
        return "\n".join(lines)


def _brief(raw):
    b = _clean(raw)
    return "" if b.startswith("<some brief description") else b


def _parse_float(s, default=0.0):
    try:
        return float(s)
    except (TypeError, ValueError):
        return default


def _parse_bounds(s):
    nums = re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[-+]?inf", s or "")
    if len(nums) >= 2:
        return (float(nums[0]), float(nums[1]))
    return (float("-inf"), float("inf"))


_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[-+]?inf"
#: table cells of a parameter row: "(default=10)" and the domain "[0;+inf)", "(-inf;+inf)", "(0;1]"
_CELL_DEFAULT = re.compile(rf"^\(\s*default\s*=\s*({_NUM})\s*\)$", re.I)
_BOUND = rf"{_NUM}|[A-Za-z_][\w.]*"   # a number or the name of another parameter ("[R1;+inf)")
_CELL_DOMAIN = re.compile(rf"^([\[(])\s*({_BOUND})\s*;\s*({_BOUND})\s*([\])])$", re.I)


def _parse_parameters(block):
    """Parameter rows of the table: name (``\\b`` cell), description, and optionally the cells
    ``(default=value)`` and the domain ``[lo;hi)`` (any order after the name). Older tables with plain numbers
    in the 3rd/4th cell are read positionally."""
    params = []
    cur = None
    for raw in _CELL.findall(block):
        cell = raw.strip()
        m = re.match(r"\\b\s+(.*)", cell, re.S)
        if m:  # new parameter name
            cur = [_clean(m.group(1))]
            params.append(cur)
        elif cur is not None:
            cur.append(_clean(cell))
    out = []
    for c in params:
        desc, default, bounds, rest, found, domain = None, None, None, [], False, ""
        for cell in c[1:]:
            md = _CELL_DEFAULT.match(cell)
            mb = _CELL_DOMAIN.match(cell)
            if md:
                default, found = float(md.group(1)), True
            elif mb:
                lo, hi = (_parse_float(mb.group(2), float("-inf")), _parse_float(mb.group(3), float("inf")))
                bounds, found, domain = (lo, hi), True, cell
            elif desc is None:
                desc = cell
            else:
                rest.append(cell)
        if not found and len(c) > 2:  # legacy: positional default and bounds
            default = _parse_float(c[2])
            bounds = _parse_bounds(c[3]) if len(c) > 3 else None
        info = ParameterInfo(name=c[0], description=desc or "", default=0.0 if default is None else default,
                             bounds=bounds if bounds is not None else (float("-inf"), float("inf")))  # fmt: skip
        info.in_table = found
        info.domain = domain    # the domain cell as written ("[R1;+inf)": bound given by another parameter)
        out.append(info)
    return out


def _with_defaults(params, sec):
    """The older paragraph "\\par Default values and domains:" fills in parameters without table cells."""
    if params and all(getattr(p, "in_table", False) for p in params):
        return params
    d = _DEFAULTS.search(sec)
    if not (d and params):
        return params
    filled = _apply_defaults(params, d.group(1))
    return [p if getattr(p, "in_table", False) else f for p, f in zip(params, filled)]


def parse_header(filename):
    """Return the list of :class:`PluginInfo` documented in one header file."""
    with open(filename, "r", errors="replace") as fh:
        text = fh.read()
    collection = os.path.splitext(os.path.basename(filename))[0]
    marks = list(_SECTION.finditer(text))
    out = []
    for i, m in enumerate(marks):
        sec = text[m.end() : marks[i + 1].start() if i + 1 < len(marks) else len(text)]
        d = _DEFGROUP.search(sec)
        name = d.group(1) if d else m.group(1)
        label = _clean(d.group(2)) if d else name
        g = _INGROUP.search(sec)
        b = _BRIEF.search(sec)
        p = _PARAMS.search(sec)
        out.append(
            PluginInfo(
                name=name,
                label=label,
                collection=collection,
                group=g.group(1) if g else "",
                brief=_brief(b.group(1)) if b else "",
                parameters=_with_defaults(_parse_parameters(p.group(1)) if p else [], sec),
                header=filename,
            )
        )
    return out


def core_infos():
    """PluginInfo entries for the model functions built into libsasfit."""
    from .core_functions import (
        CORE_C,
        CORE_EXPORTS,
        CORE_GUI,
        CORE_LABELS,
        CORE_PARAMETERS,
    )

    out = []
    for name, _, _ in CORE_EXPORTS:
        pars = [ParameterInfo(n, d) for n, d in CORE_PARAMETERS.get(name, [])]
        gui = CORE_GUI.get(name)
        out.append(
            PluginInfo(name=name, label=CORE_LABELS.get(name, name.split("_", 1)[1]), collection="libsasfit",
                       group="libsasfit", parameters=pars, brief=gui[2] if gui else "",
                       hidden=gui is None, menu_path=gui[1] if gui else (),
                       c_name=CORE_C.get(name, (name, -1))[0], kernel=CORE_C.get(name, (name, -1))[1])
        )
    return out


@lru_cache(maxsize=8)
def _catalogue(dirs):
    cat = {p.name: p for p in core_infos()}
    for d in dirs:  # later directories override earlier ones
        if not os.path.isdir(d):
            continue
        for fn in sorted(os.listdir(d)):
            if fn.startswith("sasfit_") and fn.endswith(".h"):
                for pi in parse_header(os.path.join(d, fn)):
                    cat[pi.name] = pi
    return cat


def catalogue(header_dirs=None):
    """Dict name -> :class:`PluginInfo` of all documented SASfit functions.

    ``header_dirs`` defaults to :func:`pysasfit.studio.paths.header_dirs`
    (the headers shipped with pysasfit, then those next to the plugin
    libraries, which take precedence).
    """
    dirs = tuple(header_dirs) if header_dirs is not None else tuple(paths.header_dirs())
    return dict(_catalogue(dirs))


def info(name, header_dirs=None):
    """Look up one function by its full name ('ff_sphere') or short name ('sphere')."""
    cat = catalogue(header_dirs)
    if name in cat:
        return cat[name]
    key = name.lower().replace(" ", "_")
    hits = [p for p in cat.values() if p.short_name.lower() == key or p.name.lower() == key]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        hits = [p for p in cat.values() if p.label.lower() == name.lower()]
        if len(hits) == 1:
            return hits[0]
    if len(hits) > 1:
        raise KeyError(f"'{name}' is ambiguous: {', '.join(h.name for h in hits)}")
    raise KeyError(f"no SASfit function '{name}' (try pysasfit.studio.search('{name}'))")


def search(*words, type=None, header_dirs=None):
    """Functions whose name, label, group or brief contains all ``words`` (case-insensitive)."""
    words = [w.lower() for w in words]
    out = []
    for p in catalogue(header_dirs).values():
        if type is not None and p.type != type:
            continue
        hay = " ".join([p.name, p.label, p.group, p.brief]).lower()
        if all(w in hay for w in words):
            out.append(p)
    return sorted(out, key=lambda p: p.name)


def write_profiles(out_dir, header_dirs=None, source_dir=None):
    """Write one ``profile_<name>.txt`` per function (port of SASstudio's generate_plugin_profiles.py).

    Each file lists the parameters with their descriptions. If ``source_dir``
    (a SASfit ``src/plugins`` tree) is given, the ``#define X param->p[i]``
    lines of ``sasfit_<name>.c`` are prepended, as in the original script.
    """
    os.makedirs(out_dir, exist_ok=True)
    written = []
    sources = {}
    if source_dir:
        for root, _, files in os.walk(source_dir):
            for f in files:
                if f.startswith("sasfit_") and f.endswith(".c"):
                    sources[f[7:-2]] = os.path.join(root, f)
    for p in catalogue(header_dirs).values():
        text = ""
        src = sources.get(p.name)
        if src:
            with open(src, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if "#define" in line and "param->p" in line:
                        text += line.split("#define", 1)[1].lstrip()
        text += "".join(f"{q.name}: {q.description}\n" for q in p.parameters)
        fn = os.path.join(out_dir, f"profile_{p.name}.txt")
        with open(fn, "w", encoding="utf-8") as fh:
            fh.write(text)
        written.append(fn)
    return written
