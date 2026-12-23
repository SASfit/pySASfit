"""MyST page of one plugin sheet: the hand-written :class:`~.model.Sheet` plus everything computed from the port."""

from __future__ import annotations

import math
import os
import re
import shutil
import sys

import numpy as np

from . import figures

TYPE_NAMES = {"ff": "form factor", "sq": "structure factor", "sd": "size distribution", "peak": "peak",
              "peaks": "peak"}  # fmt: skip
KIND_UNITS = {"length": "nm", "sld": "[η]", "angle": "deg", "count": "–", "fraction": "–", "dimensionless": "–",
              "exponent": "–", "intensity": "[I]", "dummy": "", "inverse_length": "nm⁻¹"}  # fmt: skip


def collection_of(spec):
    origin = getattr(spec, "origin", "")
    if origin:  # models of other packages (Jscatter): their own folder of pages
        return re.sub(r"[^a-z0-9]+", "_", origin.lower()).strip("_")
    parts = (spec.source or "").split("/")
    return parts[1] if len(parts) > 2 and parts[0] == "plugins" else "libsasfit"


def module_of(name):
    for modname, mod in sorted(sys.modules.items()):
        if modname.startswith("pysasfit.studio.ports.") and mod is not None:
            for d in getattr(mod, "SPECS", ()) or ():
                if isinstance(d, dict) and d.get("name") == name:
                    return modname
    return ""


HEADER_DIRS: list = []  # plugin header folders (generator option --headers); empty: no menu entry
#: figures taken over from the SASfit manual (SASfitGit/doc/images, PDF converted to PNG): Sheet.images
IMAGE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")


def header_info(name):
    if not HEADER_DIRS:
        return None
    try:
        from pysasfit.studio import headers

        hi = headers.catalogue(HEADER_DIRS).get(name)
        return hi if hi is not None and hi.collection != "libsasfit" else None
    except Exception:  # noqa: BLE001
        return None


def _fmt(v):
    return figures._fmt(float(v))


def _domain(prm, override):
    if override:
        return override
    if prm.kind == "dummy":
        return "unused"
    return prm.bounds_text().replace("inf", "∞")


def _param_table(spec, sheet, p):
    rows = ["| p[i] | name | meaning | unit | default | domain |", "|---:|---|---|---|---:|---|"]
    for i, prm in enumerate(spec.params):
        h = sheet.params.get(i)
        desc = h.desc if h else ("unused" if prm.kind == "dummy" else (prm.doc or ""))
        unit = h.unit if (h and h.unit) else KIND_UNITS.get(prm.kind, "")
        dflt = "" if prm.kind == "dummy" else _fmt(p[i])
        rows.append(f"| {i} | `{prm.name}` | {desc} | {unit} | {dflt} | {_domain(prm, h.domain if h else '')} |")
    return "\n".join(rows)


def _rules(spec):
    msgs = []
    for r in spec.rules:
        m = getattr(r, "message", None)
        if m is None:
            m = getattr(r, "_text", "")
        if m:
            m = re.sub(r"\s*\((?:\?|%\w+|\{:g\})\)", "", str(m)).strip()
            msgs.append(f"error if `{m}`" if not m.lower().startswith(("vector", "the ")) else m)
    return msgs


def _validation(spec):
    origin = getattr(spec, "origin", "")
    if origin:
        return (f"Python-only model; compared with {origin} and with limiting cases in "
                f"`tests/studio/test_jscatter_models.py` (deviations from {origin} are explained in the notes).")
    if not spec.c_reference:
        return "The C plugin is known to deviate; the port is not compared with it (see the notes)."
    if spec.c_integrates:
        return (f"Port and C function agree to a relative deviation ≤ {spec.rtol:g} (the C code integrates "
                "numerically with SASfit's precision setting).")  # fmt: skip
    return f"Port and C function agree to a relative deviation ≤ {spec.rtol:g}."


def _example(spec, sheet, p, modname):
    n = len(spec.parameters)
    pv = ", ".join(_fmt(v) for v in p[:n])
    names = ", ".join(spec.parameters)
    lo, hi = sheet.plot.q
    lines = ["```python", "import numpy as np", "from pysasfit.studio import ports", "",
             f'f = ports.get("{spec.name}")', f"p = f.defaults()[:{n}]  # [{names}] = [{pv}]"]  # fmt: skip
    kind = sheet.plot.kind
    for i, v in sheet.plot.params.items():
        lines.append(f"p[{i}] = {_fmt(v)}  # {spec.parameters[i]}, as in the plots")
    if kind == "2d":
        lines += [f"p[{spec.psi_index}] = 30.0  # direction of q on the detector, psi in degrees",
                  f"q = np.linspace(0.0, {_fmt(sheet.plot.qmax)}, 200)", "I = f.intensity(q, p)"]  # fmt: skip
    elif kind == "ff":
        lines += [f"q = np.logspace({math.log10(lo):.3g}, {math.log10(hi):.3g}, 200)", "I = f.intensity(q, p)"]
    elif kind == "sq" and sheet.plot.loglog:
        lines += [f"q = np.logspace({math.log10(lo):.3g}, {math.log10(hi):.3g}, 200)", "S = f.intensity(q, p)"]
    elif kind == "sq":
        lines += [f"q = np.linspace({_fmt(lo)}, {_fmt(hi)}, 200)", "S = f.intensity(q, p)"]
    elif kind in ("gr", "ur"):
        what = "g(r)" if kind == "gr" else "U(r)/kT"
        lines += [f"r = np.linspace({_fmt(lo)}, {_fmt(hi)}, 200)", f"y = f.intensity(r, p)  # {what}, argument r"]
    else:
        lines += [f"x = np.linspace({_fmt(lo)}, {_fmt(hi)}, 200)", "y = f.intensity(x, p)  # f(x)"]
    if spec.amplitude is not None and kind in ("ff", "2d"):
        lines.append("F = f.amplitude(q, p)  # scattering amplitude")
    if spec.volume is not None and kind == "ff":
        lines.append(f"V = f.volume(np.array([p[0]]), p, 0)  # volume for {spec.parameters[0]} = p[0]")
    lines.append("```")
    return "\n".join(lines)


def _image(path, alt, width):
    """MyST image directive in colon-fence form (``:::{image} path``): Markdown formatters (Prettier, editor
    format-on-save) treat a back-tick fence as a code block and drop the argument after ``{image}``."""
    return [f":::{{image}} {path}", f":alt: {alt}", f":width: {width}", ":::"]


def write(sheet, spec, out_dir, *, rel_fig="fig"):
    """Write ``<out_dir>/<name>.md`` and its figures into ``<out_dir>/<rel_fig>/``; returns the page path."""
    figures.style()
    os.makedirs(os.path.join(out_dir, rel_fig), exist_ok=True)
    n = len(spec.parameters)
    p0 = np.asarray(spec.defaults(), float)[: max(n, 1)].copy()
    p = p0.copy()
    for i, v in sheet.plot.params.items():
        p[i] = v
    name = spec.name
    prefix = name.split("_", 1)[0]
    coll = collection_of(spec)
    modname = module_of(name)
    hi = header_info(name)

    figs = {}

    def fig(key, ext="svg"):
        fn = f"{name}_{key}.{ext}"
        figs[key] = f"{rel_fig}/{fn}"
        return os.path.join(out_dir, rel_fig, fn)

    if sheet.sketch is not None:
        figures.draw_sketch(sheet, p, fig("sketch"))
    if sheet.profile is not None:
        figures.plot_profile(sheet, p, fig("profile"))
    extras = []
    for key, caption, fn, size in sheet.extra_sketches:
        figures.draw_extra(fn, p, fig(key), size)
        extras.append((figs[key], caption))
    manual = []  # figures of the SASfit manual, copied next to the generated ones (one copy per collection)
    for entry in sheet.images:
        rel, caption = entry[0], entry[1]
        width = entry[2] if len(entry) > 2 else "440px"
        src = os.path.join(IMAGE_DIR, rel)
        fn = "sasfit_" + rel.replace("/", "_")
        dst = os.path.join(out_dir, rel_fig, fn)
        if not os.path.exists(dst) or os.path.getmtime(dst) < os.path.getmtime(src):
            shutil.copyfile(src, dst)
        manual.append((f"{rel_fig}/{fn}", caption, width))
    if sheet.plot.kind == "2d":
        figures.plot_2d(spec, sheet, p, fig("map", "png"))
        if sheet.plot.extra_1d:
            figures.plot_cuts(spec, sheet, p, fig("cuts"))
    else:
        figures.plot_1d(spec, sheet, p, fig("plot"))
    if sheet.pair is not None:
        figures.plot_pair(spec, sheet, p, fig("pair"))
    extra_plots = []
    for key, caption, fn, size in sheet.extra_plots:
        figures.draw_extra_plot(fn, spec, p, fig(key), size)
        extra_plots.append((figs[key], caption))
    numbers = figures.key_numbers(spec, sheet, p)

    # every sheet starts on a new page in the PDF book (raw LaTeX, ignored by the HTML builder); the labels stay
    # directly in front of the title they point to
    L = ["```{raw} latex", "\\clearpage", "```", ""]
    L += [f"({v})=" for v in sheet.variants] + [f"({name})=", f"# {sheet.title}", ""]
    origin = getattr(spec, "origin", "")
    if origin:
        L.append(f"`{name}` · {TYPE_NAMES.get(prefix, prefix)} · {origin} model (Python)")
    else:
        L.append(f"`{name}` · {TYPE_NAMES.get(prefix, prefix)} · plugin `{coll}`")
    L.append("")
    if origin:  # no C function: the names under which pySASstudio offers the model
        exports = [f"`{name}`", f"`{name.split('_', 1)[0]}_py_{name.split('_', 1)[1]}` (pySASstudio)"]
    else:
        exports = [f"`sasfit_{name}`"] + [f"`sasfit_{v}`" for v in sheet.variants]
    if spec.amplitude is not None:
        exports.append("`_f` (amplitude)")
    if spec.volume is not None:
        exports.append("`_v` (volume)" if prefix == "ff" else "`_v` ([statistics](../statistics_v.md))")
    info = [("Function", ", ".join(exports)), ("Type", TYPE_NAMES.get(prefix, prefix))]
    if origin:
        info.append(("Origin", f"model of {origin}, implemented in Python in pySASfit (no SASfit C plugin)"))
    else:
        info.append(("Plugin", f"`{coll}`"))
    if origin and spec.group.startswith("menu:"):
        path = " ▸ ".join([*spec.group[len("menu:"):].split("/"), spec.label or sheet.title])
        info.append(("pySASstudio menu", path))
    elif hi is not None:
        info.append(("SASfit menu", f"{hi.label} (group `{hi.group}`, header `{hi.collection}.h`)"))
    elif spec.label or spec.group:
        info.append(("SASfit menu", f"{spec.label or sheet.title} (group `{spec.group}`)"))
    if spec.source:
        info.append(("C source", f"`src/{spec.source}`"))
    if modname:
        info.append(("Python port", f"`{modname}`"))
    orient = (f"ψ-dependent (2D): ψ = p[{spec.psi_index}], direction of q on the detector"
              if spec.psi_index is not None else "isotropic (depends only on the modulus q of the scattering vector)")  # fmt: skip
    if prefix in ("ff", "sq"):
        info.append(("Orientation", orient))
    info.append(("Validation", _validation(spec)))
    L += ["| | |", "|---|---|"] + [f"| **{k}** | {v} |" for k, v in info] + [""]

    L += ["## Description", "", sheet.summary.strip(), ""]

    if "sketch" in figs or "profile" in figs or extras or manual:
        L += ["## Sketch", ""]
        if "sketch" in figs and "profile" in figs:
            L += ["::::::{grid} 2", ":gutter: 2", "", "::::{grid-item}",
                  *_image(figs["sketch"], f"sketch of {sheet.title}", "100%"), "::::",
                  "::::{grid-item}", *_image(figs["profile"], "scattering length density profile", "100%"), "::::",
                  "::::::", ""]  # fmt: skip
        elif "sketch" in figs or "profile" in figs:
            k = "sketch" if "sketch" in figs else "profile"
            L += [*_image(figs[k], f"sketch of {sheet.title}", "360px"), ""]
    for path, caption in extras:
        L += [f":::{{figure}} {path}", f":alt: {caption.split(':')[0]}", ":width: 600px", "", caption, ":::", ""]
    for path, caption, width in manual:
        L += [f":::{{figure}} {path}", f":alt: {caption.split(':')[0].split('.')[0]}", f":width: {width}", "",
              f"{caption} (Figure from the SASfit manual.)", ":::", ""]

    L += ["## Mathematics", "", sheet.math.strip(), ""]

    L += ["## Parameters", "", _param_table(spec, sheet, p0), ""]
    rules = _rules(spec)
    if rules:
        L += ["Conditions between parameters (checked before evaluation):", ""] + [f"- {m}" for m in rules] + [""]
    if sheet.plot.params:
        ch = ", ".join(f"`{spec.parameters[i]}` = {_fmt(v)}" for i, v in sheet.plot.params.items())
        L += [f"The plots and numbers below use the defaults with {ch}.", ""]
    L += [
        sheet.units or (
            "Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering "
            "length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an "
            "absolute intensity)."
        ),
        "",
    ]

    L += ["## Plots", ""]
    if sheet.plot.kind == "2d":
        L += [
            *_image(figs["map"], "detector maps", "100%"), "",
            (
                "Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; "
                "see {doc}`../../../conventions`), logarithmic colour scale common to all panels."
            ),
            "",
        ]  # fmt: skip
        if "cuts" in figs:
            L += [*_image(figs["cuts"], "I(q) along q_x and q_y", "560px"), ""]
    else:
        what = "the default parameters" if not sheet.plot.vary else (
            f"the default parameters (black) and other values of `{spec.parameters[sheet.plot.vary[0]]}`")
        L += [*_image(figs["plot"], f"plot of {name}", "560px"), "",
              f"Computed with the Python port for {what}.", ""]  # fmt: skip

    for path, caption in extra_plots:
        L += [f":::{{figure}} {path}", f":alt: {caption.split(':')[0]}", ":width: 560px", "", caption, ":::", ""]
    if "pair" in figs:
        L += ["## Interaction potential and pair correlation", "",
              *_image(figs["pair"], "interaction potential, Mayer function and g(r)", "100%"), "",
              ("Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, "
               "whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. "
               + ("Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed "
                  "numerically from S(q) of the port (Lanczos window against truncation ringing), with the "
                  "number density n of the parameters." if sheet.pair.density else "")), ""]  # fmt: skip
    if numbers:
        L += ["## Characteristic values (default parameters)", "", "| quantity | value | remark |",
              "|---|---:|---|"] + [f"| {a} | {_fmt(b)} | {c} |" for a, b, c in numbers] + [""]  # fmt: skip

    L += ["## Python", "", _example(spec, sheet, p0, modname), ""]

    notes = list(sheet.notes)
    if spec.notes:
        notes.append(f"Port notes: {spec.notes}")
    if notes:
        L += ["## Notes", ""] + [f"- {t}" for t in notes] + [""]
    if sheet.history:
        L += ["## History", ""] + [f"- {t}" for t in sheet.history] + [""]
    if sheet.references:
        L += ["## References", ""] + [f"{k}. {r.markdown()}" for k, r in enumerate(sheet.references, 1)] + [""]
    if sheet.see_also or sheet.relations or sheet.counterparts:
        L += ["## See also", ""]
    if sheet.see_also:
        L += [", ".join(_link(s) for s in sheet.see_also), ""]
    if sheet.relations:
        L += ["Cross-checked relations (regression tests of pySASfit):", ""]
        L += [f"- {text.replace('{a}', _link(a)).replace('{b}', _link(b))}" for a, b, text in sheet.relations] + [""]
    if sheet.counterparts:
        L += ["The same model in other packages:", ""]
        for fn, pkg, model, remark in sheet.counterparts:
            who = "" if fn == name else f" (for `{fn}`)"
            label = model if " " in model else f"`{model}`"
            L += [f"- {pkg} {label}{who}: {remark}"]
        L += [""]
    path = os.path.join(out_dir, f"{name}.md")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    for v, vtitle in sheet.variants.items():
        write_variant(v, vtitle, name, sheet.title, out_dir)
    return path


def write_variant(name, title, main, main_title, out_dir):
    """Short page of a function documented on the sheet ``main`` (so that pySASstudio's F1, which looks for
    ``<name>.html``, finds it); it forwards the browser to the sheet."""
    L = ["---", "orphan: true", "---", "", f"# {title}", "",
         f"`{name}` is documented together with related functions on the sheet "
         f"[{main_title}]({main}.md).", "",
         "```{raw} html", f'<meta http-equiv="refresh" content="0; url={main}.html">', "```", ""]  # fmt: skip
    path = os.path.join(out_dir, f"{name}.md")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    return path


_KNOWN: set = set()  # names that have a sheet in this run (filled by the generator; others are plain code)


def _link(name):
    """{ref} link to the sheet of a function of this run, plain code otherwise."""
    return f"{{ref}}`{name}`" if name in _KNOWN else f"`{name}`"
