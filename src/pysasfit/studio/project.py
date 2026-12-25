"""Save and reload an explorer session (``*.sasstudio``): mixture, parameters, fit selection, data sets, global
parameters and links, fit settings.

The file is plain JSON.  The data are stored inside the file, so a project stays usable when the original
data file moves.  The SASfit installation is *not* stored (it is a property of the computer).
"""

from __future__ import annotations

import copy
import json
import math
import os
import re

import numpy as np

from .contribution_panel import ROLES

FORMAT = "pysasfit-studio-project"
VERSION = 1  # several data sets, global parameters and links are additions: older versions read the first data set
SUFFIX = ".sasstudio"


def _num(x):
    x = float(x)
    return x if math.isfinite(x) else None


def _row(row):
    lo, hi = row.bounds_text()
    return {"value": float(row.value), "fit": bool(row.is_fit()), "lower": lo, "upper": hi}


def _background_settings(ex):
    """The background tab (on/off, correction factor and its parameter rows) for the project file."""
    panel = getattr(ex, "bg_panel", None)
    if panel is None:
        return {}
    st = panel.state()
    return {"bg_on": st["bg_on"], "bg_corr": st["bg_corr"], "bg_corr_target": st["bg_corr_target"],
            "bg_corr_rows": {r.name: _row(r) for r in panel.corr_rows}, "bg_subtract": panel.sub_box.isChecked()}  # fmt: skip


def _load_background_settings(ex, d):
    panel = getattr(ex, "bg_panel", None)
    if panel is None:
        return
    panel.set_state({"background": panel.bg_row.value, "bg_A": panel.bgA_row.value, "bg_alpha": panel.bgalpha_row.value,
                     "bg_on": d.get("bg_on", True), "bg_corr": d.get("bg_corr"),
                     "bg_corr_target": d.get("bg_corr_target", "background")})  # fmt: skip
    for name, rd in (d.get("bg_corr_rows") or {}).items():
        _set_row(panel.corr_row(name), rd)
    panel.sub_box.setChecked(bool(d.get("bg_subtract", False)))
    ex._structure_changed()


def _current_index(ex):
    """Index of the contribution shown (-1: the background tab); older explorers: the tab index."""
    f = getattr(ex, "current_contribution_index", None)
    return f() if f is not None else ex.tabs.currentIndex()


def _set_current_index(ex, i):
    f = getattr(ex, "set_current_contribution", None)
    if f is not None:
        f(int(i))
    elif 0 <= i < ex.tabs.count():
        ex.tabs.setCurrentIndex(i)


def _set_row(row, d):
    if row is None or d is None:
        return
    row.lower.setText(str(d.get("lower", "")))
    row.lower._last = row.lower.text()
    row.upper.setText(str(d.get("upper", "")))
    row.upper._last = row.upper.text()
    row.set_value(d["value"], emit=True)
    row.set_fit(d.get("fit", False), emit=True)


def to_dict(ex):
    """The state of explorer ``ex`` as a JSON-able dictionary."""
    fp = ex.fit_panel
    contribs = []
    for p in ex.panels():
        c = {
            "ff": p.names["ff"], "sd": p.names["sd"], "sq": p.names["sq"], "approach": p.approach(),
            "scale": _row(p.scale_row), "parameters": {}, "datasets": p.datasets_text(),
            "on": bool(getattr(p, "enabled", lambda: True)()),
            "subtract": bool(getattr(p, "sub_box", None) is not None and p.sub_box.isChecked()),
        }  # fmt: skip
        ff_rows = p.param_rows["ff"]
        c["distributed"] = ff_rows[p._dist].name if 0 <= p._dist < len(ff_rows) else None
        for role in ROLES:
            c["parameters"][role] = {r.name: _row(r) for r in p.param_rows[role]}
        contribs.append(c)
    d = {
        "format": FORMAT, "version": VERSION,
        "background": _row(ex.bg_row), "bg_A": _row(ex.bgA_row), "bg_alpha": _row(ex.bgalpha_row),
        **_background_settings(ex),
        "contributions": contribs, "current": _current_index(ex),
        "integration": dict(ex.integration),
        "plot": {
            "qmin": ex.qmin.text(), "qmax": ex.qmax.text(), "points": ex.npoints.value(), "units": ex.units.currentIndex(),
            "logx": ex.logx.isChecked(), "logy": ex.logy.isChecked(), "autoscale": ex.autoscale.isChecked(),
            "mode": ex.mode_combo.currentData(), "parts": ex.show_parts.isChecked(), "sliders": ex.show_sliders,
        },
        "data": None,
        "fit": {
            "q_scale": fp.q_scale.text(), "fit_qmin": fp.fit_qmin.text(), "fit_qmax": fp.fit_qmax.text(),
            "backend": fp.backend.currentData(), "algorithm": fp.algorithm.currentData(), "max_eval": fp.max_eval.value(),
            "polish": fp.polish.isChecked(), "vp": fp.vp.isChecked(), "cache": fp.cache_requested(), "coarse": fp.coarse.isChecked(), "grid": fp.grid.isChecked(), "constraints": fp.constraints.toPlainText(), "priors": fp.priors.toPlainText(),
            "result": fp.result.toPlainText(),
            "globals": [[n, v, f, _num(lo), _num(hi)] for n, v, f, lo, hi in fp.global_table_values()],
            "links": fp.links_edit.toPlainText(), "local": sorted(fp.local_addresses()),
        },
        "datasets": [], "current_ds": ex.current_ds,
        "transform": _tr(getattr(ex, "_tr_global", None)),
        "polarisation": getattr(ex, "_pol_global", None),
        "resolution": dict(getattr(ex, "_res_global", None) or {"kind": "none"}),
        "overrides": {str(k): v for k, v in ex.overrides.items()},
    }  # fmt: skip
    ex._store_bg()
    for dt in ex.datasets:
        item = {
            "name": dt["name"], "q": [_num(v) for v in dt["q"]], "I": [_num(v) for v in dt["I"]],
            "sigma": [_num(v) for v in dt["sigma"]], "bg": dict(dt["bg"]),
        }  # fmt: skip
        if dt.get("transform") is not None:  # SESANS / MSAS (additions: older versions ignore them)
            item["transform"] = _tr(dt["transform"])
        if dt.get("polarisation"):  # polarised neutrons (studio.polarisation)
            item["polarisation"] = dict(dt["polarisation"])
        if dt.get("dq") is not None:  # the q resolution of the points (4th column of the file)
            item["dq"] = [_num(v) for v in dt["dq"]]
            item["dq_from_file"] = bool(dt.get("dq_from_file"))
        if dt.get("resolution"):  # how the model is smeared with it; projects without it: not at all
            item["resolution"] = dict(dt["resolution"])
        ses = dt.get("sesans")
        if ses:
            item["domain"] = "delta"
            item["sesans"] = {
                key: [[_num(v) for v in ses[key][0]], [_num(v) for v in ses[key][1]]] for key in ("G", "P") if ses.get(key)
            }  # fmt: skip
            if ses.get("lam") is not None:
                item["sesans"]["lam"] = [_num(v) for v in ses["lam"]]
            if ses.get("options"):
                item["sesans"]["options"] = dict(ses["options"])
        d["datasets"].append(item)
    if d["datasets"]:
        d["data"] = d["datasets"][0]  # read by version 1
    return d


def _tr(s):
    """Transform settings as JSON (numbers, strings, None)."""
    if not s:
        return None
    return {k: (_num(v) if isinstance(v, float) else v) for k, v in s.items()}


def save(ex, path):
    """Write the session of explorer ``ex`` to ``path`` (``.sasstudio`` is appended if there is no suffix); returns the path."""
    path = str(path)
    if not os.path.splitext(path)[1]:
        path += SUFFIX
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(to_dict(ex), fh, indent=1)
    return path


def _current_parameter_names(d):
    """Project ``d`` with the present names of the parameters that were renamed since it was written
    (:data:`.functions.RENAMED_PARAMETERS`): the parameter rows, the distributed parameter, the fit addresses and the
    constraint, prior and link texts. Without this a value under its old name is ignored and the default is used.
    Returns ``d`` itself if nothing was renamed, else a changed copy."""
    from .functions import renamed_parameters

    n, copied = len(d["contributions"]), False
    for i in range(n):
        for role in ROLES:
            for old, new in renamed_parameters(d["contributions"][i].get(role) or "").items():
                rows = d["contributions"][i]["parameters"].get(role, {})
                if old not in rows or new in rows:
                    continue  # written with the present name
                if not copied:
                    d, copied = copy.deepcopy(d), True
                c = d["contributions"][i]
                c["parameters"][role] = {new if k == old else k: v for k, v in c["parameters"][role].items()}
                if role == "ff" and c.get("distributed") == old:
                    c["distributed"] = new
                a_old, a_new = f"{i}.{role}.{old}", f"{i}.{role}.{new}"
                f = d.setdefault("fit", {})
                f["local"] = [a_new if a == a_old else a for a in f.get("local", [])]
                d["overrides"] = {k: {a_new if a == a_old else a: v for a, v in ov.items()}
                                  for k, ov in (d.get("overrides") or {}).items()}
                # labels (c2.ff.R, with one contribution also ff.R) and identifiers (c2_ff_R) in the texts
                pre = rf"(?:c{i + 1}[._]){'?' if n == 1 else ''}{role}[._]"
                for key in ("constraints", "priors", "links"):
                    if f.get(key):
                        f[key] = re.sub(rf"(?<![\w.])({pre}){re.escape(old)}(?!\w)", rf"\g<1>{new}", f[key])
    return d


def load_dict(ex, d):
    """Rebuild the session of explorer ``ex`` from a dictionary written by :func:`to_dict`."""
    if d.get("format") != FORMAT:
        raise ValueError("not a pySASfit studio project file")
    if int(d.get("version", 1)) > VERSION:
        raise ValueError(f"the project was written by a newer version (format {d['version']})")
    d = _current_parameter_names(d)
    pl = d.get("plot", {})
    if "integration" in d:
        ex.integration = {**ex.integration, **d["integration"]}
    old = ex.panels()
    for c in d["contributions"]:
        p = ex.add_contribution(c["ff"], c.get("sd"), c.get("sq"))
        p.set_approach(c.get("approach", "monodisperse"))
        ff_rows = {r.name: r for r in p.param_rows["ff"]}
        if c.get("distributed") in ff_rows and ff_rows[c["distributed"]].radio.isEnabled():
            ff_rows[c["distributed"]].radio.setChecked(True)
        for role in ROLES:
            rows = {r.name: r for r in p.param_rows[role]}
            for name, rd in c["parameters"].get(role, {}).items():
                _set_row(rows.get(name), rd)
        _set_row(p.scale_row, c.get("scale"))
        p.set_datasets_text(c.get("datasets", "all"))
        if hasattr(p, "set_enabled"):
            p.set_enabled(c.get("on", True))
            p.set_subtracted(c.get("subtract", False))
    for w in old:
        ex.tabs.removeTab(ex.tabs.indexOf(w))
        w.deleteLater()
    ex._structure_changed()
    _set_current_index(ex, d.get("current", 0))
    _load_background_settings(ex, d)
    _set_row(ex.bg_row, d.get("background"))
    _set_row(ex.bgA_row, d.get("bg_A"))
    _set_row(ex.bgalpha_row, d.get("bg_alpha"))
    ex.clear_data()
    nan = lambda v: np.array([np.nan if x is None else x for x in v], float)  # noqa: E731
    sets = d.get("datasets") or ([d["data"]] if d.get("data") else [])
    if sets and sets[0].get("bg"):      # the rows hold the background of the data set being added
        b0 = sets[0]["bg"]
        ex.bg_row.set_value(b0["background"], emit=False)
        ex.bgA_row.set_value(b0["bg_A"], emit=False)
        ex.bgalpha_row.set_value(b0["bg_alpha"], emit=False)
        panel = getattr(ex, "bg_panel", None)
        if panel is not None and b0.get("bg_corr_p") and panel.corr_rows:
            for r, v in zip(panel.corr_rows, b0["bg_corr_p"]):
                if v is not None:
                    r.set_value(v, emit=False)
    if d.get("transform") and hasattr(ex, "_tr_global"):
        ex._tr_global.update(d["transform"])
    if hasattr(ex, "_pol_global"):
        ex._pol_global = d.get("polarisation")
    if hasattr(ex, "set_resolution"):
        ex._res_global = {**ex._res_global, "kind": "none", **(d.get("resolution") or {})}
    for dt in sets:
        ses = None
        if dt.get("sesans"):
            ses = {key: tuple(nan(v) for v in dt["sesans"][key]) for key in ("G", "P") if dt["sesans"].get(key)}
            ses["lam"] = nan(dt["sesans"]["lam"]) if dt["sesans"].get("lam") else None
            ses["options"] = dt["sesans"].get("options")
        kw = {}
        if dt.get("transform") is not None or ses is not None:
            kw = {"transform": dt.get("transform"), "sesans": ses}
        if dt.get("polarisation"):
            kw["polarisation"] = dt["polarisation"]
        if hasattr(ex, "set_resolution"):  # projects from before 2026-12-25 have no resolution: their fits were not smeared
            kw["dq"] = nan(dt["dq"]) if dt.get("dq") else None
            kw["resolution"] = dt.get("resolution") or {"kind": "none"}
        ex.add_dataset(nan(dt["q"]), nan(dt["I"]), nan(dt["sigma"]), dt.get("name", "data"), bg=dt.get("bg"), **kw)
        if dt.get("dq"):
            ex.datasets[-1]["dq_from_file"] = bool(dt.get("dq_from_file"))
    if sets:
        ex.current_ds = 0
        if sets[0].get("bg") is None:      # version 1: the background rows hold that of the one data set
            ex._store_bg()
        cur = int(d.get("current_ds", 0))
        if 0 <= cur < len(ex.datasets):
            ex.current_ds = cur
            ex._load_bg(cur)
            ex._refresh_ds_combo()
        if hasattr(ex, "_load_tr"):
            ex._load_tr(ex.current_ds)
    elif hasattr(ex, "_load_tr"):
        ex._load_tr(None)
    ex.overrides = {int(k): {a: float(v) for a, v in ov.items()} for k, ov in (d.get("overrides") or {}).items()}
    ex.fit_panel.refresh_datasets()
    ex.fit_panel._update_buttons()
    # plot settings (after the data: loading data resets the q range)
    if pl:
        ex.qmin.setText(pl.get("qmin", ex.qmin.text()))
        ex.qmax.setText(pl.get("qmax", ex.qmax.text()))
        ex.npoints.setValue(pl.get("points", ex.npoints.value()))
        ex.units.setCurrentIndex(pl.get("units", 0))
        ex.logx.setChecked(pl.get("logx", True))
        ex.logy.setChecked(pl.get("logy", True))
        ex.autoscale.setChecked(pl.get("autoscale", True))
        ex.show_parts.setChecked(pl.get("parts", True))
        i = ex.mode_combo.findData(pl.get("mode"))
        ex.mode_combo.setCurrentIndex(max(i, 0))
        ex.sliders_action.setChecked(bool(pl.get("sliders", False)))
    f = d.get("fit", {})
    fp = ex.fit_panel
    fp.q_scale.setText(f.get("q_scale", "1"))
    fp.fit_qmin.setText(f.get("fit_qmin", ""))
    fp.fit_qmax.setText(f.get("fit_qmax", ""))
    i = fp.backend.findData(f.get("backend"))
    if i >= 0:  # the optimiser may not be installed on this computer
        fp.backend.setCurrentIndex(i)
        j = fp.algorithm.findData(f.get("algorithm"))
        if j >= 0:
            fp.algorithm.setCurrentIndex(j)
    fp.max_eval.setValue(f.get("max_eval", 0))
    fp.polish.setChecked(f.get("polish", True))
    fp.vp.setChecked(bool(f.get("vp", False)))
    fp.cache.setChecked(bool(f.get("cache", False)))
    fp.coarse.setChecked(bool(f.get("coarse", False)))
    fp.grid.setChecked(bool(f.get("grid", False)))
    fp.constraints.setPlainText(f.get("constraints", ""))
    fp.priors.setPlainText(f.get("priors", ""))
    fp.result.setPlainText(f.get("result", ""))
    inf = lambda v, sgn: sgn * math.inf if v is None else float(v)  # noqa: E731
    fp.set_global_table_values([(n, v, fit, inf(lo, -1), inf(hi, 1)) for n, v, fit, lo, hi in f.get("globals", [])],
                               f.get("links", ""))
    fp.set_local_addresses(f.get("local", []))
    fp.refresh_table()
    ex._schedule()


def load(ex, path):
    """Read a project file and rebuild the session of explorer ``ex`` from it (see :func:`load_dict`)."""
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    load_dict(ex, d)
