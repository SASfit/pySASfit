#!/usr/bin/env python3
"""Patch pySASstudio for Python plugins (sasstudio_<name>.py in ~/.pysasfit/studio_plugins or a folder of
PYSASFIT_STUDIO_PLUGINS):

* they are listed in the function menus of the model explorer, in the menu given by the plugin's ``GROUP``
  (``"menu:Python plugins/scatter"``; without GROUP below "Python plugins");
* a parameter can be a choice: ``("lattice", "description", default_index, (0, n - 1), ["name 0", "name 1", ...])``
  is shown as a combo box with the names; the value is the index.

    python patch_studio_plugin_menu.py C:\\Users\\kohlbrecher\\switchdrive\\pySASfit\\src\\pysasfit\\studio

F3 over a function (or on the picker button) shows its own picture when the function registered one (lattice view of
the pySCAtter lattice plugin; the polyhedra pictures are unchanged).

Changes headers.py, functions.py, param_row.py, contribution_panel.py, groups.py, explorer.py and picker.py of that folder
(backups *.bak). Safe to run again, also after the first version of this script; stops without changing anything when the
expected text is not found.
"""
import os
import shutil
import sys

PATCHES = [('headers.py', 'choices: tuple', '    bounds: tuple = (float("-inf"), float("inf"))\n\n    def __str__(self):\n        return f"{self.name}: {self.description} [default {self.default:g}]"', '    bounds: tuple = (float("-inf"), float("inf"))\n    choices: tuple = ()  # names of a discrete parameter: the value is the index (combo box in the model explorer)\n\n    def __str__(self):\n        return f"{self.name}: {self.description} [default {self.default:g}]"'), ('functions.py', 'def _plugin_parameters', 'def _load_python_plugin(name, short):', 'def _plugin_parameters(pars):\n    """ParameterInfo list of a plugin\'s PARAMETERS: entries ``(name, description, default, (lo, hi), [choice names])``.\n    With choice names the parameter is discrete: its value is the index of the name (combo box in the model explorer)."""\n    out = []\n    for p in pars:\n        if not isinstance(p, (tuple, list)):\n            out.append(headers.ParameterInfo(str(p), "", 0.0))\n            continue\n        desc = p[1] if len(p) > 1 else ""\n        default = float(p[2]) if len(p) > 2 else 0.0\n        bounds = tuple(p[3]) if len(p) > 3 and p[3] else (float("-inf"), float("inf"))\n        info = headers.ParameterInfo(p[0], desc, default, bounds)\n        info.choices = tuple(p[4]) if len(p) > 4 and p[4] else ()\n        out.append(info)\n    return out\n\n\ndef _load_python_plugin(name, short):'), ('functions.py', 'parameters=_plugin_parameters(pars)', '                    parameters=[headers.ParameterInfo(n, "", v) for n, v in zip(names, defs)],', '                    parameters=_plugin_parameters(pars),'), ('functions.py', 'def register_plugin_files', 'class SASfitFunction:', 'def register_plugin_files():\n    """Register the Python plugin files ``sasstudio_<name>.py`` of the plugin folders\n    (:func:`pysasfit.studio.paths.python_plugin_dirs`) as run-time functions, so that the menus of the model explorer\n    list them. The role (ff / sq / sd) is read from the line ``Plugin type ...: sq`` of the file\'s docstring (a file\n    name already starting with ``ff_`` / ``sq_`` / ``sd_`` also names it). Functions that exist as compiled SASfit plugins\n    or were registered before are left alone. Returns the names registered."""\n    import glob\n    import re\n\n    done = []\n    try:\n        known = set(headers.catalogue())\n    except Exception:  # noqa: BLE001 -- no headers: only the Python functions\n        known = set()\n    for d in paths.python_plugin_dirs():\n        for fn in sorted(glob.glob(os.path.join(d, "sasstudio_*.py"))):\n            stem = os.path.basename(fn)[len("sasstudio_"):-3]\n            role = stem.split("_", 1)[0] if stem.split("_", 1)[0] in headers.PLUGIN_TYPES else None\n            if role is None:\n                try:\n                    with open(fn, encoding="utf-8") as fh:\n                        m = re.search(r"Plugin type[^\\n]*:\\s*(ff|sq|sd)\\b", fh.read(4000))\n                except OSError:\n                    continue\n                role = m.group(1) if m else "ff"\n            name = stem if stem.split("_", 1)[0] in headers.PLUGIN_TYPES else f"{role}_{stem}"\n            if name in known or name in _PYTHON_FUNCTIONS:\n                continue\n            try:\n                impl = _load_python_plugin(name, stem)\n            except Exception:  # noqa: BLE001 -- a broken plugin must not break the menus\n                continue\n            if impl is not None and impl[1] is not None:\n                _PYTHON_FUNCTIONS[name] = impl\n                done.append(name)\n    return done\n\n\nclass SASfitFunction:'), ('param_row.py', '    combo = None', '    STEPS = 1000\n', '    STEPS = 1000\n    combo = None  # QComboBox of a discrete parameter (set_choices)\n'), ('param_row.py', 'def set_choices', '    # ------------------------------------------------------------ fit, bounds\n', '    def set_choices(self, choices):\n        """Discrete parameter: the value is the index of one of ``choices`` (names), chosen in a combo box."""\n        self.combo = QtWidgets.QComboBox()\n        self.combo.addItems([str(c) for c in choices])\n        self.combo.setToolTip(self._tip)\n        self.combo.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToContents)\n        self.combo.setMaximumWidth(260)\n        self._layout.insertWidget(self._layout.indexOf(self.edit), self.combo)\n        for w in (self.edit, self.slider, self.fit):\n            w.setVisible(False)\n        self._show(self.value)\n        self.combo.currentIndexChanged.connect(self._on_combo)\n\n    def _on_combo(self, i):\n        if not self._silent:\n            self.set_value(float(i))\n\n    # ------------------------------------------------------------ fit, bounds\n'), ('param_row.py', 'if self.combo is not None:\n            self.combo.setCurrentIndex', '        self.slider.setValue(min(max(pos, 0), self.STEPS))\n        self._silent = False\n', '        self.slider.setValue(min(max(pos, 0), self.STEPS))\n        if self.combo is not None:\n            self.combo.setCurrentIndex(min(max(int(round(v)), 0), self.combo.count() - 1))\n        self._silent = False\n'), ('param_row.py', 'self.slider.setVisible(bool(show) and self.combo is None)', '    def set_sliders(self, show):\n        self.slider.setVisible(bool(show))', '    def set_sliders(self, show):\n        self.slider.setVisible(bool(show) and self.combo is None)'), ('param_row.py', '(self.combo,) if self.combo', '        for w in (self.label, self.edit, self.slider, self.fit, self.bounds_box):\n            w.setEnabled(editable)', '        for w in (self.label, self.edit, self.slider, self.fit, self.bounds_box) + ((self.combo,) if self.combo is not None else ()):\n            w.setEnabled(editable)'), ('contribution_panel.py', 'row.set_choices(p.choices)', '                row.valueChanged.connect(lambda v, r=role, k=i: self._set_param(r, k, v))', '                if getattr(p, "choices", ()):  # discrete parameter of a plugin: choose by name\n                    row.set_choices(p.choices)\n                row.valueChanged.connect(lambda v, r=role, k=i: self._set_param(r, k, v))'), ('groups.py', '"(menu)Python plugins", "Python plugins", 2', '        return "(python)", "Python plugins", 2', '        return "(menu)Python plugins", "Python plugins", 2'), ('explorer.py', 'register_plugin_files', '    cat = dict(headers.catalogue())\n    for name, impl in _PYTHON_FUNCTIONS.items():  # functions registered at run time', '    try:  # Python plugin files sasstudio_<name>.py of the plugin folders\n        from .functions import register_plugin_files\n\n        register_plugin_files()\n    except Exception:  # noqa: BLE001\n        pass\n    cat = dict(headers.catalogue())\n    for name, impl in _PYTHON_FUNCTIONS.items():  # functions registered at run time'),
    ('picker.py', 'params_getter = None', '    previewRequested = QtCore.Signal(str)  # F3 over a menu entry (or on the button): name of the function\n', '    previewRequested = QtCore.Signal(str)  # F3 over a menu entry (or on the button): name of the function\n    params_getter = None  # callable: current parameter vector of the function (set by the contribution panel), for F3\n'),
    ('picker.py', 'previews.show(name', '        self.previewRequested.emit(name)\n        try:\n            from .polyhedra import view\n', '        self.previewRequested.emit(name)\n        try:  # functions with their own picture (plugins: lattice view of sq_lattice) get the current parameters\n            from . import previews\n\n            if previews.show(name, self.params_getter):\n                return\n        except Exception as exc:  # noqa: BLE001\n            import traceback\n\n            traceback.print_exc()\n            QtWidgets.QMessageBox.warning(self, "3D view", f"The 3D view of {name} failed:\\n{type(exc).__name__}: {exc}")\n            return\n        try:\n            from .polyhedra import view\n'),
    ('contribution_panel.py', 'pk.params_getter', '            pk.changed.connect(lambda _name, r=role: self._apply_roles((r,)))\n', '            pk.changed.connect(lambda _name, r=role: self._apply_roles((r,)))\n            pk.params_getter = lambda r=role: (list(self.contrib.vector(r)) if self.contrib is not None else None)  # F3\n'),
    ('picker.py', 'context_getter', '            if previews.show(name, self.params_getter):\n', '            if previews.show(name, self.params_getter, getattr(self, "context_getter", None)):\n'),
    ('picker.py', 'context_getter = None', '    params_getter = None  # callable: current parameter vector of the function (set by the contribution panel), for F3\n', '    params_getter = None  # callable: current parameter vector of the function (set by the contribution panel), for F3\n    context_getter = None  # callable: {"ff": (name, vector)} of the same contribution (the form factor picture in 3D views)\n'),
    ('contribution_panel.py', 'pk.context_getter', '  # F3\n', '  # F3\n            pk.context_getter = lambda: ({"ff": (self.contrib.ff.name, list(self.contrib.vector("ff")))} if self.contrib is not None else None)\n'),
    ('picker.py', 'install_f3_filter', '        sc.activated.connect(lambda: self._preview(self._name))\n', '        sc.activated.connect(lambda: self._preview(self._name))\n        try:  # F3 also with the mouse over the picker or the panel, not only with the focus on the button\n            from . import previews\n\n            previews.install_f3_filter()\n        except Exception:  # noqa: BLE001\n            pass\n')]


def main(root):
    texts, todo, missing = {}, [], []
    for fname, marker, anchor, new in PATCHES:
        path = os.path.join(root, fname)
        if fname not in texts:
            if not os.path.isfile(path):
                sys.exit(f"{path} not found - nothing changed")
            texts[fname] = open(path, encoding="utf-8").read()
        text = texts[fname]
        if marker in text:
            continue
        if text.count(anchor) != 1:
            missing.append(f"{fname}: expected text not found exactly once ({anchor.strip().splitlines()[0][:60]!r})")
            continue
        texts[fname] = text.replace(anchor, new, 1)
        todo.append(fname)
    if missing:
        sys.exit("nothing changed:\n  " + "\n  ".join(missing))
    for fname in dict.fromkeys(todo):
        path = os.path.join(root, fname)
        if not os.path.exists(path + ".bak"):
            shutil.copy2(path, path + ".bak")
        open(path, "w", encoding="utf-8").write(texts[fname])
        print("patched", path)
    if not todo:
        print("already patched")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "pysasfit", "studio"))
