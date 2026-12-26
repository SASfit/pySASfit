"""``pysasfit-studio`` command line (port of SASstudio_utilities_cli.py).

pysasfit-studio list [--type ff|sq|sd|peak]
pysasfit-studio search sphere shell
pysasfit-studio info ff_sphere
pysasfit-studio eval ff_sphere --q 0.01 0.1 0.5 --set R=50 eta=1
pysasfit-studio explore [ff_sphere] [--sq SQ] [--sd SD] [--add FF[,SD[,SQ]]] [--project FILE]   # needs PySide6
pysasfit-studio tree [ff|sq|sd]          # menu tree of the functions (groups from the .def files)
pysasfit-studio new-plugin my_gauss [--dir DIR]
pysasfit-studio plugin-wizard [DESCRIPTION.wizard.json]   # the plugin wizard (needs PySide6)
pysasfit-studio plugins [--reload]                       # Python plugins and SasView plugin models found
pysasfit-studio marketplace [--category C] [--download ID ...] [--overwrite] [--repair]   # SasView marketplace
pysasfit-studio sasview-adapter ff_sphere [--dir DIR]
pysasfit-studio profiles OUTDIR [--source SASfitGit/src/plugins]
pysasfit-studio install-binaries SOURCE [--dest DIR] [--frolov]
pysasfit-studio status
pysasfit-studio menu            # the interactive menu of the original tool
"""

from __future__ import annotations

import argparse
import math
import os
import sys

from . import headers, paths

__all__ = ["main", "new_plugin", "sasview_adapter"]


def _template(name):
    with open(os.path.join(paths.TEMPLATES, name), encoding="utf-8") as fh:
        return fh.read()


def new_plugin(name, directory=None):
    """Create ``sasstudio_<name>.py`` and a test file from the templates; returns both paths."""
    directory = directory or os.path.join(
        os.path.expanduser("~"), ".pysasfit", "studio_plugins"
    )
    os.makedirs(os.path.join(directory, "tests"), exist_ok=True)
    plugin = os.path.join(directory, f"sasstudio_{name}.py")
    test = os.path.join(directory, "tests", f"sasstudio_{name}_test.py")
    for fn, tpl in ((plugin, "python_plugin.py"), (test, "plugin_test.py")):
        if os.path.exists(fn):
            raise FileExistsError(fn)
        with open(fn, "w", encoding="utf-8") as fh:
            fh.write(_template(tpl).replace("PLUGIN_NAME", name))
    return plugin, test


def _py(value):
    """Python source of a number; infinities become ``float("inf")`` (and only those: texts stay untouched)."""
    if isinstance(value, float) and math.isinf(value):
        return 'float("inf")' if value > 0 else '-float("inf")'
    return repr(value)


def sasview_adapter(name, directory="."):
    """Write a SasView plugin model file wrapping SASfit function ``name``."""
    p = headers.info(name)
    params = ",\n".join(
        f'    ["{q.name}", "", {_py(q.default)}, [{_py(q.bounds[0])}, {_py(q.bounds[1])}], "", {q.description!r}]'
        for q in p.parameters
    )
    text = (
        _template("sasview_adapter.py")
        .replace("NAME_STR", p.name)
        .replace("TITLE_STR", p.label)
        .replace("DESCRIPTION_STR", p.brief or p.label)
        .replace(
            "CATEGORY_STR", "structure-factor" if p.type == "sq" else "shape:sasfit"
        )
        .replace("STRUCTURE_FACTOR_BOOL", str(p.type == "sq"))
        .replace("    PARAMS", params)
    )
    os.makedirs(directory, exist_ok=True)
    fn = os.path.join(directory, f"sasview_adapter_{p.name}.py")
    if os.path.exists(fn):
        raise FileExistsError(f"{fn} exists; delete it to recreate")
    with open(fn, "w", encoding="utf-8") as fh:
        fh.write(text)
    return fn


def _list(type_=None):
    for p in sorted(headers.catalogue().values(), key=lambda p: p.name):
        if type_ is None or p.type == type_:
            print(f"{p.name:45s} {p.type_name:18s} {p.label}")


def _menu():
    while True:
        print("\nSASstudio utilities (pysasfit.studio):\n")
        print("1. Create new Python plugin [and its test]")
        print("2. Create SasView adapter for an existing plugin")
        print("3. Explore a model interactively (sliders + plot)")
        print("6. Search all plugin names for key word(s)")
        print("7. List names of all available plugins")
        print("8. Get parameter info for a plugin")
        print("0. Quit")
        mode = input("\nOption: ").strip()
        try:
            if mode == "0":
                return
            elif mode == "1":
                print(
                    "created",
                    *new_plugin(
                        input("name (underscores instead of spaces): ").strip()
                    ),
                )
            elif mode == "2":
                print(
                    "created", sasview_adapter(input("SASfit function name: ").strip())
                )
            elif mode == "3":
                from .explorer import explore

                explore(input("form factor [ff_sphere]: ").strip() or "ff_sphere")
            elif mode == "6":
                for p in headers.search(*input("key word(s): ").split()):
                    print(f"{p.name:45s} {p.label}")
            elif mode == "7":
                _list()
            elif mode == "8":
                print(headers.info(input("function name: ").strip()))
        except Exception as e:  # noqa: BLE001 -- keep the menu running
            print("error:", e)


def _plugin_commands(a):
    if a.cmd == "plugin-wizard":
        try:
            from PySide6 import QtWidgets

            from .plugin_wizard import PluginWizard
        except ImportError as e:
            print(f"the plugin wizard needs PySide6 and matplotlib (pip install pysasfit[gui]): {e}")
            return 1
        from . import plugin_template

        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
        plugin = plugin_template.load(a.description) if a.description else None
        dlg = PluginWizard(plugin=plugin, folder=os.path.dirname(os.path.abspath(a.description)) if a.description else None)
        dlg.show()
        return app.exec()
    if a.cmd == "plugins":
        from . import sasmodels_bridge
        from .functions import plugin_files, register_plugin_files

        errors = []
        register_plugin_files(reload=True, errors=errors)
        print("Python plugin folders:", ", ".join(paths.python_plugin_dirs()) or "(none)")
        for fn, names in plugin_files().items():
            print(f"  {fn}: {', '.join(names) or '(no new functions)'}")
        print("SasView plugin folders:", ", ".join(paths.sasview_plugin_dirs()) or "(none)")
        if sasmodels_bridge.available():
            print("C compiler of sasmodels:", sasmodels_bridge.compiler(), "(environment variable SAS_COMPILER)")
            sasmodels_bridge.register_plugin_models(reload=True, errors=errors)
            for name, fn in sasmodels_bridge.plugin_models().items():
                print(f"  {name:40s} {fn}")
        else:
            print("  (sasmodels is not installed)")
        for fn, msg in errors:
            print(f"ERROR {fn}: {msg}")
        return 1 if errors else 0
    from . import marketplace

    if getattr(a, "repair", False):
        fixed = marketplace.repair_downloads()
        for fn, how in fixed:
            print(f"{how:12s} {fn}")
        print(f"{len(fixed)} file(s) saved as HTML pages repaired" if fixed else "nothing to repair")
        return 1 if any(how.startswith("failed") for _fn, how in fixed) else 0
    if a.download:
        for mid in a.download:
            print("\n".join(marketplace.download(mid, overwrite=a.overwrite)))
        return 0
    for m in marketplace.list_models(a.category or None):
        print(f"{m.id:5d}  {m.name:32s} {m.category:18s} {m.author:18s} {'verified' if m.verified else ''}")
    return 0


def main(argv=None):
    args = sys.argv[1:] if argv is None else list(argv)
    if args[:1] == ["explore"]:  # own argument parser, see explorer.main
        try:
            from .explorer import main as explore_main
        except ImportError as e:
            print(
                f"the explorer needs PySide6 and matplotlib (pip install pysasfit[gui]): {e}"
            )
            return 1
        return explore_main(args[1:])
    ap = argparse.ArgumentParser(
        prog="pysasfit-studio", description="Access to the SASfit plugin functions."
    )
    sub = ap.add_subparsers(dest="cmd")
    s = sub.add_parser("list")
    s.add_argument("--type", choices=["ff", "sq", "sd", "peak"])
    s = sub.add_parser("search")
    s.add_argument("words", nargs="+")
    s.add_argument("--type", choices=["ff", "sq", "sd", "peak"])
    s = sub.add_parser("info")
    s.add_argument("name")
    s = sub.add_parser("eval")
    s.add_argument("name")
    s.add_argument("--q", nargs="+", type=float, required=True)
    s.add_argument("--set", nargs="*", default=[], help="NAME=VALUE")
    s = sub.add_parser("new-plugin")
    s.add_argument("name")
    s.add_argument("--dir")
    s = sub.add_parser("sasview-adapter")
    s.add_argument("name")
    s.add_argument("--dir", default=".")
    s = sub.add_parser("profiles")
    s.add_argument("outdir")
    s.add_argument("--source")
    s = sub.add_parser("install-binaries")
    s.add_argument("source")
    s.add_argument("--dest")
    s.add_argument(
        "--frolov",
        action="store_true",
        help="also copy the FrolovPoints tables (~100 MB)",
    )
    sub.add_parser(
        "explore",
        help="interactive model plot with sliders (pysasfit-studio explore -h)",
    )
    s = sub.add_parser(
        "tree",
        help="menu tree of the functions, from the headers and the .def group files",
    )
    s.add_argument("type", nargs="?", choices=["ff", "sq", "sd"])
    s = sub.add_parser(
        "plugin-build-dir",
        help="use the plugin libraries of a SASfit source tree, e.g. SASfitGit/src/plugins (saved)",
    )
    s.add_argument(
        "path",
        nargs="?",
        help="the plugins folder of the source tree; omit to show the current one",
    )
    s.add_argument("--clear", action="store_true", help="forget the folder")
    s = sub.add_parser("plugin-wizard", help="write a Python plugin with one or several functions (GUI)")
    s.add_argument("description", nargs="?", help="a sasstudio_<name>.wizard.json to continue")
    sub.add_parser("plugins", help="the Python plugin files and SasView plugin models found, with load errors")
    s = sub.add_parser("marketplace", help="list the SasView marketplace models or download some")
    s.add_argument("--category")
    s.add_argument("--download", nargs="+", type=int, metavar="ID")
    s.add_argument("--overwrite", action="store_true")
    s.add_argument("--repair", action="store_true",
                   help="replace files that an older download saved as HTML pages by the raw files")
    sub.add_parser("status")
    sub.add_parser("menu")
    a = ap.parse_args(args)
    if a.cmd in ("plugin-wizard", "plugins", "marketplace"):
        return _plugin_commands(a)

    if a.cmd == "list":
        _list(a.type)
    elif a.cmd == "search":
        for p in headers.search(*a.words, type=a.type):
            print(f"{p.name:45s} {p.type_name:18s} {p.label}")
    elif a.cmd == "info":
        print(headers.info(a.name))
    elif a.cmd == "eval":
        from .functions import function

        named = {k: float(v) for k, v in (x.split("=", 1) for x in a.set)}
        f = function(a.name)
        for q, y in zip(a.q, f(a.q, **named)):
            print(f"{q:.6g}\t{y:.8g}")
    elif a.cmd == "new-plugin":
        print("created", *new_plugin(a.name, a.dir))
    elif a.cmd == "sasview-adapter":
        print("created", sasview_adapter(a.name, a.dir))
    elif a.cmd == "profiles":
        print(
            len(headers.write_profiles(a.outdir, source_dir=a.source)),
            "profiles written to",
            a.outdir,
        )
    elif a.cmd == "install-binaries":
        from .install import install_binaries

        install_binaries(a.source, a.dest, frolov=a.frolov)
    elif a.cmd == "tree":
        from . import groups

        defs = groups.load_groups()
        entries = list(headers.catalogue().values())
        for key, types in (
            ("ff", ("ff", "peak", "peaks")),
            ("sq", ("sq",)),
            ("sd", ("sd",)),
        ):
            if a.type in (None, key):
                print(f"{headers.PLUGIN_TYPES[key]}s:")
                print(
                    "\n".join(
                        "  " + s
                        for s in groups.tree_lines(
                            groups.build_menu(entries, types, defs)
                        )
                    )
                )
        if not defs.files:
            print("\n(no *.def files found in: " + ", ".join(paths.def_dirs()) + ")")
    elif a.cmd == "plugin-build-dir":
        if a.clear:
            paths.set_plugin_build_dir(None, save=True)
        elif a.path:
            paths.set_plugin_build_dir(a.path, save=True)
            if paths.plugin_build_dir() is None:
                print(f"warning: {a.path} is not a folder")
        d = paths.plugin_build_dir()
        print(f"plugin build tree: {d or 'none'}")
        if d:
            libs = paths.plugin_build_lib_dirs()
            print(
                f"  {len(libs)} built plugin libraries, {len(paths.plugin_build_include_dirs())} header folders"
            )
    elif a.cmd == "status":
        cat = headers.catalogue()
        print(f"header folders: {paths.header_dirs()}")
        print(f"functions documented: {len(cat)}")
        print(
            f"SASfit libraries: {paths.lib_dir() or 'not installed (pysasfit-studio install-binaries SOURCE)'}"
        )
        print(f"plugin build tree: {paths.plugin_build_dir() or 'none'}")
        print(f"Python plugin folders: {paths.python_plugin_dirs()}")
        from . import groups

        print(
            f"group files (*.def): {len(groups.load_groups().files)}  (searched: {paths.def_dirs()})"
        )
    elif a.cmd == "menu":
        _menu()
    else:
        ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
