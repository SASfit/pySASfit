"""Embedded Python terminal for pySASstudio windows: a dock that is switched on and off in the View menu.

``install(window)`` adds the checkable action "Python terminal" (Ctrl+`) to the View menu. The terminal is an
ordinary Python prompt; the namespace holds ``np``, ``window`` and ``mccooey`` (download / build / status of the
McCooey polyhedra; the download runs in the background). Output of ``print`` appears in the terminal.
Up/Down browse the history. No extra dependency."""

from __future__ import annotations

import code
import contextlib
import io
import threading

from PySide6 import QtCore, QtGui, QtWidgets

__all__ = ["PythonConsole", "install"]


class _Writer(io.TextIOBase):
    def __init__(self, emit):
        self._emit = emit

    def write(self, s):
        if s:
            self._emit(s)
        return len(s)

    def flush(self):
        pass


class PythonConsole(QtWidgets.QWidget):
    _text = QtCore.Signal(str)  # thread safe output

    def __init__(self, namespace=None, parent=None):
        super().__init__(parent)
        import numpy as np

        self.ns = {"np": np, "__name__": "__console__"}
        self.ns.update(namespace or {})
        self.ns["mccooey"] = self._mccooey
        self.ns["view"] = self._view
        self.interp = code.InteractiveConsole(self.ns)
        self.history, self.hpos, self.buffer_open = [], 0, False
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        self.out = QtWidgets.QPlainTextEdit(readOnly=True)
        self.out.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.out.setMaximumBlockCount(5000)
        self.inp = QtWidgets.QLineEdit()
        self.inp.setFont(self.out.font())
        self.inp.installEventFilter(self)
        lay.addWidget(self.out, 1)
        lay.addWidget(self.inp)
        self.inp.returnPressed.connect(self._enter)
        self._text.connect(self._append)
        self._append("Python terminal - try  mccooey()  (McCooey solids)  or  view('ff_ba_plat_icosahedron_oriented', "
                     "a=5, alpha_deg=20, beta_deg=35, psi=30)  (3D picture in the lab frame); also np, window. "
                     "View menu switches it off.\n")
        self._prompt()

    # ---- commands
    def _mccooey(self, action="status", folder=None, delay=1.0):
        """mccooey()  status;  mccooey('download')  fetch + build in the background;  mccooey('build', folder)."""
        from .polyhedra import _mccooey_fetch as f

        def work():
            try:
                f.mccooey(action, folder, delay=delay, out=lambda m: self._text.emit(m + "\n"))
            except Exception as exc:  # noqa: BLE001
                self._text.emit(f"mccooey: {type(exc).__name__}: {exc}\n")

        if action == "status":
            return f.mccooey("status", out=lambda m: self._text.emit(m + "\n"))
        threading.Thread(target=work, daemon=True).start()
        self._text.emit("(running in the background)\n")

    def _view(self, name, **params):
        """view('ff_ba_plat_icosahedron_oriented', a=5, alpha_deg=20, beta_deg=35, psi=30): 3D picture of the particle in
        the lab frame (beam +z, detector plane x-y, q in the detector plane at psi). Names as in the menu."""
        from .polyhedra import view as v

        return v.show(name.replace("ff_py_", "ff_", 1), block=False, **params)

    def _append(self, s):
        self.out.moveCursor(QtGui.QTextCursor.MoveOperation.End)
        self.out.insertPlainText(s)
        self.out.moveCursor(QtGui.QTextCursor.MoveOperation.End)

    def _prompt(self):
        self.inp.setPlaceholderText("... " if self.buffer_open else ">>> ")

    def run(self, line):
        """Execute one input line as the prompt would; returns True if more input is expected."""
        self._append(("... " if self.buffer_open else ">>> ") + line + "\n")
        w = _Writer(self._text.emit)
        with contextlib.redirect_stdout(w), contextlib.redirect_stderr(w):
            self.buffer_open = self.interp.push(line)
        self._prompt()
        return self.buffer_open

    def _enter(self):
        line = self.inp.text()
        self.inp.clear()
        if line.strip():
            self.history.append(line)
        self.hpos = len(self.history)
        self.run(line)

    def eventFilter(self, obj, ev):
        if obj is self.inp and ev.type() == QtCore.QEvent.Type.KeyPress and self.history:
            k = ev.key()
            if k in (QtCore.Qt.Key.Key_Up, QtCore.Qt.Key.Key_Down):
                self.hpos = max(0, min(len(self.history), self.hpos + (-1 if k == QtCore.Qt.Key.Key_Up else 1)))
                self.inp.setText(self.history[self.hpos] if self.hpos < len(self.history) else "")
                return True
        return super().eventFilter(obj, ev)


def install(window, namespace=None):
    """Add the dock and the checkable View-menu action "Python terminal" to a QMainWindow; returns the action."""
    ns = {"window": window}
    ns.update(namespace or {})
    dock = QtWidgets.QDockWidget("Python terminal", window)
    dock.setObjectName("python_terminal")
    dock.setWidget(PythonConsole(ns))
    window.addDockWidget(QtCore.Qt.DockWidgetArea.BottomDockWidgetArea, dock)
    dock.hide()
    from ..core.qtmenus import find_menu
    menu = find_menu(window, "View")               # not via QAction.menu(): see pysasfit.core.qtmenus
    if menu is None:
        menu = window.menuBar().addMenu("&View")
    act = dock.toggleViewAction()
    act.setText("Python terminal")
    act.setShortcut("Ctrl+`")
    menu.addAction(act)
    window.python_terminal = dock
    return act
