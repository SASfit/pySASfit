"""The menus of a menu bar, found without ``QAction.menu()``.

PySide6 up to 6.9 (e.g. the conda-forge builds) ties the Python wrapper of the menu returned by ``QAction.menu()`` to
the wrapper of that action: when the action wrapper is released -- e.g. the loop variable of
``for a in menuBar().actions()`` is reused -- the menu is destroyed ("Internal C++ object (PySide6.QtWidgets.QMenu)
already deleted"). These helpers go the other way round, from the menus (children of the window) to their
``menuAction()``, which is safe in every version.

    menu = find_menu(window, "View")          # None if there is none
    for title, menu in menubar_menus(window): ...
"""
from __future__ import annotations

from PySide6 import QtWidgets

__all__ = ["menubar_menus", "find_menu", "plain_title"]


def plain_title(text):
    return text.replace("&", "").strip()


def _menubar(owner):
    if isinstance(owner, QtWidgets.QMenuBar):
        return owner
    if isinstance(owner, QtWidgets.QMainWindow):
        return owner.menuBar()
    return None


def menubar_menus(owner):
    """[(title without '&', QMenu)] of the menus in the menu bar of ``owner`` (a QMainWindow or a QMenuBar), in the
    order of the menu bar."""
    mb = _menubar(owner)
    if mb is None:
        return []
    acts = mb.actions()
    root = owner if isinstance(owner, QtWidgets.QMainWindow) else (mb.parentWidget() or mb)
    found = []
    for m in root.findChildren(QtWidgets.QMenu):
        a = m.menuAction()
        if a in acts:
            found.append((acts.index(a), plain_title(m.title()), m))
    found.sort(key=lambda t: t[0])
    return [(t, m) for _i, t, m in found]


def find_menu(owner, title):
    """The menu ``title`` ('&' ignored) of the menu bar of ``owner``; None if it has none."""
    want = plain_title(title)
    for t, m in menubar_menus(owner):
        if t == want:
            return m
    return None
