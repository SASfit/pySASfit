"""Test hygiene.

* Preferences: the whole run uses an empty preferences folder of its own (``PYSASFIT_SETTINGS``), so the tests
  neither read nor change the user's settings.json and installations.json. Otherwise an ATSAS or DENSS found
  on this computer by an earlier session (kept in installations.json) is used instead of the fake installations
  of the tests, and the tests would write their temporary installations into the user's file. The found
  installations are also forgotten before every test.
* Qt: windows left over by a test are closed and deleted here, in the GUI thread, after the test. Otherwise
  Python's garbage collector (or a later processEvents) destroys them at a random later moment. Only the
  windows made in Python without a parent, during the test: Qt's own popups belong to their widgets, and the
  windows of module-scoped fixtures to those."""
import gc
import os
import shutil
import tempfile

import pytest

_SETTINGS_DIR = None


def pytest_configure(config):
    global _SETTINGS_DIR
    _SETTINGS_DIR = tempfile.mkdtemp(prefix="pysasfit-tests-")
    os.environ["PYSASFIT_SETTINGS"] = os.path.join(_SETTINGS_DIR, "settings.json")


def pytest_unconfigure(config):
    if _SETTINGS_DIR:
        shutil.rmtree(_SETTINGS_DIR, ignore_errors=True)


@pytest.fixture(autouse=True)
def _fresh_installations():
    """Every test starts without found installations (ATSAS, DENSS): one test's fake installation is not the
    next test's cached one."""
    if _SETTINGS_DIR:
        try:
            os.remove(os.path.join(_SETTINGS_DIR, "installations.json"))
        except OSError:
            pass
    yield


def _qt_top_levels():
    """C++ addresses of the top-level widgets that exist now (empty without Qt or QApplication)."""
    try:
        import shiboken6
        from PySide6 import QtWidgets
    except Exception:  # noqa: BLE001 -- no Qt installed
        return set()
    app = QtWidgets.QApplication.instance()
    return set() if app is None else {shiboken6.getCppPointer(w)[0] for w in app.topLevelWidgets()}


@pytest.fixture(autouse=True)
def _close_qt_windows():
    # windows that exist before the test (made by module-, class- or session-scoped fixtures, which are set up
    # first) belong to those fixtures and stay
    before = _qt_top_levels()
    yield
    try:
        from PySide6 import QtCore, QtWidgets
    except Exception:  # noqa: BLE001 -- no Qt installed
        return
    app = QtWidgets.QApplication.instance()
    if app is None:
        return
    import shiboken6
    for w in list(app.topLevelWidgets()):
        # only windows made in Python without a parent: the popups Qt keeps for a widget (the list of a combo box,
        # the popup of a completer, the tool tip) are windows too, but their owner deletes them. Deleted here
        # first, the owner later used a dangling pointer: access violation in the clean-up of the launcher test,
        # now and then, because the order of topLevelWidgets() changes from run to run (2026-12-24).
        if w.parent() is not None or not shiboken6.createdByPython(w) or shiboken6.getCppPointer(w)[0] in before:
            continue
        try:
            if hasattr(w, "shutdown"):
                w.shutdown()               # wait for worker threads of the window
            w.close()
            w.deleteLater()
        except RuntimeError:               # already deleted
            pass
    app.processEvents()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    app.processEvents()
    gc.collect()
