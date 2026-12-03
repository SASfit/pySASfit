"""Qt hygiene for the GUI tests: windows left over by a test are closed and deleted here, in the GUI thread, after the
test. Otherwise Python's garbage collector (or a later processEvents) destroys them at a random later moment."""
import gc

import pytest


@pytest.fixture(autouse=True)
def _close_qt_windows():
    yield
    try:
        from PySide6 import QtCore, QtWidgets
    except Exception:  # noqa: BLE001 -- no Qt installed
        return
    app = QtWidgets.QApplication.instance()
    if app is None:
        return
    for w in list(app.topLevelWidgets()):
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
