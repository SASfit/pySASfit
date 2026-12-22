"""Dialog: browse the SasView model marketplace and download models as SasView plugin models.

The downloaded files go to :func:`pysasfit.studio.paths.sasview_download_dir`; after a download the model explorer
reads the plugin folders again and offers the models as ``SasView / plugin models / <category>``.
Network access runs in a worker thread, so the dialog stays responsive.
"""

from __future__ import annotations

import os

from PySide6 import QtCore, QtGui, QtWidgets

from . import marketplace, paths

COLUMNS = ("Name", "Category", "Author", "Uploaded", "Verified", "Installed")


class _Signals(QtCore.QObject):
    done = QtCore.Signal(object, object)  # result, exception
    progress = QtCore.Signal(str)


class _Job(QtCore.QRunnable):
    def __init__(self, fn, *args, **kw):
        super().__init__()
        self.fn, self.args, self.kw = fn, args, kw
        self.signals = _Signals()

    def run(self):
        try:
            res = self.fn(*self.args, **self.kw)
        except Exception as exc:  # noqa: BLE001 -- reported in the dialog
            self.signals.done.emit(None, exc)
        else:
            self.signals.done.emit(res, None)


class _Item(QtWidgets.QTableWidgetItem):
    """Table item sorted without regard to case."""

    def __lt__(self, other):
        return self.text().lower() < other.text().lower()


class MarketplaceDialog(QtWidgets.QDialog):
    """List the marketplace models, show a model's page text, download the selected models.

    ``on_downloaded(paths)`` is called after a download (the explorer reloads its plugin models there)."""

    def __init__(self, parent=None, on_downloaded=None, opener=None):
        super().__init__(parent)
        self.setWindowTitle("SasView model marketplace")
        self.resize(900, 620)
        self.on_downloaded = on_downloaded
        self._opener = opener  # tests: replaces the network access
        self._models = []
        self._details = {}
        self._jobs = set()
        self._pool = QtCore.QThreadPool.globalInstance()

        lay = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        self.category = QtWidgets.QComboBox()
        self.category.addItem("all categories", "")
        for c in marketplace.CATEGORIES:
            self.category.addItem(c, c)
        self.filter = QtWidgets.QLineEdit()
        self.filter.setPlaceholderText("filter: name, description, author")
        self.filter.setClearButtonEnabled(True)
        self.verified_only = QtWidgets.QCheckBox("verified only")
        self.load_btn = QtWidgets.QPushButton("Load list")
        self.load_btn.setToolTip(f"read the model list from {marketplace.BASE_URL}")
        top.addWidget(QtWidgets.QLabel("Category:"))
        top.addWidget(self.category)
        top.addWidget(self.filter, 1)
        top.addWidget(self.verified_only)
        top.addWidget(self.load_btn)
        lay.addLayout(top)

        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        self.table = QtWidgets.QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSortIndicator(0, QtCore.Qt.SortOrder.AscendingOrder)
        self.table.setSortingEnabled(True)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        split.addWidget(self.table)
        self.details = QtWidgets.QTextBrowser()
        self.details.setOpenExternalLinks(True)
        split.addWidget(self.details)
        split.setSizes([380, 200])
        lay.addWidget(split, 1)

        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        note = QtWidgets.QLabel(
            "Contributed models are not checked by the SasView team unless marked as verified. Downloaded files go to "
            f"<a href='{QtCore.QUrl.fromLocalFile(paths.sasview_download_dir()).toString()}'>"
            f"{paths.sasview_download_dir()}</a> and appear in the menus under SasView › plugin models."
        )
        note.setWordWrap(True)
        note.setOpenExternalLinks(True)
        note.setStyleSheet("color: gray")
        lay.addWidget(note)

        bb = QtWidgets.QHBoxLayout()
        self.download_btn = QtWidgets.QPushButton("Download selected")
        self.download_btn.setEnabled(False)
        self.overwrite = QtWidgets.QCheckBox("replace existing files")
        self.web_btn = QtWidgets.QPushButton("Open page in browser")
        self.web_btn.setEnabled(False)
        folder_btn = QtWidgets.QPushButton("Open plugin folder")
        close = QtWidgets.QPushButton("Close")
        bb.addWidget(self.download_btn)
        bb.addWidget(self.overwrite)
        bb.addStretch(1)
        bb.addWidget(self.web_btn)
        bb.addWidget(folder_btn)
        bb.addWidget(close)
        lay.addLayout(bb)

        self.load_btn.clicked.connect(self.load)
        self.category.currentIndexChanged.connect(self.load)
        self.filter.textChanged.connect(self._fill)
        self.verified_only.toggled.connect(self._fill)
        self.table.itemSelectionChanged.connect(self._selected)
        self.download_btn.clicked.connect(self.download_selected)
        self.web_btn.clicked.connect(self._open_web)
        folder_btn.clicked.connect(self._open_folder)
        close.clicked.connect(self.reject)

    # ------------------------------------------------------------- workers
    def _run(self, fn, done, *args, **kw):
        job = _Job(fn, *args, **kw)
        self._jobs.add(job)

        def finished(res, exc, job=job):
            self._jobs.discard(job)
            done(res, exc)

        job.signals.done.connect(finished)
        self._pool.start(job)
        return job

    # ---------------------------------------------------------------- list
    def load(self):
        cat = self.category.currentData() or None
        self.status.setText("reading the model list …")
        self.load_btn.setEnabled(False)
        self._run(marketplace.list_models, self._loaded, category=cat, opener=self._opener)

    def _loaded(self, models, exc):
        self.load_btn.setEnabled(True)
        if exc is not None:
            self.status.setText(f"<span style='color:#b00'>The marketplace could not be read: {exc}</span>")
            return
        self._models = models or []
        self.status.setText(f"{len(self._models)} models")
        self._fill()

    @staticmethod
    def installed_files():
        """Base names (lower case) of the .py files in the SasView plugin folders."""
        out = set()
        for d in paths.sasview_plugin_dirs():
            try:
                out.update(n.lower() for n in os.listdir(d) if n.lower().endswith(".py"))
            except OSError:
                pass
        return out

    def _visible(self):
        text = self.filter.text().strip().lower()
        out = []
        for m in self._models:
            if self.verified_only.isChecked() and not m.verified:
                continue
            if text and text not in f"{m.name} {m.description} {m.author}".lower():
                continue
            out.append(m)
        return out

    def _fill(self):
        inst = self.installed_files()
        keep = {m.id for m in self.selected_models()} if self.table.rowCount() else set()
        self.table.blockSignals(True)
        self.table.clearSelection()
        self.table.setSortingEnabled(False)
        rows = self._visible()
        self.table.setRowCount(len(rows))
        for r, m in enumerate(rows):
            have = f"{m.name.lower()}.py" in inst
            vals = (m.name, m.category, m.author, m.date, "✓" if m.verified else "", "✓" if have else "")
            for c, v in enumerate(vals):
                it = _Item(v)
                if c == 0:
                    it.setData(QtCore.Qt.ItemDataRole.UserRole, m.id)
                    it.setToolTip(m.description)
                self.table.setItem(r, c, it)
        self.table.setSortingEnabled(True)
        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        sm = self.table.selectionModel()
        for r in range(self.table.rowCount()):
            if self.table.item(r, 0).data(QtCore.Qt.ItemDataRole.UserRole) in keep:
                sm.select(self.table.model().index(r, 0), QtCore.QItemSelectionModel.SelectionFlag.Select
                          | QtCore.QItemSelectionModel.SelectionFlag.Rows)  # fmt: skip
        self.table.blockSignals(False)

    # ------------------------------------------------------------ selection
    def selected_models(self):
        ids = {self.table.item(i.row(), 0).data(QtCore.Qt.ItemDataRole.UserRole)
               for i in self.table.selectionModel().selectedRows()}  # fmt: skip
        return [m for m in self._models if m.id in ids]

    def _selected(self):
        sel = self.selected_models()
        self.download_btn.setEnabled(bool(sel))
        self.web_btn.setEnabled(len(sel) == 1)
        if len(sel) != 1:
            self.details.clear()
            return
        m = sel[0]
        if m.id in self._details:
            self._show_details(m, *self._details[m.id])
            return
        self.details.setPlainText(f"{m.name}\n\n{m.description}\n\n(reading the model page …)")
        self._run(marketplace.model_files, lambda res, exc, m=m: self._details_read(m, res, exc), m.id,
                  opener=self._opener)  # fmt: skip

    def _details_read(self, m, res, exc):
        if exc is not None:
            self.details.setPlainText(f"{m.name}\n\n{m.description}\n\n(the model page could not be read: {exc})")
            return
        self._details[m.id] = res
        sel = self.selected_models()
        if len(sel) == 1 and sel[0].id == m.id:
            self._show_details(m, *res)

    def _show_details(self, m, files, verified, text):
        names = ", ".join(n for n, _u in files) or "(no files)"
        head = f"{m.name} — {m.category} — {m.author}\nFiles: {names}\n" + ("Verified by the SasView team\n" if verified else "")
        self.details.setPlainText(head + "\n" + text)

    # ------------------------------------------------------------- download
    def download_selected(self):
        sel = self.selected_models()
        if not sel:
            return
        self.download_btn.setEnabled(False)
        self.status.setText(f"downloading {', '.join(m.name for m in sel)} …")
        overwrite = self.overwrite.isChecked()

        def work():
            written, failed = [], []
            for m in sel:
                try:
                    written += marketplace.download(m.id, overwrite=overwrite, opener=self._opener)
                except Exception as exc:  # noqa: BLE001
                    failed.append((m.name, str(exc)))
            return written, failed

        self._run(work, self._downloaded)

    def _downloaded(self, res, exc):
        self.download_btn.setEnabled(bool(self.selected_models()))
        if exc is not None:
            self.status.setText(f"<span style='color:#b00'>Download failed: {exc}</span>")
            return
        written, failed = res
        msg = f"{len(written)} file(s) in {paths.sasview_download_dir()}"
        if failed:
            msg += "; failed: " + "; ".join(f"{n} ({e})" for n, e in failed)
        self.status.setText(msg)
        self._fill()
        if written and self.on_downloaded is not None:
            self.on_downloaded(written)

    # ---------------------------------------------------------------- links
    def _open_web(self):
        sel = self.selected_models()
        if len(sel) == 1:
            QtGui.QDesktopServices.openUrl(QtCore.QUrl(sel[0].url))

    def _open_folder(self):
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(paths.sasview_download_dir(create=True)))
