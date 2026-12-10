#!/usr/bin/env python3
"""MEBS OPTICS (GUI v2) - Python re-implementation of the Qt front end.

Two independent stages, mirroring the original Windows program:

  1. Field calculation  : ``<root>.dat``  ->  ``<root>.axb`` (+ ``<root>.pot``)
                           powered by :mod:`optics_fem`
  2. Column calculation : ``Cal(...).DAT`` -> first-order properties
                           powered by :mod:`optics_com` + :mod:`optics_trace`

Every number shown here comes straight out of the ported C++ numerics, so the
results are identical to those of the original Optics.exe.
"""

from __future__ import annotations

import os
import sys
import traceback

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

from PyQt6.QtCore import Qt, QThread, pyqtSignal
from PyQt6.QtGui import QAction, QFont
from PyQt6.QtWidgets import (
    QApplication,
    QComboBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

import optics_fem
import optics_com
import optics_trace

APP_TITLE = "MEBS OPTICS (GUI v2) - Python"
RAD = 180.0 / 3.141592653589793


def _crepr(v):
    """Format a real-or-complex sample value."""
    if isinstance(v, complex):
        return "%.6e %+.6e" % (v.real, v.imag)
    return "%.6e" % v


# ---------------------------------------------------------------------------
# worker threads (keeps the UI responsive during long FEM solves)
# ---------------------------------------------------------------------------
class FieldWorker(QThread):
    log = pyqtSignal(str)
    done = pyqtSignal(dict)
    failed = pyqtSignal(str, str)

    def __init__(self, path, outdir):
        super().__init__()
        self.path = path
        self.outdir = outdir

    def run(self):
        try:
            res = optics_fem.run(self.path, self.outdir, verbose=False)
            self.log.emit("  iterations = %d   eps = %.3e" %
                          (res.get("niter", 0), res.get("eps", 0.0)))
            self.done.emit(res)
        except Exception:
            self.failed.emit(str(sys.exc_info()[1]), traceback.format_exc())


class TraceWorker(QThread):
    log = pyqtSignal(str)
    done = pyqtSignal(object)
    failed = pyqtSignal(str, str)

    def __init__(self, path):
        super().__init__()
        self.path = path

    def run(self):
        try:
            tr = optics_trace.trace(self.path)
            for line in tr.log:
                self.log.emit(line)
            self.done.emit(tr)
        except Exception:
            self.failed.emit(str(sys.exc_info()[1]), traceback.format_exc())


# ---------------------------------------------------------------------------
# plotting helper
# ---------------------------------------------------------------------------
class Plot(FigureCanvasQTAgg):
    def __init__(self):
        self.fig = Figure(figsize=(5, 3), tight_layout=True)
        super().__init__(self.fig)
        self.ax = self.fig.add_subplot(111)

    def clear(self, title="", xlabel="", ylabel=""):
        self.ax.clear()
        self.ax.set_title(title)
        self.ax.set_xlabel(xlabel)
        self.ax.set_ylabel(ylabel)
        self.ax.grid(True, alpha=0.3)
        self.draw()

    def plot(self, *args, **kw):
        self.ax.plot(*args, **kw)
        self.draw()


# ---------------------------------------------------------------------------
# a simple file-picker row
# ---------------------------------------------------------------------------
class FileRow(QWidget):
    def __init__(self, caption, pattern):
        super().__init__()
        self.pattern = pattern
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(QLabel(caption))
        self.edit = QLineEdit()
        lay.addWidget(self.edit, 1)
        btn = QPushButton("...")
        btn.setFixedWidth(32)
        btn.clicked.connect(self.browse)
        lay.addWidget(btn)

    def browse(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open", "", self.pattern)
        if path:
            self.edit.setText(path)

    def path(self):
        return self.edit.text().strip()

    def set_path(self, p):
        self.edit.setText(p)


# ---------------------------------------------------------------------------
# main window
# ---------------------------------------------------------------------------
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP_TITLE)
        self.resize(1280, 860)
        self.tracer = None

        self._build_menu()

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self._build_left())
        split.addWidget(self._build_right())
        split.setSizes([380, 900])
        self.setCentralWidget(split)

        self.statusBar().showMessage("Ready")

    # -- menu ---------------------------------------------------------------
    def _build_menu(self):
        m = self.menuBar().addMenu("&File")
        act = QAction("Open Column Input...", self)
        act.triggered.connect(self.open_column)
        m.addAction(act)
        act = QAction("Open Field Mesh...", self)
        act.triggered.connect(self.open_mesh)
        m.addAction(act)
        m.addSeparator()
        act = QAction("Quit", self)
        act.triggered.connect(self.close)
        m.addAction(act)

        m = self.menuBar().addMenu("&Help")
        act = QAction("About", self)
        act.triggered.connect(self.about)
        m.addAction(act)

    def about(self):
        QMessageBox.information(
            self, "About",
            "MEBS OPTICS (GUI v2) - Python re-implementation\n\n"
            "Field calculation : FOFEM first-order FEM\n"
            "Column calculation: RK4 paraxial ray tracing,\n"
            "                    quintic-spline field interpolation,\n"
            "                    damped least-squares autofocus.\n\n"
            "Numerics ported 1:1 from the 2005 Borland C++Builder sources.")

    # -- left panel ---------------------------------------------------------
    def _build_left(self):
        w = QWidget()
        lay = QVBoxLayout(w)

        # ---- stage 1 : field calculation
        g1 = QGroupBox("1. Field Calculation  (root.dat -> root.axb/.pot)")
        l1 = QVBoxLayout(g1)
        self.mesh_row = FileRow("Mesh .dat", "Mesh files (*.dat *.DAT);;All (*)")
        l1.addWidget(self.mesh_row)
        row = QHBoxLayout()
        self.run_fem_btn = QPushButton("Compute Field")
        self.run_fem_btn.clicked.connect(self.run_fem)
        row.addWidget(self.run_fem_btn)
        l1.addLayout(row)
        lay.addWidget(g1)

        # ---- stage 2 : column calculation
        g2 = QGroupBox("2. Column Calculation  (.DAT -> first order)")
        l2 = QVBoxLayout(g2)
        self.col_row = FileRow("Column .DAT", "Column files (*.DAT *.dat);;All (*)")
        l2.addWidget(self.col_row)
        row = QHBoxLayout()
        self.run_col_btn = QPushButton("Run Ray Trace")
        self.run_col_btn.clicked.connect(self.run_column)
        row.addWidget(self.run_col_btn)
        self.ab_btn = QPushButton("Aberrations")
        self.ab_btn.setEnabled(False)
        self.ab_btn.clicked.connect(self.show_aber)
        row.addWidget(self.ab_btn)
        l2.addLayout(row)
        lay.addWidget(g2)

        # ---- log
        g3 = QGroupBox("Log")
        l3 = QVBoxLayout(g3)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(QFont("Monospace", 8))
        l3.addWidget(self.log)
        self.clear_btn = QPushButton("Clear Log")
        self.clear_btn.clicked.connect(self.log.clear)
        l3.addWidget(self.clear_btn)
        lay.addWidget(g3, 1)

        return w

    # -- right panel --------------------------------------------------------
    def _build_right(self):
        self.tabs = QTabWidget()

        # results table
        self.res_table = QTableWidget(0, 2)
        self.res_table.setHorizontalHeaderLabels(["Quantity", "Value"])
        self.res_table.horizontalHeader().setStretchLastSection(True)
        self.tabs.addTab(self.res_table, "First Order")

        # field plot
        self.p_b = Plot()
        self.p_b.clear("Axial field Bz(z)", "z (mm)", "B (T)")
        self.tabs.addTab(self.p_b, "Bz(z)")

        # potential plot
        self.p_v = Plot()
        self.p_v.clear("Axial potential Va(z)", "z (mm)", "Va (V)")
        self.tabs.addTab(self.p_v, "Va(z)")

        # ray plot
        self.p_r = Plot()
        self.p_r.clear("Paraxial rays", "z (mm)", "r (mm)")
        self.tabs.addTab(self.p_r, "Rays")

        # complex ray plot
        self.p_w = Plot()
        self.p_w.clear("Complex rays Wa / Wb", "Re", "Im")
        self.tabs.addTab(self.p_w, "Wa/Wb")

        # raw log of the tracer
        self.trace_log = QPlainTextEdit()
        self.trace_log.setReadOnly(True)
        self.trace_log.setFont(QFont("Monospace", 8))
        self.tabs.addTab(self.trace_log, "AutoFocus Log")

        return self.tabs

    # -- helpers ------------------------------------------------------------
    def say(self, s):
        self.log.appendPlainText(s)
        self.statusBar().showMessage(s)

    # -- stage 1 ------------------------------------------------------------
    def open_mesh(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open field mesh", "", "Mesh files (*.dat *.DAT);;All (*)")
        if path:
            self.mesh_row.set_path(path)

    def run_fem(self):
        path = self.mesh_row.path()
        if not path or not os.path.isfile(path):
            QMessageBox.warning(self, "Field Calculation",
                                "Please choose a valid mesh .dat file.")
            return
        self.say("Field calculation: %s" % os.path.basename(path))
        self.run_fem_btn.setEnabled(False)
        self.worker_fem = FieldWorker(path, os.path.dirname(os.path.abspath(path)))
        self.worker_fem.log.connect(self.say)
        self.worker_fem.done.connect(self.fem_done)
        self.worker_fem.failed.connect(self.fem_failed)
        self.worker_fem.start()

    def fem_done(self, res):
        self.run_fem_btn.setEnabled(True)
        self.say("  -> %s" % res.get("axb"))
        if res.get("pot"):
            self.say("  -> %s" % res.get("pot"))
        self.say("Field calculation finished.")
        self.plot_field(res)

    def fem_failed(self, msg, tb):
        self.run_fem_btn.setEnabled(True)
        self.say("*** ERROR: %s" % msg)
        self.say(tb)
        QMessageBox.critical(self, "Field Calculation", msg)

    def plot_field(self, res):
        """Draw the axial field of a freshly computed magnetic lens."""
        try:
            mesh = res.get("mesh")
            if mesh is None:
                return
            z = getattr(mesh, "z", None)
            b = getattr(mesh, "b", None)
            if z is not None and b is not None:
                self.p_b.clear("Axial field Bz(z)", "z (mm)", "B (T)")
                self.p_b.plot([v * 1e3 for v in z], b, "b-")
            va = getattr(mesh, "va", None)
            if z is not None and va is not None:
                self.p_v.clear("Axial potential Va(z)", "z (mm)", "Va (V)")
                self.p_v.plot([v * 1e3 for v in z], va, "r-")
        except Exception:
            pass

    # -- stage 2 ------------------------------------------------------------
    def open_column(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open column input", "",
            "Column files (*.DAT *.dat);;All (*)")
        if path:
            self.col_row.set_path(path)
            self.run_column()

    def run_column(self):
        path = self.col_row.path()
        if not path or not os.path.isfile(path):
            QMessageBox.warning(self, "Column Calculation",
                                "Please choose a valid column .DAT file.")
            return
        self.say("Column calculation: %s" % os.path.basename(path))
        self.run_col_btn.setEnabled(False)
        self.trace_log.clear()
        self.worker_col = TraceWorker(path)
        self.worker_col.log.connect(self.trace_log.appendPlainText)
        self.worker_col.done.connect(self.trace_done)
        self.worker_col.failed.connect(self.trace_failed)
        self.worker_col.start()

    def trace_failed(self, msg, tb):
        self.run_col_btn.setEnabled(True)
        self.say("*** ERROR: %s" % msg)
        self.say(tb)
        QMessageBox.critical(self, "Column Calculation", msg)

    def trace_done(self, tr):
        self.run_col_btn.setEnabled(True)
        self.ab_btn.setEnabled(True)
        self.tracer = tr
        self.say("Ray trace finished.")
        self.fill_results(tr)
        self.plot_rays(tr)
        self.plot_wrays(tr)

    # -- results ------------------------------------------------------------
    def fill_results(self, tr):
        f = tr.f
        col = tr.col
        pp = tr.parpro
        rows = []

        rows.append(("TITLE", tr.ai.focus.title or tr.ai.column.title or ""))
        rows.append(("Beam voltage Va0 (V)", "%.1f" % f.va0))
        rows.append(("Object plane zo (mm)", "%.4f" % (tr.zoi.za * 1e3)))
        rows.append(("Image plane zb (mm)", "%.4f" % (tr.zoi.zb * 1e3)))
        rows.append(("Final image zia (mm)", "%.4f" % (f.zia * 1e3)))
        rows.append(("MAGNIFICATION", "%.4f" % pp.mag))
        rows.append(("ROTATION ANGLE (deg)", "%.4f" % (pp.thi * RAD)))
        rows.append(("Number of intervals", "%d" % col.nj))
        rows.append(("Electrostatic lenses", "%d" % col.nlev))
        rows.append(("Magnetic lenses", "%d" % col.nleb))

        # chose focus planes
        for j in range(1, f.mcr + 1):
            rows.append(("Focus plane %d (mm)" % j, "%.4f" % (f.zcr[j] * 1e3)))

        # focusing strengths (magnetic excitation in Ampturns)
        for i in range(1, col.nleb + 1):
            ml = tr.ai.mlens[i]
            rows.append(("Magnetic lens %d  (A.t)" % i, "%.4f" % ml.amlb))
        for i in range(1, col.nlev + 1):
            el = tr.ai.elens[i]
            try:
                rows.append(("Electrostatic lens %d (V)" % i,
                             "%.4f" % (el.vele[1] if el.vele else 0.0)))
            except Exception:
                pass

        # complex rays at the image plane
        rows.append(("Wa (image)  Re/Im", _crepr(tr.image.wai)))
        rows.append(("Wb (image)  Re/Im", _crepr(tr.image.wbi)))
        rows.append(("dWa/dz (image)", _crepr(tr.image.wa1i)))
        rows.append(("Focus status", getattr(tr.ai, "FocusStatus", "")))

        self.res_table.setRowCount(len(rows))
        for r, (k, v) in enumerate(rows):
            self.res_table.setItem(r, 0, QTableWidgetItem(k))
            self.res_table.setItem(r, 1, QTableWidgetItem(v))

    def plot_rays(self, tr):
        r = tr.rays
        nj = tr.col.nj
        z = [r.z[j] * 1e3 for j in range(1, nj + 1)]
        self.p_r.clear("Paraxial rays Ra / Rb", "z (mm)", "r (mm)")
        self.p_r.plot(z, [r.ra[j] * 1e3 for j in range(1, nj + 1)],
                      "b-", label="Ra")
        self.p_r.plot(z, [r.rb[j] * 1e3 for j in range(1, nj + 1)],
                      "r-", label="Rb")
        self.p_r.ax.legend(loc="best")

        lf = tr.lfield
        self.p_b.clear("Axial field Bz(z)", "z (mm)", "B (T)")
        self.p_b.plot(z, [lf.b[j] for j in range(1, nj + 1)], "b-")
        self.p_v.clear("Axial potential Va(z)", "z (mm)", "Va (V)")
        self.p_v.plot(z, [lf.va[j] for j in range(1, nj + 1)], "r-")

    def plot_wrays(self, tr):
        r = tr.rays
        nj = tr.col.nj
        wx = [r.wa[j].real for j in range(1, nj + 1)]
        wy = [r.wa[j].imag for j in range(1, nj + 1)]
        self.p_w.clear("Complex ray Wa", "Re(Wa) (mm)", "Im(Wa) (mm)")
        self.p_w.plot(wx, wy, "b-")
        wx = [r.wb[j].real for j in range(1, nj + 1)]
        wy = [r.wb[j].imag for j in range(1, nj + 1)]
        self.p_w.plot(wx, wy, "r-")

    def show_aber(self):
        QMessageBox.information(
            self, "Aberrations",
            "3rd-order geometric aberration coefficients are not yet\n"
            "ported (Compute_3rd_Order_Geo_AB_Coefs / PlotIcs.cpp).\n\n"
            "Everything needed for them (Wa, Wb, their z-derivatives and\n"
            "the field integrals) is already computed and available on\n"
            "the tracer object.")


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    app = QApplication(argv)
    win = MainWindow()

    # convenience: pre-load a file if one is given on the command line
    if len(argv) > 1 and os.path.isfile(argv[-1]):
        p = argv[-1]
        if p.lower().endswith(".dat"):
            head = open(p, "r", errors="replace").read(4096).upper()
            if "MESH" in head or "NODE" in head:
                win.mesh_row.set_path(p)
            else:
                win.col_row.set_path(p)
                win.run_column()

    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
