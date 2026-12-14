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

import math
import os
import sys
import traceback

from PyQt6.QtCore import QPointF, Qt, QThread, pyqtSignal
from PyQt6.QtGui import QAction, QColor, QFont, QPainter, QPen, QPolygonF
from PyQt6.QtWidgets import (
    QApplication,
    QCheckBox,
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
    QProgressBar,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

# The three engine modules must sit in the same folder as this file.  If one of
# them is missing (a very common mistake when only optics_gui.py is copied) the
# import below raises and, when launched by double-click, the console-less
# process dies before any window appears.  Catch it here so the user gets told
# exactly what is wrong instead of seeing the window flash and vanish.
ENGINE_IMPORT_ERROR = None
try:
    import optics_com
    import optics_fem
    import optics_trace
    import optics_aberr
    import optics_layout
    import optics_res
except Exception:                                   # pragma: no cover
    ENGINE_IMPORT_ERROR = traceback.format_exc()
    optics_fem = optics_com = optics_trace = None
    optics_aberr = optics_layout = optics_res = None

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
    prog = pyqtSignal(str, object)      # (stage, fraction or None)

    def __init__(self, path, outdir):
        super().__init__()
        self.path = path
        self.outdir = outdir

    def run(self):
        try:
            # A 160x740 mesh needs ~90 s of pure Python, so report every ICCG
            # cycle.  Without this heartbeat the window looks frozen and the
            # disabled Compute Field button seems like a bug.
            last = [0]
            self.prog.emit("meshing", None)

            def progress(nit, eps):
                if nit <= 5 or nit - last[0] >= 10:
                    last[0] = nit
                    self.log.emit("    ICCG %4d cycles   error %.2e"
                                  % (nit, eps))
                    # the solver allows 1000 cycles; park the bar at 95%
                    self.prog.emit("ICCG %d cycles" % nit,
                                   min(0.95, nit / 1000.0))

            res = optics_fem.run(self.path, self.outdir, verbose=False,
                                 progress=progress)
            self.log.emit("  iterations = %d   eps = %.3e" %
                          (res.get("niter", 0), res.get("eps", 0.0)))
            self.prog.emit("writing field files", 1.0)
            self.done.emit(res)
        except Exception:
            self.failed.emit(str(sys.exc_info()[1]), traceback.format_exc())


class TraceWorker(QThread):
    log = pyqtSignal(str)
    done = pyqtSignal(object)
    failed = pyqtSignal(str, str)
    prog = pyqtSignal(str, object)      # (stage, fraction or None)

    def __init__(self, path):
        super().__init__()
        self.path = path

    def run(self):
        try:
            # Route "field file missing -> computing" notes to the window log.
            optics_com.set_field_log(self.log.emit)
            self.prog.emit("reading input", 0.01)

            def progress(stage, frac):
                self.prog.emit(stage, frac)

            tr = optics_trace.trace(self.path, progress=progress)
            for line in tr.log:
                self.log.emit(line)
            self.prog.emit("finished", 1.0)
            self.done.emit(tr)
        except Exception:
            self.failed.emit(str(sys.exc_info()[1]), traceback.format_exc())
        finally:
            optics_com.set_field_log(None)


# ---------------------------------------------------------------------------
# plotting helper - pure Qt painting, no matplotlib / numpy required
# ---------------------------------------------------------------------------
STYLE_COLORS = {
    "b": QColor(96, 165, 250),
    "r": QColor(248, 113, 113),
    "g": QColor(52, 211, 153),
    "k": QColor(226, 232, 240),
    "m": QColor(192, 132, 252),
    "c": QColor(34, 211, 238),
    "y": QColor(251, 191, 36),
}


def _nice(v):
    """Compact axis tick label."""
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1.0e5 or a < 1.0e-3:
        return "%.2e" % v
    if a >= 100:
        return "%.0f" % v
    if a >= 1:
        return "%.2f" % v
    return "%.4f" % v


class Plot(QWidget):
    """A tiny line-chart widget drawn with QPainter.

    Keeps the same small API the rest of the window uses::

        p.clear(title, xlabel, ylabel)
        p.plot(xs, ys, "b-", label="Ra")
        p.legend()
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(240)
        self.setSizePolicy(QSizePolicy.Policy.Expanding,
                           QSizePolicy.Policy.Expanding)
        self.setAutoFillBackground(True)
        self._series = []
        self._title = ""
        self._xlabel = ""
        self._ylabel = ""
        self._legend = False
        self._marks = []

    # -- API ---------------------------------------------------------------
    def clear(self, title="", xlabel="", ylabel=""):
        self._series = []
        self._marks = []
        self._title = title
        self._xlabel = xlabel
        self._ylabel = ylabel
        self.update()

    def plot(self, xs, ys, style="b-", label=None, **kw):
        colour = STYLE_COLORS.get((style or "b")[0], STYLE_COLORS["b"])
        pts = [(x, y) for x, y in zip(xs, ys)
               if isinstance(x, (int, float)) and isinstance(y, (int, float))
               and math.isfinite(x) and math.isfinite(y)]
        self._series.append((label or kw.get("label") or "", colour, pts))
        self.update()

    def legend(self, *a, **kw):
        self._legend = True
        self.update()

    def set_marks(self, marks):
        """Vertical dashed markers: [(x, text), ...]."""
        self._marks = list(marks or [])
        self.update()

    # -- painting ----------------------------------------------------------
    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(self.rect(), QColor(17, 24, 39))

        L, R, T, B = 74, self.width() - 18, 34, self.height() - 46
        if R - L < 60 or B - T < 40:
            return

        xs_all = [x for _, _, pp in self._series for x, _ in pp]
        ys_all = [y for _, _, pp in self._series for _, y in pp]
        if not xs_all:
            p.setPen(QColor(120, 132, 155))
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                       self._title or "no data")
            return

        xmin, xmax = min(xs_all), max(xs_all)
        ymin, ymax = min(ys_all), max(ys_all)
        if xmax == xmin:
            xmax = xmin + 1.0
        if ymax == ymin:
            ymax, ymin = ymin + 1.0, ymin - 1.0
        pad = (ymax - ymin) * 0.08
        ymin -= pad
        ymax += pad

        def px(x):
            return L + (x - xmin) / (xmax - xmin) * (R - L)

        def py(y):
            return B - (y - ymin) / (ymax - ymin) * (B - T)

        # grid + ticks
        grid = QPen(QColor(36, 48, 73))
        grid.setWidth(1)
        tick_font = QFont(self.font())
        tick_font.setPointSizeF(max(7.0, self.font().pointSizeF() - 1.5))

        for k in range(6):
            yv = ymin + (ymax - ymin) * k / 5.0
            yy = py(yv)
            p.setPen(grid)
            p.drawLine(QPointF(L, yy), QPointF(R, yy))
            p.setPen(QColor(124, 138, 165))
            p.setFont(tick_font)
            p.drawText(QPointF(6, yy + 4), _nice(yv))

        for k in range(6):
            xv = xmin + (xmax - xmin) * k / 5.0
            xx = px(xv)
            p.setPen(grid)
            p.drawLine(QPointF(xx, T), QPointF(xx, B))
            p.setPen(QColor(124, 138, 165))
            p.setFont(tick_font)
            txt = _nice(xv)
            w = p.fontMetrics().horizontalAdvance(txt)
            p.drawText(QPointF(xx - w / 2.0, B + 16), txt)

        # zero line
        if ymin < 0 < ymax:
            p.setPen(QPen(QColor(63, 77, 107), 1.2))
            p.drawLine(QPointF(L, py(0)), QPointF(R, py(0)))

        # vertical markers
        for xv, lab in self._marks:
            if xmin <= xv <= xmax:
                xx = px(xv)
                pen = QPen(QColor(245, 158, 11), 1)
                pen.setStyle(Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.drawLine(QPointF(xx, T), QPointF(xx, B))
                if lab:
                    p.setFont(tick_font)
                    p.drawText(QPointF(xx + 3, T + 12), lab)

        # series
        for label, colour, pts in self._series:
            if len(pts) < 2:
                continue
            pen = QPen(colour)
            pen.setWidthF(1.5)
            p.setPen(pen)
            poly = QPolygonF([QPointF(px(x), py(y)) for x, y in pts])
            p.drawPolyline(poly)

        # frame
        p.setPen(QPen(QColor(55, 65, 81)))
        p.drawRect(L, T, R - L, B - T)

        # title / axis labels
        p.setPen(QColor(203, 213, 225))
        p.setFont(self.font())
        p.drawText(QPointF(L, 20), self._title)
        if self._xlabel:
            p.setPen(QColor(124, 138, 165))
            p.setFont(tick_font)
            p.drawText(QPointF(R, self.height() - 8), self._xlabel)
        if self._ylabel:
            p.save()
            p.setPen(QColor(124, 138, 165))
            p.setFont(tick_font)
            p.translate(14, T + 60)
            p.rotate(-90)
            p.drawText(QPointF(0, 0), self._ylabel)
            p.restore()

        # legend
        if self._legend:
            lx = L + 10
            p.setFont(tick_font)
            for label, colour, _pts in self._series:
                if not label:
                    continue
                p.setPen(QPen(colour, 2.5))
                p.drawLine(QPointF(lx, T + 12), QPointF(lx + 18, T + 12))
                p.setPen(QColor(203, 213, 225))
                p.drawText(QPointF(lx + 23, T + 16), label)
                lx += 30 + p.fontMetrics().horizontalAdvance(label)
        p.end()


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
    # 통합 창(optics_studio)이 메쉬 편집 탭을 열 때 쓰는 훅.
    # 값이 None 이면 메쉬 편집기를 별도 창으로 띄운다.
    _mesh_host = None
    # 통합 창이 컬럼 .DAT 편집 탭을 열 때 쓰는 훅 (같은 방식).
    _col_host = None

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
        act = QAction("Save Report (.res)...", self)
        act.setShortcut("Ctrl+S")
        act.triggered.connect(self.save_res)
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

        # ---- one-click run: column .DAT -> results (computes fields if needed)
        g0 = QGroupBox("Quick Start  (.DAT -> results, auto-computes fields)")
        l0 = QVBoxLayout(g0)
        self.run_all_btn = QPushButton("\u25b6  Run Everything")
        self.run_all_btn.setMinimumHeight(34)
        f = QFont(self.run_all_btn.font())
        f.setBold(True)
        self.run_all_btn.setFont(f)
        self.run_all_btn.clicked.connect(self.run_everything)
        l0.addWidget(self.run_all_btn)
        tip = QLabel("Just pick the column .DAT - the mesh .dat files are found\n"
                     "in the same folder and .axb is computed automatically.")
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#8b96ab;")
        l0.addWidget(tip)
        lay.addWidget(g0)

        # ---- stage 1 : field calculation
        g1 = QGroupBox("1. Field Calculation  (root.dat -> root.axb/.pot)")
        l1 = QVBoxLayout(g1)
        self.mesh_row = FileRow("Mesh .dat", "Mesh files (*.dat *.DAT);;All (*)")
        l1.addWidget(self.mesh_row)
        row = QHBoxLayout()
        self.run_fem_btn = QPushButton("Compute Field")
        self.run_fem_btn.clicked.connect(self.run_fem)
        row.addWidget(self.run_fem_btn)
        # 메쉬 편집기로 바로 넘어가는 버튼 (통합 창에서는 같은 창의 탭으로 열림)
        self.edit_mesh_btn = QPushButton("메쉬 편집")
        self.edit_mesh_btn.setToolTip(
            "지금 선택한 메쉬 .dat 를 편집기에서 엽니다.\n"
            "통합 창에서는 같은 창의 '메쉬 편집' 탭으로 열리고,\n"
            "저장하면 낡은 .axb/.pot 를 지우고 필드를 다시 계산합니다.")
        self.edit_mesh_btn.clicked.connect(self.edit_mesh)
        row.addWidget(self.edit_mesh_btn)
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
        self.edit_col_btn = QPushButton(".DAT 편집")
        self.edit_col_btn.setToolTip(
            "지금 고른 컬럼 .DAT 을 프로그램 안에서 직접 고칩니다.\n"
            "Object Plane, Beam Voltage, 렌즈 위치·세기 등을 표에서 바꾸고,\n"
            "'저장 후 계산'(F5) 으로 바로 다시 돌릴 수 있습니다.")
        self.edit_col_btn.clicked.connect(self.edit_column)
        row.addWidget(self.edit_col_btn)
        l2.addLayout(row)

        # ---- beam trajectory toggle (Column tab overlay) ------------------
        self.beam_chk = QCheckBox("Show electron-beam trajectories")
        self.beam_chk.setChecked(True)
        self.beam_chk.setToolTip(
            "Overlay the traced beam pencils on the Column diagram\n"
            "(axial ray, marginal ray through the aperture, edge rays).")
        self.beam_chk.toggled.connect(self.toggle_beam)
        l2.addWidget(self.beam_chk)
        lay.addWidget(g2)

        # ---- progress gauge ----------------------------------------------
        self.prog_box = QGroupBox("Progress")
        lp = QVBoxLayout(self.prog_box)
        self.prog_label = QLabel("idle")
        self.prog_label.setStyleSheet("color:#8b96ab;")
        lp.addWidget(self.prog_label)
        self.prog = QProgressBar()
        self.prog.setRange(0, 1000)
        self.prog.setValue(0)
        self.prog.setTextVisible(True)
        self.prog.setFormat("%p%")
        self.prog.setMinimumHeight(20)
        lp.addWidget(self.prog)
        lay.addWidget(self.prog_box)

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
    def _build_column_tab(self):
        """Column tab: the diagram plus a magnification bar.

        The column is always drawn at true scale, so the aperture hole
        (tens of micrometres on a 400 mm column) is a fraction of a pixel.
        The bar magnifies the view so the hole can actually be seen.
        """
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)

        bar = QHBoxLayout()
        bar.setContentsMargins(4, 2, 4, 0)
        bar.addWidget(QLabel("확대"))
        self.zoom_out_btn = QPushButton("-")
        self.zoom_out_btn.setFixedWidth(28)
        self.zoom_out_btn.setToolTip("축소 (1x 까지)")
        self.zoom_out_btn.clicked.connect(self.zoom_out_column)
        bar.addWidget(self.zoom_out_btn)

        self.zoom_lb = QLabel("x1")
        self.zoom_lb.setMinimumWidth(64)
        self.zoom_lb.setAlignment(Qt.AlignmentFlag.AlignCenter)
        bar.addWidget(self.zoom_lb)

        self.zoom_in_btn = QPushButton("+")
        self.zoom_in_btn.setFixedWidth(28)
        self.zoom_in_btn.setToolTip("확대 (2배씩).  어퍼쳐 구멍은 x200 근처에서 보입니다.")
        self.zoom_in_btn.clicked.connect(self.zoom_in_column)
        bar.addWidget(self.zoom_in_btn)

        self.zoom_ap_btn = QPushButton("어퍼쳐 확대")
        self.zoom_ap_btn.setToolTip(
            "어퍼쳐 평면을 중심으로 x200 확대합니다.\n"
            "실제 축척 그대로 그리기 때문에 30 um 구멍은 이 확대에서만 보입니다.")
        self.zoom_ap_btn.clicked.connect(self.zoom_to_aperture)
        bar.addWidget(self.zoom_ap_btn)

        self.zoom_rst_btn = QPushButton("전체 보기")
        self.zoom_rst_btn.setToolTip("확대를 풀고 컬럼 전체를 봅니다 (x1).")
        self.zoom_rst_btn.clicked.connect(self.zoom_reset_column)
        bar.addWidget(self.zoom_rst_btn)

        # ---- pan: slide the magnified window over the column -------------
        bar.addSpacing(10)
        bar.addWidget(QLabel("이동"))
        self.pan_l_btn = QPushButton("\u25c0")
        self.pan_l_btn.setFixedWidth(28)
        self.pan_l_btn.setToolTip("왼쪽(물체 쪽)으로 이동  (←)")
        self.pan_l_btn.clicked.connect(self.pan_left_column)
        bar.addWidget(self.pan_l_btn)

        self.pan_r_btn = QPushButton("\u25b6")
        self.pan_r_btn.setFixedWidth(28)
        self.pan_r_btn.setToolTip("오른쪽(상 쪽)으로 이동  (→)")
        self.pan_r_btn.clicked.connect(self.pan_right_column)
        bar.addWidget(self.pan_r_btn)

        self.pan_u_btn = QPushButton("\u25b2")
        self.pan_u_btn.setFixedWidth(28)
        self.pan_u_btn.setToolTip("위(+r)로 이동  (↑)")
        self.pan_u_btn.clicked.connect(self.pan_up_column)
        bar.addWidget(self.pan_u_btn)

        self.pan_d_btn = QPushButton("\u25bc")
        self.pan_d_btn.setFixedWidth(28)
        self.pan_d_btn.setToolTip("아래(-r)로 이동  (↓)")
        self.pan_d_btn.clicked.connect(self.pan_down_column)
        bar.addWidget(self.pan_d_btn)

        # where the magnified window currently sits (mm)
        self.view_lb = QLabel("")
        self.view_lb.setStyleSheet("color:#666;")
        self.view_lb.setToolTip(
            "지금 화면에 보이는 z 구간과 중심 높이입니다.\n"
            "그림을 마우스로 끌어도 같은 이동이 됩니다.")
        bar.addWidget(self.view_lb)

        bar.addStretch(1)
        lay.addLayout(bar)

        lay.addWidget(self.p_col, 1)

        # keep the readout in sync with mouse / wheel / keyboard panning
        if hasattr(self.p_col, "viewChanged"):
            self.p_col.viewChanged.connect(self._update_zoom_label)
        self._update_zoom_label()
        return w

    def _apply_zoom(self, fn, *args):
        if self.p_col is None or not hasattr(self.p_col, "set_zoom"):
            return
        try:
            z = fn(*args)
        except Exception as exc:
            self.say("zoom: %s" % exc)
            return
        self._update_zoom_label()
        msg = "확대 x%.0f" % z
        if self.p_col.model is not None:
            try:
                z0, z1 = self.p_col.visible_span()
                msg += "   보이는 구간 z %.2f .. %.2f mm" % (z0, z1)
            except Exception:
                pass
        px = self._aperture_px()
        if px is not None:
            ap = self.p_col.model.plane("aperture")
            msg += ("   (어퍼쳐 %.1f um -> 화면 %.2f px)"
                    % (ap.ap_dia * 1000.0, px))
        self.say(msg)

    def _aperture_px(self):
        """Width of the aperture hole on screen, in pixels (or None)."""
        if self.p_col is None or self.p_col.model is None:
            return None
        ap = self.p_col.model.plane("aperture")
        if ap is None or not getattr(ap, "ap_dia", 0):
            return None
        try:
            v = self.p_col.view()
        except Exception:
            return None
        if v is None:
            return None
        return ap.ap_dia * v.z_scale          # mm * (px/mm) = px

    def _update_zoom_label(self):
        if self.p_col is None:
            return
        z = getattr(self.p_col, "zoom", 1.0) or 1.0
        self.zoom_lb.setText("x%.0f" % z)
        # pan buttons only make sense once the picture is magnified
        try:
            for b in (self.pan_l_btn, self.pan_r_btn,
                      self.pan_u_btn, self.pan_d_btn):
                b.setEnabled(z > 1.0001)
        except Exception:
            pass
        if not hasattr(self, "view_lb"):
            return
        try:
            if self.p_col.model is None:
                self.view_lb.setText("")
                return
            z0, z1 = self.p_col.visible_span()
            self.view_lb.setText("z %.2f .. %.2f mm   r %+.3f mm"
                                 % (z0, z1, self.p_col.center_r or 0.0))
        except Exception:
            self.view_lb.setText("")

    def zoom_in_column(self):
        self._apply_zoom(self.p_col.zoom_in)

    def zoom_out_column(self):
        self._apply_zoom(self.p_col.zoom_out)

    def zoom_to_aperture(self):
        self._apply_zoom(self.p_col.focus_aperture)

    def zoom_reset_column(self):
        self._apply_zoom(self.p_col.reset_zoom)

    # -- panning the magnified window ---------------------------------------
    def _pan_column(self, dz, dr):
        if self.p_col is None or not hasattr(self.p_col, "pan_step"):
            return
        if (getattr(self.p_col, "zoom", 1.0) or 1.0) <= 1.0001:
            self.say("이동: 먼저 확대하세요 ([+] 또는 [어퍼쳐 확대]).")
            return
        try:
            self.p_col.pan_step(dz, dr)
        except Exception as exc:
            self.say("이동: %s" % exc)
            return
        self._update_zoom_label()
        z0, z1 = self.p_col.visible_span()
        self.say("이동  ->  보이는 구간 z %.2f .. %.2f mm" % (z0, z1))

    def pan_left_column(self):
        self._pan_column(-1, 0)

    def pan_right_column(self):
        self._pan_column(+1, 0)

    def pan_up_column(self):
        self._pan_column(0, +1)

    def pan_down_column(self):
        self._pan_column(0, -1)

    # -- right panel --------------------------------------------------------
    def _build_right(self):
        self.tabs = QTabWidget()

        # results table
        self.res_table = QTableWidget(0, 2)
        self.res_table.setHorizontalHeaderLabels(["Quantity", "Value"])
        self.res_table.horizontalHeader().setStretchLastSection(True)
        self.tabs.addTab(self.res_table, "First Order")

        # column cross-section ("Column Configuration" in the original)
        self.p_col = (optics_layout.ColumnDiagram()
                      if optics_layout is not None else QLabel("layout module missing"))
        self.tabs.addTab(self._build_column_tab(), "Column")

        # 3rd-order aberrations (UpTo3rdOrderClick)
        self.aber_table = QTableWidget(0, 2)
        self.aber_table.setHorizontalHeaderLabels(["Aberration", "Value"])
        self.aber_table.horizontalHeader().setStretchLastSection(True)
        self.tabs.addTab(self.aber_table, "Aberrations")

        self.ab_text = QPlainTextEdit()
        self.ab_text.setReadOnly(True)
        self.ab_text.setFont(QFont("Monospace", 8))
        self.tabs.addTab(self.ab_text, "Aberration Text")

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

    # -- progress gauge -----------------------------------------------------
    def prog_start(self, label):
        """Show the gauge as busy and say what is happening."""
        self.prog_box.setVisible(True)
        self.prog.setRange(0, 0)          # busy / indeterminate
        self.prog.setFormat("%p%")
        self.prog_label.setText(label)
        self.statusBar().showMessage(label)
        QApplication.processEvents()

    def prog_update(self, stage, frac):
        """``fn(stage, fraction)`` sink whether it comes from trace or FEM."""
        try:
            if isinstance(frac, (int, float)):
                self.prog.setRange(0, 1000)
                self.prog.setValue(max(0, min(1000, int(frac * 1000))))
            self.prog_label.setText(stage)
            self.statusBar().showMessage("%s  (%d%%)"
                                         % (stage, int((frac or 0) * 100)))
        except Exception:
            pass

    def prog_done(self, label="done"):
        try:
            self.prog.setRange(0, 1000)
            self.prog.setValue(1000)
            self.prog_label.setText(label)
            self.statusBar().showMessage(label)
        except Exception:
            pass

    def prog_fail(self, label="failed"):
        try:
            self.prog.setRange(0, 1000)
            self.prog.setValue(0)
            self.prog_label.setText(label)
            self.statusBar().showMessage(label)
        except Exception:
            pass

    # -- beam overlay toggle ------------------------------------------------
    def toggle_beam(self, on):
        """Show / hide the electron-beam trajectories on the Column tab."""
        if self.p_col is None or not hasattr(self.p_col, "set_show_beam"):
            return
        self.p_col.set_show_beam(on)
        self.statusBar().showMessage(
            "Beam trajectories %s" % ("shown" if on else "hidden"))

    # -- stage 1 ------------------------------------------------------------
    def open_mesh(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open field mesh", "", "Mesh files (*.dat *.DAT);;All (*)")
        if path:
            self.mesh_row.set_path(path)

    def edit_mesh(self):
        """Open the current mesh .dat in the mesh editor.

        In the unified studio ``_mesh_host`` is set and this hands the path to
        the mesh tab; standalone it opens the editor as its own window.
        """
        host = MainWindow._mesh_host
        path = self.mesh_row.path()
        if not path:
            # nothing picked yet: ask for one but do not touch the row
            path, _ = QFileDialog.getOpenFileName(
                self, "편집할 메쉬 .dat 선택", "",
                "Mesh files (*.dat *.DAT);;All (*)")
            if not path:
                return
            self.mesh_row.set_path(path)
        if not os.path.isfile(path):
            QMessageBox.warning(self, "메쉬 편집",
                                "메쉬 파일을 찾을 수 없습니다.\n%s" % path)
            return
        if host is not None:
            host.open_mesh_editor(os.path.abspath(path))
            return
        try:
            import optics_meshedit
        except Exception as exc:
            QMessageBox.critical(
                self, "메쉬 편집",
                "optics_meshedit.py 를 불러오지 못했습니다.\n\n%s" % exc)
            return
        if not optics_meshedit._QT_AVAILABLE:
            QMessageBox.critical(self, "메쉬 편집",
                                 "PyQt6 가 필요합니다.\n%s"
                                 % optics_meshedit._QT_IMPORT_ERROR)
            return
        win = optics_meshedit.MeshEditorWindow(os.path.abspath(path))
        win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        win.show()

    # -- stage 2 : edit the column .DAT in place ---------------------------
    def edit_column(self):
        """Open the current column .DAT in the column editor.

        Like :meth:`edit_mesh`: in the unified studio ``_col_host`` is set and
        the file opens in its own tab; standalone it becomes a separate window.
        """
        host = MainWindow._col_host
        path = self.col_row.path()
        if not path:
            path, _ = QFileDialog.getOpenFileName(
                self, "편집할 컬럼 .DAT 선택", "",
                "Column files (*.DAT *.dat);;All (*)")
            if not path:
                return
            self.col_row.set_path(path)
        if not os.path.isfile(path):
            QMessageBox.warning(self, "컬럼 편집",
                                "컬럼 파일을 찾을 수 없습니다.\n%s" % path)
            return
        if host is not None:
            host.open_column_editor(os.path.abspath(path))
            return
        try:
            import optics_coledit
        except Exception as exc:
            QMessageBox.critical(
                self, "컬럼 편집",
                "optics_coledit.py 를 불러오지 못했습니다.\n\n%s" % exc)
            return
        if not optics_coledit._QT_AVAILABLE:
            QMessageBox.critical(self, "컬럼 편집",
                                 "PyQt6 가 필요합니다.\n%s"
                                 % optics_coledit._QT_IMPORT_ERROR)
            return
        win = optics_coledit.ColumnEditorWindow(os.path.abspath(path))
        win._run_host = self
        win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        win.show()

    def run_column_again(self, path=None):
        """Re-run the column calculation for *path* (used by the editor's F5)."""
        if path:
            self.col_row.set_path(path)
        self.ab_btn.setEnabled(False)
        self.run_column()

    def run_fem(self):
        path = self.mesh_row.path()
        if not path or not os.path.isfile(path):
            QMessageBox.warning(self, "Field Calculation",
                                "Please choose a valid mesh .dat file.")
            return
        self.say("Field calculation: %s" % os.path.basename(path))
        self.run_fem_btn.setEnabled(False)
        self.prog_start("field calculation: %s" % os.path.basename(path))
        self.worker_fem = FieldWorker(path, os.path.dirname(os.path.abspath(path)))
        self.worker_fem.log.connect(self.say)
        self.worker_fem.prog.connect(self.prog_update)
        self.worker_fem.done.connect(self.fem_done)
        self.worker_fem.failed.connect(self.fem_failed)
        self.worker_fem.start()

    def fem_done(self, res):
        self.run_fem_btn.setEnabled(True)
        self.say("  -> %s" % res.get("axb"))
        if res.get("pot"):
            self.say("  -> %s" % res.get("pot"))
        self.say("Field calculation finished.")
        self.prog_done("field calculation finished")
        self.plot_field(res)

    def fem_failed(self, msg, tb):
        self.run_fem_btn.setEnabled(True)
        self.prog_fail("field calculation failed")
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

    # -- one-click pipeline -------------------------------------------------
    def run_everything(self):
        """Pick a column .DAT and run the whole job.

        Mirrors ``FieldRun_ButtonClick``: the field files are computed from the
        mesh ``.dat`` files when they are missing, then the column is traced.
        """
        path, _ = QFileDialog.getOpenFileName(
            self, "Select the column .DAT", "",
            "Column files (*.DAT *.dat);;All (*)")
        if not path:
            return
        self.col_row.set_path(path)
        self.run_column()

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
        self.prog_start("column calculation: %s" % os.path.basename(path))
        self.worker_col = TraceWorker(path)
        self.worker_col.log.connect(self.trace_log.appendPlainText)
        self.worker_col.prog.connect(self.prog_update)
        self.worker_col.done.connect(self.trace_done)
        self.worker_col.failed.connect(self.trace_failed)
        self.worker_col.start()

    def trace_failed(self, msg, tb):
        self.run_col_btn.setEnabled(True)
        self.prog_fail("column calculation failed")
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
        self.plot_column(tr)
        self.prog_done("column calculation finished")

    def plot_column(self, tr):
        if optics_layout is None or self.p_col is None:
            return
        try:
            model = optics_layout.build_model(tr, self.col_row.path())
        except Exception as exc:
            self.say("Column diagram: %s" % exc)
            return
        self.p_col.set_model(model)
        if hasattr(self.p_col, "set_show_beam"):
            self.p_col.set_show_beam(self.beam_chk.isChecked())
        for n in model.notes:
            self.say("  %s" % n)
        self.say("Column: L = %.2f mm, r max = %.2f mm, %d element(s)"
                 % (model.span, model.r_max, len(model.lenses)))
        b = getattr(model, "beam", None)
        if b:
            self.say("Beam trace: %d pencils, drawn at %+.1f mm "
                     "(x%.0f exaggeration)"
                     % (len(b.polys), b.r_max * b.scale,
                        (b.scale / 1.0e3) if b.scale else 0.0))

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
        self.p_r.legend()

        lf = tr.lfield
        self.p_b.clear("Axial field Bz(z)", "z (mm)", "B (T)")
        self.p_b.plot(z, [lf.b[j] for j in range(1, nj + 1)], "b-")
        self.p_v.clear("Axial potential Va(z)", "z (mm)", "Va (V)")
        self.p_v.plot(z, [lf.va[j] for j in range(1, nj + 1)], "r-")

    def plot_wrays(self, tr):
        r = tr.rays
        nj = tr.col.nj
        self.p_w.clear("Complex rays Wa / Wb", "Re (mm)", "Im (mm)")
        self.p_w.plot([r.wa[j].real for j in range(1, nj + 1)],
                      [r.wa[j].imag for j in range(1, nj + 1)], "b-", label="Wa")
        self.p_w.plot([r.wb[j].real for j in range(1, nj + 1)],
                      [r.wb[j].imag for j in range(1, nj + 1)], "r-", label="Wb")
        self.p_w.legend()

    def save_res(self):
        """Write the .res report exactly as Optics.exe would (optics_res.py)."""
        tr = self.tracer
        if tr is None:
            QMessageBox.information(self, "Save Report",
                                    "Run the column calculation first.")
            return
        if optics_res is None:
            QMessageBox.critical(self, "Save Report",
                                 "optics_res.py is missing next to "
                                 "optics_gui.py.")
            return
        dat = self.col_row.path()
        default = os.path.splitext(dat)[0] + ".res" if dat else "output.res"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save report", default,
            "OPTICS report (*.res);;All (*)")
        if not path:
            return
        try:
            optics_res.write_res(tr, path)
        except Exception as exc:
            QMessageBox.critical(self, "Save Report", str(exc))
            return
        self.say("Report written: %s (%d bytes)"
                 % (os.path.basename(path), os.path.getsize(path)))

    def show_aber(self):
        """UpTo3rdOrderClick (AberMain.cpp:1440) - ported in optics_aberr.py."""
        tr = self.tracer
        if tr is None:
            QMessageBox.information(self, "Aberrations",
                                    "Run the column calculation first.")
            return
        if optics_aberr is None:
            QMessageBox.critical(self, "Aberrations",
                                 "optics_aberr.py is missing next to "
                                 "optics_gui.py.")
            return
        try:
            ab = optics_aberr.analyse(tr)
        except Exception as exc:
            QMessageBox.critical(self, "Aberrations", str(exc))
            return

        s = ab.summary()
        al = " A" if ab.present[1] else " -"
        bl = " B" if ab.present[2] else " -"
        txt = (
            "3rd-order aberrations at the image plane\n"
            "%s\n"
            "SPHERICAL         %12.5e   (Cs)\n"
            "COMA              %12.5e\n"
            "FIELD CURVATURE   %12.5e\n"
            "ASTIGMATISM       %12.5e\n"
            "DISTORTION        %12.5e\n"
            "CHROMATIC (axial) %12.5e   (Cc)\n"
            "%s\n"
            "Cs = %+.6e     Cc = %+.6e\n"
            "rays present:  wa%s  wb%s\n"
            "%s\n"
            "BEAM SPOT\n"
            "  Dg (gaussian)   %10.6f mm\n"
            "  Ds (spherical)  %10.6f um\n"
            "  Dc (chromatic)  %10.6f um\n"
            "  Dd (diffraction)%10.6f um\n"
            "  D  (total)      %10.6f mm\n"
            "%s\n"
            "BLUR  before %.5f   after %.5f  um"
            % ("-" * 52,
               s["spherical_um"], s["coma_um"], s["field_curv_um"],
               s["astig_um"], s["distortion_um"], s["chromatic_um"],
               "-" * 52, s["Cs"], s["Cc"], al, bl, "-" * 52,
               s["Dg"], s["Ds"], s["Dc"], s["Dd"], s["D"],
               "-" * 52, s["blur_before_n"], s["blur_after_n"]))
        QMessageBox.information(self, "Aberrations", txt)

        self.ab_text.setPlainText(txt)
        rows = [
            ("SPHERICAL (um)", "%.5f" % s["spherical_um"]),
            ("COMA (um)", "%.5f" % s["coma_um"]),
            ("FIELD CURVATURE (um)", "%.5f" % s["field_curv_um"]),
            ("ASTIGMATISM (um)", "%.5f" % s["astig_um"]),
            ("DISTORTION (um)", "%.5f" % s["distortion_um"]),
            ("CHROMATIC (um)", "%.5f" % s["chromatic_um"]),
            ("Cs", "%+.6e" % s["Cs"]),
            ("Cc", "%+.6e" % s["Cc"]),
            ("Dg (mm)", "%.6f" % s["Dg"]),
            ("Ds (um)", "%.6f" % s["Ds"]),
            ("Dc (um)", "%.6f" % s["Dc"]),
            ("Dd (um)", "%.6f" % s["Dd"]),
            ("D (mm)", "%.6f" % s["D"]),
            ("BLUR before", "%.5f" % s["blur_before_n"]),
            ("BLUR after", "%.5f" % s["blur_after_n"]),
        ]
        self.aber_table.setRowCount(len(rows))
        for r, (k, v) in enumerate(rows):
            self.aber_table.setItem(r, 0, QTableWidgetItem(k))
            self.aber_table.setItem(r, 1, QTableWidgetItem(v))
        self.tabs.setCurrentWidget(self.aber_table)
        self.say("Aberrations: Cs=%+.6e  Cc=%+.6e  D=%.6f mm"
                 % (s["Cs"], s["Cc"], s["D"]))


def _log_crash(text):
    """Append a traceback next to this script and echo it to stderr."""
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "optics_gui_error.log")
        with open(path, "a", encoding="utf-8") as fp:
            fp.write(text + "\n" + ("-" * 70) + "\n")
    except Exception:
        pass
    try:
        sys.stderr.write(text + "\n")
        sys.stderr.flush()
    except Exception:
        pass


def _excepthook(exc_type, exc_value, exc_tb):
    """Never let an unexpected error tear the window down silently."""
    text = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
    _log_crash(text)
    try:
        QMessageBox.critical(
            None, "OPTICS - unexpected error",
            "An unexpected error occurred.\n\n%s\n\n"
            "Details were written to optics_gui_error.log" % exc_value)
    except Exception:
        pass


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    sys.excepthook = _excepthook

    app = QApplication(argv)

    # Missing engine module -> tell the user instead of dying silently.
    if ENGINE_IMPORT_ERROR is not None:
        _log_crash(ENGINE_IMPORT_ERROR)
        QMessageBox.critical(
            None, "OPTICS - file missing",
            "The calculation modules could not be loaded.\n\n"
            "optics_gui.py must sit in the SAME FOLDER as these three files:\n"
            "    optics_com.py\n"
            "    optics_trace.py\n"
            "    optics_fem.py\n\n"
            "Folder checked: %s\n\n%s"
            % (os.path.dirname(os.path.abspath(__file__)),
               ENGINE_IMPORT_ERROR.strip().splitlines()[-1]))
        return 1

    try:
        win = MainWindow()
    except Exception:
        _log_crash(traceback.format_exc())
        QMessageBox.critical(None, "OPTICS - startup failed",
                             "The window could not be created.\n\n"
                             + traceback.format_exc(limit=3)
                             + "\nSee optics_gui_error.log")
        return 1

    # convenience: pre-load a file if one is given on the command line
    if len(argv) > 1 and os.path.isfile(argv[-1]):
        p = argv[-1]
        try:
            if p.lower().endswith(".dat"):
                head = open(p, "r", errors="replace").read(4096).upper()
                if "MESH" in head or "NODE" in head:
                    win.mesh_row.set_path(p)
                else:
                    win.col_row.set_path(p)
                    win.run_column()
        except Exception:
            _log_crash(traceback.format_exc())

    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
