#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Editor for the OPTICS column input file (``Cal(...).DAT``).

The 2005 program expected the user to open this file in Notepad, change a
number and save.  That is error prone: one stray character turns into
``: Unknown Keyword on line 27`` and the column run refuses to start.

This module gives the file a real editor:

* the scalar keywords (Object Plane, Beam Voltage, ...) are edited in a table,
* the magnetic / electrostatic lens lists are edited row by row, with an
  on/off switch that really adds or removes the leading ``//``,
* everything else stays reachable through a raw-text tab,
* saving rewrites **only the lines that changed**, so the byte layout the
  solver expects is preserved and an unedited load/save cycle is identical.

``ColumnDoc`` is pure Python (no Qt) so the format work can be tested
head-less::

    python optics_coledit.py --check      "Cal(CL1,OL2).DAT"
    python optics_coledit.py --roundtrip  "Cal(CL1,OL2).DAT"
    python optics_coledit.py "Cal(CL1,OL2).DAT"        # open the editor
"""

from __future__ import annotations

import os
import sys
import traceback

from optics_meshedit import Row, split_tokens

_QT_AVAILABLE = True
_QT_IMPORT_ERROR = None
try:
    from PyQt6.QtCore import Qt, QTimer, pyqtSignal
    from PyQt6.QtGui import QAction, QFont, QKeySequence
    from PyQt6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog,
                                 QDialogButtonBox, QFileDialog, QFormLayout,
                                 QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                                 QMainWindow, QMessageBox, QPlainTextEdit,
                                 QPushButton, QTabWidget, QTableWidget,
                                 QTableWidgetItem, QTextEdit, QToolBar,
                                 QVBoxLayout, QWidget)
except Exception as _exc:                              # pragma: no cover
    _QT_AVAILABLE = False
    _QT_IMPORT_ERROR = _exc


# ---------------------------------------------------------------------------
# what the scalars mean (keyword, label, kind, note)
#
# ``kind`` decides how the value is rewritten:
#   "text"   the rest of the line after the keyword (title only)
#   "onoff"  the token after the keyword, must be on/off
#   "num"    the token after the keyword, must be a number
#   "int"    same, but must be a whole number
# ---------------------------------------------------------------------------
SCALARS = [
    ("TITLE", "Title (제목)", "text", "자유 문장"),
    ("OUTPUT PARAXIAL RAYS", "Output Paraxial Rays", "onoff", "on / off"),
    ("OUTPUT AXIAL FIELDS", "Output Axial Fields", "onoff", "on / off"),
    ("LENS PROPERTIES", "Lens Properties", "onoff", "on / off"),
    ("TERMINAL DISPLAY", "Terminal Display", "onoff", "on / off"),
    ("OUTPUT ABS ALONG Z", "Output Abs Along z", "onoff", "on / off"),
    ("INTERVAL ADJUSTABLE", "Interval Adjustable", "onoff", "on / off"),
    ("CATHODE LENS", "Cathode Lens", "onoff", "on / off"),
    ("NUMBER OF INTERVALS", "Number of Intervals", "int", "짝수"),
    ("OBJECT PLANE", "Object Plane", "num", "mm"),
    ("IMAGE PLANE", "Image Plane (첫 값)", "num", "mm"),
    ("SOURCE SIZE", "Source Size", "num", ""),
    ("BEAM VOLTAGE", "Beam Voltage", "num", "V"),
    ("ENERGY SPREAD", "Energy Spread", "num", "eV"),
    ("SHAPED BEAM AT OBJECT PLANE", "Shaped Beam (object)", "num", "mrad"),
    ("SHAPED BEAM AT IMAGE PLANE", "Shaped Beam (image)", "num", "mrad"),
    ("SHAPED BEAM", "Shaped Beam", "num", "mrad"),
    ("APERTURE ANGLE AT OBJECT PLANE", "Aperture Angle (object)", "num", "mrad"),
    ("APERTURE ANGLE AT IMAGE PLANE", "Aperture Angle (image)", "num", "mrad"),
    ("APERTURE ANGLE", "Aperture Angle", "num", "mrad"),
    ("REAL APERTURE PLANE", "Real Aperture Plane", "num", "mm"),
    ("REAL APERTURE DIAMETER", "Real Aperture Diameter", "num", "mm"),
    ("VIRTUAL APERTURE PLANE", "Virtual Aperture Plane", "num", "mm"),
    ("COLUMN MAGNIFICATION", "Column Magnification", "num", ""),
    ("MAIN FIELD", "Main Field", "num", "mm"),
    ("SUB FIELD", "Sub Field", "num", "mm"),
    ("TERTIARY FIELD", "Tertiary Field", "num", "mm"),
    ("RADIAL SLOPE OF WB", "Radial Slope of wb", "num", ""),
    ("CIRCUM SLOPE OF WB", "Circum Slope of wb", "num", ""),
]

# lens list keywords and how many value columns each one has
LENS_SECTIONS = [
    ("MAGNETIC LENS", "자기 렌즈 (Magnetic Lens)",
     ["position", "strength", "scale", "section", "filename"]),
    ("ELECTROSTATIC LENS", "정전 렌즈 (Electrostatic Lens)",
     ["position", "scale", "section", "V1", "V2", "filename"]),
]


# ---------------------------------------------------------------------------
# the document
# ---------------------------------------------------------------------------
class ColumnDoc(object):
    """Byte-preserving editor model for one column ``.DAT`` file."""

    def __init__(self):
        self.path = ""
        self.rows = []          # list of :class:`Row` (one per line)
        self.newline = "\r\n"
        self.encoding = "utf-8"
        self.trailing_nl = True
        self.dirty = False
        self.notes = []

    # -- loading -----------------------------------------------------------
    @classmethod
    def load(cls, path):
        doc = cls()
        with open(path, "rb") as fp:
            raw = fp.read()
        for enc in ("utf-8", "cp949", "latin-1"):
            try:
                text = raw.decode(enc)
                doc.encoding = enc
                break
            except UnicodeDecodeError:
                continue
        else:                                          # pragma: no cover
            text = raw.decode("latin-1")
            doc.encoding = "latin-1"

        doc.newline = "\r\n" if "\r\n" in text else (
            "\r" if "\r" in text and "\n" not in text else "\n")
        doc.trailing_nl = text.endswith(doc.newline)
        body = text
        if doc.trailing_nl:
            body = body[:-len(doc.newline)]
        lines = body.split(doc.newline) if body else [""]
        doc.rows = [Row(x) for x in lines]
        doc.path = path
        doc.dirty = False
        return doc

    # -- saving ------------------------------------------------------------
    def text(self):
        body = self.newline.join(r.text() for r in self.rows)
        if self.trailing_nl:
            body += self.newline
        return body

    def save(self, path=None):
        path = path or self.path
        if not path:
            raise ValueError("no path")
        data = self.text()
        try:
            blob = data.encode(self.encoding)
        except (UnicodeEncodeError, LookupError):
            blob = data.encode("utf-8")
        with open(path, "wb") as fp:
            fp.write(blob)
        self.path = path
        self.dirty = False
        return path

    def md5(self):
        import hashlib
        return hashlib.md5(self.text().encode(self.encoding,
                                              errors="replace")).hexdigest()

    # -- line access -------------------------------------------------------
    @staticmethod
    def _upper(row):
        return row.text().strip().upper()

    def find(self, keyword):
        """0-based index of the line that starts with *keyword*, or -1."""
        kw = keyword.upper()
        for i, row in enumerate(self.rows):
            if self._upper(row).startswith(kw):
                return i
        return -1

    def value_index(self, keyword):
        """Token index of the value that follows *keyword*."""
        return max(1, len(keyword.split()))

    # -- scalars -----------------------------------------------------------
    def get_scalar(self, keyword):
        """Current text of the value after *keyword* (``""`` when absent)."""
        i = self.find(keyword)
        if i < 0:
            return ""
        row = self.rows[i]
        if keyword.upper() == "TITLE":
            line = row.text()
            return line[len("Title"):].strip() if line[:5].upper() == "TITLE" \
                else line[len(keyword):].strip()
        k = self.value_index(keyword)
        return row.cells[k] if k < len(row.cells) else ""

    def set_scalar(self, keyword, value):
        """Rewrite one scalar.  Returns ``(ok, message)``."""
        i = self.find(keyword)
        if i < 0:
            return False, ("이 파일에는 '%s' 항목이 없습니다.\n"
                           "'원본' 탭에서 직접 추가할 수 있습니다." % keyword)
        row = self.rows[i]
        kind = "num"
        for kw, _label, kd, _note in SCALARS:
            if kw == keyword.upper():
                kind = kd
                break
        value = str(value).strip()
        if kind == "onoff":
            if value.lower() not in ("on", "off"):
                return False, "on 또는 off 만 넣을 수 있습니다."
            value = value.lower()
        elif kind == "int":
            try:
                int(float(value))
            except ValueError:
                return False, "'%s' 은(는) 정수가 아닙니다." % value
        elif kind == "num":
            from optics_fem import check_valid_data
            if not check_valid_data(value):
                return False, "'%s' 은(는) 숫자가 아닙니다." % value

        if keyword.upper() == "TITLE":
            head = row.text()[:len("Title")] if \
                row.text()[:5].upper() == "TITLE" else "Title"
            pad = max(1, 23 - len(head))
            row.cells = []
            row.ends = []
            row.orig = head + " " * pad + value
            row.dirty = False
            # keep it a plain rewritten line
            row.orig = head + " " * pad + value
        else:
            row.set(self.value_index(keyword), value)
        self.dirty = True
        return True, ""

    # -- lens sections -----------------------------------------------------
    @staticmethod
    def _is_comment_only(text):
        """True for a ``//`` line that carries *no* value, only words.

        The shipped files put a column header right under the section keyword::

            Magnetic Lens
            //  position   strength          scale factor        section   filename
                    -226.3          1                 1                  1     cl1.axb
                    //155.5        1                 1                  1   ol_ms.axb

        The middle line is a *data* line, the last one is the same kind of line
        switched off by a leading ``//``.  The header is a comment.  Telling them
        apart by "is the first token after ``//`` a number" is what keeps the
        table rows lined up with the real file lines.
        """
        from optics_fem import check_valid_data
        s = text.strip()
        if not s.startswith("//"):
            return False
        rest = s[2:]
        toks = split_tokens(rest)
        if not toks:
            return True                                  # a lone "//"
        return not check_valid_data(toks[0][2])

    def lens_indices(self, keyword):
        """Indices of the *data* lines that belong to *keyword*'s list."""
        i = self.find(keyword)
        if i < 0:
            return []
        out = []
        j = i + 1
        n = len(self.rows)
        while j < n:
            s = self.rows[j].text()
            su = s.strip()
            if not su:
                break
            up = su.upper()
            # another keyword starts -> the list is over
            if any(up.startswith(k) for k, _l, _c in LENS_SECTIONS):
                break
            if up.startswith("ELECTRODE POTENTIAL"):
                break
            if self._is_comment_only(s):
                j += 1                                   # header / note line
                continue
            out.append(j)
            j += 1
        return out

    @staticmethod
    def lens_split(row):
        """``(enabled, cells)`` for a lens line (``//`` = disabled)."""
        cells = list(row.cells)
        if cells and cells[0] == "//":
            return False, cells[1:]
        if cells and cells[0].startswith("//"):
            return False, [cells[0][2:]] + cells[1:]
        return True, cells

    def lens_rows(self, keyword):
        """``[(line_index, enabled, cells)]`` for the lens list."""
        out = []
        for i in self.lens_indices(keyword):
            en, cells = self.lens_split(self.rows[i])
            out.append((i, en, cells))
        return out

    def set_lens_cell(self, line_index, col, value):
        """Rewrite one value of a lens line.  ``col`` is 0-based in the data."""
        row = self.rows[line_index]
        _enabled, cells = self.lens_split(row)
        # ``//155.5`` keeps the leading "//" glued to the first cell, so the
        # first value always lives at index 0; only a lone "//" token shifts.
        off = 1 if (row.cells and row.cells[0] == "//") else 0
        k = col + off
        value = str(value).strip()
        if col == len(cells) - 1:                        # filename
            if not value:
                return False, "파일 이름은 비울 수 없습니다."
            row.set(k, value)
        else:
            from optics_fem import check_valid_data
            if not check_valid_data(value):
                return False, "'%s' 은(는) 숫자가 아닙니다." % value
            row.set(k, value)
        self.dirty = True
        return True, ""

    def set_lens_enabled(self, line_index, enabled):
        """Turn a lens on/off by adding or removing the leading ``//``."""
        row = self.rows[line_index]
        line = row.text()
        head = len(line) - len(line.lstrip())
        cur_off = line.lstrip().startswith("//")
        if enabled and cur_off:
            if head >= 2:
                line = line[:head - 2] + line[head + 2:]
            else:
                line = line[head + 2:]
        elif not enabled and not cur_off:
            if head >= 2:
                line = line[:head - 2] + "//" + line[head:]
            else:
                line = line[:head] + "//" + line[head:]
        else:
            return False
        row.cells = []
        row.ends = []
        for _a, b, t in split_tokens(line):
            row.cells.append(t)
            row.ends.append(b)
        row.orig = line
        row.dirty = False
        self.dirty = True
        return True

    def add_lens(self, keyword, near_line=None):
        """Insert a new lens line after *near_line* (or at the end)."""
        idx = self.lens_indices(keyword)
        if idx:
            at = (near_line + 1) if near_line in idx else idx[-1] + 1
        else:
            k = self.find(keyword)
            if k < 0:
                return None, "이 파일에는 '%s' 목록이 없습니다." % keyword
            at = k + 1
            while at < len(self.rows) and not self.rows[at].text().strip():
                at += 1
        if idx:
            src_en, src = self.lens_split(self.rows[idx[0]])
            cells = list(src)
        else:
            cells = ["0", "1", "1", "1", "new.axb"]
        cells[len(cells) - 1] = "new.axb"
        line = "".join("%14s" % c if n == 0 else "%11s" % c
                       for n, c in enumerate(cells))
        row = Row(line)
        self.rows.insert(at, row)
        self.dirty = True
        return at, ""

    def del_lens(self, line_index):
        if not (0 <= line_index < len(self.rows)):
            return False
        del self.rows[line_index]
        self.dirty = True
        return True

    # -- summary -----------------------------------------------------------
    def summary(self):
        out = ["file     : %s" % self.path,
               "encoding : %s   newline: %r"
               % (self.encoding, self.newline),
               "lines    : %d" % len(self.rows)]
        for kw, label, _kd, _note in SCALARS:
            v = self.get_scalar(kw)
            if v != "":
                out.append("  %-28s %s" % (label, v))
        for kw, label, cols in LENS_SECTIONS:
            rows = self.lens_rows(kw)
            out.append("%s : %d" % (label, len(rows)))
            for _i, en, cells in rows:
                out.append("   %s %s" % ("[on] " if en else "[off]",
                                         "  ".join(cells)))
        return out


def open_column_doc(path):
    return ColumnDoc.load(path)


# ---------------------------------------------------------------------------
# the editor window
# ---------------------------------------------------------------------------
if _QT_AVAILABLE:

    class ColumnEditorWindow(QMainWindow):
        """Edit a column ``.DAT`` without leaving the program."""

        # absolute path of a successfully written .DAT
        colSaved = pyqtSignal(str)

        def __init__(self, path=None, parent=None):
            super().__init__(parent)
            self.setWindowTitle("컬럼 .DAT 편집기")
            self.resize(1100, 760)
            self.doc = None
            self._block = False
            self._last_dir = ""
            self.lb_file = QLabel("열린 파일 없음", self)
            self.lb_file.setStyleSheet("color:#555; padding-left:10px;")

            self.tabs = QTabWidget(self)
            self.tabs.addTab(self._build_scalar_tab(), "기본 설정")
            self.tabs.addTab(self._build_lens_tab(), "렌즈 목록")
            self.tabs.addTab(self._build_raw_tab(), "원본 텍스트")
            self.tabs.currentChanged.connect(self.on_tab_changed)
            self.setCentralWidget(self.tabs)

            self._build_actions()
            if path:
                self.open_file(path)
            else:
                self._refresh_all()

        # -- construction ---------------------------------------------------
        def _build_scalar_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            self.tbl_scalar = QTableWidget(0, 3, w)
            self.tbl_scalar.setHorizontalHeaderLabels(["항목", "값", "단위 / 설명"])
            self.tbl_scalar.setAlternatingRowColors(True)
            self.tbl_scalar.horizontalHeader().setSectionResizeMode(
                0, QHeaderView.ResizeMode.ResizeToContents)
            self.tbl_scalar.horizontalHeader().setSectionResizeMode(
                1, QHeaderView.ResizeMode.Interactive)
            self.tbl_scalar.horizontalHeader().setSectionResizeMode(
                2, QHeaderView.ResizeMode.Stretch)
            self.tbl_scalar.setColumnWidth(1, 180)
            self.tbl_scalar.itemChanged.connect(self.on_scalar_changed)
            lay.addWidget(self.tbl_scalar)
            hint = QLabel(
                "값을 고치고 Enter 를 누르면 원본 탭의 해당 줄이 바로 바뀝니다.\n"
                "여기에 없는 항목은 '원본 텍스트' 탭에서 직접 고치세요.", w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        def _build_lens_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            row = QHBoxLayout()
            row.addWidget(QLabel("목록", w))
            self.cb_lens = QComboBox(w)
            for _kw, label, _cols in LENS_SECTIONS:
                self.cb_lens.addItem(label, _kw)
            self.cb_lens.currentIndexChanged.connect(self.fill_lens)
            row.addWidget(self.cb_lens)
            self.bt_lens_add = QPushButton("행 추가", w)
            self.bt_lens_add.clicked.connect(self.add_lens_row)
            self.bt_lens_del = QPushButton("행 삭제", w)
            self.bt_lens_del.clicked.connect(self.del_lens_row)
            row.addWidget(self.bt_lens_add)
            row.addWidget(self.bt_lens_del)
            row.addStretch(1)
            lay.addLayout(row)

            self.tbl_lens = QTableWidget(0, 1, w)
            self.tbl_lens.setAlternatingRowColors(True)
            self.tbl_lens.horizontalHeader().setSectionResizeMode(
                QHeaderView.ResizeMode.ResizeToContents)
            self.tbl_lens.itemChanged.connect(self.on_lens_changed)
            lay.addWidget(self.tbl_lens, 1)

            hint = QLabel(
                "맨 앞 체크를 끄면 그 줄이 '//' 로 주석 처리되어 계산에서 빠집니다\n"
                "(원본 파일도 그렇게 꺼 둡니다).  position 단위는 mm 입니다.\n"
                "strength 는 배율, section 은 필드 파일 안의 영역 번호입니다.", w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        def _build_raw_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            self.raw_view = QPlainTextEdit(w)
            f = QFont("DejaVu Sans Mono")
            f.setStyleHint(QFont.StyleHint.TypeWriter)
            f.setPointSize(9)
            self.raw_view.setFont(f)
            lay.addWidget(self.raw_view)
            row = QHBoxLayout()
            bt = QPushButton("이 내용을 표에 반영", w)
            bt.clicked.connect(self.adopt_raw)
            row.addWidget(bt)
            row.addStretch(1)
            lay.addLayout(row)
            hint = QLabel(
                "파일 전체입니다. 여기서 고친 뒤 [이 내용을 표에 반영] 을 누르면\n"
                "기본 설정·렌즈 목록 표가 다시 만들어집니다.", w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        def _build_actions(self):
            tb = QToolBar("컬럼 편집", self)
            tb.setMovable(False)
            self.addToolBar(tb)
            self.act_open = QAction("열기", self)
            self.act_open.setShortcut(QKeySequence("Ctrl+O"))
            self.act_open.triggered.connect(self.open_file)
            self.act_save = QAction("저장", self)
            self.act_save.setShortcut(QKeySequence("Ctrl+S"))
            self.act_save.triggered.connect(self.save)
            self.act_save_as = QAction("다른 이름으로 저장", self)
            self.act_save_as.setShortcut(QKeySequence("Ctrl+Shift+S"))
            self.act_save_as.triggered.connect(self.save_as)
            self.act_run = QAction("저장 후 계산", self)
            self.act_run.setShortcut(QKeySequence("F5"))
            self.act_run.setToolTip(
                "지금 고친 내용을 저장하고, 곧바로 컬럼 계산을 다시 돌립니다.")
            self.act_run.triggered.connect(self.save_and_run)
            self.act_take = QAction("계산 탭 .DAT 불러오기", self)
            self.act_take.setToolTip(
                "① 계산 탭에서 이미 고른 컬럼 .DAT 을 그대로 이 편집기로 엽니다.")
            self.act_take.triggered.connect(self.open_from_host)
            for a in (self.act_open, self.act_take, self.act_save, self.act_save_as):
                tb.addAction(a)
            tb.addSeparator()
            tb.addAction(self.act_run)
            tb.addSeparator()
            tb.addWidget(self.lb_file)

            m = self.menuBar().addMenu("파일")
            for a in (self.act_open, self.act_take, self.act_save, self.act_save_as):
                m.addAction(a)
            m.addSeparator()
            m.addAction(self.act_run)

        # -- loading --------------------------------------------------------
        def open_file(self, path=None):
            if not path or not isinstance(path, str):
                path, _ = QFileDialog.getOpenFileName(
                    self, "컬럼 .DAT 열기", self._last_dir,
                    "Column files (*.DAT *.dat);;All (*)")
            if not path:
                return False
            try:
                self.doc = ColumnDoc.load(path)
            except Exception as exc:
                QMessageBox.critical(self, "열기 실패",
                                     "%s\n\n%s" % (path, exc))
                return False
            self._last_dir = os.path.dirname(os.path.abspath(path))
            self._refresh_all()
            self.setWindowTitle("컬럼 .DAT 편집기 - %s"
                                % os.path.basename(path))
            self.statusBar().showMessage("열었습니다: %s" % path)
            return True

        def open_from_host(self):
            """Load the ``.DAT`` the calculation tab is already pointing at."""
            host = self._run_host
            path = ""
            if host is not None:
                src = getattr(host, "gui", host)
                row = getattr(src, "col_row", None)
                if row is not None:
                    path = row.path()
            if not path:
                QMessageBox.information(
                    self, "컬럼 .DAT 불러오기",
                    "① 계산 탭에서 컬럼 .DAT 을 먼저 고르세요.\n"
                    "또는 [열기] 로 파일을 직접 선택하세요.")
                return False
            if not os.path.isfile(path):
                QMessageBox.warning(self, "컬럼 .DAT 불러오기",
                                    "파일을 찾을 수 없습니다.\n%s" % path)
                return False
            return self.open_file(path)

        def _refresh_all(self):
            self.fill_scalars()
            self.fill_lens()
            self.fill_raw()
            self._update_file_label()

        def _update_file_label(self):
            d = self.doc
            if d is None or not d.path:
                self.lb_file.setText("열린 파일 없음  -  [열기] 또는 "
                                     "[계산 탭 .DAT 불러오기]")
                return
            self.lb_file.setText("%s   (%d줄)"
                                 % (os.path.basename(d.path), len(d.rows)))

        def fill_scalars(self):
            d = self.doc
            self._block = True
            try:
                self.tbl_scalar.clearSpans()
                if d is None:
                    self.tbl_scalar.setRowCount(1)
                    it = QTableWidgetItem(
                        "아직 컬럼 .DAT 을 열지 않았습니다.  "
                        "[열기](Ctrl+O) 또는 [계산 탭 .DAT 불러오기] 를 누르세요.")
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    it.setForeground(Qt.GlobalColor.darkGray)
                    self.tbl_scalar.setItem(0, 0, it)
                    self.tbl_scalar.setSpan(0, 0, 1, 3)
                    return
                self.tbl_scalar.setRowCount(len(SCALARS))
                for n, (kw, label, _kind, note) in enumerate(SCALARS):
                    it = QTableWidgetItem(label)
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    self.tbl_scalar.setItem(n, 0, it)
                    val = d.get_scalar(kw)
                    it = QTableWidgetItem(val)
                    if val == "":
                        it.setForeground(Qt.GlobalColor.gray)
                    self.tbl_scalar.setItem(n, 1, it)
                    it = QTableWidgetItem(note)
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    self.tbl_scalar.setItem(n, 2, it)
            finally:
                self._block = False

        def fill_lens(self):
            d = self.doc
            self._block = True
            try:
                if d is None:
                    self.tbl_lens.setColumnCount(1)
                    self.tbl_lens.setHorizontalHeaderLabels(["안내"])
                    self.tbl_lens.setRowCount(1)
                    it = QTableWidgetItem(
                        "아직 컬럼 .DAT 을 열지 않았습니다.  "
                        "[열기] 또는 [계산 탭 .DAT 불러오기] 를 누르세요.")
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    it.setForeground(Qt.GlobalColor.darkGray)
                    self.tbl_lens.setItem(0, 0, it)
                    return
                kw = self.cb_lens.currentData()
                cols = ["사용"]
                for k, label, cl in LENS_SECTIONS:
                    if k == kw:
                        cols += cl
                ncol = max(len(cols), 2)
                self.tbl_lens.setColumnCount(ncol)
                self.tbl_lens.setHorizontalHeaderLabels(
                    cols + [""] * (ncol - len(cols)))
                rows = d.lens_rows(kw)
                self.tbl_lens.setRowCount(len(rows))
                for n, (idx, enabled, cells) in enumerate(rows):
                    it = QTableWidgetItem("")
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled
                                | Qt.ItemFlag.ItemIsUserCheckable)
                    it.setCheckState(Qt.CheckState.Checked if enabled
                                     else Qt.CheckState.Unchecked)
                    self.tbl_lens.setItem(n, 0, it)
                    for c in range(ncol - 1):
                        v = cells[c] if c < len(cells) else ""
                        it = QTableWidgetItem(v)
                        it.setTextAlignment(Qt.AlignmentFlag.AlignRight
                                            | Qt.AlignmentFlag.AlignVCenter)
                        self.tbl_lens.setItem(n, c + 1, it)
                self.tbl_lens.resizeColumnsToContents()
            finally:
                self._block = False

        def fill_raw(self):
            if self.doc is None:
                self.raw_view.setReadOnly(True)
                self.raw_view.setPlainText(
                    "아직 컬럼 .DAT 을 열지 않았습니다.\n\n"
                    "  [열기] (Ctrl+O)          : 컬럼 .DAT 을 직접 고릅니다\n"
                    "  [계산 탭 .DAT 불러오기]   : ① 계산 탭에서 이미 고른 .DAT 을 엽니다\n\n"
                    "파일을 열면 이 칸에 원본 텍스트가 그대로 표시됩니다.")
                return
            self.raw_view.setReadOnly(False)
            self.raw_view.setPlainText(self.doc.text())

        def on_tab_changed(self, idx):
            if self.doc is None:
                # no file yet: keep the "how to start" text on every tab
                self._refresh_all()
                return
            if idx == 2:
                self.fill_raw()
            elif idx == 0:
                self.fill_scalars()
            else:
                self.fill_lens()

        # -- edits ----------------------------------------------------------
        def on_scalar_changed(self, item):
            d = self.doc
            if d is None or self._block or item is None or item.column() != 1:
                return
            kw, label, _kind, _note = SCALARS[item.row()]
            ok, msg = d.set_scalar(kw, item.text())
            if not ok:
                QMessageBox.warning(self, "값 오류", msg)
                self._block = True
                try:
                    self.tbl_scalar.item(item.row(), 1).setText(
                        d.get_scalar(kw))
                finally:
                    self._block = False
                return
            self.fill_raw()
            self.statusBar().showMessage("%s = %s" % (label, item.text()))

        def on_lens_changed(self, item):
            d = self.doc
            if d is None or self._block or item is None:
                return
            rows = d.lens_rows(self.cb_lens.currentData())
            n, c = item.row(), item.column()
            if not (0 <= n < len(rows)):
                return
            idx, _enabled, _cells = rows[n]
            if c == 0:
                d.set_lens_enabled(
                    idx, item.checkState() == Qt.CheckState.Checked)
            else:
                ok, msg = d.set_lens_cell(idx, c - 1, item.text())
                if not ok:
                    QMessageBox.warning(self, "값 오류", msg)
                    self.fill_lens()
                    return
            self.fill_raw()
            self.statusBar().showMessage("렌즈 행 %d 수정" % (n + 1))

        def add_lens_row(self):
            d = self.doc
            if d is None:
                return
            kw = self.cb_lens.currentData()
            rows = d.lens_rows(kw)
            sel = self.tbl_lens.currentRow()
            near = rows[sel][0] if 0 <= sel < len(rows) else None
            at, msg = d.add_lens(kw, near)
            if at is None:
                QMessageBox.information(self, "행 추가", msg)
                return
            self.fill_lens()
            self.fill_raw()
            self.tbl_lens.selectRow(len(d.lens_rows(kw)) - 1)

        def del_lens_row(self):
            d = self.doc
            if d is None:
                return
            rows = d.lens_rows(self.cb_lens.currentData())
            sel = self.tbl_lens.currentRow()
            if not (0 <= sel < len(rows)):
                QMessageBox.information(self, "행 삭제",
                                        "삭제할 행을 먼저 선택하세요.")
                return
            d.del_lens(rows[sel][0])
            self.fill_lens()
            self.fill_raw()

        def adopt_raw(self):
            """Take the raw text as the new file body."""
            text = self.raw_view.toPlainText()
            d = self.doc
            if d is None:
                return
            nl = d.newline
            body = text.replace("\r\n", "\n").replace("\r", "\n")
            lines = body.split("\n")
            if lines and lines[-1] == "":
                lines.pop()
                d.trailing_nl = True
            d.rows = [Row(x) for x in lines]
            d.dirty = True
            self.fill_scalars()
            self.fill_lens()
            self.statusBar().showMessage(
                "원본 텍스트를 반영했습니다 (%d줄)." % len(d.rows))

        # -- saving ---------------------------------------------------------
        def _adopt_if_raw_dirty(self):
            if self.tabs.currentIndex() == 2 and self.doc is not None:
                self.adopt_raw()
                return True
            return False

        def save(self):
            if self.doc is None:
                return False
            self._adopt_if_raw_dirty()
            return self._do_save(self.doc.path)

        def save_as(self):
            if self.doc is None:
                return False
            start = self.doc.path or os.path.join(self._last_dir or ".",
                                                  "column.DAT")
            path, _ = QFileDialog.getSaveFileName(
                self, "컬럼 .DAT 저장", start,
                "Column files (*.DAT);;All (*)")
            if not path:
                return False
            if not os.path.splitext(path)[1]:
                path += ".DAT"
            return self._do_save(path)

        def _do_save(self, path):
            if not path:
                return False
            try:
                self.doc.save(path)
            except Exception as exc:
                QMessageBox.critical(self, "저장 실패",
                                     "%s\n\n%s" % (path, exc))
                return False
            self._last_dir = os.path.dirname(os.path.abspath(path))
            self.setWindowTitle("컬럼 .DAT 편집기 - %s"
                                % os.path.basename(path))
            self.statusBar().showMessage(
                "저장 완료: %s  (md5 %s)" % (path, self.doc.md5()))
            self.colSaved.emit(os.path.abspath(path))
            return True

        def save_and_run(self):
            """Save, then ask the calculation pane to re-run immediately."""
            if self.doc is None:
                return False
            if not self.save():
                return False
            host = self._run_host
            if host is not None:
                try:
                    host.run_column_again(self.doc.path)
                    return True
                except Exception:
                    pass
            self.statusBar().showMessage(
                "저장했습니다. 계산은 '① 계산' 탭에서 실행하세요.")
            return True

        # 통합 창이 연결되는 훅 (None 이면 단독 실행)
        _run_host = None

        def closeEvent(self, ev):
            if self.doc is not None and self.doc.dirty:
                r = QMessageBox.question(
                    self, "저장하지 않은 변경",
                    "저장하지 않은 변경이 있습니다. 닫을까요?",
                    QMessageBox.StandardButton.Discard
                    | QMessageBox.StandardButton.Cancel,
                    QMessageBox.StandardButton.Cancel)
                if r != QMessageBox.StandardButton.Discard:
                    ev.ignore()
                    return
            ev.accept()


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _cmd_col_check(path):
    doc = ColumnDoc.load(path)
    print("== %s ==" % path)
    for line in doc.summary():
        print("  " + line)
    return 0


def _cmd_col_roundtrip(path):
    doc = ColumnDoc.load(path)
    text = doc.text()
    tmp = path + ".roundtrip"
    with open(tmp, "wb") as fp:
        fp.write(text.encode(doc.encoding, errors="replace"))
    a = open(path, "rb").read()
    b = open(tmp, "rb").read()
    os.unlink(tmp)
    print("원본 %d bytes / 재작성 %d bytes" % (len(a), len(b)))
    print("RESULT: %s" % ("IDENTICAL" if a == b else "DIFFERENT"))
    return 0 if a == b else 1


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "--check":
        return _cmd_col_check(argv[1])
    if argv and argv[0] == "--roundtrip":
        return _cmd_col_roundtrip(argv[1])
    if not _QT_AVAILABLE:
        sys.stderr.write("PyQt6 가 필요합니다: %s\n" % _QT_IMPORT_ERROR)
        return 2
    app = QApplication(sys.argv[:1])
    win = ColumnEditorWindow(argv[0] if argv else None)
    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
