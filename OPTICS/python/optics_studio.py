"""MEBS OPTICS Studio - 계산 GUI 와 메쉬 편집기를 한 창에서.

2005 OPTICS GUI v2 는 두 단계로 쓰는 프로그램입니다.

    1단계  메쉬 .dat  ->  FEM 필드  (.axb / .pot)
    2단계  컬럼 .DAT  ->  광선 추적 (.res / .ray)

그 1단계의 입력이 되는 메쉬 .dat 를 고치려고 매번 다른 프로그램을 띄우는 것이
번거로워서, 두 화면을 탭 하나로 묶었습니다.  두 탭은 각각 원래 프로그램의
위젯 / 메뉴 / 툴바 / 상태줄을 **그대로** 쓰기 때문에 기존 기능은 하나도
빠지지 않습니다.

연동
----
* 계산 탭   [메쉬 편집]  ->  그 .dat 가 메쉬 탭에서 열립니다.
* 메쉬 탭   [저장]       ->  낡은 .axb/.pot 를 지우고, 같은 메쉬를 쓰고 있었다면
                            필드 계산을 다시 돌립니다 (자동 재계산 체크박스).

실행
----
    python optics_studio.py               # 빈 창
    python optics_studio.py CL1.dat       # 메쉬 탭에서 바로 열기
    python optics_studio.py --check ...   # 아래 CLI 는 메쉬 편집기 것으로 위임

CLI (optics_meshedit.py 와 동일)
    python optics_studio.py --roundtrip FILE.dat
    python optics_studio.py --tables    FILE.dat
    python optics_studio.py --selftest
"""

from __future__ import annotations

import os
import sys
import traceback

_QT_AVAILABLE = True
_QT_IMPORT_ERROR = ""
try:
    from PyQt6.QtCore import Qt, QTimer
    from PyQt6.QtGui import QAction, QKeySequence
    from PyQt6.QtWidgets import (
        QApplication,
        QCheckBox,
        QFileDialog,
        QLabel,
        QMainWindow,
        QMessageBox,
        QTabWidget,
        QToolBar,
        QWidget,
    )
except Exception:                                   # pragma: no cover
    _QT_AVAILABLE = False
    _QT_IMPORT_ERROR = traceback.format_exc()

STUDIO_TITLE = "MEBS OPTICS Studio - 계산 + 메쉬 편집"

__all__ = ["StudioWindow", "same_path", "main"]


def same_path(a, b):
    """Two paths point at the same file (Windows-case tolerant)."""
    if not a or not b:
        return False
    try:
        return os.path.normcase(os.path.realpath(a)) == \
            os.path.normcase(os.path.realpath(b))
    except Exception:
        return os.path.normcase(os.path.abspath(a)) == \
            os.path.normcase(os.path.abspath(b))


if _QT_AVAILABLE:

    import optics_gui
    import optics_meshedit
    import optics_coledit

    class StudioWindow(QMainWindow):
        """The combined window: calculation tab + mesh editor tab.

        Both panes are the untouched original windows, so every menu item,
        toolbar button and validation rule behaves exactly as it does when the
        programs are started separately.
        """

        def __init__(self, dat_path=None, parent=None):
            super().__init__(parent)
            self.setWindowTitle(STUDIO_TITLE)
            self.resize(1420, 920)
            self.setAcceptDrops(True)

            self.gui = optics_gui.MainWindow()
            self.mesh = optics_meshedit.MeshEditorWindow()
            self.col = optics_coledit.ColumnEditorWindow()

            # let the calculation pane route [메쉬 편집] / [.DAT 편집] here
            optics_gui.MainWindow._mesh_host = self
            optics_gui.MainWindow._col_host = self
            self.mesh.meshSaved.connect(self.on_mesh_saved)
            self.col.colSaved.connect(self.on_col_saved)
            # the editor's F5 asks this window to re-run the trace
            self.col._run_host = self

            self.tabs = QTabWidget(self)
            self.tabs.setTabsClosable(False)
            self.tabs.setDocumentMode(True)
            self.tabs.addTab(self.gui, "① 계산")
            self.tabs.addTab(self.mesh, "② 메쉬 편집")
            self.tabs.addTab(self.col, "③ 컬럼 .DAT")
            self.tabs.currentChanged.connect(self.on_tab_changed)
            self.setCentralWidget(self.tabs)

            self._build_toolbar()
            self._say("계산 탭에서 .DAT 를 고르고 실행하세요.  메쉬를 고치려면 "
                      "[메쉬 편집] 을 누르거나 위 탭을 쓰세요.")

            if dat_path:
                QTimer.singleShot(0, lambda: self.open_any(dat_path))

        # -- messages -------------------------------------------------------
        def _say(self, text):
            """Show *text* on the active pane's status bar.

            The two panes keep their own status bars (that is where the
            engine and the editor already report), so the studio does not
            create a third one -- two stacked status lines only wasted space.
            """
            pane = self.tabs.currentWidget() if hasattr(self, "tabs") else None
            if pane is not None:
                try:
                    pane.statusBar().showMessage(text)
                    return
                except Exception:
                    pass
            self.statusBar().showMessage(text)
            self.statusBar().setVisible(True)

        # -- toolbar --------------------------------------------------------
        def _build_toolbar(self):
            tb = QToolBar("통합 도구", self)
            tb.setMovable(False)
            tb.setObjectName("studio_toolbar")
            self.addToolBar(tb)

            self.act_calc = QAction("① 계산 탭", self)
            self.act_calc.setShortcut(QKeySequence("Ctrl+1"))
            self.act_calc.triggered.connect(lambda: self.tabs.setCurrentIndex(0))
            self.act_mesh = QAction("② 메쉬 편집 탭", self)
            self.act_mesh.setShortcut(QKeySequence("Ctrl+2"))
            self.act_mesh.triggered.connect(lambda: self.tabs.setCurrentIndex(1))
            for a in (self.act_calc, self.act_mesh):
                tb.addAction(a)
            tb.addSeparator()

            self.chk_auto = QCheckBox("메쉬 저장 후 자동 재계산", self)
            self.chk_auto.setChecked(True)
            self.chk_auto.setToolTip(
                "메쉬 탭에서 .dat 를 저장했을 때\n"
                "그 메쉬로 만든 .axb/.pot 는 낡은 값이므로 지웁니다.\n"
                "계산 탭이 같은 메쉬를 쓰고 있었다면 필드 계산을 다시 돌립니다.")
            tb.addWidget(self.chk_auto)
            tb.addSeparator()
            self.lb_link = QLabel(" 연동: -", self)
            tb.addWidget(self.lb_link)
            tb.addSeparator()

            tb.addSeparator()
            self.act_export = QAction("결과 내보내기", self)
            self.act_export.setShortcut(QKeySequence("Ctrl+E"))
            self.act_export.setToolTip(
                "계산 결과를 파일로 저장합니다.\n"
                "· .res  : Optics.exe 원본 형식 그대로\n"
                "· 수차값: TXT / CSV\n"
                "· 컬럼 그림 / 메쉬 그림: PNG")
            self.act_export.triggered.connect(self.export_results)
            tb.addAction(self.act_export)

            act_about = QAction("정보", self)
            act_about.triggered.connect(self.about)
            tb.addAction(act_about)

        def export_results(self):
            """Save what the calc tab computed, in files the user can open.

            Four artifacts, chosen by the extension the user types: ``.res``
            (byte-identical to Optics.exe output), ``.txt`` / ``.csv`` for the
            aberration values, ``.png`` for the column or mesh drawing.
            """
            f, _ = QFileDialog.getSaveFileName(
                self, "결과 내보내기",
                os.path.join(os.getcwd(), "optics_result"),
                "OPTICS 결과 (*.res *.txt *.csv *.png);;"
                "Optics .res (*.res);;수차값 TXT (*.txt);;"
                "수차값 CSV (*.csv);;그림 PNG (*.png);;모든 파일 (*)")
            if not f:
                return None
            ext = os.path.splitext(f)[1].lower()
            try:
                if ext == ".res":
                    path = self._export_res(f)
                elif ext == ".csv":
                    path = self._export_aber(f, csv=True)
                elif ext == ".png":
                    path = self._export_png(f)
                else:
                    path = self._export_aber(f, csv=False)
            except Exception as exc:
                QMessageBox.critical(self, "내보내기 실패",
                                     "%s\n\n%s" % (f, exc))
                return None
            if path:
                self._say("내보내기 완료: %s" % path)
            return path

        def _export_res(self, path):
            import optics_res
            tr = getattr(self.gui, "tracer", None)
            if tr is None:
                QMessageBox.information(
                    self, "내보내기", "계산 결과가 아직 없습니다.\n"
                    "계산 탭에서 컬럼 계산을 먼저 실행하세요.")
                return None
            optics_res.write_res(tr, path)
            return path

        def _export_aber(self, path, csv=False):
            tbl = self.gui.aber_table
            if tbl is None or tbl.rowCount() == 0:
                QMessageBox.information(
                    self, "내보내기", "수차값이 아직 없습니다.\n"
                    "계산 탭에서 컬럼 계산을 먼저 실행하세요.")
                return None
            sep = "," if csv else "\t"
            lines = []
            for r in range(tbl.rowCount()):
                cells = []
                for c in range(tbl.columnCount()):
                    it = tbl.item(r, c)
                    cells.append("" if it is None else it.text())
                lines.append(sep.join(cells))
            with open(path, "w", encoding="utf-8-sig" if csv else "utf-8",
                      newline="") as fh:
                fh.write("\n".join(lines) + "\n")
            return path

        def _export_png(self, path):
            import optics_layout
            tr = getattr(self.gui, "tracer", None)
            dat = self.gui.col_row.path()
            if tr is not None and dat:
                model = optics_layout.build_model(tr, dat)
                optics_layout.render_png(model, path)
                return path
            pm = None
            if self.gui.p_col is not None:
                pm = self.gui.p_col.grab()
            if pm is None or pm.isNull():
                QMessageBox.information(
                    self, "내보내기", "컬럼 그림이 아직 없습니다.\n"
                    "계산 탭에서 컬럼 계산을 먼저 실행하세요.")
                return None
            pm.save(path, "PNG")
            return path

        def about(self):
            QMessageBox.information(
                self, "OPTICS Studio",
                "MEBS OPTICS Studio - 계산 + 메쉬 편집 통합 창\n\n"
                "· ① 계산 탭: 2005 Optics.exe 의 필드 계산 + 컬럼 추적\n"
                "· ② 메쉬 편집 탭: 메쉬 .dat 를 마우스로 고치는 편집기\n\n"
                "메쉬를 저장하면 그 메쉬로 만든 .axb/.pot 를 자동으로 지워서\n"
                "낡은 필드로 계산되는 사고를 막습니다.")

        # -- tab handling ---------------------------------------------------
        def on_tab_changed(self, idx):
            if idx == 1:
                self._say("메쉬 편집: 점을 끌거나 표의 숫자를 고치세요.  "
                          "저장하면 계산 탭의 필드가 자동으로 무효화됩니다.")
            elif idx == 2:
                self._say("컬럼 .DAT 편집: 표에서 값을 고치고 [저장 후 계산](F5) "
                          "을 누르면 바로 다시 돌립니다.")
                # ③ 탭을 처음 열면 ① 계산 탭이 가리키는 .DAT 을 자동으로 연다
                if self.col.doc is None:
                    p = self.gui.col_row.path()
                    if p and os.path.isfile(p):
                        self.open_column_editor(os.path.abspath(p))
            else:
                self._say("계산: [Run Everything] 이 가장 빠릅니다 (.DAT 하나만 고르면 됨).")

        # -- open -----------------------------------------------------------
        def open_mesh_editor(self, path):
            """Show *path* in the mesh tab (called from the calculation pane)."""
            if not path or not os.path.isfile(path):
                return False
            self.tabs.setCurrentIndex(1)
            self.mesh.open_file(path)
            d = self.mesh.doc
            if d is not None and same_path(d.path, path):
                self.lb_link.setText(" 연동: %s" % os.path.basename(path))
                self._say("메쉬 편집 탭에서 열었습니다: %s"
                          % os.path.basename(path))
                return True
            return False

        def open_column_editor(self, path):
            """Show *path* in the column .DAT tab (from the calculation pane)."""
            if not path or not os.path.isfile(path):
                return False
            self.tabs.setCurrentIndex(2)
            self.col.open_file(path)
            d = self.col.doc
            if d is not None and same_path(d.path, path):
                self.lb_link.setText(" 연동: %s" % os.path.basename(path))
                self._say("컬럼 편집 탭에서 열었습니다: %s"
                          % os.path.basename(path))
                return True
            return False

        def on_col_saved(self, path):
            """A column .DAT was written: re-run the trace if it is the one run."""
            path = os.path.abspath(str(path))
            cur = self.gui.col_row.path()
            if cur and same_path(cur, path):
                self.gui.say("컬럼 .DAT 저장됨: %s" % os.path.basename(path))
            else:
                # the saved file is not the one the calc tab points at yet
                self.gui.col_row.set_path(path)
                self.gui.say("계산 탭의 컬럼 .DAT 을 방금 저장한 파일로 바꿨습니다: %s"
                             % os.path.basename(path))

        def run_column_again(self, path=None):
            """Re-run the trace (called by the editor's F5)."""
            if path:
                self.gui.col_row.set_path(path)
            self.tabs.setCurrentIndex(0)
            self.gui.ab_btn.setEnabled(False)
            QTimer.singleShot(0, self.gui.run_column)
            return True

        def open_any(self, path):
            """Command line / drag & drop: decide which tab should take it.

            Which tab owns a ``.dat`` cannot be told from the name alone: a
            mesh header may be ``MAGNETIC POLE PIECE REGION`` and a column file
            header ``Title  Vr mode LaB6``.  So try the mesh parser first -- a
            column ``.DAT`` simply does not parse as a node table.
            """
            p = str(path)
            if not os.path.isfile(p):
                return False
            if self._looks_like_mesh(p):
                return self.open_mesh_editor(p)
            if p.lower().endswith(".dat"):
                self.tabs.setCurrentIndex(0)
                self.gui.col_row.set_path(p)
                try:
                    self.gui.run_column()
                except Exception:
                    self.gui.say(traceback.format_exc())
                return True
            self.tabs.setCurrentIndex(0)
            self.gui.col_row.set_path(p)
            self.gui.run_column()
            return True

        @staticmethod
        def _looks_like_mesh(path):
            """True when the mesh editor can actually parse *path*."""
            try:
                doc = optics_meshedit.MeshDoc.load(path)
            except Exception:
                return False
            # a real mesh has at least a 2x2 node table and consecutive ids
            try:
                if doc.n_rows < 2 or doc.n_cols < 2:
                    return False
                ids = [doc.col_index(j) for j in range(doc.n_cols)]
                if any(b <= a for a, b in zip(ids, ids[1:])):
                    return False
                rids = [doc.row_index(i) for i in range(doc.n_rows)]
                if any(b <= a for a, b in zip(rids, rids[1:])):
                    return False
            except Exception:
                return False
            return True

        # -- linkage --------------------------------------------------------
        def on_mesh_saved(self, path):
            """Drop stale field caches, then re-run the field if it applies."""
            path = os.path.abspath(str(path))
            base, _ext = os.path.splitext(path)
            removed = []
            for ext in (".axb", ".pot"):
                p = base + ext
                if os.path.isfile(p):
                    try:
                        os.remove(p)
                        removed.append(os.path.basename(p))
                    except OSError as exc:
                        self.gui.say("  ! %s 삭제 실패: %s" % (p, exc))
            if removed:
                self.gui.say("메쉬가 바뀌어 낡은 필드 파일을 지웠습니다: %s"
                             % ", ".join(removed))
            else:
                self.gui.say("메쉬 저장됨: %s" % os.path.basename(path))

            cur = self.gui.mesh_row.path()
            if not same_path(cur, path):
                return
            if not self.chk_auto.isChecked():
                self.gui.say("필드 다시 계산이 필요합니다: [Compute Field] 를 누르세요.")
                return
            if not self.gui.run_fem_btn.isEnabled():
                self.gui.say("필드 계산이 이미 실행 중입니다.")
                return
            self.gui.say("메쉬 저장 -> 필드 다시 계산")
            self.tabs.setCurrentIndex(0)
            QTimer.singleShot(0, self.gui.run_fem)

        # -- drag & drop ----------------------------------------------------
        @staticmethod
        def _dropped_file(mime):
            if mime is None or not mime.hasUrls():
                return None
            for url in mime.urls():
                if url.isLocalFile():
                    p = url.toLocalFile()
                    if os.path.isfile(p):
                        return p
            return None

        def dragEnterEvent(self, ev):
            p = self._dropped_file(ev.mimeData())
            if p and p.lower().endswith(".dat"):
                ev.acceptProposedAction()
            else:
                ev.ignore()

        def dragMoveEvent(self, ev):
            if self._dropped_file(ev.mimeData()):
                ev.acceptProposedAction()
            else:
                ev.ignore()

        def dropEvent(self, ev):
            p = self._dropped_file(ev.mimeData())
            if not p:
                ev.ignore()
                return
            ev.acceptProposedAction()
            # the mesh pane has its own drop hint; clear ours either way
            self.open_any(p)

        # -- close ----------------------------------------------------------
        def closeEvent(self, ev):
            m = self.mesh
            if m.doc is not None and m.doc.dirty:
                if not m._confirm_discard():
                    ev.ignore()
                    return
            for attr in ("worker_fem", "worker_col"):
                w = getattr(self.gui, attr, None)
                if w is not None and w.isRunning():
                    try:
                        w.requestInterruption()
                    except Exception:
                        pass
                    if not w.wait(4000):
                        try:
                            w.terminate()
                            w.wait(1000)
                        except Exception:
                            pass
            optics_gui.MainWindow._mesh_host = None
            ev.accept()


# ---------------------------------------------------------------------------
# entry point
#
# Kept OUTSIDE the ``if _QT_AVAILABLE:`` block on purpose: the single-file
# build merges this module into OPTICS.py, and the merged file needs one flat
# ``main_studio()`` next to ``main_gui()`` / ``main_meshedit()``.
# ---------------------------------------------------------------------------
def main(argv=None):
    if not _QT_AVAILABLE:                           # pragma: no cover
        print("PyQt6 가 없어 통합 창을 열 수 없습니다.")
        print(_QT_IMPORT_ERROR)
        return 3

    argv = list(sys.argv[1:] if argv is None else argv)

    # delegate the mesh-editor CLI flags so this file can replace it
    meshedit_cli = {"--check", "--roundtrip", "--tables", "--selftest"}
    if meshedit_cli.intersection(argv):
        return optics_meshedit.main(argv)

    app = QApplication([sys.argv[0]] + argv)
    app.setApplicationName(STUDIO_TITLE)

    if optics_gui.ENGINE_IMPORT_ERROR is not None:
        QMessageBox.critical(
            None, "OPTICS - 파일 없음",
            "계산 모듈을 불러오지 못했습니다.\n\n"
            "optics_studio.py 는 아래 파일들과 같은 폴더에 있어야 합니다.\n"
            "    optics_fem.py / optics_com.py / optics_trace.py\n"
            "    optics_aberr.py / optics_res.py / optics_layout.py\n"
            "    optics_gui.py / optics_meshedit.py\n\n"
            "확인한 폴더: %s\n\n%s"
            % (os.path.dirname(os.path.abspath(__file__)),
               optics_gui.ENGINE_IMPORT_ERROR.strip().splitlines()[-1]))
        return 1

    path = None
    for a in argv:
        if not a.startswith("-"):
            path = a
            break
    win = StudioWindow(path)
    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
