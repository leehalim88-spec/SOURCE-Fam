#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mesh editor for the OPTICS first-order FEM ``.dat`` files.

The column solver (:mod:`optics_trace`) reads one ``.dat`` mesh per lens
(``CL1.dat``, ``OL2.dat`` ...).  Those files are plain text and the original
2005 program expected the user to edit them in Notepad, which is painful:
the file is a pair of *coarse* node tables (z along the axis, r across it)
plus component rectangles written in *node index* space::

    line 0      title
    line 1      pot_output   symmetry
    line 2      separator ("\\t " in the shipped files)
    line 3      z mesh-line ref numbers   (1, 11, 21, ... 737)
    line 4..N   one row per r mesh line:  index + z value of every z line
    (blank)
    line ..     r mesh-line ref numbers   (same list as line 3)
    line ..     one row per r mesh line:  index + r value of every z line
    (blank)
    block 1     polepiece components:  ja jb ia ib par
    (blank)
    block 2     coil components (Lens Circuit):  ja jb ia ib par
    (blank)
    optional    boundary potentials (Lens Polepiece) -- kept verbatim

This module gives that file a real editor:

* the coarse mesh is drawn to scale and every node can be **dragged with the
  mouse** (x -> z, y -> r, Shift locks the dominant axis),
* the z/r values can also be typed into a **spreadsheet**,
* rows and columns (mesh lines) can be split and removed,
* components (polepiece / coil rectangles) can be retyped,
* saving writes the file back **without touching anything that was not
  edited**, so an unmodified load/save cycle is byte identical.

``MeshDoc`` is pure Python (no Qt) so the format work can be tested
head-less::

    python optics_meshedit.py --check      CL1.dat     # structure + validity
    python optics_meshedit.py --roundtrip  CL1.dat     # parse -> write, md5
    python optics_meshedit.py --tables     CL1.dat     # dump the coarse grid
    python optics_meshedit.py CL1.dat                  # open the editor

Command line::

    python optics_meshedit.py [file.dat]
"""

from __future__ import annotations

import hashlib
import math
import os
import sys
import tempfile

__all__ = [
    "split_tokens", "fmt_num", "Row", "Section", "MeshDoc",
    "parse_mesh_file", "decode_input", "TEMPLATES",
    "MeshCanvas", "MeshEditorWindow", "main",
]

WS = " \t"

# Coordinates written back by the editor keep two decimals, exactly like the
# 2005 program wrote them (`%7.2f`), so an edited file stays in the same format.
EDIT_DECIMALS = 2


# ---------------------------------------------------------------------------
# small text helpers
# ---------------------------------------------------------------------------
def split_tokens(s):
    """``(start, end, text)`` of every whitespace separated token of ``s``."""
    out = []
    i, n = 0, len(s)
    while i < n:
        if s[i] in WS:
            i += 1
            continue
        j = i
        while j < n and s[j] not in WS:
            j += 1
        out.append((i, j, s[i:j]))
        i = j
    return out


def fmt_num(v, nd=2):
    """Format a coordinate/coupling value the way the shipped files do."""
    v = float(v)
    if v != v or v in (float("inf"), float("-inf")):
        raise ValueError("not a finite number")
    if abs(v) >= 1.0e5:
        return "%.4e" % v
    s = ("%." + str(nd) + "f") % v
    if s.startswith("-0") and float(s) == 0.0:
        s = s[1:]
    return s


def _layout(tokens, ends):
    """Right-align ``tokens`` so that each one ends at its original column.

    ``ends`` holds the exclusive end column of every token of the *original*
    line, which is what reproduces the shipped files exactly (the first value
    of a z row is 9 characters wide, the rest 7 -- that is how the 2005 writer
    emitted them).  A token that no longer fits simply pushes the rest of the
    line to the right instead of overwriting it.
    """
    out = []
    pos = 0
    for k, tok in enumerate(tokens):
        if k < len(ends):
            end = ends[k]
        else:
            end = pos + 1 + len(tok)
        start = end - len(tok)
        if start < pos:
            start = pos + 1
        out.append(" " * (start - pos))
        out.append(tok)
        pos = start + len(tok)
    return "".join(out)


def decode_input(raw):
    """Decode like ``RichEdit1->Lines`` does: utf-8, cp949, then latin-1."""
    for enc in ("utf-8", "cp949", "latin-1"):
        try:
            return raw.decode(enc), enc
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1"), "latin-1"       # pragma: no cover


# ---------------------------------------------------------------------------
# one physical line of the file
# ---------------------------------------------------------------------------
class Row:
    """A whitespace tokenised line that remembers where its tokens sat.

    ``cells[0]`` is the row/node index for a table row, the z-line number for
    a header, and ``ja`` for a component row.  ``text()`` returns the original
    line verbatim while nothing changed, so an untouched file round-trips
    byte for byte.
    """

    __slots__ = ("cells", "ends", "orig", "dirty")

    def __init__(self, text=""):
        self.cells = []
        self.ends = []
        for _a, b, t in split_tokens(text):
            self.cells.append(t)
            self.ends.append(b)
        self.orig = text
        self.dirty = False

    # -- text --------------------------------------------------------------
    def text(self):
        if not self.dirty:
            return self.orig
        return _layout(self.cells, self.ends)

    def set(self, k, txt):
        txt = str(txt)
        if 0 <= k < len(self.cells):
            if self.cells[k] == txt:
                return
            self.cells[k] = txt
        else:
            while len(self.cells) <= k:
                last = self.ends[-1] if self.ends else 0
                self.cells.append("")
                self.ends.append(last + 7)
            self.cells[k] = txt
        self.dirty = True

    def insert(self, k, txt, width=7):
        txt = str(txt)
        if k > 0 and k - 1 < len(self.ends):
            end = self.ends[k - 1] + width
        elif self.ends:
            end = self.ends[0] + width
        else:
            end = width
        self.cells.insert(k, txt)
        self.ends.insert(k, end)
        self.dirty = True

    def remove(self, k):
        if 0 <= k < len(self.cells):
            del self.cells[k]
            if k < len(self.ends):
                del self.ends[k]
            self.dirty = True

    # -- numbers -----------------------------------------------------------
    def value(self, k, default=0.0):
        try:
            return float(self.cells[k])
        except (IndexError, ValueError):
            return default

    def as_int(self, k, default=0):
        try:
            return int(float(self.cells[k]))
        except (IndexError, ValueError):
            return default

    # -- drag support ------------------------------------------------------
    def state(self):
        """Exact copy of this row's editable state (used to undo a drag)."""
        return (list(self.cells), list(self.ends), self.orig, self.dirty)

    def restore_state(self, st):
        self.cells = list(st[0])
        self.ends = list(st[1])
        self.orig = st[2]
        self.dirty = st[3]

    def __len__(self):
        return len(self.cells)

    def __repr__(self):
        return "<Row %r>" % (self.cells,)


class Section:
    """One component block (polepiece, coil, electrode ...)."""

    __slots__ = ("rows", "name")

    def __init__(self, texts=None, name="components"):
        self.rows = [Row(t) for t in (texts or [])]
        self.name = name

    def text(self):
        return [r.text() for r in self.rows]

    def __repr__(self):
        return "<Section %s %d rows>" % (self.name, len(self.rows))


# ---------------------------------------------------------------------------
# the document
# ---------------------------------------------------------------------------
class MeshDoc:
    """A parsed OPTICS mesh ``.dat``: coarse grid + components, editable."""

    def __init__(self):
        self.path = None
        self.encoding = "utf-8"
        self.newline = "\r\n"
        self.trailing_nl = False
        self.head = []            # 3 verbatim preamble lines
        self.z_head = Row()
        self.z_rows = []
        self.r_head = Row()
        self.r_rows = []
        self.gap_a = ""           # blank line between the two tables
        self.gap_b = ""           # blank line before the components
        # Everything after the r table, verbatim: ("raw", text) for blank or
        # free-form lines and ("row", Row, Section) for component rows.  This
        # keeps every blank line and trailing space exactly as it was, so an
        # unedited load/save cycle is byte identical.
        self.post = []
        self.sections = []
        self.notes = []
        self.dirty = False

    # -- read --------------------------------------------------------------
    @classmethod
    def load(cls, path):
        doc = cls()
        doc.path = path
        raw = open(path, "rb").read()
        text, enc = decode_input(raw)
        doc.encoding = enc
        nl = "\r\n" if "\r\n" in text else "\n"
        doc.newline = nl
        doc.trailing_nl = text.endswith(nl)
        lines = text.split(nl)
        if doc.trailing_nl and lines and lines[-1] == "":
            lines.pop()
        doc.parse(lines)
        return doc

    def parse(self, lines):
        """Split the lines into preamble / z table / r table / sections."""
        if len(lines) < 8:
            raise ValueError("file is too short to be a mesh (only %d lines)"
                             % len(lines))
        self.head = list(lines[:3])
        if not self.head[0].strip():
            raise ValueError("line 1 (title) is empty")

        i = 3
        self.z_head = Row(lines[i])
        if len(self.z_head) < 2:
            raise ValueError("z mesh ref line has no columns")
        i += 1
        zrows = []
        while i < len(lines) and lines[i].strip():
            zrows.append(Row(lines[i]))
            i += 1
        if not zrows:
            raise ValueError("z table has no rows")
        self.z_rows = zrows
        self.gap_a = lines[i] if i < len(lines) else ""
        i += 1

        if i >= len(lines):
            raise ValueError("r table is missing")
        self.r_head = Row(lines[i])
        i += 1
        rrows = []
        while i < len(lines) and lines[i].strip():
            rrows.append(Row(lines[i]))
            i += 1
        if not rrows:
            raise ValueError("r table has no rows")
        self.r_rows = rrows
        self.gap_b = lines[i] if i < len(lines) else ""
        i += 1

        # ---- component blocks / trailing text ---------------------------
        # Everything from here on is kept verbatim: blank lines keep their
        # spaces and free-form lines (boundary potentials) keep their text, so
        # a load/save cycle without edits is byte identical to the original.
        self.sections = []
        self.post = []
        sec = None
        tail_started = False
        for ln in lines[i:]:
            if not ln.strip():
                sec = None
                self.post.append(("raw", ln))
                continue
            if not tail_started and len(split_tokens(ln)) == 5:
                if sec is None:
                    sec = Section([], "block %d" % (len(self.sections) + 1))
                    self.sections.append(sec)
                row = Row(ln)
                sec.rows.append(row)
                self.post.append(("row", row, sec))
            else:
                tail_started = True
                sec = None
                self.post.append(("raw", ln))

        self._check_shape()
        self.dirty = False
        return self

    def _check_shape(self):
        """Every row must carry one index plus one value per z line."""
        n = len(self.z_head)
        for label, rows in (("z", self.z_rows), ("r", self.r_rows)):
            for k, row in enumerate(rows):
                if len(row) != n + 1:
                    self.notes.append(
                        "%s table row %d has %d values, expected %d"
                        % (label, k + 1, len(row) - 1, n))
        if len(self.z_rows) != len(self.r_rows):
            self.notes.append("z table has %d rows but r table has %d"
                              % (len(self.z_rows), len(self.r_rows)))

    # -- shape -------------------------------------------------------------
    @property
    def n_cols(self):
        return len(self.z_head)

    @property
    def n_rows(self):
        return len(self.z_rows)

    def col_index(self, j):
        return self.z_head.as_int(j)

    def row_index(self, i):
        return self.z_rows[i].as_int(0)

    def z(self, i, j):
        return self.z_rows[i].value(j + 1)

    def r(self, i, j):
        return self.r_rows[i].value(j + 1)

    def node(self, i, j):
        return (self.z(i, j), self.r(i, j))

    def bbox(self):
        zs = [self.z(i, j) for i in range(self.n_rows)
              for j in range(self.n_cols)]
        rs = [self.r(i, j) for i in range(self.n_rows)
              for j in range(self.n_cols)]
        if not zs:
            return (0.0, 1.0, 0.0, 1.0)
        return (min(zs), max(zs), min(rs), max(rs))

    # -- edit --------------------------------------------------------------
    def set_z(self, i, j, v):
        self.z_rows[i].set(j + 1, fmt_num(v, EDIT_DECIMALS))
        self.dirty = True

    def set_r(self, i, j, v):
        self.r_rows[i].set(j + 1, fmt_num(v, EDIT_DECIMALS))
        self.dirty = True

    def set_row_index(self, i, v):
        """Rename the node number of r line *i* (both tables share it)."""
        txt = "%d" % int(v)
        self.z_rows[i].set(0, txt)
        self.r_rows[i].set(0, txt)
        self.dirty = True

    def set_col_index(self, j, v):
        """Rename the node number of z line *j* (both tables share it)."""
        txt = "%d" % int(v)
        self.z_head.set(j, txt)
        self.r_head.set(j, txt)
        self.dirty = True

    def set_node(self, i, j, z, r):
        self.set_z(i, j, z)
        self.set_r(i, j, r)

    def set_title(self, text):
        self.head[0] = text
        self.dirty = True

    def set_flags(self, pot_output=None, symmetry=None):
        toks = self.head[1]
        cells = toks.split()
        a = cells[0] if len(cells) > 0 else "0"
        b = cells[1] if len(cells) > 1 else "0"
        if pot_output is not None:
            a = "%d" % int(pot_output)
        if symmetry is not None:
            b = "%d" % int(symmetry)
        self.head[1] = "%6s %6s" % (a, b)
        self.dirty = True

    def title(self):
        return self.head[0] if self.head else ""

    def flags(self):
        cells = self.head[1].split()
        pot = int(float(cells[0])) if len(cells) > 0 else 0
        sym = int(float(cells[1])) if len(cells) > 1 else 0
        return pot, sym

    # -- structural edits --------------------------------------------------
    def split_row(self, i1, i2=None):
        """Insert a mesh line between two existing ones (midpoint rule).

        The new node index is ``(a+b)//2`` and its z/r values are the average
        of its neighbours, exactly what SOURCEGUI2's mesh editor does.
        """
        if i2 is None:
            i2 = i1 + 1
        if not (0 <= i1 < i2 < self.n_rows):
            return None, "행 범위가 잘못되었습니다"
        a, b = self.row_index(i1), self.row_index(i2)
        new = (a + b) // 2
        if new <= a or new >= b:
            return None, ("두 행의 노드 번호가 %d, %d 라서 사이에 정수를 넣을 수 "
                          "없습니다 (간격 2 이상 필요)" % (a, b))
        zr = Row()
        zr.cells = [str(new)] + [fmt_num(0.5 * (self.z(i1, j) + self.z(i2, j)))
                                 for j in range(self.n_cols)]
        zr.ends = list(self.z_rows[i1].ends)[:len(zr.cells)]
        while len(zr.ends) < len(zr.cells):
            zr.ends.append(zr.ends[-1] + 7)
        zr.dirty = True
        rr = Row()
        rr.cells = [str(new)] + [fmt_num(0.5 * (self.r(i1, j) + self.r(i2, j)))
                                 for j in range(self.n_cols)]
        rr.ends = list(self.r_rows[i1].ends)[:len(rr.cells)]
        while len(rr.ends) < len(rr.cells):
            rr.ends.append(rr.ends[-1] + 7)
        rr.dirty = True
        self.z_rows.insert(i2, zr)
        self.r_rows.insert(i2, rr)
        self.dirty = True
        return i2, "행 추가: 노드 %d" % new

    def split_col(self, j1, j2=None):
        """Insert a mesh line between two z lines (midpoint rule)."""
        if j2 is None:
            j2 = j1 + 1
        if not (0 <= j1 < j2 < self.n_cols):
            return None, "열 범위가 잘못되었습니다"
        a, b = self.col_index(j1), self.col_index(j2)
        new = (a + b) // 2
        if new <= a or new >= b:
            return None, ("두 열의 노드 번호가 %d, %d 라서 사이에 정수를 넣을 수 "
                          "없습니다 (간격 2 이상 필요)" % (a, b))
        self.z_head.insert(j2, str(new), 7)
        self.r_head.insert(j2, str(new), 7)
        for i in range(self.n_rows):
            v = 0.5 * (self.z(i, j1) + self.z(i, j2))
            self.z_rows[i].insert(j2 + 1, fmt_num(v), 7)
            w = 0.5 * (self.r(i, j1) + self.r(i, j2))
            self.r_rows[i].insert(j2 + 1, fmt_num(w), 7)
        self.dirty = True
        return j2, "열 추가: 노드 %d" % new

    def best_gap_col(self, j):
        """Nearest column pair around *j* whose node numbers leave room to split.

        Shipped meshes use consecutive node numbers (``21`` then ``22``), so the
        pair directly under the cursor often cannot be halved.  Rather than
        refusing, walk outwards and report the closest pair with ``b - a >= 2``.
        """
        for d in range(0, self.n_cols):
            for k in (j - d, j + d + 1):
                if 0 <= k < self.n_cols - 1:
                    if self.col_index(k + 1) - self.col_index(k) >= 2:
                        return k
        return None

    def best_gap_row(self, i):
        for d in range(0, self.n_rows):
            for k in (i - d, i + d + 1):
                if 0 <= k < self.n_rows - 1:
                    if self.row_index(k + 1) - self.row_index(k) >= 2:
                        return k
        return None

    def remove_row(self, i):
        if self.n_rows <= 3:
            return False, "행이 3개 이하이면 삭제할 수 없습니다"
        if not (0 <= i < self.n_rows):
            return False, "행 범위 오류"
        idx = self.row_index(i)
        del self.z_rows[i]
        del self.r_rows[i]
        self._retarget_components(row_idx=idx)
        self.dirty = True
        return True, "행 삭제: 노드 %d" % idx

    def remove_col(self, j):
        if self.n_cols <= 3:
            return False, "열이 3개 이하이면 삭제할 수 없습니다"
        if not (0 <= j < self.n_cols):
            return False, "열 범위 오류"
        idx = self.col_index(j)
        self.z_head.remove(j)
        self.r_head.remove(j)
        for i in range(self.n_rows):
            self.z_rows[i].remove(j + 1)
            self.r_rows[i].remove(j + 1)
        self._retarget_components(col_idx=idx)
        self.dirty = True
        return True, "열 삭제: 노드 %d" % idx

    def _retarget_components(self, col_idx=None, row_idx=None):
        for sec in self.sections:
            for row in sec.rows:
                for k in (0, 1):
                    if col_idx is not None and row.as_int(k, -1) == col_idx:
                        row.set(k, "1" if col_idx == 0 else col_idx - 1)
                        self.notes.append(
                            "구성요소 참조 %d 가 삭제되어 %s 로 바꿨습니다"
                            % (col_idx, row.cells[k]))
                for k in (2, 3):
                    if row_idx is not None and row.as_int(k, -1) == row_idx:
                        row.set(k, "1" if row_idx == 0 else row_idx - 1)
                        self.notes.append(
                            "구성요소 참조 %d 가 삭제되어 %s 로 바꿨습니다"
                            % (row_idx, row.cells[k]))

    # -- validation --------------------------------------------------------
    def validate(self):
        """Physical sanity: z increases along a row, r is monotonic down a column."""
        msgs = []
        n, m = self.n_rows, self.n_cols
        if len(self.r_head) != len(self.z_head):
            msgs.append("z/r 표의 열 개수가 다릅니다")
        for i in range(n):
            zs = [self.z(i, j) for j in range(m)]
            for j in range(m - 1):
                if zs[j] >= zs[j + 1]:
                    msgs.append("행 %d (i=%d): z 값이 증가하지 않습니다 "
                                "(%.3f -> %.3f)" % (i + 1, self.row_index(i),
                                                    zs[j], zs[j + 1]))
                    break
        for j in range(m):
            rs = [self.r(i, j) for i in range(n)]
            up = all(rs[i] < rs[i + 1] for i in range(n - 1))
            dn = all(rs[i] > rs[i + 1] for i in range(n - 1))
            if not (up or dn):
                msgs.append("열 %d (j=%d): r 값이 단조롭지 않습니다"
                            % (j + 1, self.col_index(j)))
            if any(v < 0.0 for v in rs):
                msgs.append("열 %d: 음수 r 값이 있습니다" % (j + 1))
        for k in range(1, n):
            if self.row_index(k) <= self.row_index(k - 1):
                msgs.append("행 노드 번호가 증가하지 않습니다 (%d -> %d)"
                            % (self.row_index(k - 1), self.row_index(k)))
                break
        for k in range(1, m):
            if self.col_index(k) <= self.col_index(k - 1):
                msgs.append("열 노드 번호가 증가하지 않습니다 (%d -> %d)"
                            % (self.col_index(k - 1), self.col_index(k)))
                break
        # component refs must live inside the grid
        last_c, last_r = self.col_index(m - 1), self.row_index(n - 1)
        for si, sec in enumerate(self.sections, 1):
            for row in sec.rows:
                ja, jb = row.as_int(0), row.as_int(1)
                ia, ib = row.as_int(2), row.as_int(3)
                if not (1 <= ja <= jb <= last_c):
                    msgs.append("블록 %d: 가로 참조 %d..%d 가 격자 1..%d 를 벗어납니다"
                                % (si, ja, jb, last_c))
                if not (1 <= ia <= ib <= last_r):
                    msgs.append("블록 %d: 세로 참조 %d..%d 가 격자 1..%d 를 벗어납니다"
                                % (si, ia, ib, last_r))
        return msgs

    def summary(self):
        pot, sym = self.flags()
        z0, z1, r0, r1 = self.bbox()
        out = [
            "title      : %s" % self.title().strip(),
            "type       : pot_output=%d  symmetry=%d" % (pot, sym),
            "z lines    : %d   (%d .. %d)" % (self.n_cols, self.col_index(0),
                                              self.col_index(self.n_cols - 1)),
            "r lines    : %d   (%d .. %d)" % (self.n_rows, self.row_index(0),
                                              self.row_index(self.n_rows - 1)),
            "z range    : %.3f .. %.3f mm" % (z0, z1),
            "r range    : %.3f .. %.3f mm" % (r0, r1),
            "components : %d block(s), %d row(s)"
            % (len(self.sections), sum(len(s.rows) for s in self.sections)),
            "tail lines : %d" % sum(1 for e in self.post if e[0] == "raw"
                                    and e[1].strip()),
            "newline    : %r   encoding=%s" % (self.newline, self.encoding),
        ]
        return out

    # -- write -------------------------------------------------------------
    def to_text(self):
        out = list(self.head)
        out.append(self.z_head.text())
        for row in self.z_rows:
            out.append(row.text())
        out.append(self.gap_a)
        out.append(self.r_head.text())
        for row in self.r_rows:
            out.append(row.text())
        out.append(self.gap_b)
        for entry in self.post:
            if entry[0] == "raw":
                out.append(entry[1])
            else:
                out.append(entry[1].text())
        text = self.newline.join(out)
        if self.trailing_nl:
            text += self.newline
        return text

    def save(self, path=None):
        path = path or self.path
        if not path:
            raise ValueError("no path")
        data = self.to_text()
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
        return hashlib.md5(self.to_text().encode(self.encoding,
                                                 errors="replace")).hexdigest()

    # -- undo support ------------------------------------------------------
    def snapshot(self):
        return self.to_text()

    def restore(self, text):
        nl = self.newline
        lines = text.split(nl)
        if self.trailing_nl and lines and lines[-1] == "":
            lines.pop()
        keep = (self.path, self.encoding, self.newline, self.trailing_nl)
        self.parse(lines)
        self.path, self.encoding, self.newline, self.trailing_nl = keep
        return self


def parse_mesh_file(path):
    """Convenience wrapper: ``MeshDoc.load(path)``."""
    return MeshDoc.load(path)



# ---------------------------------------------------------------------------
# new-file templates (start a CL/OL mesh from scratch)
# ---------------------------------------------------------------------------
def build_text(zlines, rlines, zvals, rvals, comps, title,
               pot_output=1, symmetry=0):
    """Assemble a ``.dat`` body from plain lists (all values in millimetres).

    ``zlines``/``rlines`` are the coarse mesh-line node numbers, ``zvals`` and
    ``rvals`` are ``[row][col]`` grids of the same size, and ``comps`` is a
    list of blocks, each a list of ``(ja, jb, ia, ib, par)`` tuples.
    """
    n_c = len(zlines)
    head = "".join("%7d" % v for v in zlines)
    out = [title, "%6d%6d" % (pot_output, symmetry), "\t ", " " + head]
    for i, ridx in enumerate(rlines):
        cells = ["%5d" % ridx]
        cells += ["%7.2f" % zvals[i][k] for k in range(n_c)]
        out.append("".join(cells))
    out.append("")
    out.append(" " + head)
    for i, ridx in enumerate(rlines):
        cells = ["%5d" % ridx]
        cells += ["%7.2f" % rvals[i][k] for k in range(n_c)]
        out.append("".join(cells))
    out.append("")
    for block in comps:
        for c in block:
            out.append("%11d%11d%11d%11d%11s"
                       % (c[0], c[1], c[2], c[3], ("%g" % c[4])))
        out.append("")
    return "\r\n".join(out)


def template_polepiece(z0=-60.0, z1=60.0, r_max=40.0):
    """A straight-bore magnetic polepiece: 8 z lines x 5 r lines."""
    zl = [1, 11, 21, 31, 41, 51, 61, 71]
    rl = [1, 11, 21, 31, 41]
    zc = [z0 + (z1 - z0) * k / (len(zl) - 1.0) for k in range(len(zl))]
    # the bore steps in towards the axis, giving the polepiece its shape
    rc = [r_max, 0.55 * r_max, 0.30 * r_max, 0.18 * r_max, 0.0]
    zvals = [list(zc) for _ in rl]
    rvals = [[rc[i]] * len(zl) for i in range(len(rl))]
    comps = [[(1, zl[-1], rl[1], rl[-1], 1000)]]
    return build_text(zl, rl, zvals, rvals, comps,
                      "   MAGNETIC POLE PIECE REGION (ASYMMETRIC LENS)")


def template_lens_circuit(z0=-60.0, z1=60.0, r_max=40.0):
    """Polepiece + coil, i.e. the ``Lens Circuit`` mesh the column uses."""
    zl = [1, 11, 21, 31, 41, 51, 61, 71, 81, 91]
    rl = [1, 11, 21, 31, 41, 51, 61]
    zc = [z0 + (z1 - z0) * k / (len(zl) - 1.0) for k in range(len(zl))]
    rc = [r_max, 0.80 * r_max, 0.62 * r_max, 0.45 * r_max,
          0.30 * r_max, 0.16 * r_max, 0.0]
    zvals = [list(zc) for _ in rl]
    rvals = [[rc[i]] * len(zl) for i in range(len(rl))]
    comps = [
        [(1, zl[-1], rl[4], rl[-1], 1000)],       # polepiece
        [(1, zl[-1], rl[2], rl[4], 1000000)],     # coil
    ]
    return build_text(zl, rl, zvals, rvals, comps,
                      "   MAGNETIC POLE PIECE / COIL REGION (LENS CIRCUIT)")


TEMPLATES = {
    "polepiece": ("Lens Polepiece  (8x5, 자기 렌즈)", template_polepiece),
    "circuit": ("Lens Circuit  (10x7, 자기 렌즈 + 코일)", template_lens_circuit),
}


# ---------------------------------------------------------------------------
# Qt editor
# ---------------------------------------------------------------------------
# PyQt6 is optional: the format helpers above (and the --check / --roundtrip /
# --tables switches) work on a head-less machine.
_QT_AVAILABLE = True
_QT_IMPORT_ERROR = None
try:
    from PyQt6.QtCore import QPointF, QRectF, Qt, QTimer, pyqtSignal
    from PyQt6.QtGui import (QAction, QBrush, QColor, QFont, QImage, QPainter,
                             QPen, QPixmap, QPolygonF)
    from PyQt6.QtWidgets import (QApplication, QComboBox, QDialog,
                                 QDialogButtonBox, QDoubleSpinBox,
                                 QFileDialog, QFormLayout, QGroupBox,
                                 QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                                 QMainWindow, QMessageBox, QPlainTextEdit,
                                 QPushButton, QSpinBox, QSplitter,
                                 QTableWidget, QTableWidgetItem, QTabWidget,
                                 QToolBar, QVBoxLayout, QWidget)
except Exception as _exc:                          # pragma: no cover
    _QT_AVAILABLE = False
    _QT_IMPORT_ERROR = _exc


if _QT_AVAILABLE:

    DRAG_MODES = (
        ("auto", "자동: 점=그 점만, 선=그 선 전체"),
        ("line", "선 단위: z선 + r선 동시"),
        ("node", "점 하나만 (Shift=축 고정)"),
        ("comp", "폴피스/코일 경계: 사각형 테두리를 끌기"),
    )

    def _poly_hit(px, py, pts):
        """Distance from a pixel to a polyline, plus the segment it hit."""
        best_d, best_k = 1.0e18, 0
        for k in range(len(pts) - 1):
            ax, ay = pts[k].x(), pts[k].y()
            bx, by = pts[k + 1].x(), pts[k + 1].y()
            dx, dy = bx - ax, by - ay
            l2 = dx * dx + dy * dy
            if l2 <= 1.0e-12:
                t = 0.0
            else:
                t = ((px - ax) * dx + (py - ay) * dy) / l2
                t = max(0.0, min(1.0, t))
            qx, qy = ax + t * dx, ay + t * dy
            dd = math.hypot(px - qx, py - qy)
            if dd < best_d:
                best_d, best_k = dd, k
        return best_d, best_k

    PAL = {
        "bg": "#ffffff",
        "grid": "#b9c3d0",
        "grid_hi": "#6f7f96",
        "node": "#2b4c7e",
        "sel": "#d97706",
        "comp": "#e8eef7",
        "comp_edge": "#94a3b8",
        "axis": "#94a3b8",
        "text": "#1f2937",
        "dim": "#6b7280",
    }

    class MeshCanvas(QWidget):
        """Scaled drawing of a :class:`MeshDoc` whose nodes can be dragged.

        Left drag moves a node / a whole z line / a whole r line depending on
        ``drag_mode``; the wheel zooms, middle or right drag pans, and a click
        selects a node so its exact numbers can be typed on the right.
        """

        nodeSelected = pyqtSignal(int, int)
        nodesChanged = pyqtSignal()     # full refresh (drag finished)
        nodesDragged = pyqtSignal()     # light refresh (mid drag)
        dragStarted = pyqtSignal()
        dragCancelled = pyqtSignal()    # press+release with no movement
        selectionChanged = pyqtSignal()  # the set of selected nodes changed

        def __init__(self, parent=None):
            super().__init__(parent)
            self.setMinimumSize(520, 420)
            self.setMouseTracking(True)
            self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            self.doc = None
            self.drag_mode = "auto"
            self.show_labels = True
            self.show_nodes = True
            self.only_selected = True   # 점이 많아도 선택한 점만 보이게
            self.equal_scale = True
            self.sel = (0, 0)           # primary node (the one the spin boxes show)
            self.selection = {(0, 0)}   # every selected node, incl. the primary
            self.zoom = 1.0
            self.center = None          # (z, r) at the widget centre
            self._drag = None           # see mousePressEvent
            self._pan = None            # (px, py, center)
            self._hover_comp = None     # (post index, edge) under the cursor
            self._hover = None
            self.drop_hint = None       # set while a .dat is dragged over

        # -- model ---------------------------------------------------------
        def set_doc(self, doc):
            self.doc = doc
            self.sel = (0, 0)
            self.selection = {(0, 0)}
            self.zoom = 1.0
            self.center = None
            self.update()

        # -- selection -----------------------------------------------------
        def selected(self):
            """Selected nodes, primary first, clipped to the current mesh."""
            d = self.doc
            if d is None:
                return []
            out = []
            if self.sel in self.selection:
                out.append(self.sel)
            for n in sorted(self.selection):
                if n != self.sel and 0 <= n[0] < d.n_rows and 0 <= n[1] < d.n_cols:
                    out.append(n)
            return [n for n in out
                    if 0 <= n[0] < d.n_rows and 0 <= n[1] < d.n_cols]

        def select_node(self, i, j, mode="set"):
            """Change the selection: ``set``, ``add``, ``toggle`` or ``remove``."""
            d = self.doc
            if d is None or not (0 <= i < d.n_rows and 0 <= j < d.n_cols):
                return
            node = (i, j)
            if mode == "set":
                self.selection = {node}
            elif mode == "add":
                self.selection.add(node)
            elif mode == "toggle":
                if node in self.selection:
                    self.selection.discard(node)
                    if not self.selection:
                        self.selection = {node}
                    elif self.sel == node:
                        self.sel = sorted(self.selection)[0]
                    self.update()
                    self.selectionChanged.emit()
                    return
                self.selection.add(node)
            elif mode == "remove":
                self.selection.discard(node)
                if not self.selection:
                    self.selection = {node}
            self.sel = node
            self.update()
            self.selectionChanged.emit()

        def set_selection(self, nodes):
            """Replace the whole selection (used by the spreadsheet)."""
            d = self.doc
            if d is None:
                return
            keep = {(i, j) for (i, j) in nodes
                    if 0 <= i < d.n_rows and 0 <= j < d.n_cols}
            self.selection = keep or {(0, 0)}
            if self.sel not in self.selection:
                self.sel = sorted(self.selection)[0]
            self.update()
            self.selectionChanged.emit()

        def select_all(self):
            d = self.doc
            if d is None:
                return
            self.selection = {(i, j) for i in range(d.n_rows)
                              for j in range(d.n_cols)}
            self.update()
            self.selectionChanged.emit()

        def select_rows(self, i1, i2, j1, j2):
            """Rectangle (inclusive) selection -- used by Shift+click."""
            d = self.doc
            if d is None:
                return
            i1, i2 = max(0, min(i1, i2)), min(d.n_rows - 1, max(i1, i2))
            j1, j2 = max(0, min(j1, j2)), min(d.n_cols - 1, max(j1, j2))
            self.selection = {(i, j) for i in range(i1, i2 + 1)
                              for j in range(j1, j2 + 1)}
            self.update()
            self.selectionChanged.emit()

        def clear_selection(self):
            self.selection = {self.sel}
            self.update()
            self.selectionChanged.emit()

        def fit(self):
            self.zoom = 1.0
            self.center = None
            self.update()

        def set_drag_mode(self, mode):
            self.drag_mode = mode
            # 다른 모드로 갈 때 이전 모드의 강조 표시가 남지 않게 지운다
            self._hover = None
            self._hover_comp = None
            self._drag = None
            self.setCursor(Qt.CursorShape.ArrowCursor)
            self.update()

        # -- geometry ------------------------------------------------------
        def _margin(self):
            return 58.0, 26.0, 18.0, 40.0        # left, top, right, bottom

        def _size(self):
            """Drawing surface size: the widget, or the export canvas.

            ``render_pixmap`` paints into a detached image of its own size, so
            ``_plot_rect`` asks here instead of reading ``self.width()``.
            """
            s = getattr(self, "_paint_size", None)
            if s is not None:
                return s
            return self.width(), self.height()

        def _plot_rect(self):
            mL, mT, mR, mB = self._margin()
            w, h = self._size()
            return QRectF(mL, mT,
                          max(40.0, w - mL - mR),
                          max(40.0, h - mT - mB))

        def _bbox(self):
            d = self.doc
            z0, z1, r0, r1 = d.bbox()
            if z1 - z0 < 1.0e-6:
                z1 = z0 + 1.0
            if r1 - r0 < 1.0e-6:
                r1 = r0 + 1.0
            return z0, z1, r0, r1

        def _scale(self):
            box = self._plot_rect()
            z0, z1, r0, r1 = self._bbox()
            sx = box.width() / (z1 - z0)
            sy = box.height() / (r1 - r0)
            if self.equal_scale:
                s = min(sx, sy)
                sx = sy = s
            return sx * self.zoom, sy * self.zoom, box, (z0, z1, r0, r1)

        def _center_point(self):
            if self.center is not None:
                return self.center
            z0, z1, r0, r1 = self._bbox()
            return (0.5 * (z0 + z1), 0.5 * (r0 + r1))

        def to_px(self, z, r):
            sx, sy, box, _ = self._scale()
            cz, cr = self._center_point()
            return QPointF(box.center().x() + (z - cz) * sx,
                           box.center().y() - (r - cr) * sy)

        def to_data(self, px, py):
            sx, sy, box, _ = self._scale()
            cz, cr = self._center_point()
            return (cz + (px - box.center().x()) / sx,
                    cr - (py - box.center().y()) / sy)

        def _node_at(self, px, py, tol=9.0):
            if not self.doc:
                return None
            best, bd = None, tol * tol
            for i in range(self.doc.n_rows):
                for j in range(self.doc.n_cols):
                    z, r = self.doc.node(i, j)
                    p = self.to_px(z, r)
                    d = (p.x() - px) ** 2 + (p.y() - py) ** 2
                    if d <= bd:
                        bd, best = d, (i, j)
            return best

        def _pick(self, px, py, tol=11.0):
            """What is under the cursor: a node, a mesh line, or nothing.

            Returns ``("node", i, j)``, ``("col", j)``, ``("row", i)`` or None.
            A node wins over a line, and the nearer line wins over the farther
            one -- this is what makes "just grab the line and pull" work.
            """
            d = self.doc
            if not d:
                return None
            hit = self._node_at(px, py, tol)
            if hit is not None:
                return ("node", hit[0], hit[1])
            best, bkind = None, None
            for j in range(d.n_cols):
                pts = [self.to_px(d.z(i, j), d.r(i, j))
                       for i in range(d.n_rows)]
                if len(pts) < 2:
                    continue
                dd, _k = _poly_hit(px, py, pts)
                if dd <= tol and (best is None or dd < best):
                    best, bkind = dd, ("col", j)
            for i in range(d.n_rows):
                pts = [self.to_px(d.z(i, j), d.r(i, j))
                       for j in range(d.n_cols)]
                if len(pts) < 2:
                    continue
                dd, _k = _poly_hit(px, py, pts)
                if dd <= tol and (best is None or dd < best):
                    best, bkind = dd, ("row", i)
            return bkind

        # -- mouse ---------------------------------------------------------
        def _comp_edge_at(self, px, py, tol=9.0):
            """Which polepiece/coil rectangle edge is under the cursor.

            Returns ``(post_index, "col", j)`` when a *vertical* edge is hit
            (that edge lies on z line *j*), ``(post_index, "row", i)`` for a
            *horizontal* edge (r line *i*), else ``None``.

            Dragging such an edge moves the mesh line it lies on, so the
            component boundary follows the mouse.  Components address mesh
            lines by node number, and a drag never renumbers anything, so every
            other rectangle sharing that line moves with it -- which is exactly
            what "the polepiece boundary is this mesh line" means.
            """
            d = self.doc
            if not d:
                return None
            best = None
            for k, entry in enumerate(d.post):
                if entry[0] != "row":
                    continue
                row = entry[1]
                j1 = self._col_pos(row.as_int(0))
                j2 = self._col_pos(row.as_int(1))
                i1 = self._row_pos(row.as_int(2))
                i2 = self._row_pos(row.as_int(3))
                if None in (j1, j2, i1, i2):
                    continue
                ia, ib = min(i1, i2), max(i1, i2)
                ja, jb = min(j1, j2), max(j1, j2)
                for jj in (j1, j2):
                    pts = [self.to_px(d.z(ii, jj), d.r(ii, jj))
                           for ii in range(ia, ib + 1)]
                    if len(pts) < 2:
                        continue
                    dd, _x = _poly_hit(px, py, pts)
                    if dd <= tol and (best is None or dd < best[0]):
                        best = (dd, k, "col", jj)
                for ii in (i1, i2):
                    pts = [self.to_px(d.z(ii, jj), d.r(ii, jj))
                           for jj in range(ja, jb + 1)]
                    if len(pts) < 2:
                        continue
                    dd, _x = _poly_hit(px, py, pts)
                    if dd <= tol and (best is None or dd < best[0]):
                        best = (dd, k, "row", ii)
            if best is None:
                return None
            return (best[1], best[2], best[3])

        def _press_comp(self, px, py):
            """Grab a component edge and turn it into a mesh-line drag."""
            d = self.doc
            ce = self._comp_edge_at(px, py)
            if ce is None:
                self._hover = None
                self._hover_comp = None
                self.update()
                return
            k, kind, idx = ce
            base_z = [[d.z(i, j) for j in range(d.n_cols)]
                      for i in range(d.n_rows)]
            base_r = [[d.r(i, j) for j in range(d.n_cols)]
                      for i in range(d.n_rows)]
            if kind == "col":
                i_, j_ = self.sel[0], idx
                self.selection = {(i, j_) for i in range(d.n_rows)}
            else:
                i_, j_ = idx, self.sel[1]
                self.selection = {(i_, j) for j in range(d.n_cols)}
            self.sel = (i_, j_)
            self._hover_comp = (k, kind, idx)
            self.nodeSelected.emit(i_, j_)
            self.selectionChanged.emit()
            self._drag = {
                "kind": kind,
                "i": i_, "j": j_,
                "px": px, "py": py,
                "base_z": base_z, "base_r": base_r,
                "moved": False, "group": [],
                "z0": base_z[i_][j_], "r0": base_r[i_][j_],
                "comp": k,
            }
            self.setCursor(Qt.CursorShape.SizeHorCursor if kind == "col"
                           else Qt.CursorShape.SizeVerCursor)
            self.dragStarted.emit()
            self.update()

        def mousePressEvent(self, ev):
            if self.doc is None:
                return
            px, py = ev.position().x(), ev.position().y()
            btn = ev.button()
            if btn in (Qt.MouseButton.MiddleButton, Qt.MouseButton.RightButton):
                self._pan = (px, py, list(self._center_point()))
                self.setCursor(Qt.CursorShape.ClosedHandCursor)
                return
            if btn != Qt.MouseButton.LeftButton:
                return
            if self.drag_mode == "comp":
                self._press_comp(px, py)
                return
            hit = self._pick(px, py)
            if hit is None:
                # clicking empty space just clears the selection
                self._hover = None
                self.update()
                return

            mods = QApplication.keyboardModifiers()
            ctrl = bool(mods & Qt.KeyboardModifier.ControlModifier)
            shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)

            d = self.doc
            # Snapshot the untouched geometry: every mouse-move recomputes the
            # target from this snapshot, so a long drag never accumulates
            # rounding error (the old code added the delta again and again).
            base_z = [[d.z(i, j) for j in range(d.n_cols)]
                      for i in range(d.n_rows)]
            base_r = [[d.r(i, j) for j in range(d.n_cols)]
                      for i in range(d.n_rows)]
            if hit[0] == "node":
                i, j = hit[1], hit[2]
                # Ctrl adds/toggles one node, Shift extends the rectangle of
                # nodes between the primary selection and the clicked one.
                if ctrl:
                    self.select_node(i, j, "toggle")
                elif shift:
                    pi, pj = self.sel
                    self.select_rows(pi, i, pj, j)
                    self.sel = (i, j)
                    self.update()
                else:
                    self.select_node(i, j, "set")
                self.nodeSelected.emit(i, j)
            elif hit[0] == "col":
                j = hit[1]
                self.sel = (self.sel[0], j)
                if not ctrl and not shift:
                    self.selection = {(i, j) for i in range(d.n_rows)}
                self.nodeSelected.emit(self.sel[0], j)
                self.selectionChanged.emit()
            else:
                i = hit[1]
                self.sel = (i, self.sel[1])
                if not ctrl and not shift:
                    self.selection = {(i, jj) for jj in range(d.n_cols)}
                self.nodeSelected.emit(i, self.sel[1])
                self.selectionChanged.emit()

            mode = self.drag_mode
            if mode == "line":
                kind = "both" if hit[0] == "node" else hit[0]
            elif mode == "node":
                kind = "node"
            else:                                  # "auto"
                kind = "node" if hit[0] == "node" else hit[0]

            # a node drag of a multi-node selection moves the whole group
            group = sorted(self.selection) if kind == "node" else []

            self._drag = {
                "kind": kind,
                "i": self.sel[0],
                "j": self.sel[1],
                "px": px,
                "py": py,
                "base_z": base_z,
                "base_r": base_r,
                "moved": False,
                "group": group,
                "z0": base_z[self.sel[0]][self.sel[1]],
                "r0": base_r[self.sel[0]][self.sel[1]],
            }
            self.setCursor(Qt.CursorShape.SizeAllCursor)
            self.dragStarted.emit()
            self.update()

        def _apply_drag(self, px, py, shift):
            """Recompute the mesh from the press-time snapshot (no drift)."""
            g = self._drag
            d = self.doc
            sx, sy, _box, _b = self._scale()
            dz = (px - g["px"]) / sx
            dr = -(py - g["py"]) / sy
            kind = g["kind"]
            i, j = g["i"], g["j"]

            if kind == "node":
                if shift:
                    # lock to the dominant axis
                    if abs(dz) * sx >= abs(dr) * sy:
                        dr = 0.0
                    else:
                        dz = 0.0
                group = g.get("group") or [(i, j)]
                for (ii, jj) in group:
                    d.set_node(ii, jj, g["base_z"][ii][jj] + dz,
                               g["base_r"][ii][jj] + dr)
                g["moved"] = bool(dz or dr)
                return

            # Only the line being dragged is rewritten; every other cell keeps
            # its original text (and its original byte layout on save).
            if kind in ("col", "both"):
                for ii in range(d.n_rows):
                    d.set_z(ii, j, g["base_z"][ii][j] + dz)
            if kind in ("row", "both"):
                for jj in range(d.n_cols):
                    d.set_r(i, jj, g["base_r"][i][jj] + dr)
            g["moved"] = bool(dz or dr)

        def mouseMoveEvent(self, ev):
            px, py = ev.position().x(), ev.position().y()
            if self._pan is not None:
                ox, oy, c0 = self._pan
                sx, sy, _box, _b = self._scale()
                self.center = (c0[0] - (px - ox) / sx, c0[1] + (py - oy) / sy)
                self.update()
                return
            if self._drag is None:
                if self.doc is not None and self.drag_mode == "comp":
                    # 컴포넌트 경계 모드: 사각형 테두리만 집는다
                    ce = self._comp_edge_at(px, py)
                    if ce != self._hover_comp:
                        self._hover_comp = ce
                        self._hover = None
                        if ce is None:
                            self.setCursor(Qt.CursorShape.ArrowCursor)
                        elif ce[1] == "col":
                            self.setCursor(Qt.CursorShape.SizeHorCursor)
                        else:
                            self.setCursor(Qt.CursorShape.SizeVerCursor)
                        self.update()
                    return
                if self.doc is not None:
                    hit = self._pick(px, py)
                    if hit != self._hover:
                        self._hover = hit
                        if hit is None:
                            self.setCursor(Qt.CursorShape.ArrowCursor)
                        elif hit[0] == "node":
                            self.setCursor(Qt.CursorShape.SizeAllCursor)
                        elif hit[0] == "col":
                            self.setCursor(Qt.CursorShape.SizeHorCursor)
                        else:
                            self.setCursor(Qt.CursorShape.SizeVerCursor)
                        self.update()
                return
            mods = QApplication.keyboardModifiers()
            self._apply_drag(px, py,
                             bool(mods & Qt.KeyboardModifier.ShiftModifier))
            self.nodesDragged.emit()      # right hand numbers follow the mouse
            self.update()

        def _set_zline(self, j, z0, dz):
            """Shift z line *j* as a whole (every row keeps its own z)."""
            d = self.doc
            base = [d.z(i, j) for i in range(d.n_rows)]
            for i in range(d.n_rows):
                d.set_z(i, j, base[i] + dz)

        def _set_rline(self, i, r0, dr):
            """Shift r line *i* as a whole (every column keeps its own r)."""
            d = self.doc
            base = [d.r(i, j) for j in range(d.n_cols)]
            for j in range(d.n_cols):
                d.set_r(i, j, base[j] + dr)

        def mouseReleaseEvent(self, ev):
            if self._pan is not None:
                self._pan = None
                self.setCursor(Qt.CursorShape.ArrowCursor)
                return
            if self._drag is not None:
                moved = self._drag.get("moved")
                self._drag = None
                self.setCursor(Qt.CursorShape.ArrowCursor)
                if not moved:
                    # a plain click only selects the node, so drop the undo
                    # entry that dragStarted pushed
                    self.dragCancelled.emit()
                self.nodesChanged.emit()

        def wheelEvent(self, ev):
            delta = ev.angleDelta().y()
            if not delta:
                return
            before = self.to_data(ev.position().x(), ev.position().y())
            self.zoom *= 1.15 if delta > 0 else 1.0 / 1.15
            self.zoom = max(0.05, min(60.0, self.zoom))
            after = self.to_data(ev.position().x(), ev.position().y())
            c = self._center_point()
            self.center = (c[0] + (before[0] - after[0]),
                           c[1] + (before[1] - after[1]))
            self.update()

        def keyPressEvent(self, ev):
            if self.doc is None:
                return
            i, j = self.sel
            step = 0.1
            mods = QApplication.keyboardModifiers()
            if mods & Qt.KeyboardModifier.ShiftModifier:
                step = 1.0
            dz = dr = 0.0
            k = ev.key()
            if k == Qt.Key.Key_Left:
                dz = -step
            elif k == Qt.Key.Key_Right:
                dz = step
            elif k == Qt.Key.Key_Up:
                dr = step
            elif k == Qt.Key.Key_Down:
                dr = -step
            elif k == Qt.Key.Key_A and (mods & Qt.KeyboardModifier.ControlModifier):
                self.select_all()
                self.nodesChanged.emit()
                return
            elif k == Qt.Key.Key_Escape:
                self.clear_selection()
                self.nodesChanged.emit()
                return
            else:
                super().keyPressEvent(ev)
                return
            self.dragStarted.emit()
            sel = self.selected() or [(i, j)]
            if self.drag_mode == "node" or len(sel) > 1:
                for (ii, jj) in sel:
                    z, r = self.doc.node(ii, jj)
                    self.doc.set_node(ii, jj, z + dz, r + dr)
            else:
                if dz:
                    self._set_zline(j, 0.0, dz)
                if dr:
                    self._set_rline(i, 0.0, dr)
            self.nodesChanged.emit()
            self.update()

        # -- painting ------------------------------------------------------
        def paintEvent(self, ev):
            p = QPainter(self)
            p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            self._draw(p)
            p.end()

        def render_pixmap(self, width=1700, height=900):
            """Paint the mesh into a detached image of the requested size.

            The widget's own geometry is left untouched, so the exported picture
            can be much larger than the on-screen canvas.
            """
            w = max(320, int(width))
            h = max(240, int(height))
            img = QImage(w, h, QImage.Format.Format_ARGB32_Premultiplied)
            img.fill(QColor(PAL["bg"]))
            old = getattr(self, "_paint_size", None)
            self._paint_size = (w, h)
            try:
                p = QPainter(img)
                p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
                self._draw(p)
                p.end()
            finally:
                self._paint_size = old
            return QPixmap.fromImage(img)

        def save_mesh_png(self, path, width=1700, height=900):
            """Write the mesh drawing to ``path`` as PNG. True on success."""
            return bool(self.render_pixmap(width, height).save(path, "PNG"))

        def _draw(self, p):
            w, h = self._size()
            area = QRectF(0.0, 0.0, float(w), float(h))
            p.fillRect(area, QColor(PAL["bg"]))
            if self.doc is None:
                p.setPen(QColor(PAL["dim"]))
                p.drawText(area, Qt.AlignmentFlag.AlignCenter,
                           "메쉬 .dat 파일을 열거나 새로 만드세요")
                return

            d = self.doc
            box = self._plot_rect()
            sx, sy, _b, bounds = self._scale()
            z0, z1, r0, r1 = bounds

            base = QFont("DejaVu Sans Mono")
            base.setStyleHint(QFont.StyleHint.TypeWriter)
            base.setPixelSize(max(7, min(12, int(h) // 46)))
            small = QFont(base)
            small.setPixelSize(max(6, int(round(base.pixelSize() * 0.86))))
            p.setFont(small)

            # axis cross
            p.setPen(QPen(QColor(PAL["axis"]), 1.0, Qt.PenStyle.DashLine))
            if z0 <= 0.0 <= z1:
                x = self.to_px(0.0, 0.0).x()
                p.drawLine(QPointF(x, box.top()), QPointF(x, box.bottom()))
            if r0 <= 0.0 <= r1:
                y = self.to_px(0.0, 0.0).y()
                p.drawLine(QPointF(box.left(), y), QPointF(box.right(), y))

            # component rectangles (node index space -> data space)
            # A rectangle is picked by the *mesh line* it lies on, so the edge
            # under the cursor (or being dragged) is drawn on top in orange.
            post_of = {}
            for k, entry in enumerate(d.post):
                if entry[0] == "row":
                    post_of[id(entry[1])] = k
            hl = self._hover_comp
            if self._drag is not None and self._drag.get("comp") is not None:
                hl = (self._drag["comp"], self._drag["kind"],
                      self._drag["j"] if self._drag["kind"] == "col"
                      else self._drag["i"])
            p.setBrush(QBrush(QColor(PAL["comp"])))
            p.setPen(QPen(QColor(PAL["comp_edge"]), 1.0))
            edges = []
            for sec in d.sections:
                for row in sec.rows:
                    ja, jb = row.as_int(0), row.as_int(1)
                    ia, ib = row.as_int(2), row.as_int(3)
                    j1 = self._col_pos(ja)
                    j2 = self._col_pos(jb)
                    i1 = self._row_pos(ia)
                    i2 = self._row_pos(ib)
                    if None in (j1, j2, i1, i2):
                        continue
                    za, zb = d.z(i1, j1), d.z(i2, j2)
                    ra, rb = d.r(i1, j1), d.r(i2, j2)
                    pa = self.to_px(min(za, zb), max(ra, rb))
                    pb = self.to_px(max(za, zb), min(ra, rb))
                    p.drawRect(QRectF(pa, pb).normalized())
                    if hl is not None and post_of.get(id(row)) == hl[0]:
                        edges.append((row, i1, i2, j1, j2, hl[1], hl[2]))
            for (row, i1, i2, j1, j2, kind, idx) in edges:
                pen = QPen(QColor(PAL["sel"]), 2.4)
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                if kind == "col":
                    jj = j1 if self._col_pos(row.as_int(0)) == idx else j2
                    pts = [self.to_px(d.z(ii, jj), d.r(ii, jj))
                           for ii in range(min(i1, i2), max(i1, i2) + 1)]
                else:
                    ii = i1 if self._row_pos(row.as_int(2)) == idx else i2
                    pts = [self.to_px(d.z(ii, jj), d.r(ii, jj))
                           for jj in range(min(j1, j2), max(j1, j2) + 1)]
                if len(pts) >= 2:
                    p.drawPolyline(QPolygonF(pts))

            # mesh lines
            p.setBrush(Qt.BrushStyle.NoBrush)
            hover_col = self._hover[1] if (self._hover
                                           and self._hover[0] == "col") else None
            hover_row = self._hover[1] if (self._hover
                                           and self._hover[0] == "row") else None
            drag = self._drag
            drag_col = drag["j"] if (drag and drag["kind"] in ("col", "both")) else None
            drag_row = drag["i"] if (drag and drag["kind"] in ("row", "both")) else None
            for j in range(d.n_cols):
                poly = [self.to_px(d.z(i, j), d.r(i, j)) for i in range(d.n_rows)]
                if j == drag_col:
                    pen = QPen(QColor(PAL["sel"]), 2.2)
                elif j == hover_col:
                    pen = QPen(QColor(PAL["sel"]), 1.8)
                else:
                    pen = QPen(QColor(PAL["grid"]), 1.0)
                p.setPen(pen)
                p.drawPolyline(QPolygonF(poly))
            for i in range(d.n_rows):
                poly = [self.to_px(d.z(i, j), d.r(i, j)) for j in range(d.n_cols)]
                if i == drag_row:
                    pen = QPen(QColor(PAL["sel"]), 2.2)
                elif i == hover_row:
                    pen = QPen(QColor(PAL["sel"]), 1.8)
                else:
                    pen = QPen(QColor(PAL["grid"]), 1.0)
                p.setPen(pen)
                p.drawPolyline(QPolygonF(poly))

            # nodes
            hover_node = (self._hover[1], self._hover[2]) \
                if (self._hover and self._hover[0] == "node") else None
            sel_set = {n for n in self.selection
                       if 0 <= n[0] < d.n_rows and 0 <= n[1] < d.n_cols}

            def _dot(i, j, radius, color):
                pt = self.to_px(d.z(i, j), d.r(i, j))
                p.setBrush(QBrush(QColor(color)))
                p.setPen(QPen(QColor(color), 1.0))
                p.drawEllipse(pt, radius, radius)

            if self.show_nodes:
                if self.only_selected:
                    # 점이 수백 개면 화면이 점으로 덮입니다. 선택한 점만 찍고
                    # 나머지는 숨기되, 집을 수 있도록 커서 밑의 점은 보여 줍니다.
                    for (i, j) in sorted(sel_set):
                        _dot(i, j, 5.0 if (i, j) == self.sel else 4.2,
                             PAL["sel"])
                    if hover_node and hover_node not in sel_set:
                        _dot(hover_node[0], hover_node[1], 4.6, PAL["node"])
                else:
                    for i in range(d.n_rows):
                        for j in range(d.n_cols):
                            if (i, j) in sel_set:
                                _dot(i, j, 5.0 if (i, j) == self.sel else 4.2,
                                     PAL["sel"])
                            elif (i, j) == hover_node:
                                _dot(i, j, 4.6, PAL["sel"])
                            else:
                                _dot(i, j, 3.2, PAL["node"])

            # axis labels
            p.setFont(small)
            p.setPen(QColor(PAL["text"]))
            fm = p.fontMetrics()
            # "z (mm)" goes on the second line under the right end of the axis
            # so it never collides with the tick labels.
            zw = fm.horizontalAdvance("z (mm)")
            p.drawText(QPointF(box.right() - zw,
                               box.bottom() + 2 * fm.height() + 4), "z (mm)")
            p.save()
            p.translate(12.0, box.top() + 4)
            p.rotate(-90)
            p.drawText(QPointF(0, 0), "r (mm)")
            p.restore()
            for k in range(5):
                zv = z0 + (z1 - z0) * k / 4.0
                pt = self.to_px(zv, 0.0)
                t = "%.2f" % zv
                p.drawText(QPointF(pt.x() - fm.horizontalAdvance(t) / 2.0,
                                   box.bottom() + fm.height() + 2), t)
            for k in range(5):
                rv = r0 + (r1 - r0) * k / 4.0
                pt = self.to_px(0.0, rv)
                t = "%.2f" % rv
                p.drawText(QPointF(4.0, pt.y() + 4), t)

            # node index labels for the selected row/column
            if self.show_labels:
                i, j = self.sel
                if i < d.n_rows and j < d.n_cols:
                    z, r = d.node(i, j)
                    pt = self.to_px(z, r)
                    txt = "i=%d  j=%d   z=%.3f  r=%.3f" % (
                        d.row_index(i), d.col_index(j), z, r)
                    p.setPen(QColor(PAL["sel"]))
                    p.drawText(QPointF(pt.x() + 8, pt.y() - 6), txt)

            p.setBrush(Qt.BrushStyle.NoBrush)      # otherwise the border rect
            p.setPen(QPen(QColor("#94a3b8"), 1.0))  # floods the whole canvas
            p.drawRect(box)
            p.setPen(QColor(PAL["dim"]))
            p.drawText(QPointF(box.left(), box.top() - 8),
                       "%d z lines x %d r lines   zoom %.2fx   drag: %s"
                       % (d.n_cols, d.n_rows, self.zoom, self._mode_text()))

            # drag & drop hint
            if self.drop_hint:
                p.setPen(QPen(QColor(PAL["sel"]), 2.0, Qt.PenStyle.DashLine))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(box.adjusted(2, 2, -2, -2))
                p.setPen(QColor(PAL["sel"]))
                p.setFont(base)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter,
                           "여기에 놓으면 엽니다\n%s" % self.drop_hint)

        def _mode_text(self):
            for k, t in DRAG_MODES:
                if k == self.drag_mode:
                    return t
            return self.drag_mode

        def _col_pos(self, idx):
            d = self.doc
            for j in range(d.n_cols):
                if d.col_index(j) == idx:
                    return j
            if idx <= d.col_index(0):
                return 0
            if idx >= d.col_index(d.n_cols - 1):
                return d.n_cols - 1
            return None

        def _row_pos(self, idx):
            d = self.doc
            for i in range(d.n_rows):
                if d.row_index(i) == idx:
                    return i
            if idx <= d.row_index(0):
                return 0
            if idx >= d.row_index(d.n_rows - 1):
                return d.n_rows - 1
            return None

    class MeshEditorWindow(QMainWindow):
        """The editor window: drag canvas on the left, number grids on the right.

        Every edit is undoable and, most importantly, saving only rewrites the
        values that were actually touched, so the rest of the file keeps the
        byte layout the 2005 solver expects.
        """

        # A .dat was written to disk (absolute path).  The unified studio
        # listens for this so it can drop stale .axb/.pot field caches and
        # re-run the field calculation automatically.
        meshSaved = pyqtSignal(str)

        def __init__(self, path=None, parent=None):
            super().__init__(parent)
            self.doc = None
            self._undo = []
            self._redo = []
            self._block = False
            self._node = (0, 0)
            self._last_dir = os.path.dirname(os.path.abspath(path)) if path else ""
            self.setWindowTitle("OPTICS 메쉬 편집기")
            self.resize(1340, 880)
            self.setAcceptDrops(True)       # .dat 파일을 창에 끌어다 놓으면 열림
            self._build_ui()
            self._update_title()
            if path:
                self.open_file(path)

        # -- construction --------------------------------------------------
        def _build_ui(self):
            self.canvas = MeshCanvas(self)
            self.canvas.nodeSelected.connect(self.on_node_selected)
            self.canvas.nodesChanged.connect(self.on_canvas_changed)
            self.canvas.nodesDragged.connect(self.on_canvas_dragged)
            self.canvas.dragStarted.connect(self.on_drag_started)
            self.canvas.dragCancelled.connect(self.on_drag_cancelled)
            self.canvas.selectionChanged.connect(self.on_selection_changed)

            right = QTabWidget(self)
            right.addTab(self._build_grid_tab(), "값 표")
            right.addTab(self._build_node_tab(), "노드/구조")
            right.addTab(self._build_comp_tab(), "구성요소")
            right.addTab(self._build_raw_tab(), "원본 텍스트")

            split = QSplitter(Qt.Orientation.Horizontal, self)
            split.addWidget(self.canvas)
            split.addWidget(right)
            split.setStretchFactor(0, 3)
            split.setStretchFactor(1, 2)
            split.setSizes([760, 560])
            self.setCentralWidget(split)

            self._build_actions()
            self.statusBar().showMessage(
                "노드를 마우스로 끌거나 표의 숫자를 고치세요. 저장은 파일 메뉴에서.")

        def _build_actions(self):
            tb = QToolBar("주요 기능", self)
            tb.setMovable(True)
            self.addToolBar(tb)

            self.act_open = QAction("열기", self)
            self.act_open.setShortcut("Ctrl+O")
            self.act_open.triggered.connect(lambda: self.open_file())
            self.act_new = QAction("새 메쉬", self)
            self.act_new.setShortcut("Ctrl+N")
            self.act_new.triggered.connect(self.new_from_template)
            self.act_save = QAction("저장", self)
            self.act_save.setShortcut("Ctrl+S")
            self.act_save.triggered.connect(self.save)
            self.act_save_as = QAction("다른 이름으로 저장", self)
            self.act_save_as.setShortcut("Ctrl+Shift+S")
            self.act_save_as.triggered.connect(self.save_as)
            self.act_undo = QAction("실행 취소", self)
            self.act_undo.setShortcut("Ctrl+Z")
            self.act_undo.triggered.connect(self.undo)
            self.act_redo = QAction("다시 실행", self)
            self.act_redo.setShortcut("Ctrl+Y")
            self.act_redo.triggered.connect(self.redo)
            self.act_fit = QAction("화면 맞춤", self)
            self.act_fit.setShortcut("Ctrl+0")
            self.act_fit.triggered.connect(self.fit_view)
            self.act_png = QAction("그림 저장 (PNG)", self)
            self.act_png.setShortcut("Ctrl+Shift+P")
            self.act_png.setToolTip(
                "지금 보이는 메쉬 그림을 PNG 로 저장합니다.\n"
                "화면 크기와 무관하게 크게(기본 1700x900) 저장되므로\n"
                "보고서·발표 자료에 바로 쓸 수 있습니다.")
            self.act_png.triggered.connect(self.save_mesh_image)

            self.act_labels = QAction("값 말풍선", self)
            self.act_labels.setCheckable(True)
            self.act_labels.setChecked(True)
            self.act_labels.toggled.connect(self.toggle_labels)
            self.act_nodes = QAction("노드 표시", self)
            self.act_nodes.setCheckable(True)
            self.act_nodes.setChecked(True)
            self.act_nodes.toggled.connect(self.toggle_nodes)
            self.act_equal = QAction("1:1 비율", self)
            self.act_equal.setCheckable(True)
            self.act_equal.setChecked(True)
            self.act_equal.toggled.connect(self.toggle_equal)
            self.act_only_sel = QAction("선택한 점만", self)
            self.act_only_sel.setCheckable(True)
            self.act_only_sel.setChecked(True)
            self.act_only_sel.setToolTip(
                "켜면 선택한 점만 점으로 표시합니다 (나머지는 숨김).\n"
                "점이 수백 개일 때 화면이 점으로 덮이는 것을 막아 줍니다.\n"
                "끄면 예전처럼 모든 점을 표시합니다.")
            self.act_only_sel.toggled.connect(self.toggle_only_selected)

            for act in (self.act_open, self.act_new, self.act_save,
                        self.act_save_as):
                tb.addAction(act)
            tb.addSeparator()
            for act in (self.act_undo, self.act_redo):
                tb.addAction(act)
            tb.addSeparator()
            tb.addWidget(QLabel(" 드래그: ", self))
            self.cb_mode = QComboBox(self)
            for key, text in DRAG_MODES:
                self.cb_mode.addItem(text, key)
            self.cb_mode.setToolTip(
                "왼쪽 버튼으로 점이나 선을 끌어 메쉬를 옮깁니다.\n"
                "자동: 점을 잡으면 그 점만, 선을 잡으면 그 선 전체가 움직입니다.\n"
                "Shift 를 누르면 z/r 축 하나로 고정됩니다.")
            self.cb_mode.currentIndexChanged.connect(self.on_mode_changed)
            tb.addWidget(self.cb_mode)
            tb.addSeparator()
            tb.addAction(self.act_fit)
            tb.addSeparator()
            for act in (self.act_labels, self.act_nodes, self.act_equal,
                        self.act_only_sel):
                tb.addAction(act)
            tb.addSeparator()
            tb.addAction(self.act_png)

            m = self.menuBar().addMenu("파일")
            for act in (self.act_open, self.act_new):
                m.addAction(act)
            m.addSeparator()
            for act in (self.act_save, self.act_save_as):
                m.addAction(act)
            m.addSeparator()
            m.addAction(self.act_png)
            m.addSeparator()
            act_quit = QAction("끝내기", self)
            act_quit.setShortcut("Ctrl+Q")
            act_quit.triggered.connect(self.close)
            m.addAction(act_quit)

            m = self.menuBar().addMenu("편집")
            m.addAction(self.act_undo)
            m.addAction(self.act_redo)
            m.addSeparator()
            act_valid = QAction("물리 검사 다시 실행", self)
            act_valid.triggered.connect(self.refresh_validity)
            m.addAction(act_valid)

            m = self.menuBar().addMenu("보기")
            for act in (self.act_fit, self.act_labels, self.act_nodes,
                        self.act_equal, self.act_only_sel):
                m.addAction(act)

        # -- drag & drop a .dat onto the window -----------------------------
        @staticmethod
        def _dropped_dat(mime):
            """First local file in the drop whose name looks like a mesh."""
            if mime is None or not mime.hasUrls():
                return None
            found = None
            for url in mime.urls():
                if not url.isLocalFile():
                    continue
                p = url.toLocalFile()
                if not os.path.isfile(p):
                    continue
                if found is None:
                    found = p              # remember any file as a fallback
                if p.lower().endswith(".dat"):
                    return p
            return found

        def dragEnterEvent(self, ev):
            p = self._dropped_dat(ev.mimeData())
            if p:
                ev.acceptProposedAction()
                self.canvas.drop_hint = os.path.basename(p)
                self.canvas.update()
                self.statusBar().showMessage("놓으면 열립니다: %s"
                                             % os.path.basename(p))
            else:
                ev.ignore()

        def dragMoveEvent(self, ev):
            if self._dropped_dat(ev.mimeData()):
                ev.acceptProposedAction()
            else:
                ev.ignore()

        def dragLeaveEvent(self, ev):
            self.canvas.drop_hint = None
            self.canvas.update()
            ev.accept()

        def dropEvent(self, ev):
            self.canvas.drop_hint = None
            self.canvas.update()
            p = self._dropped_dat(ev.mimeData())
            if not p:
                ev.ignore()
                return
            ev.acceptProposedAction()
            if self.doc is not None and self.doc.dirty:
                if not self._confirm_discard():
                    return
            self._load_path(p, drop=True)

        # -- right hand side tabs ------------------------------------------
        def _make_table(self):
            t = QTableWidget(self)
            t.setAlternatingRowColors(True)
            t.horizontalHeader().setSectionResizeMode(
                QHeaderView.ResizeMode.ResizeToContents)
            t.verticalHeader().setSectionResizeMode(
                QHeaderView.ResizeMode.ResizeToContents)
            t.itemChanged.connect(lambda it, tt=t: self.on_cell_changed(tt, it))
            t.itemSelectionChanged.connect(lambda tt=t: self.on_table_selection(tt))
            return t

        def _build_grid_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            self.grid_tabs = QTabWidget(w)
            self.tbl_z = self._make_table()
            self.tbl_r = self._make_table()
            self.grid_tabs.addTab(self.tbl_z, "z 좌표 (mm)")
            self.grid_tabs.addTab(self.tbl_r, "r 좌표 (mm)")
            lay.addWidget(self.grid_tabs)
            hint = QLabel(
                "각 칸을 두 번 누르면 숫자를 직접 고칠 수 있습니다.  "
                "맨 윗줄 / 맨 왼쪽 열의 숫자는 메쉬선 노드 번호입니다.",
                w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        def _build_node_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)

            gb = QGroupBox("선택한 노드", w)
            form = QFormLayout(gb)
            self.sp_i = QSpinBox(gb)
            self.sp_i.setRange(1, 1)
            self.sp_j = QSpinBox(gb)
            self.sp_j.setRange(1, 1)
            self.lb_rowid = QLabel("-", gb)
            self.lb_colid = QLabel("-", gb)
            self.sp_z = QDoubleSpinBox(gb)
            self.sp_z.setDecimals(3)
            self.sp_z.setRange(-1.0e4, 1.0e4)
            self.sp_z.setSingleStep(0.1)
            self.sp_z.setSuffix(" mm")
            self.sp_r = QDoubleSpinBox(gb)
            self.sp_r.setDecimals(3)
            self.sp_r.setRange(-1.0e4, 1.0e4)
            self.sp_r.setSingleStep(0.1)
            self.sp_r.setSuffix(" mm")
            form.addRow("행 i (r 선)", self.sp_i)
            form.addRow("열 j (z 선)", self.sp_j)
            form.addRow("행 노드 번호", self.lb_rowid)
            form.addRow("열 노드 번호", self.lb_colid)
            form.addRow("z 좌표", self.sp_z)
            form.addRow("r 좌표", self.sp_r)
            row = QHBoxLayout()
            self.btn_apply = QPushButton("이 노드 값 적용", gb)
            self.btn_apply.setDefault(True)
            self.btn_apply.clicked.connect(self.apply_node)
            self.btn_rename = QPushButton("노드 번호 바꾸기", gb)
            self.btn_rename.clicked.connect(self.rename_nodes)
            row.addWidget(self.btn_apply)
            row.addWidget(self.btn_rename)
            form.addRow(row)
            lay.addWidget(gb)

            gb2 = QGroupBox("메쉬 구조", w)
            v2 = QVBoxLayout(gb2)
            row2 = QHBoxLayout()
            self.btn_row_add = QPushButton("행 추가 (위/아래 사이)", gb2)
            self.btn_row_add.clicked.connect(self.insert_row)
            self.btn_row_del = QPushButton("행 삭제", gb2)
            self.btn_row_del.clicked.connect(self.delete_row)
            row2.addWidget(self.btn_row_add)
            row2.addWidget(self.btn_row_del)
            v2.addLayout(row2)
            row3 = QHBoxLayout()
            self.btn_col_add = QPushButton("열 추가 (좌/우 사이)", gb2)
            self.btn_col_add.clicked.connect(self.insert_col)
            self.btn_col_del = QPushButton("열 삭제", gb2)
            self.btn_col_del.clicked.connect(self.delete_col)
            row3.addWidget(self.btn_col_add)
            row3.addWidget(self.btn_col_del)
            v2.addLayout(row3)
            note = QLabel(
                "새 메쉬선은 이웃한 두 선의 중간값으로 만들어지고, 노드 번호는 "
                "(a+b)/2 의 정수가 됩니다.  두 선의 번호 차가 2 이상이어야 합니다.", gb2)
            note.setWordWrap(True)
            v2.addWidget(note)
            lay.addWidget(gb2)

            gb_batch = QGroupBox("선택한 점 일괄 이동", w)
            v4 = QVBoxLayout(gb_batch)
            self.lb_selinfo = QLabel("선택: 1개", gb_batch)
            v4.addWidget(self.lb_selinfo)

            rowb1 = QHBoxLayout()
            rowb1.addWidget(QLabel("Δz", gb_batch))
            self.sp_dz = QDoubleSpinBox(gb_batch)
            self.sp_dz.setDecimals(3)
            self.sp_dz.setRange(-1.0e4, 1.0e4)
            self.sp_dz.setSingleStep(1.0)
            self.sp_dz.setSuffix(" mm")
            self.sp_dz.setValue(0.0)
            rowb1.addWidget(self.sp_dz)
            rowb1.addWidget(QLabel("Δr", gb_batch))
            self.sp_dr = QDoubleSpinBox(gb_batch)
            self.sp_dr.setDecimals(3)
            self.sp_dr.setRange(-1.0e4, 1.0e4)
            self.sp_dr.setSingleStep(1.0)
            self.sp_dr.setSuffix(" mm")
            self.sp_dr.setValue(0.0)
            rowb1.addWidget(self.sp_dr)
            v4.addLayout(rowb1)

            rowb2 = QHBoxLayout()
            self.btn_dz_p1 = QPushButton("z +1", gb_batch)
            self.btn_dz_m1 = QPushButton("z -1", gb_batch)
            self.btn_dr_p1 = QPushButton("r +1", gb_batch)
            self.btn_dr_m1 = QPushButton("r -1", gb_batch)
            self.btn_dz_p1.clicked.connect(lambda: self.nudge_selection(1.0, 0.0))
            self.btn_dz_m1.clicked.connect(lambda: self.nudge_selection(-1.0, 0.0))
            self.btn_dr_p1.clicked.connect(lambda: self.nudge_selection(0.0, 1.0))
            self.btn_dr_m1.clicked.connect(lambda: self.nudge_selection(0.0, -1.0))
            for b in (self.btn_dz_p1, self.btn_dz_m1,
                      self.btn_dr_p1, self.btn_dr_m1):
                rowb2.addWidget(b)
            v4.addLayout(rowb2)

            rowb3 = QHBoxLayout()
            self.btn_batch_apply = QPushButton("Δz / Δr 만큼 이동", gb_batch)
            self.btn_batch_apply.clicked.connect(
                lambda: self.nudge_selection(self.sp_dz.value(),
                                             self.sp_dr.value()))
            rowb3.addWidget(self.btn_batch_apply)
            v4.addLayout(rowb3)

            rowb4 = QHBoxLayout()
            self.btn_sel_all = QPushButton("전체 선택", gb_batch)
            self.btn_sel_all.clicked.connect(self.select_all_nodes)
            self.btn_sel_none = QPushButton("선택 해제", gb_batch)
            self.btn_sel_none.clicked.connect(self.select_no_nodes)
            self.btn_sel_rect = QPushButton("사각형 선택", gb_batch)
            self.btn_sel_rect.clicked.connect(self.select_rect_hint)
            for b in (self.btn_sel_all, self.btn_sel_none, self.btn_sel_rect):
                rowb4.addWidget(b)
            v4.addLayout(rowb4)

            note_b = QLabel(
                "캔버스에서 점을 Ctrl+클릭으로 추가/해제, Shift+클릭으로 사각형 "
                "범위 선택, Ctrl+A 전체 선택, Esc 해제입니다.\n"
                "표에서도 여러 칸을 끌어 선택하면 그 점들이 함께 선택됩니다.",
                gb_batch)
            note_b.setWordWrap(True)
            v4.addWidget(note_b)
            lay.addWidget(gb_batch)

            gb3 = QGroupBox("물리 검사", w)
            v3 = QVBoxLayout(gb3)
            self.val_view = QPlainTextEdit(gb3)
            self.val_view.setReadOnly(True)
            self.val_view.setMaximumHeight(130)
            v3.addWidget(self.val_view)
            lay.addWidget(gb3)
            lay.addStretch(1)
            return w

        def _build_comp_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            self.tbl_comp = QTableWidget(self)
            self.tbl_comp.setColumnCount(6)
            self.tbl_comp.setHorizontalHeaderLabels(
                ["블록", "열 시작", "열 끝", "행 시작", "행 끝", "값(par)"])
            self.tbl_comp.setAlternatingRowColors(True)
            self.tbl_comp.horizontalHeader().setSectionResizeMode(
                QHeaderView.ResizeMode.ResizeToContents)
            self.tbl_comp.itemChanged.connect(self.on_comp_changed)
            self.tbl_comp.itemSelectionChanged.connect(self.on_comp_selected)
            lay.addWidget(self.tbl_comp)

            row = QHBoxLayout()
            self.bt_comp_add = QPushButton("행 추가", w)
            self.bt_comp_add.setToolTip(
                "선택한 행과 같은 블록에 구성요소 사각형을 하나 더 만듭니다.\n"
                "새 행은 선택한 행의 번호를 그대로 복사하므로, 만든 뒤\n"
                "열/행 시작·끝 값을 고쳐 원하는 영역을 지정하세요.")
            self.bt_comp_add.clicked.connect(self.add_comp_row)
            self.bt_comp_del = QPushButton("행 삭제", w)
            self.bt_comp_del.setToolTip(
                "선택한 구성요소 사각형을 삭제합니다 (실행 취소 가능).")
            self.bt_comp_del.clicked.connect(self.del_comp_row)
            row.addWidget(self.bt_comp_add)
            row.addWidget(self.bt_comp_del)
            row.addStretch(1)
            lay.addLayout(row)

            hint = QLabel(
                "구성요소(폴피스/코일) 사각형을 노드 번호로 지정합니다.\n"
                "· 블록 1 = 폴피스(polepiece), 블록 2 = 코일(coil) 영역입니다.\n"
                "· 값(par): 폴피스는 투자율 상수(보통 1000), 코일은 전류값(예 27, 33)이며\n"
                "  코일 값의 부호가 자계 방향을 정합니다.\n"
                "· 사각형은 격자 노드를 '이름'으로 가리키므로, 왼쪽 그림에서 그 노드를\n"
                "  드래그하면 사각형도 같이 따라 움직입니다.", w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        def _build_raw_tab(self):
            w = QWidget(self)
            lay = QVBoxLayout(w)
            self.raw_view = QPlainTextEdit(w)
            self.raw_view.setReadOnly(True)
            f = QFont("DejaVu Sans Mono")
            f.setStyleHint(QFont.StyleHint.TypeWriter)
            self.raw_view.setFont(f)
            lay.addWidget(self.raw_view)
            hint = QLabel(
                "저장될 파일의 내용입니다.  손대지 않은 줄은 원본 바이트 그대로 "
                "남습니다.", w)
            hint.setWordWrap(True)
            lay.addWidget(hint)
            return w

        # -- document plumbing ---------------------------------------------
        def _update_title(self):
            name = os.path.basename(self.doc.path) if (self.doc and self.doc.path) \
                else "제목 없음"
            mark = " *" if (self.doc and self.doc.dirty) else ""
            self.setWindowTitle("OPTICS 메쉬 편집기 - %s%s" % (name, mark))

        def push_undo(self, label=""):
            if self.doc is None or self._block:
                return
            snap = self.doc.snapshot()
            if self._undo and self._undo[-1][1] == snap:
                return
            self._undo.append((label, snap))
            if len(self._undo) > 120:
                self._undo.pop(0)
            self._redo = []

        def undo(self):
            if not self._undo or self.doc is None:
                return
            label, snap = self._undo.pop()
            self._redo.append((label, self.doc.snapshot()))
            self.doc.restore(snap)
            self.refresh_all()
            self.statusBar().showMessage("실행 취소: %s" % (label or "편집"))

        def redo(self):
            if not self._redo or self.doc is None:
                return
            label, snap = self._redo.pop()
            self._undo.append((label, self.doc.snapshot()))
            self.doc.restore(snap)
            self.refresh_all()
            self.statusBar().showMessage("다시 실행: %s" % (label or "편집"))

        def open_file(self, path=None):
            if self.doc is not None and self.doc.dirty:
                if not self._confirm_discard():
                    return
            if not path:
                path, _ = QFileDialog.getOpenFileName(
                    self, "메쉬 .dat 열기", self._last_dir,
                    "OPTICS 메쉬 (*.dat);;모든 파일 (*)")
            if not path:
                return
            self._load_path(path)

        def _load_path(self, path, drop=False):
            """Load *path*; shared by the Open dialog and drag & drop."""
            try:
                doc = MeshDoc.load(path)
            except Exception as exc:
                QMessageBox.critical(
                    self, "열기 실패",
                    "%s\n\n%s\n\n메쉬 .dat 파일이 맞는지 확인하세요." % (path, exc))
                return False
            self._last_dir = os.path.dirname(os.path.abspath(path))
            self._undo = []
            self._redo = []
            self.doc = doc
            self.canvas.set_doc(doc)
            self._node = (0, 0)
            self._sync_spin_ranges()
            self.refresh_all()
            self.statusBar().showMessage(
                "%s: %s   (%d z선 x %d r선, 블록 %d개)"
                % ("끌어다 놓음" if drop else "열었습니다",
                   os.path.basename(path), doc.n_cols, doc.n_rows,
                   len(doc.sections)))
            return True

        def new_from_template(self):
            keys = list(TEMPLATES.keys())
            names = [TEMPLATES[k][0] for k in keys]
            dlg = QDialog(self)
            dlg.setWindowTitle("새 메쉬 만들기")
            v = QVBoxLayout(dlg)
            v.addWidget(QLabel("처음 만들 메쉬 종류를 고르세요:", dlg))
            cb = QComboBox(dlg)
            cb.addItems(names)
            v.addWidget(cb)
            form = QFormLayout()
            sp0 = QDoubleSpinBox(dlg)
            sp0.setRange(-1.0e4, 0.0)
            sp0.setValue(-60.0)
            sp0.setSuffix(" mm")
            sp1 = QDoubleSpinBox(dlg)
            sp1.setRange(0.0, 1.0e4)
            sp1.setValue(60.0)
            sp1.setSuffix(" mm")
            spr = QDoubleSpinBox(dlg)
            spr.setRange(0.1, 1.0e4)
            spr.setValue(40.0)
            spr.setSuffix(" mm")
            form.addRow("z 시작", sp0)
            form.addRow("z 끝", sp1)
            form.addRow("최대 반경 r", spr)
            v.addLayout(form)
            bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok |
                                  QDialogButtonBox.StandardButton.Cancel, dlg)
            bb.accepted.connect(dlg.accept)
            bb.rejected.connect(dlg.reject)
            v.addWidget(bb)
            if dlg.exec() != QDialog.DialogCode.Accepted:
                return
            key = keys[cb.currentIndex()]
            text = TEMPLATES[key][1](sp0.value(), sp1.value(), spr.value())
            doc = MeshDoc()
            doc.newline = "\r\n"
            doc.trailing_nl = False
            doc.parse(text.split("\r\n"))
            doc.path = None
            doc.dirty = True
            self.doc = doc
            self._undo = []
            self._redo = []
            self.canvas.set_doc(doc)
            self._node = (0, 0)
            self._sync_spin_ranges()
            self.refresh_all()
            self.statusBar().showMessage(
                "새 메쉬를 만들었습니다 (%s). 저장하면 .dat 파일이 됩니다."
                % TEMPLATES[key][0])

        def save_mesh_image(self, path=None):
            """Save the mesh drawing as a PNG the user can open or print."""
            if self.doc is None:
                QMessageBox.information(self, "그림 저장",
                                        "먼저 메쉬 .dat 파일을 여세요.")
                return None
            if not path:
                if self.doc.path:
                    base = os.path.splitext(os.path.basename(self.doc.path))[0]
                else:
                    base = "mesh"
                start = os.path.join(self._last_dir or ".", base + ".png")
                path, _ = QFileDialog.getSaveFileName(
                    self, "메쉬 그림 저장", start,
                    "PNG 그림 (*.png);;모든 파일 (*)")
                if not path:
                    return None
                if not os.path.splitext(path)[1]:
                    path += ".png"
            if not self.canvas.save_mesh_png(path):
                QMessageBox.critical(self, "그림 저장 실패",
                                     "PNG 를 쓰지 못했습니다:\n%s" % path)
                return None
            self.statusBar().showMessage("그림 저장 완료: %s" % path)
            return path

        def save(self):
            if self.doc is None:
                return False
            if not self.doc.path:
                return self.save_as()
            return self._do_save(self.doc.path)

        def save_as(self):
            if self.doc is None:
                return False
            start = self.doc.path or os.path.join(self._last_dir or ".",
                                                  "new_mesh.dat")
            path, _ = QFileDialog.getSaveFileName(
                self, "메쉬 .dat 저장", start, "OPTICS 메쉬 (*.dat);;모든 파일 (*)")
            if not path:
                return False
            if not os.path.splitext(path)[1]:
                path += ".dat"
            return self._do_save(path)

        def _do_save(self, path):
            msgs = self.doc.validate()
            if msgs:
                txt = "\n".join("  - " + m for m in msgs[:12])
                if len(msgs) > 12:
                    txt += "\n  ... 외 %d 건" % (len(msgs) - 12)
                r = QMessageBox.question(
                    self, "물리 검사 경고",
                    "아래 항목이 물리적으로 이상합니다.\n\n%s\n\n그래도 저장할까요?"
                    % txt,
                    QMessageBox.StandardButton.Save |
                    QMessageBox.StandardButton.Cancel,
                    QMessageBox.StandardButton.Save)
                if r != QMessageBox.StandardButton.Save:
                    return False
            try:
                self.doc.save(path)
            except Exception as exc:
                QMessageBox.critical(self, "저장 실패", "%s\n\n%s" % (path, exc))
                return False
            self._last_dir = os.path.dirname(os.path.abspath(path))
            self._update_title()
            self.refresh_validity()
            self.refresh_raw()
            self.statusBar().showMessage(
                "저장 완료: %s  (md5 %s)" % (path, self.doc.md5()))
            # 알린다: 통합 창은 이 신호로 낡은 .axb/.pot 를 지우고 다시 계산한다.
            self.meshSaved.emit(os.path.abspath(path))
            return True

        def _confirm_discard(self):
            r = QMessageBox.question(
                self, "저장하지 않은 변경",
                "저장하지 않은 변경이 있습니다. 버릴까요?",
                QMessageBox.StandardButton.Discard |
                QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel)
            return r == QMessageBox.StandardButton.Discard

        def closeEvent(self, ev):
            if self.doc is not None and self.doc.dirty:
                if not self._confirm_discard():
                    ev.ignore()
                    return
            ev.accept()

        # -- view helpers ---------------------------------------------------
        def fit_view(self):
            self.canvas.fit()

        def toggle_labels(self, on):
            self.canvas.show_labels = bool(on)
            self.canvas.update()

        def toggle_nodes(self, on):
            self.canvas.show_nodes = bool(on)
            self.canvas.update()

        def toggle_equal(self, on):
            self.canvas.equal_scale = bool(on)
            self.canvas.update()

        def toggle_only_selected(self, on):
            self.canvas.only_selected = bool(on)
            self.canvas.update()
            self.statusBar().showMessage(
                "선택한 점만 표시: %s" % ("켜짐" if on else "꺼짐 (모든 점 표시)"))

        def on_mode_changed(self, idx):
            mode = self.cb_mode.itemData(idx) or "auto"
            self.canvas.set_drag_mode(mode)
            self.statusBar().showMessage("드래그 모드: %s" % self.cb_mode.currentText())
            self.canvas.update()

        # -- refreshing -----------------------------------------------------
        def refresh_all(self):
            self._sync_spin_ranges()
            self.fill_tables()
            self.fill_comp_table()
            self.refresh_validity()
            self.refresh_raw()
            self._update_title()
            self._update_selinfo()
            self.canvas.update()

        def _sync_spin_ranges(self):
            d = self.doc
            if d is None:
                for sp in (self.sp_i, self.sp_j):
                    sp.setRange(1, 1)
                return
            self.sp_i.setRange(1, d.n_rows)
            self.sp_j.setRange(1, d.n_cols)
            i = min(max(self._node[0] + 1, 1), d.n_rows)
            j = min(max(self._node[1] + 1, 1), d.n_cols)
            self._block = True
            self.sp_i.setValue(i)
            self.sp_j.setValue(j)
            self._block = False
            self._show_node_in_spins(i - 1, j - 1)

        def _show_node_in_spins(self, i, j):
            d = self.doc
            if d is None:
                return
            self._block = True
            self.sp_z.setValue(d.z(i, j))
            self.sp_r.setValue(d.r(i, j))
            self.lb_rowid.setText(str(d.row_index(i)))
            self.lb_colid.setText(str(d.col_index(j)))
            self._block = False

        def fill_tables(self):
            d = self.doc
            self._block = True
            try:
                for tbl, getter in ((self.tbl_z, d.z if d else None),
                                    (self.tbl_r, d.r if d else None)):
                    if d is None or getter is None:
                        tbl.clear()
                        tbl.setRowCount(0)
                        tbl.setColumnCount(0)
                        continue
                    tbl.setRowCount(d.n_rows + 1)
                    tbl.setColumnCount(d.n_cols + 1)
                    tbl.setHorizontalHeaderItem(
                        0, QTableWidgetItem("IDX"))
                    tbl.setVerticalHeaderItem(0, QTableWidgetItem("IDX"))
                    for j in range(d.n_cols):
                        tbl.setHorizontalHeaderItem(
                            j + 1, QTableWidgetItem("%d" % d.col_index(j)))
                    for i in range(d.n_rows):
                        tbl.setVerticalHeaderItem(
                            i + 1, QTableWidgetItem("%d" % d.row_index(i)))
                    head = QTableWidgetItem("IDX")
                    head.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    tbl.setItem(0, 0, head)
                    for j in range(d.n_cols):
                        it = QTableWidgetItem("%d" % d.col_index(j))
                        it.setForeground(QBrush(QColor(PAL["dim"])))
                        tbl.setItem(0, j + 1, it)
                    for i in range(d.n_rows):
                        it = QTableWidgetItem("%d" % d.row_index(i))
                        it.setForeground(QBrush(QColor(PAL["dim"])))
                        tbl.setItem(i + 1, 0, it)
                    for i in range(d.n_rows):
                        for j in range(d.n_cols):
                            it = QTableWidgetItem(
                                "%.3f" % getter(i, j))
                            it.setTextAlignment(
                                Qt.AlignmentFlag.AlignRight |
                                Qt.AlignmentFlag.AlignVCenter)
                            tbl.setItem(i + 1, j + 1, it)
                    # highlight every selected node
                    nodes = set(self.selection_nodes())
                    for (i, j) in nodes:
                        sel = tbl.item(i + 1, j + 1)
                        if sel is not None:
                            sel.setBackground(QBrush(QColor("#fde68a")))
            finally:
                self._block = False

        def fill_comp_table(self):
            d = self.doc
            self._block = True
            try:
                self.tbl_comp.clearContents()
                if d is None:
                    self.tbl_comp.setRowCount(0)
                    return
                rows = []
                for si, sec in enumerate(d.sections):
                    for row in sec.rows:
                        rows.append((si, row))
                self.tbl_comp.setRowCount(len(rows))
                for n, (si, row) in enumerate(rows):
                    it = QTableWidgetItem("블록 %d" % (si + 1))
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    self.tbl_comp.setItem(n, 0, it)
                    for k in range(4):
                        it = QTableWidgetItem(str(row.as_int(k)))
                        it.setTextAlignment(Qt.AlignmentFlag.AlignRight |
                                            Qt.AlignmentFlag.AlignVCenter)
                        self.tbl_comp.setItem(n, k + 1, it)
                    par = row.cells[4] if len(row) > 4 else "1"
                    it = QTableWidgetItem(par)
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight |
                                        Qt.AlignmentFlag.AlignVCenter)
                    self.tbl_comp.setItem(n, 5, it)
            finally:
                self._block = False

        def refresh_validity(self):
            d = self.doc
            if d is None:
                self.val_view.setPlainText("메쉬를 열거나 새로 만드세요.")
                return
            msgs = d.validate()
            extra = [n for n in d.notes if n]
            z0, z1, r0, r1 = d.bbox()
            lines = ["z: %d 선  (%.2f .. %.2f mm)" % (d.n_cols, z0, z1),
                     "r: %d 선  (%.2f .. %.2f mm)" % (d.n_rows, r0, r1),
                     ""]
            if msgs:
                lines.append("경고 %d 건:" % len(msgs))
                lines += ["  - " + m for m in msgs[:20]]
                if len(msgs) > 20:
                    lines.append("  ... 외 %d 건" % (len(msgs) - 20))
            else:
                lines.append("물리 검사 통과 (z 증가, r 단조, 구성요소 범위 정상)")
            if extra:
                lines.append("")
                lines.append("참고:")
                lines += ["  - " + m for m in extra[:8]]
            self.val_view.setPlainText("\n".join(lines))

        def refresh_raw(self):
            d = self.doc
            if d is None:
                self.raw_view.setPlainText("")
                return
            text = d.to_text()
            self.raw_view.setPlainText(text.replace("\r\n", "\n"))

        # -- table edits ----------------------------------------------------
        def on_cell_changed(self, tbl, item):
            d = self.doc
            if d is None or self._block or item is None:
                return
            r, c = item.row(), item.column()
            which = "z" if tbl is self.tbl_z else "r"
            txt = item.text().strip()
            if r == 0 and c == 0:
                return
            self.push_undo("%s 표 셀 수정" % which)
            try:
                if r == 0:                      # z-line node number
                    d.set_col_index(c - 1, int(float(txt)))
                elif c == 0:                    # r-line node number
                    d.set_row_index(r - 1, int(float(txt)))
                else:                           # coordinate
                    val = float(txt)
                    if which == "z":
                        d.set_z(r - 1, c - 1, val)
                    else:
                        d.set_r(r - 1, c - 1, val)
            except ValueError:
                QMessageBox.warning(self, "숫자 오류",
                                    "%r 은(는) 숫자가 아닙니다." % txt)
                self.refresh_all()
                return
            self._node = (max(0, r - 1), max(0, c - 1))
            # Rebuilding the table from inside itemChanged would delete the
            # very QTableWidgetItem Qt is still holding, so defer one event
            # loop turn.
            QTimer.singleShot(0, self.refresh_all)
            self.statusBar().showMessage("수정: %s[%d,%d] = %s"
                                         % (which, r, c, txt))

        def on_table_selection(self, tbl):
            if self._block or self.doc is None:
                return
            items = tbl.selectedItems()
            if not items:
                return
            d = self.doc
            # 표에서 여러 칸을 끌어 선택하면 그 점들이 캔버스에서도 함께 선택된다.
            nodes = set()
            for it in items:
                if it.row() < 1 or it.column() < 1:
                    continue                  # 머리글(노드 번호) 칸 무시
                i = min(max(it.row() - 1, 0), d.n_rows - 1)
                j = min(max(it.column() - 1, 0), d.n_cols - 1)
                nodes.add((i, j))
            if not nodes:
                it = items[0]
                i = min(max(it.row() - 1, 0), d.n_rows - 1)
                j = min(max(it.column() - 1, 0), d.n_cols - 1)
                nodes = {(i, j)}
            self._block = True
            try:
                self.canvas.set_selection(nodes)
            finally:
                self._block = False
            i, j = self.canvas.sel
            self._node = (i, j)
            self._sync_spin_ranges()
            self.canvas.update()
            self._update_selinfo()

        def on_node_selected(self, i, j):
            self._node = (i, j)
            self._sync_spin_ranges()
            tbl = self.tbl_z
            self._block = True
            try:
                tbl.setCurrentCell(i + 1, j + 1)
            finally:
                self._block = False
            self.statusBar().showMessage(
                "노드 선택: i=%d (r 선 %d)  j=%d (z 선 %d)  z=%.3f  r=%.3f"
                % (i + 1, self.doc.row_index(i), j + 1,
                   self.doc.col_index(j), self.doc.z(i, j), self.doc.r(i, j)))

        # -- drag plumbing ---------------------------------------------------
        def on_drag_started(self):
            """Snapshot before the first movement so one drag = one undo step."""
            self.push_undo("드래그")

        def on_drag_cancelled(self):
            """The user pressed and released without moving: drop that undo."""
            if self._undo and self._undo[-1][0] == "드래그":
                snap = self._undo[-1][1]
                if self.doc is not None and self.doc.snapshot() == snap:
                    self._undo.pop()

        def on_canvas_dragged(self):
            """Called on every mouse-move: refresh the numbers, not the layout.

            Rebuilding the tables would reset the selection and fight the
            drag, so only the cell text is rewritten in place.  That is what
            makes the right-hand numbers track the mouse live.
            """
            d = self.doc
            if d is None:
                return
            self._block = True
            try:
                for tbl, getter in ((self.tbl_z, d.z), (self.tbl_r, d.r)):
                    if (tbl.rowCount() != d.n_rows + 1
                            or tbl.columnCount() != d.n_cols + 1):
                        continue
                    for i in range(d.n_rows):
                        for j in range(d.n_cols):
                            it = tbl.item(i + 1, j + 1)
                            if it is None:
                                continue
                            txt = "%.3f" % getter(i, j)
                            if it.text() != txt:
                                it.setText(txt)
                i, j = self.canvas.sel
                self._node = (i, j)
                self._show_node_in_spins(i, j)
            finally:
                self._block = False
            self.refresh_val_only()
            self._update_title()
            self._update_selinfo()
            self.statusBar().showMessage(
                "드래그 중: i=%d j=%d   z=%.3f  r=%.3f   (선택 %d 점)"
                % (i + 1, j + 1, d.z(i, j), d.r(i, j),
                   len(self.selection_nodes())))

        def on_canvas_changed(self):
            if self.doc is None:
                return
            self._sync_spin_ranges()
            self.fill_tables()
            self.refresh_validity()
            self.refresh_raw()
            self._update_title()

        def refresh_val_only(self):
            d = self.doc
            if d is None:
                return
            msgs = d.validate()
            if msgs:
                self.val_view.setPlainText(
                    "경고 %d 건:\n" % len(msgs)
                    + "\n".join("  - " + m for m in msgs[:20]))
            else:
                self.val_view.setPlainText(
                    "물리 검사 통과 (z 증가, r 단조, 구성요소 범위 정상)")

        # -- node editor ----------------------------------------------------
        def _spin_node(self):
            return self.sp_i.value() - 1, self.sp_j.value() - 1

        def apply_node(self):
            d = self.doc
            if d is None:
                return
            i, j = self._spin_node()
            self.push_undo("노드 값 입력")
            d.set_node(i, j, self.sp_z.value(), self.sp_r.value())
            self._node = (i, j)
            self.canvas.sel = (i, j)
            self.refresh_all()
            self.statusBar().showMessage(
                "노드 i=%d j=%d 값을 z=%.3f, r=%.3f 로 설정"
                % (i + 1, j + 1, self.sp_z.value(), self.sp_r.value()))

        # -- batch move of the current selection ------------------------------
        def selection_nodes(self):
            """The canvas selection clipped to the mesh, as a sorted list."""
            d = self.doc
            if d is None:
                return []
            canvas_sel = getattr(self.canvas, "selection", None)
            if canvas_sel:
                nodes = {(i, j) for (i, j) in canvas_sel
                         if 0 <= i < d.n_rows and 0 <= j < d.n_cols}
            else:
                nodes = set()
            if not nodes:
                i, j = self._node
                if 0 <= i < d.n_rows and 0 <= j < d.n_cols:
                    nodes = {(i, j)}
            return sorted(nodes)

        def _update_selinfo(self):
            lb = getattr(self, "lb_selinfo", None)
            if lb is None:
                return
            n = len(self.selection_nodes())
            d = self.doc
            if d is None:
                lb.setText("선택: 없음")
                return
            lb.setText(
                "선택: %d / %d 점  (전체 %d x %d)"
                % (n, d.n_rows * d.n_cols, d.n_cols, d.n_rows))

        def nudge_selection(self, dz, dr):
            """Move every selected node by (dz, dr) as a single undo step."""
            d = self.doc
            if d is None:
                return
            nodes = self.selection_nodes()
            if not nodes:
                return
            if not dz and not dr:
                self.statusBar().showMessage("이동량이 0 입니다. Δz / Δr 을 입력하세요.")
                return
            self.push_undo("선택 점 일괄 이동")
            for (i, j) in nodes:
                z, r = d.node(i, j)
                d.set_node(i, j, z + dz, r + dr)
            self._block = True
            try:
                self.fill_tables()
            finally:
                self._block = False
            self._sync_spin_ranges()
            self.refresh_validity()
            self.refresh_raw()
            self._update_title()
            self._update_selinfo()
            self.canvas.update()
            self.statusBar().showMessage(
                "선택한 %d 개 점을 z %+.3f mm, r %+.3f mm 만큼 이동했습니다."
                % (len(nodes), dz, dr))

        def select_all_nodes(self):
            if self.doc is None:
                return
            self.canvas.select_all()
            self.on_selection_changed()

        def select_no_nodes(self):
            if self.doc is None:
                return
            i, j = self._node
            self.canvas.set_selection({(i, j)})
            self.on_selection_changed()

        def select_rect_hint(self):
            self.statusBar().showMessage(
                "캔버스에서 Shift+클릭하면 기준 점에서 클릭한 점까지 사각형으로 "
                "선택됩니다. Ctrl+클릭은 하나씩 추가/해제입니다.")

        def on_selection_changed(self):
            """Canvas selection changed: refresh the info label and the tables."""
            self._update_selinfo()
            self.canvas.update()
            self._highlight_table_selection()

        def _highlight_table_selection(self):
            d = self.doc
            if d is None:
                return
            nodes = set(self.selection_nodes())
            self._block = True
            try:
                for tbl in (self.tbl_z, self.tbl_r):
                    if (tbl.rowCount() != d.n_rows + 1
                            or tbl.columnCount() != d.n_cols + 1):
                        continue
                    for i in range(d.n_rows):
                        for j in range(d.n_cols):
                            it = tbl.item(i + 1, j + 1)
                            if it is None:
                                continue
                            if (i, j) in nodes:
                                it.setBackground(QBrush(QColor("#fde68a")))
                            else:
                                it.setBackground(QBrush(Qt.BrushStyle.NoBrush))
            finally:
                self._block = False

        def rename_nodes(self):
            d = self.doc
            if d is None:
                return
            i, j = self._spin_node()
            dlg = QDialog(self)
            dlg.setWindowTitle("메쉬선 노드 번호 바꾸기")
            v = QVBoxLayout(dlg)
            form = QFormLayout()
            sp_row = QSpinBox(dlg)
            sp_row.setRange(1, 10 ** 7)
            sp_row.setValue(d.row_index(i))
            sp_col = QSpinBox(dlg)
            sp_col.setRange(1, 10 ** 7)
            sp_col.setValue(d.col_index(j))
            form.addRow("이 행(r 선) 번호", sp_row)
            form.addRow("이 열(z 선) 번호", sp_col)
            v.addLayout(form)
            note = QLabel(
                "노드 번호는 두 표(z/r)에 함께 쓰입니다.  값을 고치면 그 선의 "
                "번호가 모두 바뀝니다.", dlg)
            note.setWordWrap(True)
            v.addWidget(note)
            bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok |
                                  QDialogButtonBox.StandardButton.Cancel, dlg)
            bb.accepted.connect(dlg.accept)
            bb.rejected.connect(dlg.reject)
            v.addWidget(bb)
            if dlg.exec() != QDialog.DialogCode.Accepted:
                return
            self.push_undo("노드 번호 변경")
            d.set_row_index(i, sp_row.value())
            d.set_col_index(j, sp_col.value())
            self.refresh_all()
            self.statusBar().showMessage(
                "노드 번호 변경: 행 %d, 열 %d"
                % (sp_row.value(), sp_col.value()))

        # -- structure ------------------------------------------------------
        def insert_row(self):
            d = self.doc
            if d is None:
                return
            i, _j = self._spin_node()
            if i >= d.n_rows - 1:
                i = d.n_rows - 2
            if i < 0:
                return
            k = d.best_gap_row(i)
            if k is None:
                QMessageBox.warning(
                    self, "행 추가 실패",
                    "노드 번호 간격이 2 이상인 이웃한 두 행이 없습니다.\n"
                    "노드 번호를 바꾼 뒤 다시 시도하세요.")
                return
            self.push_undo("행 추가")
            pos, msg = d.split_row(k, k + 1)
            if pos is None:
                if self._undo:
                    self._undo.pop()
                QMessageBox.warning(self, "행 추가 실패", msg)
                return
            self._node = (pos, self._node[1])
            self.refresh_all()
            self.statusBar().showMessage(msg)

        def delete_row(self):
            d = self.doc
            if d is None:
                return
            i, _j = self._spin_node()
            self.push_undo("행 삭제")
            ok, msg = d.remove_row(i)
            if not ok:
                if self._undo:
                    self._undo.pop()
                QMessageBox.warning(self, "행 삭제 실패", msg)
                return
            self._node = (min(i, d.n_rows - 1), self._node[1])
            self.refresh_all()
            self.statusBar().showMessage(msg)

        def insert_col(self):
            d = self.doc
            if d is None:
                return
            _i, j = self._spin_node()
            if j >= d.n_cols - 1:
                j = d.n_cols - 2
            if j < 0:
                return
            k = d.best_gap_col(j)
            if k is None:
                QMessageBox.warning(
                    self, "열 추가 실패",
                    "노드 번호 간격이 2 이상인 이웃한 두 열이 없습니다.\n"
                    "노드 번호를 바꾼 뒤 다시 시도하세요.")
                return
            self.push_undo("열 추가")
            pos, msg = d.split_col(k, k + 1)
            if pos is None:
                if self._undo:
                    self._undo.pop()
                QMessageBox.warning(self, "열 추가 실패", msg)
                return
            self._node = (self._node[0], pos)
            self.refresh_all()
            self.statusBar().showMessage(msg)

        def delete_col(self):
            d = self.doc
            if d is None:
                return
            _i, j = self._spin_node()
            self.push_undo("열 삭제")
            ok, msg = d.remove_col(j)
            if not ok:
                self._undo.pop() if self._undo else None
                QMessageBox.warning(self, "열 삭제 실패", msg)
                return
            self._node = (self._node[0], min(j, d.n_cols - 1))
            self.refresh_all()
            self.statusBar().showMessage(msg)

        # -- components -----------------------------------------------------
        def on_comp_changed(self, item):
            d = self.doc
            if d is None or self._block or item is None:
                return
            n, c = item.row(), item.column()
            rows = []
            for sec in d.sections:
                for row in sec.rows:
                    rows.append(row)
            if not (0 <= n < len(rows)) or c == 0:
                return
            txt = item.text().strip()
            self.push_undo("구성요소 수정")
            try:
                if c == 5:
                    rows[n].set(4, txt)
                else:
                    rows[n].set(c - 1, "%d" % int(float(txt)))
            except ValueError:
                QMessageBox.warning(self, "숫자 오류",
                                    "%r 은(는) 숫자가 아닙니다." % txt)
                self.refresh_all()
                return
            d.dirty = True
            QTimer.singleShot(0, self.refresh_all)
            self.statusBar().showMessage("구성요소 행 %d 수정" % (n + 1))

        def on_comp_selected(self):
            pass

        def _comp_entries(self):
            """Component rows in table order, as ``(post_index, row, sec)``.

            ``tbl_comp`` is filled block by block straight from ``doc.post``, so
            table row *n* is the *n*-th ``("row", ...)`` entry of ``post``.
            """
            d = self.doc
            out = []
            if d is None:
                return out
            for k, entry in enumerate(d.post):
                if entry[0] == "row":
                    out.append((k, entry[1], entry[2]))
            return out

        def add_comp_row(self):
            """Duplicate the selected component rectangle (undoable)."""
            d = self.doc
            if d is None:
                return
            entries = self._comp_entries()
            if not entries:
                QMessageBox.information(
                    self, "행 추가",
                    "이 메쉬에는 구성요소 블록이 없습니다.\n"
                    "블록은 .dat 파일의 표 아래쪽에 직접 추가해야 합니다.")
                return
            n = self.tbl_comp.currentRow()
            if not (0 <= n < len(entries)):
                n = len(entries) - 1
            k, src, sec = entries[n]
            self.push_undo("구성요소 행 추가")
            new = Row()
            new.cells = list(src.cells)
            new.ends = list(src.ends)
            new.dirty = True
            try:
                at = sec.rows.index(src) + 1
            except ValueError:                       # pragma: no cover
                at = len(sec.rows)
            sec.rows.insert(at, new)
            d.post.insert(k + 1, ("row", new, sec))
            d.dirty = True
            self.refresh_all()
            self.tbl_comp.selectRow(n + 1)
            self.statusBar().showMessage(
                "구성요소 행을 추가했습니다. 열/행 시작·끝 값을 고치세요.")

        def del_comp_row(self):
            """Delete the selected component rectangle (undoable)."""
            d = self.doc
            if d is None:
                return
            entries = self._comp_entries()
            n = self.tbl_comp.currentRow()
            if not (0 <= n < len(entries)):
                QMessageBox.information(self, "행 삭제",
                                        "삭제할 행을 먼저 선택하세요.")
                return
            k, row, sec = entries[n]
            left = sum(len(s.rows) for s in d.sections) - 1
            if left < 0:
                return
            self.push_undo("구성요소 행 삭제")
            try:
                sec.rows.remove(row)
            except ValueError:                       # pragma: no cover
                pass
            d.post.pop(k)
            d.dirty = True
            self.refresh_all()
            if self.tbl_comp.rowCount():
                self.tbl_comp.selectRow(min(n, self.tbl_comp.rowCount() - 1))
            self.statusBar().showMessage("구성요소 행을 삭제했습니다.")

# --- CLI commands -----------------------------------------------------
def _cmd_check(path):
    doc = MeshDoc.load(path)
    print("== %s ==" % path)
    for line in doc.summary():
        print("  " + line)
    msgs = doc.validate()
    if doc.notes:
        print("  notes:")
        for m in doc.notes:
            print("    - " + m)
    if msgs:
        print("  물리 경고 %d건:" % len(msgs))
        for m in msgs:
            print("    - " + m)
        return 1
    print("  물리 검사 통과")
    return 0

def _cmd_roundtrip(path):
    doc = MeshDoc.load(path)
    text = doc.to_text()
    raw = open(path, "rb").read()
    orig_md5 = hashlib.md5(raw).hexdigest()
    try:
        blob = text.encode(doc.encoding)
    except (UnicodeEncodeError, LookupError):
        blob = text.encode("utf-8")
    new_md5 = hashlib.md5(blob).hexdigest()
    same = blob == raw
    print("%-14s rows=%d cols=%d secs=%d post=%d  %s  (%d -> %d bytes)"
          % (os.path.basename(path), doc.n_rows, doc.n_cols,
             len(doc.sections),
             sum(1 for e in doc.post if e[0] == "raw"),
             "IDENTICAL" if same else "DIFFERENT",
             len(raw), len(blob)))
    print("  md5 %s -> %s" % (orig_md5, new_md5))
    return 0 if same else 2

def _cmd_tables(path):
    doc = MeshDoc.load(path)
    print("== %s ==" % path)
    print("  title    : %s" % doc.title().strip())
    pot, sym = doc.flags()
    print("  pot/sym  : %d / %d" % (pot, sym))
    print("  z lines  : " + " ".join("%g" % doc.col_index(j)
                                      for j in range(doc.n_cols)))
    for i in range(doc.n_rows):
        print("  r %-5d  " % doc.row_index(i)
              + " ".join("%8.3f" % doc.z(i, j)
                         for j in range(doc.n_cols)))
    print("")
    for i in range(doc.n_rows):
        print("  r %-5d  " % doc.row_index(i)
              + " ".join("%8.3f" % doc.r(i, j)
                         for j in range(doc.n_cols)))
    for si, sec in enumerate(doc.sections, 1):
        print("  블록 %d:" % si)
        for row in sec.rows:
            print("    " + row.text())
    return 0

def _selftest_meshedit():
    """Head-less checks: format round-trip, edits, templates, save/reload."""
    fails = []

    def ok(cond, what):
        print("  %-6s %s" % ("PASS" if cond else "FAIL", what))
        if not cond:
            fails.append(what)

    samples = []
    base = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(base)
    for rel in ("samples/cal_cl1_ol2_case2/CL1.dat",
                "samples/cal_cl1_ol2_case2/OL2.dat",
                "samples/cal_cl1_ol2_rtf/CL1.dat",
                "samples/manual_mlensp1/mlensp1.dat"):
        p = os.path.join(root, rel)
        if os.path.isfile(p):
            samples.append(p)
    print("== round-trip ==")
    for p in samples:
        d = MeshDoc.load(p)
        blob = d.to_text().encode(d.encoding, errors="replace")
        ok(blob == open(p, "rb").read(),
           "%s byte identical" % os.path.basename(p))

    if not samples:
        print("  (no sample .dat found, skipping)")
        return 1 if fails else 0

    print("== edit + save + reload ==")
    src = samples[0]
    d = MeshDoc.load(src)
    i0, j0 = d.n_rows // 2, d.n_cols // 2
    z0, r0 = d.node(i0, j0)
    d.set_node(i0, j0, z0 + 1.25, r0 + 0.75)
    ok(abs(d.z(i0, j0) - (z0 + 1.25)) < 1e-9, "set_node z")
    ok(abs(d.r(i0, j0) - (r0 + 0.75)) < 1e-9, "set_node r")
    snap = d.snapshot()
    d.set_z(i0, j0, z0)
    d.restore(snap)
    ok(abs(d.z(i0, j0) - (z0 + 1.25)) < 1e-9, "snapshot/restore")
    tmp = os.path.join(tempfile.gettempdir(), "meshedit_selftest.dat")
    d.save(tmp)
    d2 = MeshDoc.load(tmp)
    ok(abs(d2.z(i0, j0) - d.z(i0, j0)) < 1e-9, "save + reload keeps z")
    ok(abs(d2.r(i0, j0) - d.r(i0, j0)) < 1e-9, "save + reload keeps r")
    ok(d2.n_cols == d.n_cols and d2.n_rows == d.n_rows, "shape preserved")
    ok(len(d2.sections) == len(d.sections), "components preserved")

    print("== structure ==")
    d3 = MeshDoc.load(src)
    nc0, nr0 = d3.n_cols, d3.n_rows
    pos, msg = d3.split_col(0, 1)
    ok(pos == 1 and d3.n_cols == nc0 + 1, "split_col -> %s" % msg)
    pos, msg = d3.split_row(0, 1)
    ok(pos == 1 and d3.n_rows == nr0 + 1, "split_row -> %s" % msg)
    ok(d3.remove_col(1)[0] and d3.n_cols == nc0, "remove_col")
    ok(d3.remove_row(1)[0] and d3.n_rows == nr0, "remove_row")

    print("== templates ==")
    for key, (name, fn) in TEMPLATES.items():
        text = fn()
        t = MeshDoc()
        t.newline = "\r\n"
        t.parse(text.split("\r\n"))
        ok(not t.validate(), "%s template is physically valid" % key)
        ok(t.n_cols >= 5 and t.n_rows >= 4,
           "%s template is %dx%d" % (key, t.n_cols, t.n_rows))
        path = os.path.join(tempfile.gettempdir(),
                            "meshedit_%s.dat" % key)
        t.save(path)
        back = MeshDoc.load(path)
        ok(back.n_cols == t.n_cols and back.n_rows == t.n_rows,
           "%s template save + reload" % key)
        os.remove(path)

    print("== FEM parser acceptance ==")
    try:
        sys.path.insert(0, base)
        import optics_fem
        for key, (name, fn) in TEMPLATES.items():
            text = fn()
            path = os.path.join(tempfile.gettempdir(),
                                "meshedit_fem_%s.dat" % key)
            with open(path, "wb") as fp:
                fp.write(text.encode("utf-8"))
            try:
                mesh = optics_fem.set_fem_mesh(path)
                ok(mesh is not None,
                   "optics_fem accepts the %s template (%s)"
                   % (key, getattr(mesh, "mesh_name", "")))
            except Exception as exc:
                ok(False, "optics_fem %s template: %s" % (key, exc))
            finally:
                if os.path.exists(path):
                    os.remove(path)
        # and an edited real file
        path = os.path.join(tempfile.gettempdir(),
                            "meshedit_fem_edit.dat")
        d4 = MeshDoc.load(src)
        d4.set_node(1, 1, d4.z(1, 1) + 0.5, d4.r(1, 1))
        d4.save(path)
        try:
            mesh = optics_fem.set_fem_mesh(path)
            ok(mesh is not None, "optics_fem accepts an edited CL1 mesh")
        except Exception as exc:
            ok(False, "optics_fem edited mesh: %s" % exc)
        finally:
            if os.path.exists(path):
                os.remove(path)
    except ImportError as exc:
        print("  (optics_fem not importable: %s)" % exc)
    finally:
        for junk in ("meshedit_selftest.dat",):
            p = os.path.join(tempfile.gettempdir(), junk)
            if os.path.exists(p):
                os.remove(p)

    print("")
    if fails:
        print("RESULT: %d FAILED" % len(fails))
        return 1
    print("RESULT: all checks passed")
    return 0

def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--selftest" in argv:
        return _selftest_meshedit()
    for flag, fn in (("--check", _cmd_check),
                     ("--roundtrip", _cmd_roundtrip),
                     ("--tables", _cmd_tables)):
        if flag in argv:
            k = argv.index(flag)
            rest = [a for a in argv[k + 1:] if not a.startswith("-")]
            if not rest:
                print("usage: %s %s FILE.dat" % (argv[0]
                                                 if argv else "meshedit",
                                                 flag))
                return 2
            return fn(rest[0])

    if not _QT_AVAILABLE:
        print("PyQt6 가 없어 편집기를 열 수 없습니다: %s" % _QT_IMPORT_ERROR)
        print("형식 검사는 아래처럼 실행하세요:")
        print("  python %s --check     FILE.dat" % os.path.basename(__file__))
        print("  python %s --roundtrip FILE.dat" % os.path.basename(__file__))
        print("  python %s --tables    FILE.dat" % os.path.basename(__file__))
        return 3

    app = QApplication(argv if argv else [sys.argv[0]])
    app.setApplicationName("OPTICS 메쉬 편집기")
    path = None
    for a in argv:
        if not a.startswith("-"):
            path = a
            break
    win = MeshEditorWindow(path)
    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
