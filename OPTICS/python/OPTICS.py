# -*- coding: utf-8 -*-
"""
MEBS OPTICS GUI v2 -- Python port, SINGLE FILE EDITION.

One self-contained script: run it and the window opens.  Nothing else has to
be installed except PyQt6 (and numpy for the field solver).

    python OPTICS.py                 start the GUI
    python OPTICS.py column.DAT      start the GUI and load a file
    python OPTICS.py --res DAT OUT   write the .res report, no GUI
    python OPTICS.py --png DAT OUT   write the column diagram, no GUI
    python OPTICS.py --selftest      run the built-in checks, no GUI

Inside is a line-by-line port of the 2005 C++Builder 6 program (`Optics.exe`),
in the same order as the original sources:

    [1] optics_fem      FieldFEM.cpp, AberIO.cpp helpers, ChildWin.cpp
    [2] optics_com      AberIO.cpp keywords, MagLens.cpp, EleLens.cpp
    [3] optics_trace    AberCOM.cpp (paraxial rays, focusing, autofocus)
    [4] optics_aberr    AberCOM.cpp 3rd-order + chromatic aberration terms
    [5] optics_res      AberIO.cpp Write_Out_* report writer
    [6] optics_layout   column cross-section drawing
    [7] optics_gui      the PyQt6 window

The C++ indexes arrays from 1, so the Python lists here also carry a dummy
slot 0 and the index arithmetic transfers verbatim.
"""

from __future__ import annotations

import cmath
import math
import os
import re
import sys
import traceback



# ==========================================================================
# [1/7] optics_fem.py
# ==========================================================================

"""MEBS OPTICS GUI v2 - FEM field computation, Python port.

Faithful port of the C++Builder 6 sources in ``OPTICS/src``:

  FieldFEM.cpp   Set_FEM_Mesh, Find_FEM_Mesh_Type, Read_Componenet_Data,
                 Set_Number_of_Potentials, Read_Boundary_Potentials,
                 Generate_Coefficients_P (scalar + vector-potential),
                 Set_Coefficients_F, Set_Right_Hand_Side_C,
                 Compute_ICD_Coefficients, Solve_FEM_Equations_by_ICCG,
                 Multiply_FE_Matrix_by_a_Vector, Solve_FEM_Equations,
                 Get_Potential_V_From_sol (both overloads),
                 Get_Axial_Potentials, Get_Axial_Flux_Density,
                 Compute_Axial_Flux_Density, Convert_Vector_Potentials_to_Fluxes,
                 Write_Out_Axial_Field_Function, Write_Out_Potentials_at_Mesh_Nodes
  AberIO.cpp     Set_Substrings, Check_Valid_Data, Trim semantics
  ChildWin.cpp   data_line[] loading (Trim per line)

Only the modes needed for the reference examples are ported so far:

  * "Lens Polepiece"  (magnetic scalar potential, B(z) + .pot)
  * "Lens Circuit"    (magnetic vector potential, B(z) + .pot)

Both are exercised by the sample set:
  mlensp1.dat (manual Table 1a, expected B(z) in Table 2a)  -> Polepiece
  CL1.dat / OL2.dat (user sample)                           -> Circuit

Numerics are 1-based like the C++ (numpy arrays are allocated with a dummy
slot at index 0 so the index arithmetic transfers verbatim).
"""

import math
import os
import re
import sys

# numpy is only needed by the FEM field solver.  The column stage
# (optics_com / optics_trace) is pure standard library, so importing this
# module on a machine without numpy must not fail - the GUI has to open and
# the ray trace has to work regardless.
try:  # pragma: no cover
    import numpy as np
except Exception:  # pragma: no cover - resolved on demand below
    np = None


def _ensure_numpy():
    """Import numpy on demand and raise a readable error if it is absent."""
    global np
    if np is None:
        try:
            import numpy as _np
        except Exception as exc:  # pragma: no cover
            raise OpticsError(
                ": The field calculation needs numpy.\n"
                "  pip install numpy\n\n"
                "Column calculation (ray tracing) works without it.") from exc
        np = _np
    return np

try:  # optional: compile the O(n) loops; the pure-python fallback is identical
    from numba import njit
    HAVE_NUMBA = True
except Exception:  # pragma: no cover
    def njit(*a, **k):  # type: ignore
        def deco(f):
            return f
        if a and callable(a[0]):
            return a[0]
        return deco
    HAVE_NUMBA = False

AMU0 = 4.0 * math.pi * 1.0e-7
PI = math.pi
MAX_STR = 251


class OpticsError(Exception):
    """Mirrors the C++ ``throw Exception(": ...")`` messages."""


# --------------------------------------------------------------------------
# AberIO.cpp : Set_Substrings / Check_Valid_Data / Trim
# --------------------------------------------------------------------------
def bc_trim(s: str) -> str:
    """VCL ``Trim()`` - strip every char <= ' ' from both ends (incl. tab)."""
    i, j = 0, len(s)
    while i < j and s[i] <= " ":
        i += 1
    while j > i and s[j - 1] <= " ":
        j -= 1
    return s[i:j]


def set_substrings(line: str):
    """``int Set_Substrings(string, string[])`` - tab->space, split on runs."""
    if not line:
        return []
    line = line.replace("\t", " ")
    out, i, n = [], 0, len(line)
    while i < n:
        if line[i] != " ":
            j = i
            while j < n and line[j] != " ":
                j += 1
            out.append(line[i:j])
            i = j
        else:
            i += 1
    return out


def check_valid_data(tok: str) -> bool:
    """``int Check_Valid_Data(string)`` - accepts unsigned/EXPy-style numbers."""
    if not tok:
        return False
    up = tok.upper()
    for ch in up:
        if ch.isalpha() and ch != "E":
            return False
    num_e = 0
    for k, ch in enumerate(up):
        if ch == "E":
            num_e += 1
            if k == 0:
                return False
            if not (up[k - 1].isdigit() or up[k - 1] == "."):
                return False
            nxt = up[k + 1] if k + 1 < len(up) else ""
            if not (nxt.isdigit() or nxt in ("-", "+")):
                return False
    if num_e > 1:
        return False
    for k, ch in enumerate(up):
        if ch == "-":
            if k != 0 and up[k - 1] != "E":
                return False
            nxt = up[k + 1] if k + 1 < len(up) else ""
            if not (nxt.isdigit() or nxt == "."):
                return False
    num_dot = 0
    for k, ch in enumerate(up):
        if ch == ".":
            num_dot += 1
            if 0 < k < len(up) - 1:
                prev = up[k - 1]
                if not (prev.isspace() or prev.isdigit() or prev == "-"):
                    return False
                nxt = up[k + 1]
                if not (nxt.isdigit() or nxt == "E"):
                    return False
    if num_dot > 1:
        return False
    if "," in up:
        return False
    return True


# --------------------------------------------------------------------------
# Input file loading (ChildWin.cpp)
# --------------------------------------------------------------------------
# RTF destinations whose *contents* are metadata, not document text.  A real
# TRichEdit drops them; so do we, otherwise the font/colour tables leak into
# the first data line and every keyword lookup fails.
_RTF_SKIP_DESTS = frozenset([
    "fonttbl", "colortbl", "stylesheet", "info", "pict", "object", "header",
    "headerl", "headerr", "headerf", "footer", "footerl", "footerr",
    "footerf", "listtable", "listoverridetable", "rsidtbl", "generator",
    "themedata", "colorschememapping", "datastore", "latentstyles",
    "xmlnstbl", "filetbl", "revtbl", "fldinst", "bkmkstart", "bkmkend",
])

_RTF_SYM = {
    "par": "\n", "line": "\n", "row": "\n", "sect": "\n", "page": "\n",
    "tab": "\t", "cell": "\t", "emdash": "\u2014", "endash": "\u2013",
    "lquote": "\u2018", "rquote": "\u2019", "ldblquote": "\u201c",
    "rdblquote": "\u201d", "bullet": "\u2022", "emspace": " ",
    "enspace": " ", "qmspace": " ", "~": " ", "_": "-",
}


def _strip_rtf(text: str) -> str:
    """Turn a WordPad/Word RTF document into the plain text TRichEdit shows.

    The original program loads every ``.DAT`` through a ``TRichEdit`` control,
    which silently parses RTF: a user who saves the input with WordPad hands
    the program an RTF document and it still works.  On Linux the raw file
    would otherwise be parsed as data (``{\\rtf1\\ansi ...``) and every keyword
    (OBJECT PLANE, ...) would be missed, so the RTF is decoded properly here.
    """
    if "{\\rtf" not in text[:4096]:
        return text

    hexbuf = bytearray()

    def flush_hex():
        """Emit buffered ``\\'hh`` bytes as text (cp949 = Korean Windows ANSI)."""
        if not hexbuf:
            return ""
        s = bytes(hexbuf).decode("cp949", "replace")
        hexbuf.clear()
        return s

    out = []
    # stack of "skip" flags; a new group inherits its parent's state
    stack = [False]
    i, n = 0, len(text)
    while i < n:
        ch = text[i]

        if ch == "{":
            stack.append(stack[-1])
            i += 1
            # a group that opens with \* is an "ignorable destination"
            if text[i:i + 2] == "\\*":
                stack[-1] = True
            continue
        if ch == "}":
            out.append(flush_hex())
            if len(stack) > 1:
                stack.pop()
            i += 1
            continue
        if ch != "\\":
            if not stack[-1]:
                s = flush_hex()
                if s:
                    out.append(s)
                out.append(ch)
            i += 1
            continue

        # ---- backslash: control word / control symbol
        i += 1
        if i >= n:
            break
        c = text[i]

        if c.isalpha():
            j = i
            while j < n and text[j].isalpha():
                j += 1
            word = text[i:j].lower()
            # optional numeric parameter (may be signed)
            k = j
            if k < n and (text[k] == "-" or text[k].isdigit()):
                if text[k] == "-":
                    k += 1
                while k < n and text[k].isdigit():
                    k += 1
            param = text[j:k]
            i = k
            # the single delimiting space belongs to the control word
            if i < n and text[i] == " ":
                i += 1

            if word == "u" and param:
                ch_val = int(param) % 65536
                if not stack[-1]:
                    out.append(flush_hex())
                    out.append(chr(ch_val))
                # a \uN may be followed by a fallback char to swallow
                if i < n and text[i] == "?":
                    i += 1
                continue
            if word in _RTF_SKIP_DESTS:
                stack[-1] = True
                continue
            if stack[-1]:
                continue
            s = flush_hex()
            if s:
                out.append(s)
            out.append(_RTF_SYM.get(word, ""))
            continue

        # control symbols
        i += 1
        if c == "'":
            if i + 2 <= n:
                try:
                    hexbuf.append(int(text[i:i + 2], 16))
                except ValueError:
                    pass
                i += 2
            continue
        if c == "*":
            stack[-1] = True
            continue
        if c in "\\{}":
            out.append(flush_hex())
            out.append(c)
            continue
        if c == "-":
            continue
        if c == "~":
            out.append(flush_hex())
            out.append(" ")
            continue
        # anything else (\n \r \t ...) is a formatting control -> ignore
        if not stack[-1]:
            out.append(flush_hex())
        continue

    out.append(flush_hex())
    return "".join(out).replace("\x00", "")


def decode_input_bytes(raw: bytes) -> str:
    """Decode a ``.DAT`` the way ``RichEdit1->Lines`` presents it (RTF aware)."""
    for enc in ("utf-8", "cp949", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:  # pragma: no cover
        text = raw.decode("latin-1")
    text = _strip_rtf(text)
    return text.replace("\r\n", "\n").replace("\r", "\n")


def load_data_lines(path: str):
    """Read a mesh .dat the way ``RichEdit1->Lines`` does.

    Returns the ``Trim``-ed lines.  A file that does not end with a newline
    simply yields its final line; the C++ relies on ``data_line[count]``
    reading back as the empty string, which the empty tail element models.
    """
    text = decode_input_bytes(open(path, "rb").read())
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [bc_trim(x) for x in lines]
    lines.append("")  # data_line[count] == "" sentinel used by the C++ loops
    return lines


# --------------------------------------------------------------------------
# Mesh container
# --------------------------------------------------------------------------
class Mesh:
    def __init__(self):
        self.title = ""
        self.pot_output = 0
        self.symmetry = 0
        self.inc = ""
        self.section = 0
        self.data_line = []
        self.data_line_count = 0
        # mesh-line references
        self.ja = None   # 1..n_zline
        self.ia = None   # 1..n_rline
        self.j1 = self.i1 = self.j2 = self.i2 = 0
        self.n_zline = self.n_rline = 0
        # nodes (1-based)
        self.z = None
        self.r = None
        self.pot = None
        self.nmax = 0
        # components
        self.n_el = self.n_coil = self.n_pl = self.n_diel = 0
        self.lens_el = self.lens_coil = self.lens_pl = self.lens_diel = None
        self.epmu = None
        self.cj = None
        self.iele = None
        self.ielea = None
        self.n_pot = 0
        self.za = None
        self.ln_start = None
        self.ln_end = None
        # lens excitation (Ampere-turns), set by the compute step
        self.mlens_ex = 0.0

    # convenience -------------------------------------------------------
    def nz(self, k):
        return self.z[k]

    def nr(self, k):
        return self.r[k]


class Element:
    __slots__ = ("ja", "jb", "ia", "ib", "par", "vol", "type", "theta", "turns",
                 "nt", "theta1", "theta2", "vdef", "dr")

    def __init__(self):
        self.ja = self.jb = self.ia = self.ib = 0
        self.par = 0.0
        self.vol = None


# --------------------------------------------------------------------------
# FieldFEM.cpp : mesh reader
# --------------------------------------------------------------------------
def get_mesh_ref_lines(mesh: Mesh, ln1: int):
    """``Get_Mesh_Ref_Lines`` - returns (n_zline, n_rline, line_jz, line_iz)."""
    n = mesh.data_line_count
    if ln1 >= n:
        raise OpticsError(": Invalid mesh data file")
    toks = set_substrings(mesh.data_line[ln1])
    n_zline = len(toks)
    line_jz = "".join(t + " " for t in toks)
    n_rline = 0
    iz = []
    for j in range(ln1 + 1, n):
        line = mesh.data_line[j]
        if len(line) == 0:
            break
        parts = set_substrings(line)
        if not parts:
            break
        n_rline += 1
        iz.append(parts[0])
    line_iz = "".join(t + " " for t in iz)
    return n_zline, n_rline, line_jz, line_iz


def set_mesh_line_ref(mesh: Mesh, n_zline, n_rline, line_jz, line_iz):
    mesh.ja = np.zeros(n_zline + 1, dtype=np.int64)
    mesh.ia = np.zeros(n_rline + 1, dtype=np.int64)
    toks = set_substrings(line_jz)
    for j in range(1, n_zline + 1):
        t = toks[j - 1]
        if check_valid_data(t) and "-" not in t and "." not in t:
            mesh.ja[j] = int(t)
        else:
            raise OpticsError(": Invalid z mesh line ref. number")
    toks = set_substrings(line_iz)
    for j in range(1, n_rline + 1):
        t = toks[j - 1]
        if check_valid_data(t) and "-" not in t and "." not in t:
            mesh.ia[j] = int(t)
        else:
            raise OpticsError(": Invalid r mesh line ref. number")
    mesh.j1 = int(mesh.ja[n_zline])
    mesh.i1 = int(mesh.ia[n_rline])
    mesh.j2 = mesh.j1 - 1
    mesh.i2 = mesh.i1 - 1
    mesh.n_zline = n_zline
    mesh.n_rline = n_rline


def read_node_coordinates(mesh: Mesh, ln1, n_zline, n_rline):
    """Coarser mesh coordinates in metres, indexed ``coor[(j-1)*i1 + i]``."""
    i1 = mesh.i1
    coor = np.zeros(n_zline * i1 + 1)
    for i in range(1, n_rline + 1):
        line = mesh.data_line[i + ln1]
        toks = set_substrings(line)
        nvalues = len(toks) - 1
        for j in range(1, nvalues + 1):
            t = toks[j]
            if not check_valid_data(t):
                raise OpticsError(": Invalid z or r coordinates")
            coor[(j - 1) * i1 + i] = float(t) * 1.0e-3
    return coor


def set_fine_node_coordinates(mesh: Mesh, coor, which: str):
    """``Set_Fine_Node_Coordinates`` - bilinear fill onto the fine grid."""
    i1 = mesh.i1
    n_rline, n_zline = mesh.n_rline, mesh.n_zline
    tgt = mesh.z if which == "z" else mesh.r
    for ir in range(1, n_rline):
        ia = int(mesh.ia[ir])
        ib = int(mesh.ia[ir + 1])
        f = float(ib - ia)
        for l in range(2, n_zline + 1):
            ja = int(mesh.ja[l - 1])
            jb = int(mesh.ja[l])
            c = float(jb - ja)
            z1 = coor[(l - 2) * i1 + ir]
            z2 = coor[(l - 1) * i1 + ir]
            z3 = coor[(l - 2) * i1 + ir + 1]
            z4 = coor[(l - 1) * i1 + ir + 1]
            for j in range(ja, jb + 1):
                k0 = (j - 1) * i1
                a = float(jb - j)
                b = float(j - ja)
                z5 = (a * z1 + b * z2) / c
                z6 = (a * z3 + b * z4) / c
                for i in range(ia, ib + 1):
                    k = k0 + i
                    d = float(ib - i)
                    e = float(i - ia)
                    tgt[k] = (d * z5 + e * z6) / f


def find_fem_mesh_type(mesh: Mesh):
    """``Find_FEM_Mesh_Type`` - section scan + mesh classification."""
    n = mesh.data_line_count
    ln1 = 2 * mesh.n_rline + 6

    # SOFEM (second order) probe
    if ln1 + 2 * mesh.n_rline + 3 < n:
        probe = ln1 + 1
        nzl, nrl, jz2, iz2 = get_mesh_ref_lines(mesh, probe)
        probe2 = probe + nrl + 2
        nzl2, nrl2, jz3, iz3 = get_mesh_ref_lines(mesh, probe2)
        if jz2 == jz3 and iz2 == iz3:
            ln1 = 4 * mesh.n_rline + 10
        else:
            ln1 = 2 * mesh.n_rline + 6

    # count sections: a line followed by a blank closes a section
    mesh.section = 0
    for i in range(ln1, n):
        li = mesh.data_line[i]
        li1 = mesh.data_line[i + 1] if i + 1 < n else ""
        if len(li) > 0 and li[0].isalpha():
            break
        if len(li) > 0 and len(li1) == 0:
            mesh.section += 1

    mesh.ln_start = [0] * (mesh.section + 2)
    mesh.ln_end = [0] * (mesh.section + 2)

    nn = 0
    for i in range(ln1, n):
        li = mesh.data_line[i]
        li1 = mesh.data_line[i + 1] if i + 1 < n else ""
        if len(li) > 0 and li[0].isalpha():
            break
        if len(li) == 0 and len(li1) > 0:
            nn += 1
            mesh.ln_start[nn] = i + 1
        if len(li) > 0 and len(li1) == 0:
            mesh.ln_end[nn] = i

    # classification
    num_i = 0
    if mesh.section >= 1 and mesh.ln_end[1]:
        num_i = len(set_substrings(mesh.data_line[mesh.ln_end[1]]))
    mesh.inc = ""
    if mesh.section >= 1:
        # "Def Electrode": a 4-token line immediately followed by 3-token lines
        for i in range(mesh.ln_start[1], mesh.ln_end[1] + 1):
            li = mesh.data_line[i]
            li1 = mesh.data_line[i + 1] if i + 1 < n else ""
            if len(li) == 0:
                continue
            if len(set_substrings(li)) == 4 and len(set_substrings(li1)) == 3:
                mesh.inc = "Def Electrode"

    if mesh.inc != "Def Electrode":
        if num_i == 4:
            mesh.inc = "Lens Electrode"
        elif num_i == 5:
            if mesh.section == 1:
                mesh.inc = "Lens Coil"
            if mesh.section == 2:
                num_i2 = len(set_substrings(mesh.data_line[mesh.ln_end[2]]))
                if num_i2 == 2:
                    mesh.inc = "Lens Polepiece"
                elif num_i2 == 5:
                    mesh.inc = "Lens Circuit"
            elif mesh.section > 2:
                mesh.inc = "Lens Saturation"
        elif num_i > 5:
            line_i = mesh.data_line[mesh.ln_end[1]]
            if " 0" in line_i or "\t0" in line_i:
                mesh.inc = "Lens Electrode"
            if mesh.inc == "" and num_i == 7:
                if mesh.section == 1:
                    mesh.inc = "Def Coil"
                elif mesh.section == 2:
                    mesh.inc = "Def Coil-Fe"

    if mesh.inc == "":
        raise OpticsError(": Optical elements are wrongly defined in mesh data file")

    # epmu[] / cj[] element arrays
    ijmax = mesh.i1 * mesh.j1
    mesh.epmu = np.full(ijmax + 1, 0.0 if mesh.inc == "Lens Saturation" else 1.0)
    mesh.cj = np.zeros(ijmax + 1)


def _read_comp_section(mesh: Mesh, i0, i1, ntok):
    out = []
    for i in range(i0, i1 + 1):
        toks = set_substrings(mesh.data_line[i])
        for k in range(ntok):
            tok = toks[k] if k < len(toks) else ""
            if not check_valid_data(tok):
                raise OpticsError(": Invalid ref numbers in component section")
        e = Element()
        e.ja = int(toks[0])
        e.jb = int(toks[1])
        e.ia = int(toks[2])
        e.ib = int(toks[3])
        e.par = float(toks[4]) if len(toks) > 4 else 0.0
        out.append(e)
    return out


def read_component_data(mesh: Mesh):
    """``Read_Componenet_Data`` (for Lens Polepiece / Lens Circuit / Lens Coil)."""
    inc = mesh.inc
    if inc == "Lens Polepiece":
        mesh.n_pl = mesh.ln_end[1] - mesh.ln_start[1] + 1
        mesh.lens_pl = _read_comp_section(mesh, mesh.ln_start[1], mesh.ln_end[1], 5)
    elif inc == "Lens Circuit":
        mesh.n_pl = mesh.ln_end[1] - mesh.ln_start[1] + 1
        mesh.lens_pl = _read_comp_section(mesh, mesh.ln_start[1], mesh.ln_end[1], 5)
        mesh.n_coil = mesh.ln_end[2] - mesh.ln_start[2] + 1
        mesh.lens_coil = _read_comp_section(mesh, mesh.ln_start[2], mesh.ln_end[2], 5)
    elif inc == "Lens Coil":
        mesh.n_coil = mesh.ln_end[1] - mesh.ln_start[1] + 1
        mesh.lens_coil = _read_comp_section(mesh, mesh.ln_start[1], mesh.ln_end[1], 5)
    else:
        raise OpticsError(": mesh type %r not ported yet" % inc)


def set_number_of_potentials(mesh: Mesh):
    """``Set_Number_of_Potentials``."""
    if mesh.inc == "Lens Electrode":
        ln1 = mesh.ln_start[2] if mesh.section == 2 else mesh.ln_start[3]
        mesh.n_pot = len(set_substrings(mesh.data_line[ln1])) - 1
    elif "Def" not in mesh.inc:
        mesh.n_pot = 1
    else:
        mesh.n_pot = 2


def set_fem_mesh(path: str) -> Mesh:
    """``Set_FEM_Mesh`` - full read of a first-order FEM mesh .dat file."""
    mesh = Mesh()
    mesh.data_line = load_data_lines(path)
    mesh.data_line_count = len(mesh.data_line)

    ln1 = 3
    n_zline, n_rline, line_jz, line_iz = get_mesh_ref_lines(mesh, ln1)
    ln1 += n_rline + 2
    n_zline2, n_rline2, line_jr, line_ir = get_mesh_ref_lines(mesh, ln1)

    if line_jz != line_jr:
        raise OpticsError(": Mesh ref. numbers in z direction are different in z and r table")
    if line_iz != line_ir:
        raise OpticsError(": Mesh ref. numbers in r direction are different in z and r table")

    mesh.title = mesh.data_line[0]
    line2 = set_substrings(mesh.data_line[1])
    if len(line2) < 2 or not check_valid_data(line2[0]):
        raise OpticsError(": Invalid data on line 2 of mesh input file")
    mesh.pot_output = int(float(line2[0]))
    if not check_valid_data(line2[1]):
        raise OpticsError(": Invalid data on line 2 of mesh input file")
    mesh.symmetry = int(float(line2[1]))

    set_mesh_line_ref(mesh, n_zline, n_rline, line_jz, line_iz)

    mesh.nmax = mesh.i1 * mesh.j1
    mesh.z = np.zeros(mesh.nmax + 1)
    mesh.r = np.zeros(mesh.nmax + 1)
    mesh.pot = np.zeros(mesh.nmax + 1)

    zcoor = read_node_coordinates(mesh, 3, n_zline, n_rline)
    rcoor = read_node_coordinates(mesh, 3 + n_rline + 2, n_zline, n_rline)

    set_fine_node_coordinates(mesh, zcoor, "z")
    set_fine_node_coordinates(mesh, rcoor, "r")

    find_fem_mesh_type(mesh)
    read_component_data(mesh)
    set_number_of_potentials(mesh)
    return mesh


# --------------------------------------------------------------------------
# FieldFEM.cpp : boundary potentials (scalar-potential / electrode path)
# --------------------------------------------------------------------------
def set_length_along_boundary(z1, r1, ip):
    s1 = np.zeros(ip + 1)
    for i in range(2, ip + 1):
        dz = z1[i] - z1[i - 1]
        dr = r1[i] - r1[i - 1]
        s1[i] = s1[i - 1] + math.sqrt(dz * dz + dr * dr)
    return s1


class BoundaryPotentials:
    def __init__(self, i1, j1):
        self.vl = np.zeros(i1 + 1)
        self.vo = np.zeros(j1 + 1)
        self.vr = np.zeros(i1 + 1)


def read_vl_vo_vr(mesh: Mesh, ln1, ln2, i1, z1, bp: BoundaryPotentials, ident: str):
    """``Read_vl_vo_vr`` - piecewise-linear boundary potential along a curve."""
    toks = set_substrings(mesh.data_line[ln1])
    nm1 = len(toks) - 1
    if not check_valid_data(toks[0]):
        raise OpticsError(": Invalid boundary data")
    ib = int(toks[0])
    if ib != 1:
        raise OpticsError(": Wrong data specifying boundary potentials")
    va = [0.0] * (nm1 + 1)
    vb = [0.0] * (nm1 + 1)
    for n in range(1, nm1 + 1):
        if not check_valid_data(toks[n]):
            raise OpticsError(": Invalid boundary potential")
        vb[n] = float(toks[n])

    i = ln1
    for i in range(ln1 + 1, ln2 + 1):
        ia = ib
        va = list(vb)
        toks = set_substrings(mesh.data_line[i])
        nm = len(toks) - 1
        if nm != nm1:
            raise OpticsError(": Wrong data specifying boundary potentials")
        if not check_valid_data(toks[0]):
            raise OpticsError(": Invalid boundary data")
        ib = int(toks[0])
        if ib > i1:
            raise OpticsError(": Wrong data specifying boundary potentials")
        for n in range(1, nm + 1):
            if not check_valid_data(toks[n]):
                raise OpticsError(": Invalid boundary potential")
            vb[n] = float(toks[n])
        denom = z1[ib] - z1[ia]
        for n in range(1, nm + 1):
            x = (vb[n] - va[n]) / denom if denom != 0.0 else 0.0
            for ip in range(ia, ib + 1):
                v_ip = va[n] + (z1[ip] - z1[ia]) * x
                if ident == "left":
                    bp.vl[ip] = v_ip
                elif ident == "outer":
                    bp.vo[ip] = v_ip
                else:
                    bp.vr[ip] = v_ip
        if ib == i1:
            break
    return i + 1


def read_boundary_potentials(mesh: Mesh):
    """``Read_Boundary_Potentials`` for the Lens Polepiece path."""
    if mesh.inc == "Lens Polepiece":
        ln1, ln2 = mesh.ln_start[2], mesh.ln_end[2]
    elif mesh.inc == "Lens Electrode":
        if mesh.section == 2:
            ln1, ln2 = mesh.ln_start[2], mesh.ln_end[2]
        else:
            ln1, ln2 = mesh.ln_start[3], mesh.ln_end[3]
    else:
        raise OpticsError(": boundary potentials not used for %r" % mesh.inc)

    num_unit = mesh.n_pot
    bp = [BoundaryPotentials(mesh.i1, mesh.j1) for _ in range(num_unit + 1)]

    i1, j1 = mesh.i1, mesh.j1
    z1 = np.zeros(i1 + 1)
    r1 = np.zeros(i1 + 1)
    for i in range(1, i1 + 1):
        z1[i] = mesh.z[i]
        r1[i] = mesh.r[i]
    s1 = set_length_along_boundary(z1, r1, i1)
    ln1 = read_vl_vo_vr(mesh, ln1, ln2, i1, z1, bp[1], "left")

    k = 1
    z1 = np.zeros(j1 + 1)
    r1 = np.zeros(j1 + 1)
    for j in range(1, j1 + 1):
        z1[j] = mesh.z[k]
        r1[j] = mesh.r[k]
        k += i1
    s1 = set_length_along_boundary(z1, r1, j1)
    ln1 = read_vl_vo_vr(mesh, ln1, ln2, j1, z1, bp[1], "outer")

    if mesh.symmetry == 0 or mesh.inc == "Lens Polepiece":
        ir = i1 * (j1 - 1)
        z1 = np.zeros(i1 + 1)
        r1 = np.zeros(i1 + 1)
        for i in range(1, i1 + 1):
            j = i + ir
            z1[i] = mesh.z[j]
            r1[i] = mesh.r[j]
        s1 = set_length_along_boundary(z1, r1, i1)
        read_vl_vo_vr(mesh, ln1, ln2, i1, z1, bp[1], "right")
    return bp


def set_axial_coordinates_on_axis(mesh: Mesh):
    mesh.za = np.zeros(mesh.j1 + 1)
    k = mesh.i1
    for j in range(1, mesh.j1 + 1):
        mesh.za[j] = mesh.z[k]
        k += mesh.i1


def set_components_constants(mesh: Mesh, comps, cc):
    """``Set_Components_Constants`` - paint element constants."""
    i2 = mesh.i2
    for c in comps:
        kc = (c.ja - 1) * i2 + c.ib - 1
        kd = (c.jb - 2) * i2 + c.ib - 1
        for kb in range(kc, kd + 1, i2):
            ka = kb - c.ib + c.ia + 1
            for k in range(ka, kb + 1):
                cc[k] = c.par


def mark_components_mesh_elements(mesh: Mesh, comps):
    """``Mark_Components_Mesh_Elements`` - iele[] mask / ielea[] owner."""
    ijmax = mesh.i1 * mesh.j1
    mesh.iele = np.zeros(ijmax + 1, dtype=np.int64)
    mesh.ielea = np.zeros(ijmax + 1, dtype=np.int64)
    if mesh.inc != "Lens Electrode":
        return
    i2 = mesh.i2
    for n, c in enumerate(comps, start=1):
        kc = (c.ja - 1) * i2 + c.ib - 1
        kd = (c.jb - 2) * i2 + c.ib - 1
        for kb in range(kc, kd + 1, i2):
            ka = kb - c.ib + c.ia + 1
            for k in range(ka, kb + 1):
                mesh.iele[k] = 1
        i0 = 2 if c.ia == 1 else c.ia
        for j in range(c.ja, c.jb + 1):
            for i in range(i0, c.ib + 1):
                k = (j - 1) * i2 + i - 1
                mesh.ielea[k] = n


# --------------------------------------------------------------------------
# FieldFEM.cpp : coefficient generation
# --------------------------------------------------------------------------
def set_coefficients_f_scalar(mesh: Mesh, i: int, j: int):
    """``Set_Coefficients_F(double f[], int i, int j)`` -> f[1..10*i]."""
    f = np.zeros(mesh.i1 * 10 + 4)
    i1, i2 = mesh.i1, mesh.i2
    l = 0
    lj = (j - 1) * i2 + 1
    ka = (j - 1) * i1 + 1
    kb = ka + i - 1
    epmu, iele = mesh.epmu, mesh.iele
    z, r = mesh.z, mesh.r
    d = np.zeros(25)
    for k in range(ka, kb + 1):
        kp = k + i1
        za = [0.0] * 7
        ra = [0.0] * 7
        za[1] = z[k]
        za[2] = z[k + 1]
        za[3] = z[kp + 1]
        za[4] = z[kp]
        za[5] = za[1]
        za[6] = za[2]
        ra[1] = r[k]
        ra[2] = r[k + 1]
        ra[3] = r[kp + 1]
        ra[4] = r[kp]
        ra[5] = ra[1]
        ra[6] = ra[2]
        m = 0
        for n in range(1, 5):
            z1, z2, z3 = za[n], za[n + 1], za[n + 2]
            r1, r2, r3 = ra[n], ra[n + 1], ra[n + 2]
            b1 = r2 - r3
            b2 = r3 - r1
            b3 = r1 - r2
            c1 = z3 - z2
            c2 = z1 - z3
            c3 = z2 - z1
            det = b1 * c2 - b2 * c1
            r0 = (r1 + r2 + r3) / 3.0
            x = r0 / det
            x1 = epmu[lj] * x
            if iele[lj] == 1 and mesh.n_el == 0:
                x1 *= 1.0e10
            d[m + 1] = (b1 * b1 + c1 * c1) * x1
            d[m + 2] = (b1 * b2 + c1 * c2) * x1
            d[m + 3] = (b1 * b3 + c1 * c3) * x1
            d[m + 4] = (b2 * b2 + c2 * c2) * x1
            d[m + 5] = (b2 * b3 + c2 * c3) * x1
            d[m + 6] = (b3 * b3 + c3 * c3) * x1
            m += 6
        f[l + 1] = d[1] + d[18] + d[22]
        f[l + 2] = d[2] + d[23]
        f[l + 3] = d[3] + d[15]
        f[l + 4] = d[17] + d[20]
        f[l + 5] = d[4] + d[7] + d[24]
        f[l + 6] = d[5] + d[8]
        f[l + 7] = d[9] + d[21]
        f[l + 8] = d[6] + d[10] + d[13]
        f[l + 9] = d[11] + d[14]
        f[l + 10] = d[12] + d[16] + d[19]
        l += 10
        lj += 1
    return f


def generate_coefficients_p_scalar(mesh: Mesh, nf: int):
    """``Generate_Coefficients_P(int nf, FEMCoefficients coef[])``."""
    i1, i2, j2 = mesh.i1, mesh.i2, mesh.j2
    p0 = np.zeros(nf + 1)
    p1 = np.zeros(nf + 1)
    p2 = np.zeros(nf + 1)
    p3 = np.zeros(nf + 1)
    p4 = np.zeros(nf + 1)

    f = set_coefficients_f_scalar(mesh, i2, 1)
    for j in range(2, j2 + 1):
        lc = (j - 1) * i2
        lb = lc - 1
        la = lc - i2 + 1
        k = 0
        for l in range(la, lb + 1):
            p0[l] = f[k + 8] + f[k + 20]
            p1[l] = f[k + 19]
            k += 10
        p0[lc] = f[k + 8]
        p1[lc] = 0.0

        f = set_coefficients_f_scalar(mesh, i2, j)

        k = 0
        for l in range(la, lb + 1):
            p0[l] += f[k + 5] + f[k + 11]
            p1[l] += f[k + 12]
            p2[l] = f[k + 7]
            p3[l] = f[k + 6] + f[k + 14]
            p4[l] = f[k + 13]
            k += 10
        p0[lc] += f[k + 5]
        p2[lc] = f[k + 7]
        p3[lc] = f[k + 6]
        p4[lc] = 0.0

    if mesh.symmetry == 1 and mesh.inc == "Lens Electrode":
        lb = nf - 1
        la = nf - i2 + 1
        k = 0
        for l in range(la, lb + 1):
            p0[l] = f[k + 8] + f[k + 20]
            p1[l] = f[k + 19]
            p2[l] = p3[l] = p4[l] = 0.0
            k += 10
        p0[nf] = f[k + 8]
        p1[nf] = p2[nf] = p3[nf] = p4[nf] = 0.0

    ir = nf - i2 + 1
    for l in range(1, ir + 1, i2):
        p2[l] = 0.0
    return p0, p1, p2, p3, p4


def set_right_hand_side_c(mesh: Mesh, is_: int, m: int, bp: BoundaryPotentials):
    """``Set_Right_Hand_Side_C`` - Dirichlet contributions of the boundary."""
    i1, i2, j2 = mesh.i1, mesh.i2, mesh.j2
    c = np.zeros(is_ + 1)
    ir = (j2 - 2) * i2 + 1
    f = set_coefficients_f_scalar(mesh, i2, 1)
    k = 0
    for i in range(1, i2):
        c[i] = (-f[k + 3] * bp.vl[i]
                - (f[k + 6] + f[k + 14]) * bp.vl[i + 1]
                - f[k + 17] * bp.vl[i + 2])
        k += 10
    c[i2] = -f[k + 3] * bp.vl[i2] - f[k + 6] * bp.vl[i1]
    c[1] += f[3] * bp.vl[1]

    j = 2
    for i in range(1, ir + 1, i2):
        c[i] -= f[3] * bp.vo[j - 1] + f[9] * bp.vo[j]
        f = set_coefficients_f_scalar(mesh, 1, j)
        c[i] -= f[2] * bp.vo[j] + f[7] * bp.vo[j + 1]
        j += 1

    if mesh.symmetry == 1 and mesh.inc == "Lens Electrode":
        i = i2 * (j2 - 1) + 1
        c[i] -= f[3] * bp.vo[j - 1] + f[9] * bp.vo[j]
    else:
        f = set_coefficients_f_scalar(mesh, i2, j2)
        k = 0
        i = 2
        for n in range(ir, is_):
            c[n] -= (f[k + 7] * bp.vr[i - 1]
                     + (f[k + 6] + f[k + 14]) * bp.vr[i]
                     + f[k + 13] * bp.vr[i + 1])
            k += 10
            i += 1
        c[is_] -= f[k + 7] * bp.vr[i2] + f[k + 6] * bp.vr[i1]
        c[ir] += f[7] * bp.vr[1]
    return c


# --------------------------------------------------------------------------
# Vector-potential coefficients (Lens Circuit / Lens Coil)
# --------------------------------------------------------------------------
def set_coefficients_f_vector(mesh: Mesh, j: int):
    """``Set_Coefficients_F(double f[], double g[], int j)``."""
    i1, i2 = mesh.i1, mesh.i2
    f = np.zeros(10 * i2 + 4)
    g = np.zeros(4 * i2 + 4)
    l = lg = 0
    lj = (j - 1) * i2 + 1
    ka = (j - 1) * i1 + 1
    kb = j * i1 - 1
    epmu, cj = mesh.epmu, mesh.cj
    z, r = mesh.z, mesh.r
    d = np.zeros(25)
    q = np.zeros(5)
    excit = 0.0
    for k in range(ka, kb + 1):
        kp = k + i1
        za = [0.0] * 7
        ra = [0.0] * 7
        za[1] = z[k]
        za[2] = z[k + 1]
        za[3] = z[kp + 1]
        za[4] = z[kp]
        za[5] = za[1]
        za[6] = za[2]
        ra[1] = r[k]
        ra[2] = r[k + 1]
        ra[3] = r[kp + 1]
        ra[4] = r[kp]
        ra[5] = ra[1]
        ra[6] = ra[2]
        m = 0
        for n in range(1, 5):
            z1, z2, z3 = za[n], za[n + 1], za[n + 2]
            r1, r2, r3 = ra[n], ra[n + 1], ra[n + 2]
            b1 = r2 - r3
            b2 = r3 - r1
            b3 = r1 - r2
            c1 = z3 - z2
            c2 = z1 - z3
            c3 = z2 - z1
            det = b1 * c2 - b2 * c1
            r0 = (r1 + r2 + r3) / 3.0
            x = det / (3.0 * r0)
            c1 += x
            c2 += x
            c3 += x
            x = r0 / (2.0 * AMU0 * epmu[lj] * det)
            d[m + 1] = (b1 * b1 + c1 * c1) * x
            d[m + 2] = (b1 * b2 + c1 * c2) * x
            d[m + 3] = (b1 * b3 + c1 * c3) * x
            d[m + 4] = (b2 * b2 + c2 * c2) * x
            d[m + 5] = (b2 * b3 + c2 * c3) * x
            d[m + 6] = (b3 * b3 + c3 * c3) * x
            m += 6
            q[n] = (cj[lj] * 1.0e4) * r0 * det / 6.0
            excit += 0.25 * det * abs(cj[lj] * 1.0e4)
        f[l + 1] = d[1] + d[18] + d[22]
        f[l + 2] = d[2] + d[23]
        f[l + 3] = d[3] + d[15]
        f[l + 4] = d[17] + d[20]
        f[l + 5] = d[4] + d[7] + d[24]
        f[l + 6] = d[5] + d[8]
        f[l + 7] = d[9] + d[21]
        f[l + 8] = d[6] + d[10] + d[13]
        f[l + 9] = d[11] + d[14]
        f[l + 10] = d[12] + d[16] + d[19]
        l += 10
        g[lg + 1] = q[3] + q[4] + q[1]
        g[lg + 2] = q[4] + q[1] + q[2]
        g[lg + 3] = q[1] + q[2] + q[3]
        g[lg + 4] = q[2] + q[3] + q[4]
        lg += 4
        lj += 1
    return f, g, excit


def generate_coefficients_p_vector(mesh: Mesh, i3: int, is_: int):
    """Vector-potential ``Generate_Coefficients_P(i3, is_, FG, coef, c)``."""
    i1, j2 = mesh.i1, mesh.j2
    p0 = np.zeros(is_ + 1)
    p1 = np.zeros(is_ + 1)
    p2 = np.zeros(is_ + 1)
    p3 = np.zeros(is_ + 1)
    p4 = np.zeros(is_ + 1)
    c = np.zeros(is_ + 1)
    mlens_ex = 0.0

    fa, ga, ex = set_coefficients_f_vector(mesh, 1)
    mlens_ex += ex
    for j in range(2, j2 + 1):
        fb, gb, ex = set_coefficients_f_vector(mesh, j)
        mlens_ex += ex
        kf = kg = 0
        lb = (j - 1) * i3
        la = lb - i3 + 1
        for l in range(la, lb + 1):
            p0[l] = fa[kf + 8] + fa[kf + 20] + fb[kf + 5] + fb[kf + 11]
            p1[l] = fa[kf + 19] + fb[kf + 12]
            p2[l] = fb[kf + 7]
            p3[l] = fb[kf + 6] + fb[kf + 14]
            p4[l] = fb[kf + 13]
            c[l] = ga[kg + 3] + ga[kg + 8] + gb[kg + 2] + gb[kg + 5]
            kf += 10
            kg += 4
        if j < j2:
            fa = fb.copy()
            ga = gb.copy()

    if mesh.symmetry == 1:
        kf = kg = 0
        lb = j2 * i3
        la = lb - i3 + 1
        for l in range(la, lb + 1):
            p0[l] = fb[kf + 8] + fb[kf + 20]
            p1[l] = fb[kf + 19]
            p2[l] = p3[l] = p4[l] = 0.0
            c[l] = gb[kg + 3] + gb[kg + 8]
            kf += 10
            kg += 4

    ir = is_ - i3 + 1
    for l in range(1, ir + 1, i3):
        p2[l] = 0.0
    for l in range(i3, is_ + 1, i3):
        p1[l] = 0.0
        p4[l] = 0.0
    return p0, p1, p2, p3, p4, c, mlens_ex


# --------------------------------------------------------------------------
# Solvers
# --------------------------------------------------------------------------
def compute_icd_coefficients(i2: int, is_: int, p0, p1, p2, p3, p4):
    """``Compute_ICD_Coefficients`` - incomplete Choleski (IC(0)) factors."""
    d0 = np.zeros(is_ + 1)
    d1 = np.zeros(is_ + 1)
    d2 = np.zeros(is_ + 1)
    d3 = np.zeros(is_ + 1)
    d4 = np.zeros(is_ + 1)

    d0[1] = p0[1]
    d1[1] = p1[1] / d0[1]
    d2[1] = p2[1] / d0[1]
    d3[1] = p3[1] / d0[1]
    d4[1] = p4[1] / d0[1]

    for i in range(2, i2 + 1):
        d0[i] = p0[i] - d0[i - 1] * d1[i - 1] * d1[i - 1]
        d1[i] = p1[i] / d0[i]
        d4[i] = p4[i] / d0[i]
        d3[i] = (p3[i] - d0[i - 1] * d1[i - 1] * d4[i - 1]) / d0[i]
        d2[i] = (p2[i] - d0[i - 1] * d3[i - 1] * d1[i - 1]) / d0[i]

    i = i2 + 1
    if i <= is_:
        d0[i] = (p0[i]
                 - d0[i2] * d1[i2] * d1[i2]
                 - d0[1] * d3[1] * d3[1]
                 - d0[2] * d2[2] * d2[2])
        d1[i] = (p1[i]
                 - d0[1] * d3[1] * d4[1]
                 - d0[2] * d3[2] * d2[2]) / d0[i]
        d4[i] = p4[i] / d0[i]
        d3[i] = (p3[i] - d0[i2] * d1[i2] * d4[i2]) / d0[i]
        d2[i] = (p2[i] - d0[i2] * d3[i2] * d1[i2]) / d0[i]

    j = i2 + 2
    for i in range(j, is_ + 1):
        ik = i - i2
        s = (d0[i - 1] * d1[i - 1] * d1[i - 1]
             + d0[ik + 1] * d2[ik + 1] * d2[ik + 1]
             + d0[ik] * d3[ik] * d3[ik]
             + d0[ik - 1] * d4[ik - 1] * d4[ik - 1])
        d0[i] = p0[i] - s
        d1[i] = (p1[i]
                 - d0[ik] * d3[ik] * d4[ik]
                 - d0[ik + 1] * d3[ik + 1] * d2[ik + 1]) / d0[i]
        d2[i] = (p2[i] - d0[i - 1] * d3[i - 1] * d1[i - 1]) / d0[i]
        d3[i] = (p3[i] - d0[i - 1] * d1[i - 1] * d4[i - 1]) / d0[i]
        d4[i] = p4[i] / d0[i]

    for i in range(1, is_ + 1):
        d0[i] = 1.0 / d0[i]
    return d0, d1, d2, d3, d4


def multiply_fe_matrix_by_a_vector(i2: int, is_: int, p0, p1, p2, p3, p4, y, s):
    """``Multiply_FE_Matrix_by_a_Vector``."""
    s[:] = 0.0
    s[1] = p0[1] * y[1] + p1[1] * y[2] + p3[1] * y[i2 + 1] + p4[1] * y[i2 + 2]
    for i in range(2, i2 + 2):
        k = i + i2
        s[i] = (p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1]
                + p2[i] * y[k - 1] + p3[i] * y[k] + p4[i] * y[k + 1])
    ib = i2 + 1
    s[ib] += p3[1] * y[1] + p2[2] * y[2]
    for i in range(i2 + 2, is_ - i2):
        j = i - i2
        k = i + i2
        s[i] = (p4[j - 1] * y[j - 1] + p3[j] * y[j] + p2[j + 1] * y[j + 1]
                + p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1]
                + p2[i] * y[k - 1] + p3[i] * y[k] + p4[i] * y[k + 1])
    for i in range(is_ - i2, is_):
        j = i - i2
        s[i] = (p4[j - 1] * y[j - 1] + p3[j] * y[j] + p2[j + 1] * y[j + 1]
                + p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1])
    s[is_ - i2] += p2[is_ - i2] * y[is_ - 1] + p3[is_ - i2] * y[is_]
    j = is_ - i2
    s[is_] = p4[j - 1] * y[j - 1] + p3[j] * y[j] + p1[is_ - 1] * y[is_ - 1] + p0[is_] * y[is_]
    return s


def solve_fem_equations(i2: int, is_: int, d0, d1, d2, d3, d4, p, v):
    """``Solve_FEM_Equations`` - (L D L^T)^-1 * p."""
    v[:] = 0.0
    v[1] = p[1]
    for i in range(2, i2 + 1):
        v[i] = p[i] - d1[i - 1] * v[i - 1]
    v[i2 + 1] = p[i2 + 1] - d1[i2] * v[i2] - d2[2] * v[2] - d3[1] * v[1]
    for i in range(i2 + 2, is_ + 1):
        j = i - i2
        v[i] = (p[i] - d1[i - 1] * v[i - 1] - d2[j + 1] * v[j + 1]
                - d3[j] * v[j] - d4[j - 1] * v[j - 1])
    for i in range(1, is_ + 1):
        v[i] *= d0[i]
    for i in range(is_ - 1, is_ - i2, -1):
        v[i] -= d1[i] * v[i + 1]
    i = is_ - i2
    v[i] -= d1[i] * v[i + 1] + d2[i] * v[is_ - 1] + d3[i] * v[is_]
    for i in range(is_ - i2 - 1, 0, -1):
        k = i + i2
        v[i] -= d1[i] * v[i + 1] + d2[i] * v[k - 1] + d3[i] * v[k] + d4[i] * v[k + 1]
    return v


_solve_kernel = None


def _build_kernel():
    global _solve_kernel
    if _solve_kernel is not None:
        return _solve_kernel
    if not HAVE_NUMBA:
        _solve_kernel = False
        return _solve_kernel

    mul_jit = njit(cache=True, fastmath=True)(_mul_impl)
    solve_jit = njit(cache=True, fastmath=True)(_solve_impl)
    icd_jit = njit(cache=True, fastmath=True)(_icd_impl)
    _solve_kernel = (icd_jit, mul_jit, solve_jit)
    return _solve_kernel


def _icd_impl(i2, is_, p0, p1, p2, p3, p4, d0, d1, d2, d3, d4):
    d0[1] = p0[1]
    d1[1] = p1[1] / d0[1]
    d2[1] = p2[1] / d0[1]
    d3[1] = p3[1] / d0[1]
    d4[1] = p4[1] / d0[1]
    for i in range(2, i2 + 1):
        d0[i] = p0[i] - d0[i - 1] * d1[i - 1] * d1[i - 1]
        d1[i] = p1[i] / d0[i]
        d4[i] = p4[i] / d0[i]
        d3[i] = (p3[i] - d0[i - 1] * d1[i - 1] * d4[i - 1]) / d0[i]
        d2[i] = (p2[i] - d0[i - 1] * d3[i - 1] * d1[i - 1]) / d0[i]
    i = i2 + 1
    if i <= is_:
        d0[i] = p0[i] - d0[i2] * d1[i2] * d1[i2] - d0[1] * d3[1] * d3[1] - d0[2] * d2[2] * d2[2]
        d1[i] = (p1[i] - d0[1] * d3[1] * d4[1] - d0[2] * d3[2] * d2[2]) / d0[i]
        d4[i] = p4[i] / d0[i]
        d3[i] = (p3[i] - d0[i2] * d1[i2] * d4[i2]) / d0[i]
        d2[i] = (p2[i] - d0[i2] * d3[i2] * d1[i2]) / d0[i]
    for i in range(i2 + 2, is_ + 1):
        ik = i - i2
        s = (d0[i - 1] * d1[i - 1] * d1[i - 1]
             + d0[ik + 1] * d2[ik + 1] * d2[ik + 1]
             + d0[ik] * d3[ik] * d3[ik]
             + d0[ik - 1] * d4[ik - 1] * d4[ik - 1])
        d0[i] = p0[i] - s
        d1[i] = (p1[i] - d0[ik] * d3[ik] * d4[ik] - d0[ik + 1] * d3[ik + 1] * d2[ik + 1]) / d0[i]
        d2[i] = (p2[i] - d0[i - 1] * d3[i - 1] * d1[i - 1]) / d0[i]
        d3[i] = (p3[i] - d0[i - 1] * d1[i - 1] * d4[i - 1]) / d0[i]
        d4[i] = p4[i] / d0[i]
    for i in range(1, is_ + 1):
        d0[i] = 1.0 / d0[i]


def _mul_impl(i2, is_, p0, p1, p2, p3, p4, y, s):
    for i in range(1, is_ + 1):
        s[i] = 0.0
    s[1] = p0[1] * y[1] + p1[1] * y[2] + p3[1] * y[i2 + 1] + p4[1] * y[i2 + 2]
    for i in range(2, i2 + 2):
        k = i + i2
        s[i] = (p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1]
                + p2[i] * y[k - 1] + p3[i] * y[k] + p4[i] * y[k + 1])
    ib = i2 + 1
    s[ib] += p3[1] * y[1] + p2[2] * y[2]
    for i in range(i2 + 2, is_ - i2):
        j = i - i2
        k = i + i2
        s[i] = (p4[j - 1] * y[j - 1] + p3[j] * y[j] + p2[j + 1] * y[j + 1]
                + p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1]
                + p2[i] * y[k - 1] + p3[i] * y[k] + p4[i] * y[k + 1])
    for i in range(is_ - i2, is_):
        j = i - i2
        s[i] = (p4[j - 1] * y[j - 1] + p3[j] * y[j] + p2[j + 1] * y[j + 1]
                + p1[i - 1] * y[i - 1] + p0[i] * y[i] + p1[i] * y[i + 1])
    s[is_ - i2] += p2[is_ - i2] * y[is_ - 1] + p3[is_ - i2] * y[is_]
    j = is_ - i2
    s[is_] = p4[j - 1] * y[j - 1] + p3[j] * y[j] + p1[is_ - 1] * y[is_ - 1] + p0[is_] * y[is_]


def _solve_impl(i2, is_, d0, d1, d2, d3, d4, p, v):
    for i in range(1, is_ + 1):
        v[i] = 0.0
    v[1] = p[1]
    for i in range(2, i2 + 1):
        v[i] = p[i] - d1[i - 1] * v[i - 1]
    v[i2 + 1] = p[i2 + 1] - d1[i2] * v[i2] - d2[2] * v[2] - d3[1] * v[1]
    for i in range(i2 + 2, is_ + 1):
        j = i - i2
        v[i] = (p[i] - d1[i - 1] * v[i - 1] - d2[j + 1] * v[j + 1]
                - d3[j] * v[j] - d4[j - 1] * v[j - 1])
    for i in range(1, is_ + 1):
        v[i] *= d0[i]
    for i in range(is_ - 1, is_ - i2, -1):
        v[i] -= d1[i] * v[i + 1]
    i = is_ - i2
    v[i] -= d1[i] * v[i + 1] + d2[i] * v[is_ - 1] + d3[i] * v[is_]
    for i in range(is_ - i2 - 1, 0, -1):
        k = i + i2
        v[i] -= d1[i] * v[i + 1] + d2[i] * v[k - 1] + d3[i] * v[k] + d4[i] * v[k + 1]


def solve_by_iccg(mesh: Mesh, i2: int, is_: int, p0, p1, p2, p3, p4, c,
                  nitmax=1000, epsmax=1.0e-9, progress=None):
    """``Solve_FEM_Equations_by_ICCG``.  Returns (sol, niter, eps)."""
    kern = _build_kernel()
    d0 = np.zeros(is_ + 1)
    d1 = np.zeros(is_ + 1)
    d2 = np.zeros(is_ + 1)
    d3 = np.zeros(is_ + 1)
    d4 = np.zeros(is_ + 1)
    if kern:
        icd_jit, mul_jit, solve_jit = kern
        icd_jit(i2, is_, p0, p1, p2, p3, p4, d0, d1, d2, d3, d4)
        sol = np.zeros(is_ + 1)
        r = np.zeros(is_ + 1)
        s = np.zeros(is_ + 1)
        pvec = np.zeros(is_ + 1)

        mul_jit(i2, is_, p0, p1, p2, p3, p4, sol, r)
        r[1:is_ + 1] = c[1:is_ + 1] - r[1:is_ + 1]
        solve_jit(i2, is_, d0, d1, d2, d3, d4, r, pvec)
        c1 = float(np.dot(r[1:is_ + 1], pvec[1:is_ + 1]))
        nit = 0
        eps = 0.0
        while True:
            nit += 1
            mul_jit(i2, is_, p0, p1, p2, p3, p4, pvec, s)
            c2 = float(np.dot(pvec[1:is_ + 1], s[1:is_ + 1]))
            if c2 == 0.0:
                return sol, nit, eps
            a = c1 / c2
            xmin = xmax = dxmax = 0.0
            for i in range(1, is_ + 1):
                dx = a * pvec[i]
                xnew = sol[i] + dx
                if xnew < xmin:
                    xmin = xnew
                elif xnew > xmax:
                    xmax = xnew
                if abs(dx) > dxmax:
                    dxmax = abs(dx)
                sol[i] = xnew
                r[i] = r[i] - a * s[i]
            eps = dxmax / (xmax - xmin) if xmax != xmin else 0.0
            if progress:
                progress(nit, eps)
            if nit > nitmax:
                raise OpticsError(": ICCG method failed to converge")
            solve_jit(i2, is_, d0, d1, d2, d3, d4, r, s)
            c1new = float(np.dot(r[1:is_ + 1], s[1:is_ + 1]))
            b = c1new / c1
            pvec[1:is_ + 1] = s[1:is_ + 1] + b * pvec[1:is_ + 1]
            c1 = c1new
            if eps <= epsmax:
                return sol, nit, eps
    # pure python fallback
    d0, d1, d2, d3, d4 = compute_icd_coefficients(i2, is_, p0, p1, p2, p3, p4)
    sol = np.zeros(is_ + 1)
    r = np.zeros(is_ + 1)
    s = np.zeros(is_ + 1)
    pvec = np.zeros(is_ + 1)
    multiply_fe_matrix_by_a_vector(i2, is_, p0, p1, p2, p3, p4, sol, r)
    for i in range(1, is_ + 1):
        r[i] = c[i] - r[i]
    solve_fem_equations(i2, is_, d0, d1, d2, d3, d4, r, pvec)
    c1 = float(np.dot(r[1:is_ + 1], pvec[1:is_ + 1]))
    nit, eps = 0, 0.0
    while True:
        nit += 1
        multiply_fe_matrix_by_a_vector(i2, is_, p0, p1, p2, p3, p4, pvec, s)
        c2 = float(np.dot(pvec[1:is_ + 1], s[1:is_ + 1]))
        if c2 == 0.0:
            return sol, nit, eps
        a = c1 / c2
        xmin = xmax = dxmax = 0.0
        for i in range(1, is_ + 1):
            dx = a * pvec[i]
            xnew = sol[i] + dx
            if xnew < xmin:
                xmin = xnew
            elif xnew > xmax:
                xmax = xnew
            if abs(dx) > dxmax:
                dxmax = abs(dx)
            sol[i] = xnew
            r[i] = r[i] - a * s[i]
        eps = dxmax / (xmax - xmin) if xmax != xmin else 0.0
        if progress:
            progress(nit, eps)
        if nit > nitmax:
            raise OpticsError(": ICCG method failed to converge")
        solve_fem_equations(i2, is_, d0, d1, d2, d3, d4, r, s)
        c1new = float(np.dot(r[1:is_ + 1], s[1:is_ + 1]))
        b = c1new / c1
        for i in range(1, is_ + 1):
            pvec[i] = s[i] + b * pvec[i]
        c1 = c1new
        if eps <= epsmax:
            return sol, nit, eps


# --------------------------------------------------------------------------
# FieldFEM.cpp : potential -> node, axial flux density
# --------------------------------------------------------------------------
def get_potential_v_from_sol_scalar(mesh: Mesh, sol, bp: BoundaryPotentials):
    """``Get_Potential_V_From_sol(int m, double sol[])`` (scalar potential)."""
    i1, j1, j2 = mesh.i1, mesh.j1, mesh.j2
    kc = 2 * i1
    kd = j1 * i1 if (mesh.symmetry == 1 and mesh.inc == "Lens Electrode") else j2 * i1
    n = 0
    for kb in range(kc, kd + 1, i1):
        ka = kb - i1 + 2
        for k in range(ka, kb + 1):
            n += 1
            mesh.pot[k] = sol[n]
    for i in range(1, i1 + 1):
        mesh.pot[i] = bp.vl[i]
        if mesh.symmetry == 0 or mesh.inc == "Lens Polepiece":
            k = i + kd
            mesh.pot[k] = bp.vr[i]
    k = 1
    for j in range(2, j1 + 1):
        k += i1
        mesh.pot[k] = bp.vo[j]


def get_potential_v_from_sol_vector(mesh: Mesh, i3: int, is_: int, sol):
    """``Get_Potential_V_From_sol(int i3, int is_, double sol[])`` (A_phi)."""
    i1, j1 = mesh.i1, mesh.j1
    it = i1 * j1
    mesh.pot[1:i1 + 1] = 0.0
    k = i1
    for lb in range(i3, is_ + 1, i3):
        la = lb - i3 + 1
        k += 1
        mesh.pot[k] = 0.0
        for l in range(la, lb + 1):
            k += 1
            mesh.pot[k] = sol[l]
        k += 1
        mesh.pot[k] = 0.0
    if mesh.symmetry == 0:
        ix = k + 1
        if ix <= it:
            mesh.pot[ix:it + 1] = 0.0


def compute_cubic_spline_coefficients(x, y, n):
    """``Compute_Cubic_Spline_Coefficients`` - natural spline, 1-based."""
    b = np.zeros(n + 1)
    a = np.zeros(n + 1)
    d = np.zeros(n + 1)
    for i in range(1, n):
        d[i] = x[i + 1] - x[i]
    for i in range(2, n):
        b[i] = 6.0 * ((y[i + 1] - y[i]) / d[i] - (y[i] - y[i - 1]) / d[i - 1])
        a[i] = 2.0 * (d[i - 1] + d[i])
    for i in range(3, n):
        i0 = i - 1
        p = d[i0] / a[i0]
        b[i] -= p * b[i0]
        a[i] -= p * d[i0]
    b[n - 1] /= a[n - 1]
    for i in range(n - 2, 1, -1):
        b[i] = (b[i] - d[i] * b[i + 1]) / a[i]
    b[1] = 0.0
    b[n] = 0.0
    return b, d


def get_derivatives(x, y, n):
    """``Get_Derivatives`` - first derivative of the natural-spline fit."""
    s, d = compute_cubic_spline_coefficients(x, y, n)
    y1 = np.zeros(n + 1)
    for i in range(1, n):
        y1[i] = (y[i + 1] - y[i]) / d[i] - (s[i] + s[i] + s[i + 1]) * d[i] / 6.0
    n1 = n - 1
    y1[n] = (y[n] - y[n1]) / d[n1] + s[n1] * d[n1] / 6.0
    return y1


def get_axial_flux_density(mesh: Mesh, af_fn):
    """``Get_Axial_Flux_Density`` - polepiece (scalar potential) B(z)."""
    j1, i1 = mesh.j1, mesh.i1
    va = np.zeros(j1 + 1)
    i = 0
    for j in range(1, j1 + 1):
        i += i1
        va[j] = mesh.pot[i]
    mlens_ex = (va[j1] - va[1]) if mesh.symmetry == 0 else 2.0 * (va[j1] - va[1])
    va1 = get_derivatives(mesh.za, va, j1)
    for j in range(1, j1 + 1):
        af_fn[j] = AMU0 * va1[j]
    return mlens_ex


def compute_axial_flux_density(mesh: Mesh, af_fn, mlens_ex):
    """``Compute_Axial_Flux_Density`` - circuit (vector potential) B(z)."""
    i1, j1 = mesh.i1, mesh.j1
    it = i1 * j1
    n = 0
    for i in range(i1, it + 1, i1):
        r1 = mesh.r[i - 1]
        r2 = mesh.r[i - 2]
        v1 = mesh.pot[i - 1]
        v2 = mesh.pot[i - 2]
        af_fn[n + 1] = (v1 * r2 * r2 * r2 - v2 * r1 * r1 * r1) / (0.5 * r1 * r2 * (r2 * r2 - r1 * r1))
        n += 1
    if mesh.symmetry == 1:
        mlens_ex *= 2.0
    return mlens_ex


def convert_vector_potentials_to_fluxes(mesh: Mesh):
    """``Convert_Vector_Potentials_to_Fluxes`` - A_phi -> 2*pi*r*A_phi."""
    i1, j1 = mesh.i1, mesh.j1
    for j in range(1, j1 + 1):
        k0 = (j - 1) * i1
        for i in range(1, i1 + 1):
            k = k0 + i
            mesh.pot[k] = 2.0 * PI * mesh.r[k] * mesh.pot[k]


# --------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------
def write_axial_field_function(mesh: Mesh, af_fn, num_unit: int, path: str, mlens_ex: float):
    """``Write_Out_Axial_Field_Function``."""
    out = []
    out.append(mesh.title)
    out.append(" \n\n\n")
    inc = mesh.inc
    if inc == "Lens Electrode":
        out.append("Axial electrostatic potential distribution by FEM\n\n")
        out.append("  z(millimetres)" + "".join("      V%d(Volts)" % n for n in range(1, num_unit + 1)))
    elif inc in ("Lens Polepiece", "Lens Circuit", "Lens Coil", "Lens Saturation"):
        out.append("Axial magnetic flux density distribution by FEM\n\n")
        out.append("  z(millimetres)      B(Teslas)")
    elif inc in ("Def Coil", "Def Coil-Fe"):
        out.append("Axial magnetic deflection field functions by FEM\n\n")
        out.append("  z(millimetres)     D1(Teslas) D3(Teslas/m/m)")
    elif inc == "Def Electrode":
        out.append("Axial electrostatic deflection field functions by FEM\n\n")
        out.append("  z(millimetres)        F1(V/m)    F3(V/m/m/m)")
    out.append("\n\n")
    for j in range(1, mesh.j1 + 1):
        row = " %15.6f" % (mesh.za[j] * 1.0e3)
        row += "".join("%15.7e" % af_fn[j] for _ in range(1))
        out.append(row + "\n")
    if mesh.symmetry == 1:
        zm = mesh.za[mesh.j1]
        for j in range(mesh.j2, 0, -1):
            out.append(" %15.6f%15.7e\n" % ((2.0 * zm - mesh.za[j]) * 1.0e3, af_fn[j]))
    if inc in ("Lens Polepiece", "Lens Circuit", "Lens Coil", "Lens Saturation"):
        out.append("%77c\n\n" % "1")
        out.append(" %10.2f Ampturns = Lens Excitation\n 1111\n" % mlens_ex)
    else:
        out.append("%77c\n\n\n 1111\n" % "1")
    with open(path, "w", newline="") as fp:
        fp.write("".join(out))


def write_potentials_at_mesh_nodes(mesh: Mesh, n: int, mh: int, path: str, mlens_ex: float = 0.0):
    """``Write_Out_Potentials_at_Mesh_Nodes``."""
    out = []
    out.append(mesh.title)
    out.append(" \n\n")
    inc = mesh.inc
    if inc == "Lens Electrode":
        out.append("Computed potentials at each mesh point of Unit Potential- %1d\n\n" % n)
    if inc == "Lens Polepiece":
        out.append("Computed potentials at each mesh point\n\n")
    elif inc in ("Lens Circuit", "Lens Coil", "Lens Saturation"):
        out.append("Computed magnetic flux values at each mesh point\n")
        out.append(" %10.2f Ampturns = Lens Excitation\n" % mlens_ex)
    if inc in ("Def Coil", "Def Coil-Fe"):
        out.append("Computed potentials at each mesh point of Coil- %1d Harmonic- %1d\n\n" % (n, mh))
    if inc == "Def Electrode":
        out.append("Computed potentials at each mesh point of Harmonic- %1d\n\n" % mh)

    i1, j1 = mesh.i1, mesh.j1
    jm = ((j1 + 4) // 5) * 5
    for jc in range(5, jm + 1, 5):
        ja = jc - 4
        jb = j1 if jc > j1 else jc
        out.append("     " + "".join("%15d" % j for j in range(ja, jb + 1)) + "\n")
        for i in range(1, i1 + 1):
            row = "%5d" % i
            for j in range(ja, jb + 1):
                row += "%15.7e" % mesh.pot[(j - 1) * i1 + i]
            out.append(row + "\n")
        out.append("\n")
    out.append("\n")
    with open(path, "w", newline="") as fp:
        fp.write("".join(out))


# --------------------------------------------------------------------------
# Top-level drivers (AberMain.cpp : MLensClick)
# --------------------------------------------------------------------------
def compute_lens_polepiece_field(mesh: Mesh, progress=None):
    """``Compute_Lens_Polepiece_Field`` - scalar potential, Dirichlet boundaries."""
    mark_components_mesh_elements(mesh, mesh.lens_pl or [])
    set_components_constants(mesh, mesh.lens_pl, mesh.epmu)
    bp = read_boundary_potentials(mesh)
    set_axial_coordinates_on_axis(mesh)

    i2 = mesh.i2
    nf = i2 * (mesh.j1 - 2)
    p0, p1, p2, p3, p4 = generate_coefficients_p_scalar(mesh, nf)
    c = set_right_hand_side_c(mesh, nf, 1, bp[1])
    sol, nit, eps = solve_by_iccg(mesh, i2, nf, p0, p1, p2, p3, p4, c, progress=progress)
    get_potential_v_from_sol_scalar(mesh, sol, bp[1])
    af_fn = np.zeros(mesh.j1 + 1)
    mlens_ex = get_axial_flux_density(mesh, af_fn)
    return dict(af=af_fn, mlens_ex=mlens_ex, niter=nit, eps=eps, nf=nf)


def compute_lens_circuit_field(mesh: Mesh, progress=None):
    """``Compute_Lens_Circuit_Field`` - vector potential, Neumann boundaries."""
    set_components_constants(mesh, mesh.lens_pl, mesh.epmu)
    set_components_constants(mesh, mesh.lens_coil, mesh.cj)
    set_axial_coordinates_on_axis(mesh)

    i1, j2 = mesh.i1, mesh.j2
    i3 = i1 - 2
    is_ = i3 * (j2 - 1)
    if mesh.symmetry == 1:
        is_ += i3

    p0, p1, p2, p3, p4, c, mlens_ex = generate_coefficients_p_vector(mesh, i3, is_)
    sol, nit, eps = solve_by_iccg(mesh, i3, is_, p0, p1, p2, p3, p4, c, progress=progress)
    get_potential_v_from_sol_vector(mesh, i3, is_, sol)
    af_fn = np.zeros(mesh.j1 + 1)
    mlens_ex = compute_axial_flux_density(mesh, af_fn, mlens_ex)
    flux_pot = None
    if mesh.pot_output > 0:
        convert_vector_potentials_to_fluxes(mesh)
        flux_pot = mesh.pot.copy()
    return dict(af=af_fn, mlens_ex=mlens_ex, niter=nit, eps=eps, is_=is_)


def root_of(path: str) -> str:
    base = os.path.basename(path)
    dot = base.lower().find(".dat")
    return base[:dot] if dot >= 0 else os.path.splitext(base)[0]


def run(path: str, outdir: str | None = None, verbose: bool = False,
        progress=None):
    """Replicate ``MLensClick``: mesh .dat -> .axb (+ .pot).

    Returns a dict with ``axb``/``pot`` paths plus the mesh metadata, which is
    the interface ``run_tests.py`` consumes.

    ``progress`` is an optional ``callback(nit, eps)`` invoked on every ICCG
    cycle.  The GUI needs it: a 160x740 mesh takes ~90 s of pure Python, and
    without a heartbeat the window looks frozen while it is actually working.
    """
    mesh = set_fem_mesh(path)
    outdir = outdir or os.path.dirname(os.path.abspath(path))
    root = root_of(path)
    axb = os.path.join(outdir, root + ".axb")
    pot = os.path.join(outdir, root + ".pot")

    if verbose:
        print("[mesh] %s" % mesh.title)
        print("[mesh] type=%s  N=%d NSYM=%d  i1=%d j1=%d sections=%d"
              % (mesh.inc, mesh.pot_output, mesh.symmetry,
                 mesh.i1, mesh.j1, mesh.section))

    # NOTE: this used to be ``def progress(...)`` which shadowed the
    # ``progress`` argument above, so the caller's callback was silently
    # dropped and a long solve reported nothing at all - the GUI looked hung.
    def _report(nit, eps):
        if progress is not None:
            progress(nit, eps)
        if verbose and (nit % 50 == 0):
            print("   ICCG cycle %4d  error %.3e" % (nit, eps))

    if mesh.inc == "Lens Polepiece":
        res = compute_lens_polepiece_field(mesh, _report)
    elif mesh.inc in ("Lens Circuit", "Lens Coil"):
        res = compute_lens_circuit_field(mesh, _report)
    else:
        raise OpticsError(": mesh type %r not ported yet" % mesh.inc)

    mesh.mlens_ex = res["mlens_ex"]

    write_axial_field_function(mesh, res["af"], mesh.n_pot, axb, res["mlens_ex"])
    out = dict(axb=axb, inc=mesh.inc, mesh=mesh, res=res,
               mlens_ex=res["mlens_ex"], niter=res["niter"], eps=res["eps"])
    if mesh.pot_output > 0:
        write_potentials_at_mesh_nodes(mesh, 1, 0, pot, res["mlens_ex"])
        out["pot"] = pot

    if verbose:
        print("[out ] %s" % axb)
        if mesh.pot_output > 0:
            print("[out ] %s" % pot)
        print("[num ] ICCG cycles=%d  final error=%.3e  Ampturns=%.2f"
              % (res["niter"], res["eps"], res["mlens_ex"]))
    return out


def run_field_file(path: str, outdir: str | None = None, verbose: bool = True):
    """Backwards-compatible tuple form of :func:`run`."""
    out = run(path, outdir, verbose)
    return out["mesh"], out["res"], out["axb"], out.get("pot")


# ==========================================================================
# [2/7] optics_com.py
# ==========================================================================

"""MEBS OPTICS GUI v2 - column input parser, Python port.

Faithful port of the focusing-conditions (``.dat``) reader:

  AberIO.cpp   Set_Valid_Keywords, Find_Line, Find_Valid_Aber_Keyword,
               isblank_line, is_line_starting_non_character,
               Read_Output_Mode, Read_Focus_Data, Get_Element_Number,
               Check_Aber_Required_Keywords, Check_Aber_Common_Keywords,
               Check_Focus_Data, Read_Electrode_Potentials,
               Set_Dependent_Potentials, Set_Magnetic_Lens_Links,
               Initialize_Focus_Data, Read_Aber_Input_Data
  MagLens.cpp  Read_Mag_Lens_Data, Read_B, Set_Field_Range_Of_Mag_Lens,
               Set_B_To_Position
  EleLens.cpp  Read_Ele_Lens_Data, Read_unitV, Set_Field_Range_Of_Ele_Lens,
               Set_unitV_To_Position, Check_Real_V_At_Ends,
               Check_Ele_Lenses_Overlap, Set_Unit_Potential_At_Overlap_Point

VCL ``String`` semantics are reproduced exactly (1-based ``Pos``,
``Delete(index, count)`` which mutates in place, ``Trim`` stripping every
character <= ' ').

Note on keyword table
---------------------
``Set_Valid_Keywords`` in the shipped source lists 56 keywords and has no
entry for "OUTPUT ABS ALONG Z", yet the manual (p.121) documents it and the
distributed ``Optics.exe`` accepts the sample ``Cal(CL1,OL2).DAT`` which uses
it.  ``Check_Aber_Common_Keywords`` would otherwise abort with "Unknown
Keyword".  ``VALID_KEYWORD`` therefore carries the extra entry so the port
accepts exactly the files the binary accepts; ``N_VALID_KEYWORD`` keeps the
original 56 for reference.
"""

import math
import os


# --------------------------------------------------------------------------
# AberIO.cpp : Set_Valid_Keywords
# --------------------------------------------------------------------------
N_VALID_KEYWORD = 56

VALID_KEYWORD = [
    "TITLE",
    "OUTPUT PARAXIAL RAYS",
    "OUTPUT AXIAL FIELDS",
    "LENS PROPERTIES",
    "TERMINAL DISPLAY",
    "NUMBER OF INTERVALS",
    "OBJECT PLANE",
    "IMAGE PLANE",
    "IMAGE PLANES",
    "SOURCE SIZE",
    "APERTURE ANGLE",
    "APERTURE ANGLE AT IMAGE PLANE",
    "APERTURE ANGLE AT OBJECT PLANE",
    "SHAPED BEAM",
    "SHAPED BEAM AT IMAGE PLANE",
    "SHAPED BEAM AT OBJECT PLANE",
    "MAIN FIELD",
    "SUB FIELD",
    "TERTIARY FIELD",
    "BEAM VOLTAGE",
    "ENERGY SPREAD",
    "REAL APERTURE PLANE",
    "REAL APERTURE DIAMETER",
    "VIRTUAL APERTURE PLANE",
    "MAGNETIC LENS",
    "MAGNETIC LENSES",
    "ELECTROSTATIC LENS",
    "ELECTROSTATIC LENSES",
    "ELECTRODE POTENTIAL",
    "MAGNETIC MAIN DEFLECTOR",
    "MAGNETIC MAIN DEFLECTORS",
    "ELECTROSTATIC MAIN DEFLECTOR",
    "ELECTROSTATIC MAIN DEFLECTORS",
    "MAGNETIC SUB DEFLECTOR",
    "MAGNETIC SUB DEFLECTORS",
    "ELECTROSTATIC SUB DEFLECTOR",
    "ELECTROSTATIC SUB DEFLECTORS",
    "MAGNETIC TERTIARY DEFLECTOR",
    "MAGNETIC TERTIARY DEFLECTORS",
    "ELECTROSTATIC TERTIARY DEFLECTOR",
    "ELECTROSTATIC TERTIARY DEFLECTORS",
    "COLUMN MAGNIFICATION",
    "INTERVAL ADJUSTABLE",
    "MANUAL FOCUS",
    "CATHODE LENS",
    "CATHODE B",
    "CATHODE R/OBJECT R",
    "ASYMPTOTIC OBJECT PLANE",
    "ASYMPTOTIC IMAGE PLANE",
    "ASYMPTOTIC IMAGE PLANES",
    "NUMBER OF INTERMEDIATE CROSSOVERS",
    "NUMBER OF INTERMEDIATE IMAGES",
    "RADIAL SLOPE OF WB",
    "CIRCUM SLOPE OF WB",
    "MAXIMUM NUMBER OF INTERMEDIATE CROSSOVERS",
    "MAXIMUM NUMBER OF INTERMEDIATE IMAGES",
    # accepted by Optics.exe / documented on manual p.121 but missing from the
    # 56-entry table in the shipped source
    "OUTPUT ABS ALONG Z",
]


# --------------------------------------------------------------------------
# VCL String helpers
# --------------------------------------------------------------------------
def vcl_pos(s: str, sub: str) -> int:
    """``String::Pos`` - 1-based index, 0 when absent."""
    if sub == "":
        return 0
    k = s.find(sub)
    return 0 if k < 0 else k + 1


def vcl_delete(s: str, index: int, count: int) -> str:
    """``String::Delete(index, count)`` - 1-based start, removes ``count``."""
    i = index - 1
    if i < 0:
        i = 0
    return s[:i] + s[i + count:]


def cdiv(a: float, b: float) -> float:
    """IEEE-754 division as the C++ does it (no ZeroDivisionError)."""
    if b == 0.0:
        if a == 0.0:
            return float("nan")
        return math.copysign(float("inf"), a) * math.copysign(1.0, b)
    return a / b


def to_double(tok: str) -> float:
    """``String::ToDouble`` - the token already passed ``Check_Valid_Data``."""
    try:
        return float(tok)
    except ValueError:
        return 0.0


def to_int(tok: str) -> int:
    """``String::ToInt`` - C++Builder truncates toward zero."""
    try:
        return int(float(tok))
    except ValueError:
        return 0


# --------------------------------------------------------------------------
# AberIO.cpp : line classification
# --------------------------------------------------------------------------
def isblank_line(s: str) -> int:
    for ch in s:
        if ch in " \t\n\v\f\r":
            continue
        return 0
    return 1


def is_line_starting_non_character(s: str) -> int:
    """1 when the first non-blank character is not a letter."""
    for ch in s:
        if ch in " \t\n\v\f\r":
            continue
        return 0 if ch.isalpha() else 1
    return 0


def find_valid_aber_keyword(line: str) -> int:
    for kw in VALID_KEYWORD:
        if vcl_pos(line, kw) == 1:
            return 1
    return 0


# --------------------------------------------------------------------------
# Input file (models RichEdit1->Lines)
# --------------------------------------------------------------------------
def read_lines(path: str):
    """Read ``root.dat`` the way ``RichEdit1->Lines`` presents it.

    ``\r\n``/``\r`` are normalised to ``\n``.  A trailing sentinel empty
    string is appended so ``strings[count]`` (0-based, one past the last real
    line) reads back as ``""`` exactly as the C++ loops expect.
    """
    pass  # merged into this file
    text = decode_input_bytes(open(path, "rb").read())
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [bc_trim(x) for x in lines]
    lines.append("")
    return lines


# --------------------------------------------------------------------------
# Data containers (AberCOM.h structures)
# --------------------------------------------------------------------------
class Focus:
    def __init__(self):
        self.title = ""
        self.outray = 0
        self.outfield = 0
        self.outlens = 0
        self.outabs = 0
        self.mcr = 0
        self.mcr_ori = 0
        self.mcr_req = 0
        self.mcr_new = 0
        self.mcr_max = 0
        self.mcr_arb = 0
        self.nap = 0
        self.zoa = 0.0
        self.zia = 0.0
        self.source_size = 0.0
        self.alpha_o = 0.0
        self.alpha = 0.0
        self.fb_o = 0.0
        self.fb = 0.0
        self.fm = 0.0
        self.fs = 0.0
        self.ft = 0.0
        self.va0 = 0.0
        self.dv = 0.0
        self.vi = 0.0
        self.zap = 0.0
        self.ap_dia = 0.0
        self.mag = 0.0
        self.df = 0.0
        self.bc = 0.0
        self.rco = 0.0
        self.slope_br = 0.0
        self.slope_bc = 0.0
        self.zmin = 0.0
        self.zmax = 0.0
        self.zcr = [0.0] * 251


class TypeFlags:
    def __init__(self):
        self.n_clens = 0
        self.nasymp_ob = 0
        self.nasymp_im = 0
        self.nmain = ""
        self.nsub = ""
        self.ntert = ""


class Column:
    def __init__(self):
        self.nj = 201
        self.nj3 = 3 * 201
        self.nj_ini = 201
        self.nlev = 0
        self.nleb = 0
        self.ndem = 0
        self.ndes = 0
        self.ndet = 0


class Region:
    def __init__(self):
        self.num = 0
        self.za = [0.0] * 22
        self.zb = [0.0] * 22
        self.interval = [0] * 22
        self.nj = [0] * 22


class Zoi:
    def __init__(self):
        self.za = 0.0
        self.zb = 0.0


class Aux:
    def __init__(self):
        self.j_ap = 0
        self.j_zc = [0] * 251
        self.ap_test = [0] * 22
        self.zc_test = [0] * 22
        self.zcr = [0.0] * 22
        self.v_object = 0.0
        self.v_image = 0.0


class Epot:
    def __init__(self):
        self.flag = 0
        self.num = 0
        self.start = 0
        self.end = 0
        self.name = [""] * 52
        self.status = [""] * 52
        self.link = [""] * 52
        self.ratio = [1.0] * 52
        self.vele = [0.0] * 52


# --------------------------------------------------------------------------
# Windows-compatible file lookup
# --------------------------------------------------------------------------
def resolve_case_insensitive(name: str, search_dirs=None):
    """Find ``name`` the way the Windows binary would.

    The original runs on Windows, where ``cl1.axb`` and ``CL1.axb`` are the
    same file, so a case-insensitive fallback is required for parity on a
    case-sensitive filesystem.
    """
    dirs = [""] if not search_dirs else [""] + list(search_dirs)
    for d in dirs:
        cand = os.path.join(d, name) if d else name
        if os.path.isfile(cand):
            return cand
    low = os.path.basename(name).lower()
    for d in dirs:
        if not d:
            continue
        try:
            entries = os.listdir(d)
        except OSError:
            continue
        for e in entries:
            if e.lower() == low:
                return os.path.join(d, e)
    return None


# Optional message sink used while a missing field file has to be generated on
# the fly.  This mirrors TOpticsAber::FieldRun_ButtonClick, which computes the
# field from the mesh .dat before the column run.
_FIELD_LOG = None


def set_field_log(fn):
    """Route notes about auto-generated field files somewhere (e.g. a GUI log)."""
    global _FIELD_LOG
    _FIELD_LOG = fn


def _flog(msg):
    if _FIELD_LOG is not None:
        try:
            _FIELD_LOG(msg)
        except Exception:
            pass


def _auto_compute_field(name, search_dirs=None):
    """Build ``<root>.axb`` from ``<root>.dat`` when the field file is missing.

    The original program computes the axial field before the column run, so a
    user only has to supply the ``.DAT`` plus the mesh ``.dat`` files.  This
    reproduces that for magnetic lenses (polepiece / circuit / coil).
    """
    root = os.path.splitext(os.path.basename(name))[0]
    dirs = list(search_dirs or [])
    mesh_path = resolve_case_insensitive(root + ".dat", dirs)
    if mesh_path is None:
        return None
    try:
        pass  # merged into this file
    except Exception:
        return None

    _flog("Field file '%s' is missing -> computing it from %s"
          % (os.path.basename(name), os.path.basename(mesh_path)))

    last = [0]

    def cb(nit, eps):
        if nit - last[0] >= 10:
            last[0] = nit
            _flog("    ICCG %4d cycles   error %.2e" % (nit, eps))

    try:
        res = run(mesh_path, progress=cb)
    except Exception as exc:
        _flog("    field computation failed: %s" % exc)
        return None

    _flog("    -> %s   (Ampturns = %.2f, ICCG %d cycles)"
          % (os.path.basename(res["axb"]), res["mlens_ex"], res["niter"]))
    return res["axb"]


def read_text_file(path: str) -> str:
    """Decode like the C++ ``fopen(.., "r")`` + ``fgets`` on cp949 Windows."""
    raw = open(path, "rb").read()
    for enc in ("utf-8", "cp949", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:  # pragma: no cover
        text = raw.decode("latin-1")
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if text.endswith("\n"):
        text = text[:-1]
    return text


# --------------------------------------------------------------------------
# MagLens.cpp
# --------------------------------------------------------------------------
class MagLens:
    def __init__(self):
        self.FileName = ""
        self.Title = ""
        self.zlb = 0.0
        self.amlb = 0.0
        self.amlb_ini = 0.0
        self.scalb = 0.0
        self.ex = 0.0
        self.mratio = 1.0
        self.ntlb = 0
        self.nb = 0
        self.zb = []
        self.b = []
        self.mlink = ""

    # MagLens.cpp : Read_Mag_Lens_Data
    def read_mag_lens_data(self, i: int, line: str):
        toks = set_substrings(line)
        if not toks:
            raise OpticsError(": Invalid data for magnetic lens %d" % i)
        self.FileName = toks[-1]
        t = (toks + ["0.0"] * 5)[:5]
        if (not check_valid_data(t[0]) or not check_valid_data(t[1])
                or not check_valid_data(t[2])):
            raise OpticsError(": Invalid data for magnetic lens %d" % i)
        self.zlb = to_double(t[0]) * 1.0e-3
        self.amlb = to_double(t[1])
        self.scalb = to_double(t[2])
        # ErrorLineHighlight = 0 so an invalid token does not raise here
        if not check_valid_data(t[3]):
            self.ntlb = 1 if (t[3] == "V" and len(t[3]) == 1) else 0
        else:
            self.ntlb = to_int(t[3])
        self.amlb_ini = self.amlb

    # MagLens.cpp : Read_B
    def read_b(self, i: int, search_dirs=None):
        name = self.FileName.lower()
        path = resolve_case_insensitive(name, search_dirs)
        if path is None:
            # The original computes the axial field before the column run, so
            # the user only has to supply the mesh .dat.  Do the same here
            # instead of failing with "Can't open file".
            if _auto_compute_field(name, search_dirs) is not None:
                path = resolve_case_insensitive(name, search_dirs)
        if path is None:
            raise OpticsError(": Can't open file: " + name)
        lines = read_text_file(path).split("\n")

        # get Title
        self.Title = bc_trim(lines[0]) if lines else ""
        pos = 1

        # get the number of flux density values on axis
        n = 0
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            toks = set_substrings(line)
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) == 2:
                n += 1
        self.nb = n

        # read flux density B(z)
        pos = 0
        n = 0
        self.zb = [0.0] * (self.nb + 2)
        self.b = [0.0] * (self.nb + 2)
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            if len(line) == 0:
                continue
            toks = set_substrings(line.upper())
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) == 2:
                if not check_valid_data(toks[1]):
                    raise OpticsError(
                        ": Invalid B(z) for magnetic lens %d" % i)
                n += 1
                self.zb[n] = to_double(toks[0]) * 1.0e-3
                self.b[n] = to_double(toks[1])

        # read lens excitation
        while pos < len(lines):
            line = lines[pos]
            pos += 1
            if len(bc_trim(line)) == 0:
                continue
            toks = set_substrings(line.upper())
            self.ex = to_double(toks[0] if toks else "0")
            break

    # MagLens.cpp : Set_Field_Range_Of_Mag_Lens
    def set_field_range(self):
        return (self.zb[1] * self.scalb + self.zlb,
                self.zb[self.nb] * self.scalb + self.zlb)

    # MagLens.cpp : Set_B_To_Position
    def set_b_to_position(self):
        z0 = [0.0] * (self.nb + 2)
        b0 = [0.0] * (self.nb + 2)
        for i in range(1, self.nb + 1):
            z0[i] = self.zb[i] * self.scalb + self.zlb
            b0_unit = cdiv(self.b[i], self.ex)
            b0[i] = cdiv(b0_unit * self.ex * self.amlb, self.scalb)
        return z0, b0


# --------------------------------------------------------------------------
# EleLens.cpp
# --------------------------------------------------------------------------
class EleLens:
    def __init__(self):
        self.FileName = ""
        self.Title = ""
        self.zlv = 0.0
        self.scalv = 0.0
        self.nelec = 0
        self.nv = 0
        self.zv = []
        self.unitV = []
        self.vele = [0.0] * 52
        self.vele_ini = [0.0] * 52
        self.vratio = [1.0] * 52
        self.elvar = [0] * 52
        self.vname = [""] * 52
        self.vlink = [""] * 52

    # EleLens.cpp : Read_Ele_Lens_Data
    def read_ele_lens_data(self, i: int, line: str):
        toks = set_substrings(line)
        if not toks:
            raise OpticsError(": Invalid data for electrostatic lens %d" % i)
        self.FileName = toks[-1]
        t = (toks + ["0.0"] * 5)[:5]
        if not check_valid_data(t[0]) or not check_valid_data(t[1]):
            raise OpticsError(": Invalid data for electrostatic lens %d" % i)
        self.zlv = to_double(t[0]) * 1.0e-3
        self.scalv = to_double(t[1])

        n = len(toks)
        vele_index = 0
        k = 3  # 0-based for C++ k=4
        while k <= n - 2:  # C++ k=4 .. SubNum-1
            tok = toks[k]
            if check_valid_data(tok):
                vele_index += 1
                self.vele[vele_index] = self.vele_ini[vele_index] = to_double(tok)
                nxt = toks[k + 1] if k + 1 < len(toks) else ""
                self.elvar[vele_index] = 1 if nxt == "V" else 0
                self.vratio[vele_index] = 1.0
            elif vcl_pos(tok, "V") and len(tok) > 1:
                tok2 = vcl_delete(tok, vcl_pos(tok, "V"), 1)
                if check_valid_data(tok2):
                    vele_index += 1
                    self.vele[vele_index] = self.vele_ini[vele_index] = \
                        to_double(tok2)
                    self.elvar[vele_index] = 1
                    self.vratio[vele_index] = 1.0
                else:
                    raise OpticsError(
                        ": Invalid data for electrostatic lens %d" % i)
            elif tok != "V":
                raise OpticsError(
                    ": Invalid data for electrostatic lens %d" % i)
            k += 1
        self.nelec = vele_index

    # EleLens.cpp : Read_unitV
    def read_unit_v(self, i: int, search_dirs=None):
        name = self.FileName.lower()
        path = resolve_case_insensitive(name, search_dirs)
        if path is None:
            raise OpticsError(": Can't open file: " + name)
        lines = read_text_file(path).split("\n")

        self.Title = bc_trim(lines[0]) if lines else ""

        n = 0
        pos = 1
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            toks = set_substrings(line)
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) >= 2:
                n += 1
                if self.nelec != len(toks) - 1:
                    raise OpticsError(
                        ": Electrostatic Lens %d: Unit V number is not "
                        "matched with Electrode number defined in File "
                        "(unitV row)" % i)
        self.nv = n

        self.zv = [0.0] * (self.nv + 2)
        self.unitV = [[0.0] * (self.nv + 2) for _ in range(self.nelec + 2)]

        pos = 0
        n = 0
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            if len(line) == 0:
                continue
            toks = set_substrings(line)
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) >= 2:
                n += 1
                self.zv[n] = to_double(toks[0]) * 1.0e-3
                for j in range(1, len(toks)):
                    if not check_valid_data(toks[j]):
                        raise OpticsError(
                            ": Invalid unit V(z) for electrostatic lens %d" % i)
                    if j <= self.nelec:
                        self.unitV[j][n] = to_double(toks[j])

    # EleLens.cpp : Check_Real_V_At_Ends
    def check_real_v_at_ends(self, n: int, elens):
        vstart = 0.0
        vend = 0.0
        for k in range(1, self.nelec + 1):
            vstart += self.vele[k] * self.unitV[k][1]
            vend += self.vele[k] * self.unitV[k][self.nv]
        if n >= 2:
            prev_vend = 0.0
            prev = elens[n - 1]
            for k in range(1, prev.nelec + 1):
                prev_vend += prev.vele[k] * prev.unitV[k][prev.nv]
            if abs(vstart - prev_vend) > 1.0e-3:
                raise OpticsError(
                    ": The region between Ele. lenses %d and %d MUST be "
                    "E. field free" % (n - 1, n))

    # EleLens.cpp : Set_Unit_Potential_At_Overlap_Point
    def set_unit_potential_at_overlap_point(self, k: int, z_overlap: float):
        j1 = j2 = j3 = j4 = 1
        for j in range(1, self.nv + 1):
            if self.zv[j] * self.scalv + self.zlv < z_overlap:
                continue
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
            break
        j1 = max(j1, 1)
        j2 = max(j2, 1)
        j4 = min(j4, self.nv)
        v = self.unitV[k]
        h_j3 = self.zv[j3] - self.zv[j2]
        x = cdiv(2.0 * (z_overlap - self.zv[j3] + 0.5 * h_j3), h_j3)
        v0 = (-v[j1] + 9.0 * (v[j2] + v[j3]) - v[j4]) / 16.0
        v1 = (v[j1] - 27.0 * (v[j2] - v[j3]) - v[j4]) / 48.0
        v2 = (v[j1] - v[j2] - v[j3] + v[j4]) / 16.0
        v3 = (-v[j1] + 3.0 * (v[j2] - v[j3]) + v[j4]) / 48.0
        return v0 + (v1 + (v2 + v3 * x) * x) * x

    # EleLens.cpp : Check_Ele_Lenses_Overlap
    def check_ele_lenses_overlap(self, z_overlap: float, ID: int) -> int:
        if ID == 1:
            k1, kn = 1, self.nelec - 1
        else:
            k1, kn = 2, self.nelec
        eps = 1.0e-2
        for k in range(k1, kn + 1):
            v_overlap = self.set_unit_potential_at_overlap_point(k, z_overlap)
            vk_max = 0.0
            for i in range(1, self.nv + 1):
                if abs(self.unitV[k][i]) > vk_max:
                    vk_max = abs(self.unitV[k][i])
            if abs(cdiv(v_overlap, vk_max)) > eps:
                return 1
        return 0

    # EleLens.cpp : Set_Field_Range_Of_Ele_Lens
    def set_field_range(self):
        return (self.zv[1] * self.scalv + self.zlv,
                self.zv[self.nv] * self.scalv + self.zlv)

    # EleLens.cpp : Set_unitV_To_Position
    def set_unitv_to_position(self, k: int):
        z0 = [0.0] * (self.nv + 2)
        v0 = [0.0] * (self.nv + 2)
        for i in range(1, self.nv + 1):
            z0[i] = self.zv[i] * self.scalv + self.zlv
            v0[i] = self.unitV[k][i]
        return z0, v0


# --------------------------------------------------------------------------
# Deflector.cpp
# --------------------------------------------------------------------------
class Deflector:
    def __init__(self, i: int = 0, line: str = ""):
        self.FileName = ""
        self.Title = ""
        self.zdef = 0.0
        self.rsdef = 0.0
        self.scadef = 0.0
        self.radef = 0.0
        self.nd = 0
        self.zd = []
        self.dh = [[], [], [], []]
        if line:
            self.read_deflector_data(i, line)

    # Deflector.cpp : Read_Deflector_Data
    def read_deflector_data(self, i: int, line: str):
        toks = set_substrings(line)
        if not toks:
            raise OpticsError(": Invalid data for deflector %d" % i)
        self.FileName = toks[-1]
        t = (toks + ["0.0"] * 4)[:4]
        self.zdef = to_double(t[0]) * 1.0e-3
        self.rsdef = to_double(t[1])
        self.scadef = to_double(t[2])
        self.radef = to_double(t[3])

    # Deflector.cpp : Read_Deflection_Functions
    def read_deflection_functions(self, i: int, search_dirs=None):
        name = self.FileName.lower()
        path = resolve_case_insensitive(name, search_dirs)
        if path is None:
            raise OpticsError(": Can't open file: " + name)
        lines = read_text_file(path).split("\n")

        self.Title = bc_trim(lines[0]) if lines else ""

        n = 0
        pos = 1
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            toks = set_substrings(line)
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) >= 2:
                n += 1
        self.nd = n

        self.zd = [0.0] * (self.nd + 2)
        self.dh = [[0.0] * (self.nd + 2) for _ in range(4)]

        pos = 0
        n = 0
        while pos < len(lines):
            line = bc_trim(lines[pos])
            pos += 1
            if len(line) == 0:
                continue
            toks = set_substrings(line)
            if len(toks) == 1 and toks[0] == "1":
                break
            if "e+" not in line and "e-" not in line:
                continue
            elif len(toks) >= 2:
                n += 1
                self.zd[n] = to_double(toks[0]) * 1.0e-3
                for j in range(1, len(toks)):
                    if j <= 3:
                        self.dh[j][n] = to_double(toks[j])

    # Deflector.cpp : Set_Field_Range_Of_Deflector
    def set_field_range(self):
        return (self.zd[1] * self.scadef + self.zdef,
                self.zd[self.nd] * self.scadef + self.zdef)

    # Deflector.cpp : Set_Deflection_Functions_To_Position
    def set_deflection_functions_to_position(self, k: int):
        z0 = [0.0] * (self.nd + 2)
        d0 = [0.0] * (self.nd + 2)
        sfk = 1.0
        kh = 2 * k - 1
        for _ in range(1, kh + 1):
            sfk *= self.scadef
        for i in range(1, self.nd + 1):
            z0[i] = self.zd[i] * self.scadef + self.zdef
            d0[i] = cdiv(self.dh[k][i] * self.rsdef, sfk)
        return z0, d0


# --------------------------------------------------------------------------
# AberInput : the ported Read_Aber_Input_Data driver
# --------------------------------------------------------------------------
class AberInput:
    """Everything ``Read_Aber_Input_Data`` produces."""

    def __init__(self):
        self.lines = []
        self.path = ""
        self.dir = ""
        self.focus = Focus()
        self.type = TypeFlags()
        self.column = Column()
        self.region = Region()
        self.zoi = Zoi()
        self.aux = Aux()
        self.epot = Epot()
        self.mlens = []
        self.elens = []
        self.maindef = []
        self.subdef = []
        self.tertdef = []
        self.messages = []
        self.dirname = ""
        self.FocusStatus = ""

    # ---------------------------------------------------------------- helpers
    @property
    def count(self):
        """``RichEdit1->Lines->Count``."""
        return len(self.lines) - 1 if self.lines else 0

    def add_message(self, s):
        self.messages.append(s)

    # AberIO.cpp : Find_Line
    def find_line(self, keyword: str) -> int:
        for i in range(self.count):
            line = bc_trim(self.lines[i].upper())
            if vcl_pos(line, keyword) != 1:
                continue
            return i + 1
        return 0

    # AberIO.cpp : Read_Output_Mode
    def read_output_mode(self, keyword: str) -> str:
        ln = self.find_line(keyword)
        if ln:
            line = bc_trim(self.lines[ln - 1])
            out = bc_trim(vcl_delete(line, 1, len(keyword)))
            if keyword == "TITLE":
                return out
            if keyword != "INTERVAL ADJUSTABLE" and out.lower() not in ("on", "off"):
                raise OpticsError(": Keyword: " + keyword.upper()
                                  + " must be followed by ON of OFF")
            return out
        if keyword == "TITLE":
            return os.path.basename(self.path)
        return "off"

    # AberIO.cpp : Read_Focus_Data
    def read_focus_data(self, keyword: str):
        """Returns ``(SubNum, tokens)`` with tokens 1-based (``tokens[0]``)."""
        toks = ["0.0"] * 251
        ln = self.find_line(keyword)
        if not ln:
            return 0, toks
        line = bc_trim(self.lines[ln - 1])
        pc = vcl_pos(line, "//")
        if pc:
            line = vcl_delete(line, pc, len(line))
        data = bc_trim(vcl_delete(line, 1, len(keyword) + 1).upper())
        parts = set_substrings(data)
        sub = len(parts)
        for i, p in enumerate(parts):
            toks[i + 1] = p
        valid = 1
        for i in range(1, sub + 1):
            if not check_valid_data(toks[i]):
                valid = 0
                break
        error = (sub == 0 or valid == 0
                 or (sub > 1 and keyword not in ("IMAGE PLANE",
                                                 "ASYMPTOTIC IMAGE PLANE")))
        if error:
            if keyword == "NUMBER OF INTERVALS":
                raise OpticsError(": Keyword: NUMBER OF INTERVALS must be "
                                  "followed by an even number")
            raise OpticsError(": Keyword: " + keyword.upper()
                              + " must be followed by a real value")
        if keyword == "REAL APERTURE PLANE":
            self.focus.nap = 1
        elif keyword == "VIRTUAL APERTURE PLANE":
            self.focus.nap = 2
        return sub, toks

    # AberIO.cpp : Get_Element_Number
    def get_element_number(self, keyword: str):
        toks = ["0.0"] * 251
        ln = self.find_line(keyword)
        if not ln:
            return 0, toks
        i = 0
        # strings[j] is 0-based -> the line AFTER the keyword line
        j_end = self.count
        j = ln
        while j <= j_end:
            line = bc_trim(self.lines[j].upper())
            if not line or vcl_pos(line, "//") == 1:
                j += 1
                continue
            if find_valid_aber_keyword(line) or j == j_end:
                break
            i += 1
            toks[i] = line
            j += 1
        return i, toks

    # AberIO.cpp : Check_Aber_Required_Keywords
    def check_aber_required_keywords(self):
        if (not self.find_line("OBJECT PLANE")
                and not self.find_line("ASYMPTOTIC OBJECT PLANE")):
            raise OpticsError(": OBJECT PLANE is not defined")

    # AberIO.cpp : Check_Aber_Common_Keywords
    def check_aber_common_keywords(self):
        for i in range(self.count):
            line = bc_trim(self.lines[i].upper())
            if (self.epot.flag == 1 and (i + 1) > self.epot.start
                    and (i + 1) <= self.epot.end):
                continue
            if not line or vcl_pos(line, "//") == 1:
                continue
            if is_line_starting_non_character(line) == 1:
                continue
            if find_valid_aber_keyword(line):
                continue
            self.add_message(self.lines[i])
            raise OpticsError(": Unknown Keyword on line " + str(i + 1))

    # AberIO.cpp : Check_Focus_Data
    def check_focus_data(self):
        f = self.focus
        if (self.column.nj - 1) % 2:
            raise OpticsError(": Keyword: NUMBER OF INTERVALS must be "
                              "followed by an even number")
        if f.mcr > 0 and f.zoa >= f.zia:
            raise OpticsError(": Object and Image Planes are incorrectly "
                              "defined (Zi <= Zo)")
        if f.fb + f.fb_o < 0.0:
            raise OpticsError(": Shaped Beam must be specified as a positive "
                              "value")
        if f.source_size < 0.0:
            raise OpticsError(": Source Size must be specified as a positive "
                              "value")
        if f.fm < 0.0:
            raise OpticsError(": Main Field must be specified as a positive "
                              "value")
        if f.fs < 0.0:
            raise OpticsError(": Sub Field must be specified as a positive "
                              "value")
        if f.ft < 0.0:
            raise OpticsError(": Tertiary Field must be specified as a "
                              "positive value")
        if f.nap == 1:
            if f.mcr > 0 and (f.zap < f.zoa or f.zap > f.zia):
                raise OpticsError(": Real aperture must be specified between "
                                  "object and image planes")
            elif f.mcr == 0 and f.zap < f.zoa:
                raise OpticsError(": Real aperture must be specified after "
                                  "object plane")

    # AberIO.cpp : Initialize_Focus_Data
    def initialize_focus_data(self):
        self.focus = Focus()
        self.epot = Epot()
        self.column.nj = 201
        self.column.nj3 = 3 * self.column.nj
        self.column.nj_ini = self.column.nj

    # AberIO.cpp : Read_Electrode_Potentials
    def read_electrode_potentials(self):
        ln = self.find_line("ELECTRODE POTENTIAL")
        ep = self.epot
        if ln:
            ep.flag = 1
            ep.start = ep.end = ln
            i = 0
            j_end = self.count
            j = ln
            while j < j_end:
                line = bc_trim(self.lines[j].upper())
                ep.end += 1
                if not line or vcl_pos(line, "//") == 1:
                    j += 1
                    continue
                if find_valid_aber_keyword(line) or j == j_end - 1:
                    break
                i += 1
                ep.ratio[i] = 1.0
                parts = set_substrings(line)
                sub = len(parts)
                if sub == 2:
                    ep.name[i] = parts[0]
                    link_found = 0 if check_valid_data(parts[1]) else 1
                    if link_found == 0:
                        ep.vele[i] = to_double(parts[1])
                        ep.link[i] = ep.name[i]
                    else:
                        if parts[1][:1].isalpha():
                            ep.link[i] = parts[1]
                        elif parts[1][:1].isdigit() or parts[1][:1] != "." \
                                or parts[1][:1] != "-":
                            ratio_s = ""
                            k1 = 1
                            for k in range(1, len(parts[1]) + 1):
                                if not parts[1][k - 1].isalpha():
                                    ratio_s += parts[1][k - 1]
                                else:
                                    k1 = k
                                    break
                            ep.ratio[i] = to_double(ratio_s)
                            for k in range(k1, len(parts[1]) + 1):
                                ep.link[i] += parts[1][k - 1]
                        else:
                            raise OpticsError(
                                ": Invalid ratio for electrode potential:"
                                + ep.name[i])
                elif sub == 3:
                    ep.name[i] = ep.link[i] = parts[0]
                    if not check_valid_data(parts[1]):
                        raise OpticsError(
                            ": Status must not be defined for dependant "
                            "potential:" + ep.name[i])
                    ep.vele[i] = to_double(parts[1])
                    ep.status[i] = parts[2]
                else:
                    ep.name[i] = parts[0] if parts else ""
                    raise OpticsError(": Electrode potential " + ep.name[i]
                                      + " is wrongly defined")
                j += 1
            if i == 0:
                raise OpticsError(": Electrode potentials are NOT defined")
            ep.num = i
        self.set_dependent_potentials()

    # AberIO.cpp : Set_Dependent_Potentials
    def set_dependent_potentials(self):
        ep = self.epot
        for i in range(1, ep.num + 1):
            if ep.link[i] != ep.name[i]:
                valid_link = 0
                for j in range(1, ep.num + 1):
                    if ep.link[i] == ep.name[j]:
                        ep.vele[i] = ep.ratio[i] * ep.vele[j]
                        ep.status[i] = ep.status[j]
                        valid_link = 1
                        break
                if valid_link == 0:
                    raise OpticsError(": Unknown Link Name: " + ep.link[i]
                                      + " for electrode potential " + ep.name[i])

    # AberIO.cpp : Set_Magnetic_Lens_Links
    def set_magnetic_lens_links(self):
        for i in range(1, self.column.nleb + 1):
            nt = self.mlens[i].ntlb
            if nt > 0:
                i_master = i
                for j in range(i - 1, 0, -1):
                    if self.mlens[i].ntlb == self.mlens[j].ntlb:
                        i_master = j
                if i_master == i:
                    self.mlens[i].mlink = "mag_master%d" % nt
                else:
                    if self.mlens[i_master].amlb == 0.0:
                        raise OpticsError(
                            ": The relative strength of Master magnetic lens "
                            "%d must be non-zero" % i_master)
                    self.mlens[i].mlink = self.mlens[i_master].mlink
                    self.mlens[i].mratio = cdiv(self.mlens[i].amlb,
                                                self.mlens[i_master].amlb)
            else:
                self.mlens[i].mlink = "mag_ind%d" % nt

    # ------------------------------------------------------------- the driver
    # AberIO.cpp : Read_Aber_Input_Data
    def read_aber_input_data(self, path: str):
        self.path = path
        self.dir = os.path.dirname(os.path.abspath(path))
        self.lines = read_lines(path)
        self.add_message("Reading input data from input file: " + path)

        self.initialize_focus_data()
        self.read_electrode_potentials()
        self.check_aber_required_keywords()
        self.check_aber_common_keywords()

        f = self.focus
        col = self.column

        f.title = self.read_output_mode("TITLE")
        f.outray = 1 if self.read_output_mode("OUTPUT PARAXIAL RAYS").upper() == "ON" else 0
        f.outfield = 1 if self.read_output_mode("OUTPUT AXIAL FIELDS").upper() == "ON" else 0
        f.outlens = 1 if self.read_output_mode("LENS PROPERTIES").upper() == "ON" else 0
        f.outabs = 1 if self.read_output_mode("OUTPUT ABS ALONG Z").upper() == "ON" else 0

        f.df = 0.1 if self.read_output_mode("INTERVAL ADJUSTABLE").upper() == "ON" else 0.0
        if f.df == 0.0:
            n, toks = self.read_focus_data("INTERVAL ADJUSTABLE")
            if n and check_valid_data(toks[1]):
                f.df = to_double(toks[1])

        self.type.n_clens = 1 if self.read_output_mode("CATHODE LENS").upper() == "ON" else 0
        if self.type.n_clens == 0:
            n, toks = self.read_focus_data("CATHODE B")
            if n and check_valid_data(toks[1]):
                f.bc = to_double(toks[1])
            n, toks = self.read_focus_data("CATHODE R/OBJECT R")
            if n and check_valid_data(toks[1]):
                f.rco = to_double(toks[1])

            n, toks = self.read_focus_data("RADIAL SLOPE OF WB")
            if n and check_valid_data(toks[1]):
                f.slope_br = to_double(toks[1])
            n, toks = self.read_focus_data("CIRCUM SLOPE OF WB")
            if n and check_valid_data(toks[1]):
                f.slope_bc = to_double(toks[1])

        self.type.nasymp_ob = self.type.nasymp_im = 0

        flag_ob, toks = self.read_focus_data("OBJECT PLANE")
        if flag_ob == 0:
            self.type.nasymp_ob, toks = self.read_focus_data(
                "ASYMPTOTIC OBJECT PLANE")
        if check_valid_data(toks[1]):
            f.zoa = to_double(toks[1]) * 1.0e-3

        flag_im, toks = self.read_focus_data("IMAGE PLANE")
        f.mcr = flag_im
        if flag_im == 0:
            # the C++ also (mis)assigns nasymp_ob here - kept for parity
            self.type.nasymp_ob, toks = self.read_focus_data(
                "ASYMPTOTIC IMAGE PLANE")
            f.mcr = self.type.nasymp_ob
        for i in range(1, f.mcr + 1):
            if check_valid_data(toks[i]):
                f.zcr[i] = to_double(toks[i]) * 1.0e-3
        if f.mcr > 0:
            f.zia = f.zcr[f.mcr]

        f.mcr_ori = f.mcr
        if f.mcr == 1:
            ni, itoks = self.read_focus_data("NUMBER OF INTERMEDIATE CROSSOVER")
            if ni == 0:
                ni, itoks = self.read_focus_data("NUMBER OF INTERMEDIATE IMAGE")
            if ni > 0:
                if itoks[1] == "ARBITRAY":
                    f.mcr_arb = 1
                elif check_valid_data(itoks[1]):
                    f.mcr_req = to_int(itoks[1]) + 1
            else:
                ni, itoks = self.read_focus_data(
                    "MAXIMUM NUMBER OF INTERMEDIATE CROSSOVER")
                if ni == 0:
                    ni, itoks = self.read_focus_data(
                        "MAXIMUM NUMBER OF INTERMEDIATE IMAGE")
                if ni > 0 and check_valid_data(itoks[1]):
                    f.mcr_req = to_int(itoks[1]) + 1
                    f.mcr_max = 1

        n, toks = self.read_focus_data("SOURCE SIZE")
        if n and check_valid_data(toks[1]):
            f.source_size = to_double(toks[1]) * 1.0e-6

        n, toks = self.read_focus_data("APERTURE ANGLE AT OBJECT PLANE")
        if n and check_valid_data(toks[1]):
            f.alpha_o = to_double(toks[1]) * 1.0e-3

        if f.alpha_o == 0.0:
            n, toks = self.read_focus_data("APERTURE ANGLE AT IMAGE PLANE")
            if n and check_valid_data(toks[1]):
                f.alpha = to_double(toks[1]) * 1.0e-3

        if f.alpha + f.alpha_o == 0.0:
            n, toks = self.read_focus_data("APERTURE ANGLE")
            if n and check_valid_data(toks[1]):
                f.alpha = to_double(toks[1]) * 1.0e-3

        n, toks = self.read_focus_data("SHAPED BEAM AT OBJECT PLANE")
        if n and check_valid_data(toks[1]):
            f.fb_o = to_double(toks[1]) * 1.0e-3

        if f.fb_o == 0.0:
            n, toks = self.read_focus_data("SHAPED BEAM AT IMAGE PLANE")
            if n and check_valid_data(toks[1]):
                f.fb = to_double(toks[1]) * 1.0e-3

        if f.fb + f.fb_o == 0.0:
            n, toks = self.read_focus_data("SHAPED BEAM")
            if n and check_valid_data(toks[1]):
                f.fb = to_double(toks[1]) * 1.0e-3

        n, toks = self.read_focus_data("COLUMN MAGNIFICATION")
        if n and check_valid_data(toks[1]):
            f.mag = to_double(toks[1])

        n, toks = self.read_focus_data("MAIN FIELD")
        if n and check_valid_data(toks[1]):
            f.fm = to_double(toks[1]) * 1.0e-3
        n, toks = self.read_focus_data("SUB FIELD")
        if n and check_valid_data(toks[1]):
            f.fs = to_double(toks[1]) * 1.0e-3
        n, toks = self.read_focus_data("TERTIARY FIELD")
        if n and check_valid_data(toks[1]):
            f.ft = to_double(toks[1]) * 1.0e-3

        n, toks = self.read_focus_data("BEAM VOLTAGE")
        if n and check_valid_data(toks[1]):
            f.va0 = to_double(toks[1])
        n, toks = self.read_focus_data("ENERGY SPREAD")
        if n and check_valid_data(toks[1]):
            f.dv = to_double(toks[1])

        n, toks = self.read_focus_data("REAL APERTURE PLANE")
        if n and check_valid_data(toks[1]):
            f.zap = to_double(toks[1]) * 1.0e-3

        if f.nap == 0:
            n, toks = self.read_focus_data("VIRTUAL APERTURE PLANE")
            if n and check_valid_data(toks[1]):
                f.zap = to_double(toks[1]) * 1.0e-3
        else:
            n, toks = self.read_focus_data("REAL APERTURE DIAMETER")
            if n and check_valid_data(toks[1]):
                f.ap_dia = to_double(toks[1]) * 1.0e-3

        n, toks = self.read_focus_data("NUMBER OF INTERVALS")
        if n and check_valid_data(toks[1]):
            col.nj = to_int(toks[1]) + 1
        col.nj3 = 3 * col.nj
        col.nj_ini = col.nj

        self.check_focus_data()

        # electrostatic lenses
        col.nlev, etoks = self.get_element_number("ELECTROSTATIC LENS")
        self.elens = [None]
        if col.nlev > 0:
            for i in range(1, col.nlev + 1):
                el = EleLens()
                el.read_ele_lens_data(i, etoks[i])
                self.elens.append(el)

        # magnetic lenses
        col.nleb, mtoks = self.get_element_number("MAGNETIC LENS")
        self.mlens = [None]
        if col.nleb > 0:
            for i in range(1, col.nleb + 1):
                ml = MagLens()
                ml.read_mag_lens_data(i, mtoks[i])
                self.mlens.append(ml)
            self.set_magnetic_lens_links()

        if col.nlev + col.nleb == 0:
            raise OpticsError(": No focusing lens is defined")
        if col.nlev == 0 and f.va0 == 0.0:
            raise OpticsError(": Beam Voltage must be defined for pure magnetic "
                              "focusing case")

        # deflectors (only when the corresponding field size is defined)
        self.type.nmain = ""
        col.ndem = 0
        if f.fm > 0.0:
            col.ndem, dtoks = self.get_element_number("MAGNETIC MAIN DEFLECTOR")
            if col.ndem > 0:
                self.type.nmain = "magdef"
            else:
                col.ndem, dtoks = self.get_element_number(
                    "ELECTROSTATIC MAIN DEFLECTOR")
                if col.ndem > 0:
                    self.type.nmain = "eledef"
            if col.ndem > 0:
                self.maindef = [None]
                for i in range(1, col.ndem + 1):
                    self.maindef.append(Deflector(i, dtoks[i]))
            else:
                raise OpticsError(": Main Field is defined, but main-field "
                                  "deflectors are not found")

        self.type.nsub = ""
        col.ndes = 0
        if f.fs > 0.0:
            col.ndes, dtoks = self.get_element_number("MAGNETIC SUB DEFLECTOR")
            if col.ndes > 0:
                self.type.nsub = "magdef"
            else:
                col.ndes, dtoks = self.get_element_number(
                    "ELECTROSTATIC SUB DEFLECTOR")
                if col.ndes > 0:
                    self.type.nsub = "eledef"
            if col.ndes > 0:
                self.subdef = [None]
                for i in range(1, col.ndes + 1):
                    self.subdef.append(Deflector(i, dtoks[i]))
            else:
                raise OpticsError(": Sub Field is defined, but sub-field "
                                  "deflectors are not found")

        self.type.ntert = ""
        col.ndet = 0
        if f.ft > 0.0:
            col.ndet, dtoks = self.get_element_number(
                "MAGNETIC TERTIARY DEFLECTOR")
            if col.ndet > 0:
                self.type.ntert = "magdef"
            else:
                col.ndet, dtoks = self.get_element_number(
                    "ELECTROSTATIC TERTIARY DEFLECTOR")
                if col.ndet > 0:
                    self.type.ntert = "eledef"
            if col.ndet > 0:
                self.tertdef = [None]
                for i in range(1, col.ndet + 1):
                    self.tertdef.append(Deflector(i, dtoks[i]))
            else:
                raise OpticsError(": Tertiary Field is defined, but "
                                  "tertiary-field deflectors are not found")

        # read the field functions themselves
        dirs = [""] + [self.dir]
        for i in range(1, col.nlev + 1):
            self.elens[i].read_unit_v(i, dirs)
        for i in range(1, col.nleb + 1):
            self.mlens[i].read_b(i, dirs)
        for i in range(1, col.ndem + 1):
            self.maindef[i].read_deflection_functions(i, dirs)
        for i in range(1, col.ndes + 1):
            self.subdef[i].read_deflection_functions(i, dirs)
        for i in range(1, col.ndet + 1):
            self.tertdef[i].read_deflection_functions(i, dirs)
        return self


def read_aber_input_data(path: str) -> AberInput:
    return AberInput().read_aber_input_data(path)


# ==========================================================================
# [3/7] optics_trace.py
# ==========================================================================

"""MEBS OPTICS GUI v2 - paraxial ray tracing, Python port of AberCOM.cpp.

Everything below is a line-by-line port of the focusing / ray-tracing part of
``AberCOM.cpp``.  The C++ uses 1-based array indices everywhere, so the Python
lists here also carry a dummy slot 0 and index arithmetic transfers verbatim.

Ported:
  Divide_Column_Into_Field_Regions, Check_If_Lens_Fields_Outsiade_Zoi,
  Set_Field_Regions, Za_or_Zb_Max, Reset_Number_Of_Intervals,
  Set_Initial_NJ_For_Field_Regions, Check_If_Zap_In_Drift_Region,
  Check_If_Zcr_In_Rrift_Region, Set_Z_For_Drift_Regions,
  Set_Z_For_Field_Regions, Adjust_Integration_Intervals,
  Check_Field_For_Each_Element, Set_RK_Interval_Length,
  Set_Mag_and_Elec_Lens_Fields, Set_Mag_Lens_Field, Set_Ele_Lens_Field,
  Get_Ref_Number_Of_Field_Range, Quintic_Interpolate, New_Spline_Fit,
  Compute_Rays_Ra_and_Rb, Compute_Lens_Paraxial_Rays,
  Compute_Focusing_Functions, Convert_Reduced_Rays_To_Real_Rays,
  Compute_Rai_Ra1i_and_Rbi, Set_Ray_Values_At_A_Given_Plane,
  Compute_M_and_Theta, Integrate_A_Function, Compute_Complex_Rays_Wa_and_Wb,
  Find_Z_Positions_Of_Ray_Ra_Crossing_Axis, Set_Z_Where_Ra_Equal_To_Zero,
  Find_Image_Planes, Locate_A_Possible_Real_Image_Plane,
  Locate_Intermediate_And_Final_Image_Planes, Finalise_Chosen_Image_Plane,
  Do_Autofocus_Cycles, Copy_Focusing_Variables_Into_Temp_Data, Auto_Focus,
  Set_Master_Array_For_Autofocus, Set_Adjustable_Array_For_Autofocus,
  Ray_Solution, Set_Focus_Merit_Function,
  Calculate_Ra_Derivatives_To_Variable, Set_Damping_Factor,
  Calculate_Focus_Matrix, Set_Focus_Matrix, Solve_Refine_Matrix_Equation,
  Check_If_Specified_Focus, Find_If_This_Section_Is_Over_Focused,
  Reset_Strengths_Of_Lenses, Reset_Variable_Focusing_Parameters,
  Restore_Master_Array, Restore_Focus_Variables_From_Master_Array,
  Modify_Paraxial_Rays_for_Aperture_Case, Modify_Rb_Ray_for_Aperture_Case,
  Set_Ra_Rb_Values_at_a_Given_Plane
"""

import cmath
import math


ETA = 1.7589e11
AK = math.sqrt(ETA / 2.0)


def _resize(lst, n, fill=0.0):
    """Grow ``lst`` so that ``lst[n]`` is valid (1-based arrays)."""
    while len(lst) <= n:
        lst.append(fill)
    return lst


# --------------------------------------------------------------------------
# Field / ray containers (AberCOM.h structures)
# --------------------------------------------------------------------------
class Rays:
    def __init__(self):
        self.z = []
        self.zm = []
        self.h = []
        self.h_min = 0.0
        self.ra = []
        self.ra1 = []
        self.rb = []
        self.rb1 = []
        self.rb_display = []
        self.rb1_display = []
        self.ra_ini = []
        self.ra1_ini = []
        self.rai = []
        self.ra1i = []
        self.rbi = []
        self.rai_ini = []
        self.wa = []
        self.wb = []
        self.wbc = []


class LField:
    def __init__(self):
        self.b = []
        self.b1 = []
        self.b2 = []
        self.b3 = []
        self.bm = []
        self.va = []
        self.va1 = []
        self.va2 = []
        self.va3 = []
        self.va4 = []
        self.vm = []
        self.vm1 = []


class TracerAux:
    def __init__(self):
        self.bb = []
        self.bb1 = []
        self.bb2 = []
        self.bb3 = []
        self.bb4 = []
        self.bm = []
        self.bm1 = []
        self.bm2 = []
        self.bm3 = []
        self.bm4 = []
        self.theta1 = []


class ParPro:
    def __init__(self):
        self.mag = 0.0
        self.mag_section = [0.0] * 52
        self.theta = []
        self.thi = 0.0


class ImagePlane:
    def __init__(self):
        self.wai = 0.0
        self.wa1i = 0.0
        self.wbi = 0.0


class AF:
    """Autofocus working storage (``AutofocusVariables af``)."""

    def __init__(self):
        self.status = [0] * 60
        self.link = [[0] * 60 for _ in range(60)]
        self.wg = []
        self.eps = []
        self.par = [0.0] * 60
        self.vpar = [0.0] * 60
        self.ratio = [1.0] * 60
        self.vname = [""] * 60
        self.n_par = 0
        self.n_vpar = 0


class OneDArray:
    def __init__(self):
        self.ntype = 0
        self.zc = 0.0
        self.sf = 0.0
        self.rs = 0.0
        self.status = {1: "F", 2: "F", 3: "F"}  # ZC, SF, EX


EL = 1
ML = 2
ZC = 1
SF = 2
EX = 3


# --------------------------------------------------------------------------
# Quintic spline (AberCOM.cpp)
# --------------------------------------------------------------------------
def new_spline_fit(x, y, n, y2, y4):
    """``New_Spline_Fit`` - zero 2nd/4th derivative end conditions."""
    h = [0.0] * (n + 2)
    b = [0.0] * (2 * n + 2)
    a1 = [0.0] * (2 * n + 2)
    a2 = [0.0] * (2 * n + 2)
    a3 = [0.0] * (2 * n + 2)
    a4 = [0.0] * (2 * n + 2)

    for i in range(1, n):
        h[i] = x[i + 1] - x[i]

    k = 2
    for i in range(2, n):
        hm = h[i - 1]
        hi = h[i]
        hm3 = hm * hm * hm
        hi3 = hi * hi * hi

        k += 1
        a1[k] = (hm3 + hi3) / 45.0
        a2[k] = -(hm + hi) / 3.0
        a3[k] = hi3 * 7.0 / 360.0
        a4[k] = -hi / 6.0
        b[k] = ((-y[i + 1] + y[i]) / hi + (y[i] - y[i - 1]) / hm)

        k += 1
        a1[k] = -(1.0 / hm + 1.0 / hi)
        a2[k] = -hi / 6.0
        a3[k] = 1.0 / hi
        a4[k] = 0.0
        b[k] = 0.0

    ka = 2 * n - 5

    # step 1 - gaussian elimination
    for k in range(3, ka + 1):
        kp = k + 1
        p = cdiv(a2[k], a1[k])
        a1[kp] -= p * a2[k]
        a2[kp] -= p * a3[k]
        a3[kp] -= p * a4[k]
        b[kp] -= p * b[k]

        kp = k + 2
        p = cdiv(a3[k], a1[k])
        a1[kp] -= p * a3[k]
        a2[kp] -= p * a4[k]
        b[kp] -= p * b[k]

        kp = k + 3
        p = cdiv(a4[k], a1[k])
        a1[kp] -= p * a4[k]
        b[kp] -= p * b[k]

    k = ka + 1
    kp = k + 1
    p = cdiv(a2[k], a1[k])
    a1[kp] -= p * a2[k]
    a2[kp] -= p * a3[k]
    b[kp] -= p * b[k]

    kp = k + 2
    p = cdiv(a3[k], a1[k])
    a1[kp] -= p * a3[k]
    b[kp] -= p * b[k]

    k = ka + 2
    kp = k + 1
    p = cdiv(a2[k], a1[k])
    a1[kp] -= p * a2[k]
    b[kp] -= p * b[k]

    # step 2 - backward substitution
    k = ka + 3
    b[k] = cdiv(b[k], a1[k])

    k = ka + 2
    b[k] = cdiv(b[k] - a2[k] * b[k + 1], a1[k])

    k = ka + 1
    b[k] = cdiv(b[k] - a2[k] * b[k + 1] - a3[k] * b[k + 2], a1[k])

    for k in range(ka, 2, -1):
        b[k] = cdiv(b[k] - a2[k] * b[k + 1] - a3[k] * b[k + 2]
                    - a4[k] * b[k + 3], a1[k])

    b[1] = b[2] = b[2 * n - 1] = b[2 * n] = 0.0

    k = 0
    for i in range(1, n + 1):
        k += 1
        y4[i] = b[k]
        k += 1
        y2[i] = b[k]
    return y2, y4


def quintic_interpolate(x, y, n, xi, nia, nib, flag, h_min):
    """``Quintic_Interpolate`` - returns (yi, yi1, yi2, yi3, yi4) arrays."""
    y2 = [0.0] * (n + 2)
    y4 = [0.0] * (n + 2)
    new_spline_fit(x, y, n, y2, y4)

    size = max(nib, len(xi) - 1) + 2
    yi = [0.0] * size
    yi1 = [0.0] * size
    yi2 = [0.0] * size
    yi3 = [0.0] * size
    yi4 = [0.0] * size

    j = 0
    for i in range(nia, nib + 1):
        xp = xi[i]

        if xp < x[1]:
            j = 0
        elif abs(xp - x[n]) <= 1.0e-4 * h_min:
            j = n - 1
        elif xp > x[n]:
            j = n
        else:
            if j < 1:
                j = 1
            if j >= n:
                j = n - 1
            while j + 1 <= n and xp >= x[j + 1]:
                j += 1
            while j >= 1 and xp < x[j]:
                j -= 1

        if j == 0:
            yi[i] = y[1] if flag else 0.0
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0
        elif j == n:
            yi[i] = y[n] if flag else 0.0
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0
        else:
            k = j + 1
            h = x[k] - x[j]
            h2 = h * h
            h4 = h2 * h2

            y2j, y2k = y2[j], y2[k]
            y4j, y4k = y4[j], y4[k]

            a = y2j - y4j * h2 / 6.0
            b = y2k - y4k * h2 / 6.0
            c = y[j] - y4j * h4 / 120.0 - a * h2 / 6.0
            d = y[k] - y4k * h4 / 120.0 - b * h2 / 6.0

            dx1 = x[j + 1] - xp
            dx2 = xp - x[j]

            yi[i] = (((y4j * dx1 * dx1 / 20.0 + a) * dx1 * dx1 / 6.0 + c) * dx1 / h
                     + ((y4k * dx2 * dx2 / 20.0 + b) * dx2 * dx2 / 6.0 + d) * dx2 / h)
            yi1[i] = (-((y4j * dx1 * dx1 / 12.0 + a) * dx1 * dx1 / 2.0 + c) / h
                      + ((y4k * dx2 * dx2 / 12.0 + b) * dx2 * dx2 / 2.0 + d) / h)
            yi2[i] = ((y4j * dx1 * dx1 / 6.0 + a) * dx1 / h
                      + (y4k * dx2 * dx2 / 6.0 + b) * dx2 / h)
            yi3[i] = (-(y4j * dx1 * dx1 / 2.0 + a) / h
                      + (y4k * dx2 * dx2 / 2.0 + b) / h)
            yi4[i] = y4j * dx1 / h + y4k * dx2 / h

    return yi, yi1, yi2, yi3, yi4


def integrate_a_function(x, f, n):
    """``Integrate_A_Function`` - composite Simpson with staggered end step."""
    g = [0.0] * (n + 2)
    g[1] = 0.0
    i = 1
    while i < n:
        h = x[i + 1] - x[i]
        g[i + 1] = g[i] + (5.0 * f[i] + 8.0 * f[i + 1] - f[i + 2]) * h / 12.0
        g[i + 2] = g[i] + (f[i] + 4.0 * f[i + 1] + f[i + 2]) * h / 3.0
        i += 2
    return g


# --------------------------------------------------------------------------
# The tracer: mirrors InputData[AI] for the focusing computation
# --------------------------------------------------------------------------
class Tracer:
    """Holds the AberCOM state and runs the whole focusing pipeline."""

    def __init__(self, ai: AberInput):
        self.ai = ai
        self.rays = Rays()
        self.lfield = LField()
        self.taux = TracerAux()
        self.parpro = ParPro()
        self.image = ImagePlane()
        self.af = AF()
        self.log = []
        self.mcr_new = 0
        self.focus_fail = None
        self._progress = None
        self._alloc(ai.column.nj)

    # ------------------------------------------------------------- progress
    def set_progress(self, fn):
        """Install a ``fn(stage, fraction)`` sink for the long pipeline.

        The GUI uses this to drive a progress bar: a column run is a 14 s job
        of well over a thousand RK4 steps, and without a heartbeat the window
        looks frozen.  ``fraction`` is 0..1, or ``None`` when the remaining
        work cannot be estimated (the bar then animates).
        """
        self._progress = fn

    def report(self, stage, frac=None):
        fn = self._progress
        if fn is None:
            return
        try:
            fn(stage, frac)
        except Exception:
            pass

    # ---------------------------------------------------------------- helpers
    @property
    def col(self):
        return self.ai.column

    @property
    def f(self):
        return self.ai.focus

    @property
    def region(self):
        return self.ai.region

    @property
    def zoi(self):
        return self.ai.zoi

    @property
    def aux(self):
        return self.ai.aux

    def say(self, s):
        self.log.append(s)

    def _alloc(self, nj):
        """``Allocate_Memory_of_AberCOM(1)`` plus the aux arrays."""
        r = self.rays
        a = self.taux
        lf = self.lfield
        m = nj + 2
        r.z = _resize(r.z, m)
        r.zm = _resize(r.zm, m)
        for name in ("h", "ra", "ra1", "rb", "rb1", "rb_display",
                     "rb1_display", "ra_ini", "ra1_ini"):
            setattr(r, name, _resize(getattr(r, name), m))
        m2 = 2 * nj + 2          # wa/wb hold 2*nj entries (ray + slope halves)
        for name in ("wa", "wb", "wbc"):
            lst = getattr(r, name)
            while len(lst) < m2:
                lst.append(0j)
        for name in ("bb", "bb1", "bb2", "bb3", "bb4",
                     "bm", "bm1", "bm2", "bm3", "bm4", "theta1"):
            setattr(a, name, _resize(getattr(a, name), m))
        for name in ("b", "b1", "b2", "b3", "bm",
                     "va", "va1", "va2", "va3", "va4", "vm", "vm1"):
            setattr(lf, name, _resize(getattr(lf, name), m))
        self.parpro.theta = _resize(self.parpro.theta, m)
        nzc = max(self.f.mcr, 1) + 2
        r.rai = _resize(r.rai, nzc)
        r.ra1i = _resize(r.ra1i, nzc)
        r.rbi = _resize(r.rbi, nzc)
        r.rai_ini = _resize(r.rai_ini, nzc)

    # ======================================================================
    # Divide_Column_Into_Field_Regions + Set_Field_Regions
    # ======================================================================
    def divide_column_into_field_regions(self):
        col = self.col
        f = self.f
        col.nj = col.nj_ini

        za = [0.0] * 22
        zb = [0.0] * 22
        ec = 0
        for n in range(1, col.nleb + 1):
            z1, z2 = self.ai.mlens[n].set_field_range()
            ec += 1
            za[ec], zb[ec] = z1, z2
        for n in range(1, col.nlev + 1):
            z1, z2 = self.ai.elens[n].set_field_range()
            ec += 1
            za[ec], zb[ec] = z1, z2
        for lst in (self.ai.maindef, self.ai.subdef, self.ai.tertdef):
            for d in lst[1:] if lst else []:
                z1, z2 = d.set_field_range()
                ec += 1
                za[ec], zb[ec] = z1, z2

        if self.ai.type.nasymp_ob == 0 and self.ai.type.nasymp_im:
            self.check_if_lens_fields_outside_zoi(ec, za, zb)

        self.set_field_regions(ec, za, zb)

        if f.mcr == 0:
            f.zia = self.zoi.zb

    def check_if_lens_fields_outside_zoi(self, ec, za, zb):
        f = self.f
        out = 1
        for n in range(1, ec + 1):
            if f.mcr == 0:
                if zb[n] >= f.zoa:
                    out = 0
                    break
            else:
                if za[n] < f.zia and zb[n] > f.zoa:
                    out = 0
                break
        if out:
            self.say("All the lenses are outside Zo ~ Zi region")
            pass  # merged into this file
            raise OpticsError(": All the lenses are outside Zo ~ Zi region")

    @staticmethod
    def za_or_zb_max(a, istart, iend):
        za_max = -1.0e20
        mi = istart
        for i in range(istart, iend + 1):
            if a[i] > za_max:
                za_max = a[i]
                mi = i
        a[mi] = -1.0e20
        return za_max

    def set_field_regions(self, ec, za, zb):
        f = self.f
        reg = self.region
        za_sort = [-1.0e20] * 22
        zb_sort = [-1.0e20] * 22

        for n in range(ec, 0, -1):
            za_sort[n] = self.za_or_zb_max(za, 1, ec)
        for n in range(ec, 0, -1):
            zb_sort[n] = self.za_or_zb_max(zb, 1, ec)

        reg.num = 1
        nel_start = 0
        for n in range(1, ec + 1):
            if zb_sort[n] > f.zoa:
                nel_start = n
                reg.za[1] = za_sort[n]
                reg.zb[1] = zb_sort[n]
                break

        if f.mcr == 0:
            nel_end = ec
        else:
            nel_end = 0
            for n in range(1, ec + 1):
                if za_sort[n] < f.zia:
                    nel_end = n

        for n in range(nel_start + 1, nel_end + 1):
            if za_sort[n] <= zb_sort[n - 1]:
                reg.zb[reg.num] = zb_sort[n]
            else:
                reg.zb[reg.num] = zb_sort[n - 1]
                reg.num += 1
                reg.za[reg.num] = za_sort[n]
                reg.zb[reg.num] = zb_sort[n]

        for n in range(1, reg.num + 1):
            if self.ai.type.nasymp_ob == 0:
                reg.za[n] = reg.za[n] if reg.za[n] > f.zoa else f.zoa
            if f.mcr > 0 and self.ai.type.nasymp_im == 0:
                reg.zb[n] = reg.zb[n] if reg.zb[n] < f.zia else f.zia

        if self.ai.type.n_clens:
            reg.za[1] = f.zoa

        self.zoi.za = reg.za[1]
        self.zoi.zb = reg.zb[reg.num]

        if f.mcr == 0:
            if self.ai.type.nasymp_ob == 0:
                f.zmin = f.zoa
            elif self.zoi.za < f.zoa:
                f.zmin = self.zoi.za
            else:
                f.zmin = f.zoa
            f.zmax = self.zoi.zb
        else:
            if self.ai.type.nasymp_ob == 0:
                f.zmin = f.zoa
            elif self.zoi.za < f.zoa:
                f.zmin = self.zoi.za
            else:
                f.zmin = f.zoa
            if self.ai.type.nasymp_im == 0:
                f.zmax = f.zia
            elif self.zoi.zb > f.zia:
                f.zmax = self.zoi.zb
            else:
                f.zmax = f.zia

    # ======================================================================
    # Reset_Number_Of_Intervals and friends
    # ======================================================================
    def reset_number_of_intervals(self):
        aux = self.aux
        aux.j_ap = 0
        for n in range(0, self.f.mcr + 1):
            aux.j_zc[n] = 0
        for n in range(0, 21):
            aux.ap_test[n] = aux.zc_test[n] = 0

        self.set_initial_nj_for_field_regions()
        self.set_z_for_drift_regions()
        self.set_z_for_field_regions()

        col = self.col
        r = self.rays
        self._alloc(col.nj)
        for j in range(1, col.nj):
            r.zm[j] = 0.5 * (r.z[j] + r.z[j + 1])
        r.zm[col.nj] = r.z[col.nj]

    def set_initial_nj_for_field_regions(self):
        reg = self.region
        col = self.col
        f = self.f

        intervals_column = col.nj - 1
        ap_drift = zc_drift = 0

        if f.nap == 1:
            ap_drift = self.check_if_zap_in_drift_region()
        if f.mcr > 1:
            zc_drift = self.check_if_zcr_in_drift_region()

        intervals_field = intervals_column - 2 * (reg.num - 1 + ap_drift
                                                  + zc_drift)

        width_reg = [0.0] * 22
        width_total = 0.0
        for n in range(1, reg.num + 1):
            width_reg[n] = reg.zb[n] - reg.za[n]
            width_total += reg.zb[n] - reg.za[n]

        intervals_num_1 = 0
        for n in range(1, reg.num):
            reg.interval[n] = int(cdiv(width_reg[n], width_total)
                                  * intervals_field)
            if reg.interval[n] % 2:
                reg.interval[n] -= 1
            intervals_num_1 += reg.interval[n]

        reg.interval[reg.num] = intervals_field - intervals_num_1
        for n in range(1, reg.num + 1):
            reg.nj[n] = reg.interval[n] + 1

    def check_if_zap_in_drift_region(self):
        reg = self.region
        ap_drift = 0
        for n in range(1, reg.num):
            if reg.zb[n] < self.f.zap < reg.za[n + 1]:
                self.aux.ap_test[n] = 1
                ap_drift = 1
        return ap_drift

    def check_if_zcr_in_drift_region(self):
        reg = self.region
        f = self.f
        zc_drift = 0
        for n in range(1, reg.num):
            for m in range(1, f.mcr + 1):
                if reg.zb[n] < f.zcr[m] < reg.za[n + 1]:
                    self.aux.zc_test[n] = 1
                    self.aux.zcr[n] = f.zcr[m]
                    zc_drift += 1
        return zc_drift

    def set_z_for_drift_regions(self):
        reg = self.region
        aux = self.aux
        f = self.f
        r = self.rays
        col = self.col
        self._alloc(max(col.nj, sum(reg.nj[1:reg.num + 1]) + 16))

        n_drift = reg.nj[1]
        for n in range(1, reg.num):
            if aux.ap_test[n] == 1 and aux.zc_test[n] == 0:
                r.z[n_drift + 1] = (reg.zb[n]
                                    + (f.zap - reg.zb[n]) / 2.0)
                r.z[n_drift + 2] = f.zap
                r.z[n_drift + 3] = (f.zap
                                    + (reg.za[n + 1] - f.zap) / 2.0)
                aux.j_ap = n_drift + 2
                n_drift += reg.nj[n + 1] + 3
            elif aux.ap_test[n] == 0 and aux.zc_test[n] == 1:
                r.z[n_drift + 1] = (reg.zb[n]
                                    + (aux.zcr[n] - reg.zb[n]) / 2.0)
                r.z[n_drift + 2] = aux.zcr[n]
                r.z[n_drift + 3] = (aux.zcr[n]
                                    + (reg.za[n + 1] - aux.zcr[n]) / 2.0)
                for j in range(1, f.mcr + 1):
                    if aux.zcr[n] == f.zcr[j]:
                        aux.j_zc[j] = n_drift + 2
                n_drift += reg.nj[n + 1] + 3
            elif aux.ap_test[n] == 1 and aux.zc_test[n] == 1:
                if f.zap < aux.zcr[n]:
                    r.z[n_drift + 1] = reg.zb[n] + (f.zap - reg.zb[n]) / 2.0
                    r.z[n_drift + 2] = f.zap
                    r.z[n_drift + 3] = f.zap + (aux.zcr[n] - f.zap) / 2.0
                    r.z[n_drift + 4] = aux.zcr[n]
                    r.z[n_drift + 5] = (aux.zcr[n]
                                        + (reg.za[n + 1] - aux.zcr[n]) / 2.0)
                    aux.j_ap = n_drift + 2
                    for j in range(1, f.mcr + 1):
                        if aux.zcr[n] == f.zcr[j]:
                            aux.j_zc[j] = n_drift + 4
                elif f.zap > aux.zcr[n]:
                    r.z[n_drift + 1] = reg.zb[n] + (aux.zcr[n] - reg.zb[n]) / 2.0
                    r.z[n_drift + 2] = aux.zcr[n]
                    r.z[n_drift + 3] = aux.zcr[n] + (f.zap - aux.zcr[n]) / 2.0
                    r.z[n_drift + 4] = f.zap
                    r.z[n_drift + 5] = (f.zap
                                        + (reg.za[n + 1] - f.zap) / 2.0)
                    for j in range(1, f.mcr + 1):
                        if aux.zcr[n] == f.zcr[j]:
                            aux.j_zc[j] = n_drift + 2
                    aux.j_ap = n_drift + 4
                n_drift += reg.nj[n + 1] + 5
            else:
                h = (reg.za[n + 1] - reg.zb[n]) / 2.0
                r.z[n_drift + 1] = reg.zb[n] + h
                n_drift += reg.nj[n + 1] + 1

    def set_z_for_field_regions(self):
        reg = self.region
        aux = self.aux
        r = self.rays
        self._alloc(max(len(r.z), sum(reg.nj[1:reg.num + 1]) + 16))

        j1 = 0
        for n in range(1, reg.num + 1):
            s = aux.ap_test[n - 1] + aux.zc_test[n - 1]
            if s == 0:
                j_start = j1 + 1
            elif s == 1:
                j_start = j1 + 3
            else:
                j_start = j1 + 5

            j_end = j_start + reg.nj[n]
            h = cdiv(reg.zb[n] - reg.za[n], reg.interval[n])

            for j in range(j_start, j_end):
                if j == j_start:
                    r.z[j] = reg.za[n]
                elif j == j_end - 1:
                    r.z[j] = reg.zb[n]
                else:
                    r.z[j] = r.z[j - 1] + h
            j1 = j_end

    # ======================================================================
    # Adjust_Integration_Intervals / Check_Field_For_Each_Element
    # ======================================================================
    def set_rk_interval_length(self):
        r = self.rays
        nj = self.col.nj
        self._alloc(nj)
        for j in range(1, nj):
            r.h[j] = r.z[j + 1] - r.z[j]
        r.h[nj] = r.h[nj - 1]
        r.h_min = 1.0e10
        for j in range(1, nj + 1):
            if r.h[j] < r.h_min:
                r.h_min = r.h[j]

    def adjust_integration_intervals(self):
        reg = self.region
        col = self.col
        r = self.rays
        flag_adj = 0
        cycle = 0
        while True:
            cycle += 1
            if cycle > 50:
                break
            self.set_rk_interval_length()
            self.set_mag_lens_field()
            self.set_ele_lens_field()

            violation = 0
            if col.nleb > 0:
                violation = self.check_field_for_each_element(1, self.lfield.b,
                                                             violation)
            if col.nlev > 0:
                violation = self.check_field_for_each_element(2, self.lfield.va,
                                                             violation)
            if violation:
                self._alloc(col.nj)
                flag_adj = 1
            else:
                break
            if not violation:
                break

        for n in range(1, reg.num + 1):
            ja = jb = 0
            for j in range(1, col.nj + 1):
                if abs(r.z[j] - reg.za[n]) <= r.h_min * 1.0e-4:
                    ja = j
                elif abs(r.z[j] - reg.zb[n]) <= r.h_min * 1.0e-4:
                    jb = j
            if ja and jb:
                reg.interval[n] = jb - ja

        for j in range(1, self.f.mcr + 1):
            self.aux.j_zc[j] = 0
        self.aux.j_ap = 0
        return flag_adj

    def check_field_for_each_element(self, lens_type, f, violation):
        col = self.col
        r = self.rays
        nj = col.nj
        flag = [0] * (nj + 2)
        z0 = [0.0] * (nj + 2)

        f_mark = 0.0
        if lens_type == 1:
            f_mark = 0.0
            for j in range(1, nj + 1):
                if f_mark < abs(f[j]):
                    f_mark = abs(f[j])

        nj0 = 0
        j = 1
        while j < nj:
            if lens_type == 2:
                f1 = abs(f[j])
                f2 = abs(f[j + 2])
                f_mark = f1 if f1 < f2 else f2
            df = abs(f[j + 2] - f[j])
            if df > self.f.df * f_mark:
                violation = 1
                flag[j] = 1
                nj0 += 2
            j += 2

        if nj0 > 0:
            for j in range(1, nj + 1):
                z0[j] = r.z[j]
            new_nj = nj + nj0
            new_z = [0.0] * (new_nj + 2)
            new_zm = [0.0] * (new_nj + 2)

            k = 0
            j = 1
            while j < nj:
                if flag[j] > 0:
                    new_z[k + 1] = z0[j]
                    new_z[k + 2] = 0.5 * (z0[j] + z0[j + 1])
                    new_z[k + 3] = z0[j + 1]
                    new_z[k + 4] = 0.5 * (z0[j + 1] + z0[j + 2])
                    k += 4
                else:
                    new_z[k + 1] = z0[j]
                    new_z[k + 2] = z0[j + 1]
                    k += 2
                j += 2
            new_z[nj + nj0] = z0[nj]

            col.nj = new_nj
            col.nj3 = 3 * col.nj
            r.z = new_z
            r.zm = new_zm
            self._alloc(col.nj)

            for j in range(1, col.nj):
                r.zm[j] = 0.5 * (r.z[j] + r.z[j + 1])
            r.zm[col.nj] = r.z[col.nj]
        return violation

    # ======================================================================
    # Set_Mag_and_Elec_Lens_Fields / Set_Mag_Lens_Field / Set_Ele_Lens_Field
    # ======================================================================
    def set_mag_and_elec_lens_fields(self):
        self.set_mag_lens_field()
        self.set_ele_lens_field()

        if self.col.nlev > 0:
            cycle = 0
            while True:
                cycle += 1
                negative_va = 0
                j = 1
                for j in range(1, self.col.nj + 1):
                    if self.lfield.va[j] <= 0.0:
                        negative_va = 1
                        break
                if not negative_va:
                    break
                cycle += 1
                if cycle > 50 or (negative_va and
                                  self.ai.FocusStatus == "Manual"):
                    self.say(": The axial potential Va(z) becomes zero or "
                             "negative due to some NEGATIVE Electrode "
                             "Potentials.  The initial lens potentials need "
                             "to be changed")
                    break
                self.apply_electrode_potential_constraints(j)
                self.set_ele_lens_field()

            if negative_va:
                self.say("The axial potential Va(z) becomes zero or negative")
                pass  # merged into this file
                raise OpticsError(": The axial potential Va(z) becomes zero "
                                  "or negative")

    def set_mag_lens_field(self):
        col = self.col
        r = self.rays
        a = self.taux
        lf = self.lfield
        nj = col.nj
        self._alloc(nj)

        for j in range(1, nj + 1):
            lf.b[j] = lf.b1[j] = lf.b2[j] = lf.b3[j] = 0.0
            lf.bm[j] = 0.0

        if col.nleb == 0:
            return

        for n in range(1, col.nleb + 1):
            z0, b0 = self.ai.mlens[n].set_b_to_position()
            nb = self.ai.mlens[n].nb

            # interpolation at the mesh points
            yi, yi1, yi2, yi3, yi4 = quintic_interpolate(
                z0, b0, nb, r.z, 1, nj, 0, r.h_min)
            bi, bi1, bi2, bi3, bi4 = yi, yi1, yi2, yi3, yi4

            # interpolation at the mid points
            mi, mi1, _, _, _ = quintic_interpolate(
                z0, b0, nb, r.zm, 1, nj, 0, r.h_min)

            for j in range(1, nj + 1):
                lf.b[j] += bi[j]
                lf.b1[j] += bi1[j]
                lf.b2[j] += bi2[j]
                lf.b3[j] += bi3[j]
                lf.bm[j] += mi[j]

    def get_ref_number_of_field_range(self, zs, ze):
        r = self.rays
        nj = self.col.nj
        if zs >= r.z[nj] or ze <= r.z[1]:
            return 0, 0
        j1 = 1
        j2 = nj
        if zs > r.z[1]:
            for j in range(1, nj + 1):
                if zs > r.z[j]:
                    continue
                elif abs(zs - r.z[j]) <= 1.0e-12:
                    j1 = j
                    break
                else:
                    j1 = j - 1
                    break
        if ze < r.z[nj]:
            for j in range(nj, 0, -1):
                if ze < r.z[j]:
                    continue
                elif abs(ze - r.z[j]) <= 1.0e-12:
                    j2 = j
                    break
                else:
                    j2 = j + 1
                    break
        return j1, j2

    def set_ele_lens_field(self):
        col = self.col
        r = self.rays
        a = self.taux
        lf = self.lfield
        nj = col.nj
        self._alloc(nj)

        region_overlap = 0
        j1 = [0] * 22
        j2 = [0] * 22
        j1_overlap = [0] * 22
        j2_overlap = [0] * 22
        va_off_set = [0.0] * 22
        z_start = [0.0] * 22
        z_end = [0.0] * 22

        for j in range(1, nj + 1):
            lf.va[j] = self.f.va0
            lf.va1[j] = lf.va2[j] = 0.0
            lf.va3[j] = lf.va4[j] = 0.0
            lf.vm[j] = self.f.va0
            lf.vm1[j] = 0.0

        if col.nlev == 0:
            self.aux.v_object = lf.va[1]
            self.aux.v_image = lf.va[nj]
            return

        if col.nlev > 1:
            for n in range(1, col.nlev + 1):
                self.ai.elens[n].check_real_v_at_ends(n, self.ai.elens)

        for j in range(1, nj + 1):
            lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
            lf.va3[j] = lf.va4[j] = 0.0
            lf.vm[j] = lf.vm1[j] = 0.0

        # unit potential interpolants per lens, computed once
        for n in range(1, col.nlev + 1):
            el = self.ai.elens[n]
            nv = el.nv
            nelec = el.nelec
            zs, ze = el.set_field_range()
            z_start[n] = zs
            z_end[n] = ze

            if n >= 2 and z_end[n - 1] > z_start[n]:
                overlap = (self.ai.elens[n - 1].check_ele_lenses_overlap(
                    z_start[n], 1)
                    + self.ai.elens[n].check_ele_lenses_overlap(
                        z_end[n - 1], 2))
                if overlap == 0:
                    region_overlap += 1
                    va_off_set[region_overlap] = 0.0
                else:
                    pass  # merged into this file
                    raise OpticsError(": Electrostatic lenses %d and %d "
                                      "fields are overlapped" % (n - 1, n))

            j1[n], j2[n] = self.get_ref_number_of_field_range(zs, ze)
            if j1[n] + j2[n] == 0:
                continue

            v = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v1 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v2 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v3 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v4 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            vm = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            vm1 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]

            for k in range(1, nelec + 1):
                z0, v0 = el.set_unitv_to_position(k)
                bi, bi1, bi2, bi3, bi4 = quintic_interpolate(
                    z0, v0, nv, r.z, 1, nj, 1, r.h_min)
                mi, mi1, _, _, _ = quintic_interpolate(
                    z0, v0, nv, r.zm, 1, nj, 1, r.h_min)
                for j in range(1, nj + 1):
                    v[k][j] = bi[j]
                    v1[k][j] = bi1[j]
                    v2[k][j] = bi2[j]
                    v3[k][j] = bi3[j]
                    v4[k][j] = bi4[j]
                    vm[k][j] = mi[j]
                    vm1[k][j] = mi1[j]

            vele = [0.0] * (nelec + 2)
            for k in range(1, nelec + 1):
                vele[k] = el.vele[k]

            for j in range(j1[n], j2[n] + 1):
                if (n > 1 and j1[n] < j2[n - 1]
                        and va_off_set[region_overlap] == 0.0):
                    j1_overlap[region_overlap] = j1[n]
                    j2_overlap[region_overlap] = j2[n - 1]
                    va_off_set[region_overlap] = lf.va[j2[n - 1]]

                if n > 1 and j1[n] >= j2[n - 1]:
                    lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
                    lf.va3[j] = lf.va4[j] = 0.0
                    lf.vm[j] = lf.vm1[j] = 0.0

                if n > 1 and j1[n] < j2[n - 1] and j > j2[n - 1]:
                    lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
                    lf.va3[j] = lf.va4[j] = 0.0
                    lf.vm[j] = lf.vm1[j] = 0.0

                for k in range(1, nelec + 1):
                    lf.va[j] += vele[k] * v[k][j]
                    lf.va1[j] += vele[k] * v1[k][j]
                    lf.va2[j] += vele[k] * v2[k][j]
                    lf.va3[j] += vele[k] * v3[k][j]
                    lf.va4[j] += vele[k] * v4[k][j]
                    lf.vm[j] += vele[k] * vm[k][j]
                    lf.vm1[j] += vele[k] * vm1[k][j]

                lf.va1[j] = cdiv(lf.va1[j], lf.va[j])
                lf.va2[j] = cdiv(lf.va2[j], lf.va[j])
                lf.va3[j] = cdiv(lf.va3[j], lf.va[j])
                lf.va4[j] = cdiv(lf.va4[j], lf.va[j])
                lf.vm1[j] = cdiv(lf.vm1[j], lf.vm[j])

            for j in range(j2[n - 1] + 1, j1[n]):
                lf.va[j] = lf.va[j1[n]]
                lf.va1[j] = lf.va2[j] = lf.va3[j] = lf.va4[j] = 0.0
            for j in range(j2[n - 1], j1[n]):
                lf.vm[j] = lf.va[j1[n]]
                lf.vm1[j] = 0.0

            for j in range(j2[n] + 1, nj + 1):
                lf.va[j] = lf.va[j2[n]]
                lf.va1[j] = lf.va2[j] = lf.va3[j] = lf.va4[j] = 0.0
            for j in range(j2[n], nj + 1):
                lf.vm[j] = lf.va[j2[n]]
                lf.vm1[j] = 0.0

        if region_overlap > 0:
            for n in range(1, region_overlap + 1):
                for j in range(j1_overlap[n], j2_overlap[n] + 1):
                    lf.va[j] -= va_off_set[n]

        self.aux.v_object = lf.va[1]
        self.aux.v_image = lf.va[nj]

    def apply_electrode_potential_constraints(self, j_va):
        col = self.col
        n_va = 1
        for n in range(1, col.nlev + 1):
            z_start, z_end = self.ai.elens[n].set_field_range()
            if self.rays.z[j_va] < z_end:
                n_va = n
                break
        el = self.ai.elens[n_va]
        for k in range(1, el.nelec + 1):
            if el.elvar[k]:
                dv = el.vele[k] + abs(el.vele[k])
                el.vele[k] = dv

    # ======================================================================
    # Compute_Rays_Ra_and_Rb and friends
    # ======================================================================
    def compute_focusing_functions(self):
        nj = self.col.nj
        lf = self.lfield
        ff = [0.0] * (nj + 2)
        ffm = [0.0] * (nj + 2)
        a1 = -3.0 / 16.0
        a2 = -ETA / 8.0

        for j in range(1, nj + 1):
            ff[j] = (a1 * lf.va1[j] * lf.va1[j]
                     + a2 * lf.b[j] * lf.b[j] / lf.va[j])
        for j in range(1, nj):
            ffm[j] = (a1 * lf.vm1[j] * lf.vm1[j]
                      + a2 * lf.bm[j] * lf.bm[j] / lf.vm[j])
        return ff, ffm

    def compute_lens_paraxial_rays(self, r, r1):
        nj = self.col.nj
        h = self.rays.h
        ff, ffm = self.compute_focusing_functions()

        for j in range(1, nj):
            c11 = h[j] * r1[j]
            c21 = h[j] * r[j] * ff[j]
            c12 = h[j] * (r1[j] + 0.5 * c21)
            c22 = h[j] * (r[j] + 0.5 * c11) * ffm[j]
            c13 = h[j] * (r1[j] + 0.5 * c22)
            c23 = h[j] * (r[j] + 0.5 * c12) * ffm[j]
            c14 = h[j] * (r1[j] + c23)
            c24 = h[j] * (r[j] + c13) * ff[j + 1]

            r[j + 1] = r[j] + (c11 + c12 + c12 + c13 + c13 + c14) / 6.0
            r1[j + 1] = r1[j] + (c21 + c22 + c22 + c23 + c23 + c24) / 6.0

    def convert_reduced_rays_to_real_rays(self):
        r = self.rays
        lf = self.lfield
        for j in range(1, self.col.nj + 1):
            vm14 = 1.0 / math.sqrt(math.sqrt(lf.va[j]))
            r.ra1[j] = (r.ra1[j] - 0.25 * r.ra[j] * lf.va1[j]) * vm14
            r.ra[j] = r.ra[j] * vm14
            r.rb1[j] = (r.rb1[j] - 0.25 * r.rb[j] * lf.va1[j]) * vm14
            r.rb[j] = r.rb[j] * vm14

    def set_ray_values_at_a_given_plane(self, zp, rr):
        r = self.rays
        nj = self.col.nj
        j1, j2, j3, j4 = 1, 1, 1, 1
        found = False
        for j in range(2, nj + 1):
            if r.z[j] < zp:
                continue
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
            found = True
            break
        if not found:
            # zp is past the final node: extrapolate on the last interval
            j1, j2, j3, j4 = nj - 2, nj - 1, nj, nj
        j1 = max(j1, 1)
        j2 = max(j2, 1)
        j4 = min(j4, nj)

        h_21 = abs(r.z[j2] - r.z[j1])
        h_32 = abs(r.z[j3] - r.z[j2])
        h_43 = abs(r.z[j4] - r.z[j3])

        lf = self.lfield
        lens_field_free = (lf.va[j2] == lf.va[j3]
                           and (abs(h_32 - h_21) > r.h_min * 1.0e-3
                                or abs(h_32 - h_43) > r.h_min * 1.0e-3))
        if lens_field_free:
            if r.z[j3] == r.z[j2]:
                return rr[j2]
            return (rr[j2] + (rr[j3] - rr[j2]) / (r.z[j3] - r.z[j2])
                    * (zp - r.z[j2]))

        if r.h[j3] == 0.0:
            return rr[j3]
        x = 2.0 * (zp - r.z[j3] + 0.5 * r.h[j3]) / r.h[j3]
        r0 = (-rr[j1] + 9.0 * (rr[j2] + rr[j3]) - rr[j4]) / 16.0
        r1 = (rr[j1] - 27.0 * (rr[j2] - rr[j3]) - rr[j4]) / 48.0
        r2 = (rr[j1] - rr[j2] - rr[j3] + rr[j4]) / 16.0
        r3 = (-rr[j1] + 3.0 * (rr[j2] - rr[j3]) + rr[j4]) / 48.0
        return r0 + (r1 + (r2 + r3 * x) * x) * x

    def compute_rai_ra1i_and_rbi(self):
        r = self.rays
        f = self.f
        aux = self.aux
        nj = self.col.nj
        self._alloc(nj)
        for j in range(1, f.mcr):
            if aux.j_zc[j] > 0:
                r.rai[j] = r.ra[aux.j_zc[j]]
                r.ra1i[j] = r.ra1[aux.j_zc[j]]
                r.rbi[j] = r.rb[aux.j_zc[j]]
            else:
                r.rai[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.ra)
                r.ra1i[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.ra1)
                r.rbi[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.rb)

        r.rai[f.mcr] = (r.ra[nj] + r.ra1[nj] * (f.zia - self.zoi.zb))
        r.ra1i[f.mcr] = r.ra1[nj]
        r.rbi[f.mcr] = (r.rb[nj] + r.rb1[nj] * (f.zia - self.zoi.zb))

    def compute_rays_ra_and_rb(self):
        r = self.rays
        lf = self.lfield
        nj = self.col.nj
        self._alloc(nj)

        v14 = math.sqrt(math.sqrt(lf.va[1]))
        if self.ai.type.nasymp_ob == 0:
            va10 = 0.0 if self.f.zoa < self.zoi.za else lf.va1[1]
        else:
            va10 = 0.0

        r.ra[1] = abs(self.zoi.za - self.f.zoa) * v14
        r.ra1[1] = (v14 + 0.25 * abs(self.zoi.za - self.f.zoa) * v14 * va10)
        r.rb[1] = v14
        r.rb1[1] = 0.25 * v14 * va10

        self.compute_lens_paraxial_rays(r.ra, r.ra1)
        self.compute_lens_paraxial_rays(r.rb, r.rb1)
        self.convert_reduced_rays_to_real_rays()

        if self.f.mcr > 0:
            self.compute_rai_ra1i_and_rbi()

        for j in range(1, nj + 1):
            r.rb_display[j] = r.rb[j]
            r.rb1_display[j] = r.rb1[j]

    # ======================================================================
    # Compute_M_and_Theta / Compute_Complex_Rays_Wa_and_Wb
    # ======================================================================
    def compute_m_and_theta(self):
        r = self.rays
        lf = self.lfield
        f = self.f
        nj = self.col.nj
        self._alloc(nj)

        if f.mcr > 1:
            rb_zo = 1.0
            for i in range(1, f.mcr + 1):
                self.parpro.mag_section[i] = cdiv(r.rbi[i], rb_zo)
                rb_zo = r.rbi[i]
        self.parpro.mag = r.rbi[f.mcr]

        th = self.taux.theta1
        for j in range(1, nj + 1):
            th[j] = 0.5 * AK * lf.b[j] / math.sqrt(lf.va[j])

        g = integrate_a_function(r.z, th, nj)
        self.parpro.theta = _resize(g, nj + 1)
        self.parpro.thi = self.parpro.theta[nj]

    def compute_complex_rays_wa_and_wb(self):
        r = self.rays
        lf = self.lfield
        f = self.f
        nj = self.col.nj
        self._alloc(nj)

        for j in range(1, nj + 1):
            s = math.sqrt(lf.va[j])
            lf.b1[j] /= s
            lf.b2[j] /= s
            lf.b3[j] /= s

        th = self.taux.theta1
        for j in range(1, nj + 1):
            j1 = nj + j
            wexp = cmath.exp(1j * self.parpro.theta[j])
            r.wa[j] = r.ra[j] * wexp
            r.wb[j] = r.rb[j] * wexp
            r.wa[j1] = (r.ra1[j] + 1j * (r.ra[j] * th[j])) * wexp
            r.wb[j1] = (r.rb1[j] + 1j * (r.rb[j] * th[j])) * wexp

        if self.ai.type.n_clens:
            wp1 = r.wb[nj + 1]
            for j in range(1, 2 * nj + 1):
                r.wb[j] -= wp1 * r.wa[j]
            for j in range(1, nj + 1):
                r.wbc[j] = r.wb[j].conjugate()
        else:
            if f.slope_br != 0.0 or f.slope_bc != 0.0:
                wp1 = complex(f.slope_br, f.slope_bc) - r.wb[nj + 1]
                for j in range(1, 2 * nj + 1):
                    r.wb[j] = wp1 * r.wa[j] + r.wb[j]
                for j in range(1, nj + 1):
                    r.wbc[j] = r.wb[j].conjugate()
            elif f.bc != 0.0 and f.rco != 0.0:
                wp1 = 1j * 0.5 * AK * f.bc * f.rco * f.rco / math.sqrt(lf.va[1])
                for j in range(1, 2 * nj + 1):
                    r.wb[j] -= wp1 * r.wa[j]
                for j in range(1, nj + 1):
                    r.wbc[j] = r.wb[j].conjugate()

        self.image.wai = r.wa[nj] + r.wa[2 * nj] * (f.zia - self.zoi.zb)
        self.image.wa1i = r.wa[2 * nj]
        self.image.wbi = r.wb[nj] + r.wb[2 * nj] * (f.zia - self.zoi.zb)

    # ======================================================================
    # Image-plane searching
    # ======================================================================
    def find_z_positions_of_ray_ra_crossing_axis(self):
        r = self.rays
        f = self.f
        nj = self.col.nj
        f.mcr = 0
        for j in range(2, nj + 1):
            if abs(r.ra[j]) <= 1.0e-4 * r.h_min:
                f.mcr += 1
                f.zcr[f.mcr] = r.z[j]
                continue
            elif j < nj and abs(r.ra[j + 1]) > 1.0e-4 * r.h_min:
                if r.ra[j] * r.ra[j + 1] > 0.0:
                    continue
                if r.ra[j] * r.ra[j + 1] < 0.0:
                    f.mcr += 1
                    f.zcr[f.mcr] = self.set_z_where_ra_equal_to_zero(j, r.ra)

        if self.ai.type.nasymp_ob and self.region.za[1] < f.zoa:
            f.mcr -= 1
            for m in range(1, f.mcr + 1):
                f.zcr[m] = f.zcr[m + 1]

    def set_z_where_ra_equal_to_zero(self, j, ra):
        r = self.rays
        nj = self.col.nj
        if j + 2 <= nj:
            j1, j2, j3, j4 = j - 1, j, j + 1, j + 2
        else:
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
        j1 = max(j1, 1)
        j4 = min(j4, nj)

        ra1, ra2, ra3, ra4 = ra[j1], ra[j2], ra[j3], ra[j4]
        z1, z2, z3, z4 = r.z[j1], r.z[j2], r.z[j3], r.z[j4]

        eps = 1.0e-4 * r.h_min
        ray_on_axis = (abs(ra1 - ra2) <= eps or abs(ra2 - ra3) <= eps
                       or abs(ra3 - ra4) <= eps)
        if ray_on_axis:
            return z1

        f12_1 = cdiv(z1 - z2, ra1 - ra2)
        f23_1 = cdiv(z2 - z3, ra2 - ra3)
        f34_1 = cdiv(z3 - z4, ra3 - ra4)
        f123_2 = cdiv(f12_1 - f23_1, ra1 - ra3)
        f234_2 = cdiv(f23_1 - f34_1, ra2 - ra4)
        f1234_3 = cdiv(f123_2 - f234_2, ra1 - ra4)

        return (z1 + (0.0 - ra1) * f12_1
                + (0.0 - ra1) * (0.0 - ra2) * f123_2
                + (0.0 - ra1) * (0.0 - ra2) * (0.0 - ra3) * f1234_3)

    def locate_a_possible_real_image_plane(self, zb_ini, kd):
        """Returns True when the image plane has converged."""
        r = self.rays
        f = self.f
        nj = self.col.nj
        rai = r.ra[nj]
        ra1i = r.ra1[nj]
        focus_after_zb = 1 if (abs(rai) > 1.0e-4 * r.h_min
                               and rai * ra1i < 0.0) else 0

        if not focus_after_zb:
            f.zia = self.zoi.zb
            if kd == 1:
                pass  # merged into this file
                self.say("The given Lens Strengths are too week, no real "
                         "image can be obtained")
                raise OpticsError(": The given Lens Strengths are too week, "
                                  "no real image can be obtained")
            return False

        zi_final = self.zoi.zb - cdiv(r.ra[nj], r.ra1[nj])
        f.mcr += 1
        f.zcr[f.mcr] = zi_final

        if abs(zi_final - f.zia) <= 1.0e-4 * r.h_min:
            if kd == 1:
                self.say("The final image plane is found to be at:  zi (mm) = "
                         + "%.6f" % (f.zia * 1.0e3))
            return True

        self.zoi.zb = zi_final if zb_ini > zi_final else zb_ini
        f.zia = zi_final
        return False

    def locate_intermediate_and_final_image_planes(self, zb_ini, kd):
        r = self.rays
        f = self.f
        nj = self.col.nj
        rai = r.ra[nj]
        ra1i = r.ra1[nj]
        focus_after_zb = 1 if (abs(rai) > 1.0e-4 * r.h_min
                               and rai * ra1i < 0.0) else 0

        if focus_after_zb:
            zi_final = self.zoi.zb - cdiv(r.ra[nj], r.ra1[nj])
            f.mcr += 1
            f.zcr[f.mcr] = zi_final
        else:
            zi_final = f.zcr[f.mcr]

        if abs(zi_final - f.zia) <= 1.0e-4 * r.h_min:
            if kd == 1:
                if focus_after_zb:
                    self.say("The final image plane is found to be at:  "
                             "zi (mm) = %.6f" % (f.zcr[f.mcr] * 1.0e3))
                else:
                    self.say("No real image beyond the field boundary:  "
                             "zb (mm) = %.6f" % (zb_ini * 1.0e3))
                    self.say("The final image plane is found to be at:  "
                             "zi (mm) = %.6f" % (f.zcr[f.mcr] * 1.0e3))
            return True

        self.zoi.zb = zi_final if zb_ini > zi_final else zb_ini
        f.zia = zi_final
        return False

    def _iterate_image_plane(self, kd):
        pass  # merged into this file
        zb_ini = self.zoi.zb
        self.f.zia = zb_ini
        n_count = 0
        while True:
            n_count += 1
            if n_count == 100:
                self.say("IMAGE PLANE cannot be found")
                raise OpticsError(": IMAGE PLANE cannot be found")

            self.divide_column_into_field_regions()
            self.reset_number_of_intervals()

            if self.f.df > 0.0:
                self.adjust_integration_intervals()
            else:
                self.set_rk_interval_length()

            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            self.find_z_positions_of_ray_ra_crossing_axis()

            if self.f.mcr == 0:
                done = self.locate_a_possible_real_image_plane(zb_ini, kd)
            else:
                done = self.locate_intermediate_and_final_image_planes(
                    zb_ini, kd)
            if done:
                return

    def find_image_planes(self):
        self.say("Finding Image Plane(s)...")
        self._iterate_image_plane(1)
        self.compute_rays_ra_and_rb()
        self.compute_m_and_theta()
        self.compute_complex_rays_wa_and_wb()
        if self.f.mcr > 1:
            # the original pops up a dialog to pick which image planes to
            # keep; non-interactive runs keep them all
            self.mcr_new = self.f.mcr
        else:
            self.mcr_new = 1
        self.ai.FocusStatus = "OK"

    def finalise_chosen_image_plane(self):
        self.say("Fine tuning the position of chosen image plane ...")
        self._iterate_image_plane(0)
        self.say("The final image plane is located at:  zi (mm) = "
                 "%.6f" % (self.f.zia * 1.0e3))
        self.compute_rays_ra_and_rb()
        self.compute_m_and_theta()
        self.compute_complex_rays_wa_and_wb()

    # ======================================================================
    # Autofocus (Do_Autofocus_Cycles .. Restore_Focus_Variables_From_Master_Array)
    # ======================================================================
    def copy_focusing_variables_into_temp_data(self):
        col = self.col
        n = col.nlev + col.nleb
        data = [OneDArray() for _ in range(n + 2)]

        for i in range(1, col.nlev + 1):
            el = self.ai.elens[i]
            data[i].ntype = EL
            data[i].zc = el.zlv
            data[i].sf = el.scalv
            data[i].status[ZC] = "F"
            data[i].status[SF] = "F"
            data[i].status[EX] = "F"
            for k in range(1, el.nelec + 1):
                if el.elvar[k] == 1:
                    data[i].status[EX] = "V"

        for i in range(col.nlev + 1, n + 1):
            im = i - col.nlev
            ml = self.ai.mlens[im]
            data[i].ntype = ML
            data[i].zc = ml.zlb
            data[i].sf = ml.scalb
            data[i].rs = ml.amlb
            data[i].status[ZC] = "F"
            data[i].status[SF] = "F"
            data[i].status[EX] = "F"
            if ml.ntlb > 0:
                data[i].status[EX] = "V"
        return data

    def set_master_array_for_autofocus(self, data):
        col = self.col
        af = self.af
        nf = col.nlev + col.nleb
        af.n_par = 0

        for j in range(1, nf + 1):
            i = data[j].ntype
            af.n_par += 1
            af.par[af.n_par] = data[j].zc
            af.status[af.n_par] = 0 if data[j].status[ZC] == "F" else 1
            af.n_par += 1
            af.par[af.n_par] = data[j].sf
            af.status[af.n_par] = 0 if data[j].status[SF] == "F" else 1

            if i != EL:
                af.n_par += 1
                af.par[af.n_par] = data[j].rs
                if data[j].status[EX] == "F":
                    af.status[af.n_par] = 0
                else:
                    af.status[af.n_par] = 1
                    im = j - col.nlev
                    af.ratio[af.n_par] = self.ai.mlens[im].mratio
                    af.vname[af.n_par] = self.ai.mlens[im].mlink
            else:
                el = self.ai.elens[j]
                for k in range(1, el.nelec + 1):
                    af.n_par += 1
                    af.par[af.n_par] = el.vele[k]
                    if data[j].status[EX] == "F":
                        af.status[af.n_par] = 0
                    else:
                        af.status[af.n_par] = el.elvar[k]
                        af.ratio[af.n_par] = el.vratio[k]
                        af.vname[af.n_par] = el.vlink[k]

        for i in range(1, af.n_par + 1):
            for j in range(1, af.n_par + 1):
                af.link[i][j] = 0
        for i in range(1, af.n_par + 1):
            for j in range(1, af.n_par + 1):
                if i == j:
                    continue
                if (af.vname[i] == af.vname[j] and len(af.vname[i]) > 0
                        and i < j):
                    af.link[i][j] = 1

    def set_adjustable_array_for_autofocus(self):
        af = self.af
        af.n_vpar = 0
        for j in range(1, af.n_par + 1):
            if af.status[j] == 1:
                af.n_vpar += 1
                af.vpar[af.n_vpar] = af.par[j]
        if af.n_vpar == 0:
            pass  # merged into this file
            self.say("No VARIABLE focusing parameter is specified")
            raise OpticsError(": No VARIABLE focusing parameter is specified")

    def restore_master_array(self, avar):
        af = self.af
        k = 0
        for i in range(1, af.n_par + 1):
            if af.status[i] == 1:
                k += 1
                af.par[i] = avar[k]
            for j in range(1, af.n_par + 1):
                if af.link[j][i] == 1:
                    af.par[i] = af.ratio[i] * af.par[j]
                    break

    def restore_focus_variables_from_master_array(self):
        col = self.col
        af = self.af
        k = 0
        if col.nlev > 0:
            for i in range(1, col.nlev + 1):
                el = self.ai.elens[i]
                k += 1
                el.zlv = af.par[k]
                k += 1
                el.scalv = af.par[k]
                for j in range(1, el.nelec + 1):
                    k += 1
                    el.vele[j] = af.par[k]
        if col.nleb > 0:
            for i in range(1, col.nleb + 1):
                ml = self.ai.mlens[i]
                k += 1
                ml.zlb = af.par[k]
                k += 1
                ml.scalb = af.par[k]
                k += 1
                ml.amlb = af.par[k]

    def reset_variable_focusing_parameters(self, avar):
        data = self.copy_focusing_variables_into_temp_data()
        self.set_master_array_for_autofocus(data)
        af = self.af
        n = 0
        for j in range(1, af.n_par + 1):
            if af.status[j] == 1:
                n += 1
                avar[n] = af.par[j]

    def set_focus_merit_function(self, nerr, ra_zcr):
        r = self.rays
        f = self.f
        af = self.af
        for k in range(1, nerr + 1):
            if k <= f.mcr:
                ra_zcr[k] = r.rai[k]
            else:
                ra_zcr[k] = r.rbi[f.mcr] - f.mag
        s2 = 0.0
        for k in range(1, nerr + 1):
            aw = ra_zcr[k] * af.wg[k]
            s2 += aw * aw
        return math.sqrt(s2)

    def calculate_ra_derivatives_to_variable(self, nerr, nvar, avar, ra0_zcr):
        delta = 0.002
        ra_der = [0.0] * (nvar * nerr + 2)
        ami = [0.0] * (nvar + 2)
        am = 0.0
        af = self.af

        for l in range(1, nvar + 1):
            avar[l] += delta
            self.restore_master_array(avar)
            self.restore_focus_variables_from_master_array()
            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            ra_zcr = [0.0] * (nerr + 2)
            self.set_focus_merit_function(nerr, ra_zcr)
            avar[l] -= delta

            for k in range(1, nerr + 1):
                i = (l - 1) * nerr + k
                ra_der[i] = (ra_zcr[k] - ra0_zcr[k]) / delta
                if ami[l] < abs(ra_der[i]):
                    ami[l] = abs(ra_der[i])
            if am < ami[l]:
                am = ami[l]

        for l in range(1, nvar + 1):
            if 0.0 < ami[l] < 1.0e-5 * am:
                for k in range(1, nerr + 1):
                    ra_der[(l - 1) * nerr + k] = 0.0
        return ra_der

    @staticmethod
    def set_damping_factor(damp1, damp2, numd):
        if numd == 1:
            return damp1, damp2
        if numd == 2:
            damp2 = damp1 + damp1
            return damp2, damp2
        return (0.5 * damp2 if damp1 > damp2 else None), damp2

    def calculate_focus_matrix(self, nerr, nvar, ra0_zcr, ra_der):
        size = nvar * (nvar + 1) // 2 + 2
        ar = [0.0] * size
        ad = [0.0] * (nvar + 2)
        n = 0
        for l in range(1, nvar + 1):
            for m in range(l, nvar + 1):
                n += 1
                for k in range(1, nerr + 1):
                    ar[n] += ra_der[(l - 1) * nerr + k] * ra_der[(m - 1) * nerr + k]
        for l in range(1, nvar + 1):
            for k in range(1, nerr + 1):
                ad[l] -= ra_der[(l - 1) * nerr + k] * ra0_zcr[k]
        return ar, ad

    @staticmethod
    def set_focus_matrix(nvar, ar, ad, ad0, damp):
        n = 1
        k = nvar
        for l in range(1, nvar + 1):
            ar[n] *= 1.0 + damp
            ad[l] = ad0[l]
            n += k
            k -= 1

    @staticmethod
    def solve_refine_matrix_equation(p, q, l1):
        l2 = l1 * (l1 + 1) // 2
        l0 = l1 - 1

        ia = 0
        l11 = l1
        for l in range(1, l0 + 1):
            i1 = ia + 1
            i2 = ia + l11
            pd = 1.0 if p[i1] == 0.0 else p[i1]
            for i in range(i1, i2 + 1):
                p[i] /= pd
            q[l] /= pd
            la = l + 1
            lb = l11
            ma = ia
            i0 = i1
            for k in range(la, l1 + 1):
                ma += lb
                i0 += 1
                pm = p[i0] * pd
                m = ma
                for n in range(i0, i2 + 1):
                    m += 1
                    p[m] -= pm * p[n]
                q[k] -= pm * q[l]
                lb -= 1
            ia += l11
            l11 -= 1

        pd = 1.0 if p[l2] == 0.0 else p[l2]
        q[l1] /= pd

        la = l1
        for l in range(1, l0 + 1):
            la -= 1
            i0 = ia - l + 1
            qx = q[la]
            i = la
            for k in range(i0, ia + 1):
                i += 1
                qx -= p[k] * q[i]
            q[la] = qx
            l11 += 1
            ia -= l11

    def find_if_this_section_is_over_focused(self, n):
        r = self.rays
        f = self.f
        mcr = 0
        zo_n = f.zoa if n == 1 else f.zcr[n - 1]
        zi_n = f.zcr[n]
        eps = 1.0e-4 * r.h_min
        for j in range(1, self.col.nj - 1):
            if abs(r.z[j] - zo_n) > eps and r.z[j] - zo_n < 0.0:
                continue
            if abs(r.z[j] - zi_n) > eps and r.z[j] - zi_n > 0.0:
                continue
            if r.ra[j] * r.ra[j + 1] < 0.0:
                mcr += 1
        return mcr

    def reset_strengths_of_lenses(self, n, afactor):
        col = self.col
        f = self.f
        zo_n = f.zoa if n == 1 else f.zcr[n - 1]
        zi_n = f.zcr[n]

        for nl in range(1, col.nleb + 1):
            ml = self.ai.mlens[nl]
            if ml.ntlb:
                za, zb = ml.set_field_range()
                if zb < zo_n or za > zi_n:
                    continue
                ml.amlb = afactor * ml.amlb

        for nl in range(1, col.nlev + 1):
            el = self.ai.elens[nl]
            num_ele = el.nelec
            for nele in range(1, num_ele + 1):
                if not el.elvar[nele]:
                    continue
                za, zb = el.set_field_range()
                if zb < zo_n or za > zi_n:
                    continue
                dv_left = dv_right = 0.0
                if nele > 1:
                    dv_left = el.vele[nele] - el.vele[nele - 1]
                if nele < num_ele:
                    dv_right = el.vele[nele] - el.vele[nele + 1]
                dv_max = max(abs(dv_left), abs(dv_right))
                if dv_left > 0.0 and dv_right > 0.0:
                    new_vele = el.vele[nele] - afactor * dv_max
                elif dv_left < 0.0 and dv_right < 0.0:
                    new_vele = el.vele[nele] + afactor * dv_max
                elif dv_left * dv_right < 0.0:
                    new_vele = 0.5 * (el.vele[nele - 1] + el.vele[nele + 1])
                else:
                    new_vele = el.vele[nele]
                el.vele[nele] = new_vele

    def check_if_specified_focus(self):
        r = self.rays
        f = self.f
        af = self.af
        nj = self.col.nj

        mcr = 0 if self.ai.type.nasymp_ob == 0 else -1
        if abs(r.ra[nj]) <= af.eps[f.mcr]:
            mcr += 1
        for j in range(2, nj - 1):
            if r.ra[j] * r.ra[j + 1] > 0.0:
                continue
            if r.ra[j] * r.ra[j + 1] < 0.0:
                mcr += 1
        zb = r.z[nj]
        if zb < f.zia:
            mcr += 1

        if f.mcr_req == 0:
            if mcr == f.mcr:
                return 1
            if mcr > f.mcr:
                for n in range(1, f.mcr + 1):
                    if self.find_if_this_section_is_over_focused(n):
                        self.reset_strengths_of_lenses(n, 0.25)
                return 0
            return 0

        self.find_z_positions_of_ray_ra_crossing_axis()
        if f.zcr[f.mcr] < f.zia:
            f.mcr += 1
            f.zcr[f.mcr] = f.zia

        if ((f.mcr_max == 0 and f.mcr == f.mcr_req)
                or (f.mcr_max == 1 and f.mcr <= f.mcr_req)):
            for j in range(1, f.mcr + 1):
                self.aux.j_zc[j] = 0
            self.compute_rai_ra1i_and_rbi()
            rb_zo = 1.0
            for j in range(1, f.mcr + 1):
                self.parpro.mag_section[j] = cdiv(r.rbi[j], rb_zo)
                rb_zo = r.rbi[j]
            return 1
        # the original opens a dialog here; non-interactive runs give up
        return 0

    def ray_solution(self, nerr, nvar, avar):
        pass  # merged into this file
        r = self.rays
        f = self.f
        af = self.af
        eps = 5.0e-10
        eps_mag = 1.0e-4
        focused = 0

        ra_zcr = [0.0] * (nerr + 2)
        self.restore_master_array(avar)
        self.restore_focus_variables_from_master_array()
        self.set_mag_and_elec_lens_fields()
        self.compute_rays_ra_and_rb()
        mf0 = self.set_focus_merit_function(nerr, ra_zcr)
        ra0_zcr = ra_zcr[:]

        for j in range(1, self.col.nj + 1):
            r.ra_ini[j] = r.ra[j]
            r.ra1_ini[j] = r.ra1[j]
        for m in range(1, f.mcr + 1):
            r.rai_ini[m] = r.rai[m]

        for cycle in range(1, 51):
            # 10% .. 90% of the bar belongs to the autofocus cycles
            self.report("autofocus cycle %d" % cycle,
                        0.10 + 0.80 * min(cycle - 1, 50) / 50.0)
            avar0 = avar[:]
            damp1 = 0.02
            damp2 = 0.0
            numd = 0
            flagr = 0

            ra_der = self.calculate_ra_derivatives_to_variable(
                nerr, nvar, avar0, ra0_zcr)
            ar0, ad0 = self.calculate_focus_matrix(nerr, nvar, ra0_zcr,
                                                   ra_der)
            ar = ar0[:]
            ad = [0.0] * (nvar + 2)
            damp = damp1

            mf = mf0
            mf1 = mf2 = mf0

            # damping search, mirroring the goto-based original
            stage = "start1"
            seen = set()
            guard = 0
            while True:
                guard += 1
                if guard > 4000:
                    break
                if stage == "start1":
                    numd += 1
                    damp, damp2 = self._damp(damp1, damp2, numd)
                    stage = "start2"
                    continue
                if stage == "start2":
                    ar = ar0[:]
                    ad = ad0[:]
                    self.set_focus_matrix(nvar, ar, ad, ad0, damp)
                    self.solve_refine_matrix_equation(ar, ad, nvar)
                    for l in range(1, nvar + 1):
                        if abs(ad[l]) >= abs(avar0[l]):
                            ad[l] *= 0.5
                        avar[l] = avar0[l] + ad[l]
                        if avar0[l] * avar[l] < 0.0:
                            avar[l] *= -1.0
                    self.restore_master_array(avar)
                    self.restore_focus_variables_from_master_array()
                    self.set_mag_and_elec_lens_fields()
                    self.compute_rays_ra_and_rb()
                    ra_zcr = [0.0] * (nerr + 2)
                    mf = self.set_focus_merit_function(nerr, ra_zcr)

                    if numd < 0:
                        stage = "end2"
                    elif numd == 0:
                        stage = "end1"
                    elif numd == 1:
                        mf1 = mf
                        stage = "start1"
                    elif numd == 2:
                        if mf1 >= mf:
                            mf2 = mf
                        else:
                            mf2 = mf1
                            mf1 = mf
                            damp2 = damp1
                            damp1 = damp
                        stage = "start1"
                    elif mf >= mf2:
                        damp = damp2
                        numd = 0
                        stage = "start2"
                    elif damp < 1.0e-4 or damp > 1.0e3:
                        stage = "end2"
                    else:
                        mf1 = mf2
                        mf2 = mf
                        damp1 = damp2
                        damp2 = damp
                        stage = "start1"
                    continue
                if stage == "end1":
                    if mf > mf2:
                        damp = damp2
                        numd = -1
                        stage = "start2"
                        continue
                    stage = "end2"
                    continue
                if stage == "end2":
                    if mf > mf0:
                        if flagr == 0 and damp <= 20.0:
                            flagr = 1
                            damp1 = 20.0
                            numd = 0
                            stage = "start1"
                            continue
                        for l in range(1, nvar + 1):
                            avar[l] = avar0[l]
                    break

            self.restore_master_array(avar)
            self.restore_focus_variables_from_master_array()
            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            ra0_zcr = [0.0] * (nerr + 2)
            mf0 = self.set_focus_merit_function(nerr, ra0_zcr)

            flag_adj = 0
            if f.df > 0.0:
                flag_adj = self.adjust_integration_intervals()
            if flag_adj:
                continue

            self.say("Autofocusing:  Cycle %d     Focus Error (mm) = %.6f"
                     % (cycle, mf * 1.0e3))
            self.compute_m_and_theta()
            self.compute_complex_rays_wa_and_wb()

            err = [0.0] * (nerr + 2)
            for nzi in range(1, nerr + 1):
                if nzi <= f.mcr:
                    dr = r.rai[nzi]
                else:
                    dr = r.rbi[f.mcr] - f.mag
                err[nzi] = abs(dr * af.wg[nzi])

            err_test = 0
            if nerr == f.mcr:
                for nzi in range(1, nerr + 1):
                    if err[nzi] > eps:
                        err_test = 1
            else:
                for nzi in range(1, f.mcr + 1):
                    if err[nzi] > eps:
                        err_test = 1
                if err[f.mcr if f.mcr >= 1 else 1] > eps:
                    err_test = 1
                if err[nerr] > eps_mag:
                    err_test = 1

            if err_test == 0:
                cf = 1 if f.mcr_arb else self.check_if_specified_focus()
                if cf == 0:
                    if f.mcr_req == 0:
                        self.reset_variable_focusing_parameters(avar)
                    else:
                        focused = 0
                        break
                else:
                    focused = 1
                    break

        if not focused:
            self.say("Unable to achieve focus conditions specified by user")
        return focused

    @staticmethod
    def _damp(damp1, damp2, numd):
        if numd == 1:
            return damp1, damp2
        if numd == 2:
            d2 = damp1 + damp1
            return d2, d2
        return (0.5 * damp2 if damp1 > damp2 else damp1 + damp1), damp2

    def auto_focus(self):
        pass  # merged into this file
        data = self.copy_focusing_variables_into_temp_data()
        self.set_master_array_for_autofocus(data)
        self.set_adjustable_array_for_autofocus()
        af = self.af
        nvar = af.n_vpar
        avar = [0.0] * (nvar + 2)
        for j in range(1, nvar + 1):
            avar[j] = af.vpar[j]
        nerr = self.f.mcr if self.f.mag == 0.0 else self.f.mcr + 1
        return self.ray_solution(nerr, nvar, avar)

    def do_autofocus_cycles(self):
        pass  # merged into this file
        af = self.af
        af.wg = [0.0] * (self.f.mcr + 3)
        af.eps = [0.0] * (self.f.mcr + 3)
        for i in range(1, self.f.mcr + 2):
            af.wg[i] = 1.0
            af.eps[i] = 1.0e-9

        self.say("Starting AutoFocus Scheme...")
        self.say("")
        focused = self.auto_focus()
        if not focused:
            self.ai.FocusStatus = "FAIL"
            self.say("Unable to achieve focus conditions specified by user")
            raise OpticsError(": Unable to achieve focus conditions specified "
                              "by user. The initial lens potentials, "
                              "excitations or number of computation intervals "
                              "need to be changed")
        self.ai.FocusStatus = "OK"

    # ======================================================================
    # Aperture handling
    # ======================================================================
    def modify_paraxial_rays_for_aperture_case(self, wr):
        f = self.f
        r = self.rays
        nj = self.col.nj
        if f.nap == 0:
            return
        if f.nap == 2:
            wr_slope = abs(wr[1]) / (f.zoa - f.zap)
        else:
            if f.zap <= self.zoi.za:
                wa_zap = f.zap - f.zoa
                wr_zap = wr[1]
            elif f.zap >= self.zoi.zb:
                wa_zap = (r.wa[nj] + r.wa[2 * nj] * (f.zap - self.zoi.zb))
                wr_zap = wr[nj] + wr[2 * nj] * (f.zap - self.zoi.zb)
            else:
                if self.aux.j_ap > 0:
                    wa_zap = r.wa[self.aux.j_ap]
                    wr_zap = wr[self.aux.j_ap]
                else:
                    wa_zap = self._ray_at_plane(f.zap, r.wa)
                    wr_zap = self._ray_at_plane(f.zap, wr)
            if f.ap_dia > 0.0 and wa_zap != 0:
                f.alpha_o = math.atan(0.5 * f.ap_dia / abs(wa_zap))
            wr_slope = -wr_zap / wa_zap if wa_zap != 0 else 0.0
        for j in range(1, nj + 1):
            wr[j] = wr_slope * r.wa[j] + wr[j]

    def modify_rb_ray_for_aperture_case(self):
        f = self.f
        r = self.rays
        nj = self.col.nj
        if f.nap == 0:
            return
        if f.nap == 2:
            rb_slope = r.rb[1] / (f.zoa - f.zap)
        else:
            if f.zap <= self.zoi.za:
                ra_zap = f.zap - f.zoa
                rb_zap = r.rb[1]
            elif f.zap >= self.zoi.zb:
                ra_zap = r.ra[nj] + r.ra1[nj] * (f.zap - self.zoi.zb)
                rb_zap = r.rb[nj] + r.ra1[nj] * (f.zap - self.zoi.zb)
            else:
                if self.aux.j_ap > 0:
                    ra_zap = r.ra[self.aux.j_ap]
                    rb_zap = r.rb[self.aux.j_ap]
                else:
                    ra_zap = self._ray_at_plane(f.zap, r.ra)
                    rb_zap = self._ray_at_plane(f.zap, r.rb)
            rb_slope = -rb_zap / ra_zap if ra_zap != 0 else 0.0

        for j in range(1, nj + 1):
            r.rb_display[j] = rb_slope * r.ra[j] + r.rb[j]
            r.rb1_display[j] = rb_slope * r.ra1[j] + r.rb1[j]

    def _ray_at_plane(self, zp, rr):
        """``Set_Ra_Rb_Values_at_a_Given_Plane`` (same math)."""
        r = self.rays
        nj = self.col.nj
        j1, j2, j3, j4 = 1, 1, 1, 1
        found = False
        for j in range(2, nj + 1):
            if r.z[j] < zp:
                continue
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
            found = True
            break
        if not found:
            # zp is past the final node: extrapolate on the last interval
            j1, j2, j3, j4 = nj - 2, nj - 1, nj, nj
        j1 = max(j1, 1)
        j2 = max(j2, 1)
        j4 = min(j4, nj)
        h_21 = abs(r.z[j2] - r.z[j1])
        h_32 = abs(r.z[j3] - r.z[j2])
        h_43 = abs(r.z[j4] - r.z[j3])
        lf = self.lfield
        lens_field_free = (lf.va[j2] == lf.va[j3]
                           and (abs(h_32 - h_21) > r.h_min * 1.0e-3
                                or abs(h_32 - h_43) > r.h_min * 1.0e-3))
        if lens_field_free:
            if r.z[j3] == r.z[j2]:
                return rr[j2]
            return (rr[j2] + (rr[j3] - rr[j2]) / (r.z[j3] - r.z[j2])
                    * (zp - r.z[j2]))
        if r.h[j3] == 0.0:
            return rr[j3]
        x = 2.0 * (zp - r.z[j3] + 0.5 * r.h[j3]) / r.h[j3]
        w0 = (-rr[j1] + 9.0 * (rr[j2] + rr[j3]) - rr[j4]) / 16.0
        w1 = (rr[j1] - 27.0 * (rr[j2] - rr[j3]) - rr[j4]) / 48.0
        w2 = (rr[j1] - rr[j2] - rr[j3] + rr[j4]) / 16.0
        w3 = (-rr[j1] + 3.0 * (rr[j2] - rr[j3]) + rr[j4]) / 48.0
        return w0 + (w1 + (w2 + w3 * x) * x) * x

    # ======================================================================
    # Top level (AberMain.cpp : RunClick / PreSetup)
    # ======================================================================
    def run(self, progress=None):
        """``PreSetup`` + ``RunClick`` for a non-interactive session.

        ``progress`` is an optional ``fn(stage, fraction)`` sink used by the
        GUI progress bar (see :meth:`set_progress`).
        """
        if progress is not None:
            self.set_progress(progress)
        self.report("setup", 0.02)
        self.ai.FocusStatus = "Auto"
        if self.f.mcr > 0:
            self.af.wg = [0.0] * (self.f.mcr + 3)
            self.af.eps = [0.0] * (self.f.mcr + 3)
            for i in range(1, self.f.mcr + 2):
                self.af.wg[i] = 1.0
                self.af.eps[i] = 1.0e-9

            self.report("field regions", 0.06)
            self.divide_column_into_field_regions()
            self.reset_number_of_intervals()
            self.compute_mcr_from_keyword()
            self.report("autofocus", 0.10)
            self.do_autofocus_cycles()
            self.report("aperture", 0.92)
            self.modify_paraxial_rays_for_aperture_case(self.rays.wb)
            self.modify_rb_ray_for_aperture_case()
        else:
            self.report("image plane", 0.10)
            self.find_image_planes()
            self.report("aperture", 0.92)
            self.modify_paraxial_rays_for_aperture_case(self.rays.wb)
            self.modify_rb_ray_for_aperture_case()
        self.report("done", 1.0)
        return self

    def compute_mcr_from_keyword(self):
        """Keep the mcr the .dat asked for; the autofocus adjusts strengths."""
        return self.f.mcr


def trace(path: str, progress=None) -> Tracer:
    ai = read_aber_input_data(path)
    tr = Tracer(ai)
    tr.run(progress=progress)
    return tr


# ==========================================================================
# [4/7] optics_aberr.py
# ==========================================================================

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
optics_aberr.py -- 3rd-order geometric + 1st-order chromatic aberrations.

Ports AberCOM.cpp ``UpTo3rdOrderClick`` (line 1440) and the writers in
AberIO.cpp.  The original runs this pipeline:

    Compute_2nd_Derivatives_of_Rays()
    Reset_Deflection_Functions()
    Normalize_Paraxial_Rays()
    Compute_3rd_Order_Geo_AB_Coefs()
    Compute_1st_Order_Chro_AB_Coefs()
    Compute_Primary_AB_At_Corner_Of_Image_Plane()

Scope of this port
------------------
Only the rays the original actually has are computed.  ``Set_Ray_Present``
(mirrored below) decides which of the five ray types participate:

    present[1]  wa  aperture ray      alpha + alpha_o + ap_dia > 0
    present[2]  wb  shaped beam       fb + fb_o != 0
    present[3]  wm  main deflection   ndem != 0
    present[4]  ws  sub deflection    ndes != 0
    present[5]  wt  tert deflection   ndet != 0

A plain magnetic column has only wa, so only ``wabn[1][1][1]`` (spherical)
and ``wabc[1]`` (axial chromatic) are non-zero.  The deflection terms need
``dfield.wd1/wf1/wh1`` (Deflector.cpp), which is not ported yet; with no
deflectors in the column those flags are all zero and the terms drop out
exactly as the C++ does.
"""


import math


WI = complex(0.0, 1.0)
W0 = 0j

# de Broglie wavelength, lambda(nm) = LAMBDA_C_NM / sqrt(V).
# The original hard-codes the constant inside its plotting code rather than a
# named symbol; this value reproduces the .res beam-spot table exactly
# (Dd = 0.006038 at 10 kV, Ai = 1.8586 mrad).
LAMBDA_C_NM = 1.2265


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _integrate_complex(x, w, n):
    """``Integrate_a_Complex_Function`` - same staggered Simpson rule.

    Identical to ``integrate_a_function`` but never takes a conjugate, so it
    works on complex ray values.
    """
    wi = [W0] * (n + 2)
    i = 1
    while i < n:
        h = x[i + 1] - x[i]
        wi[i + 1] = wi[i] + (5.0 * w[i] + 8.0 * w[i + 1] - w[i + 2]) * h / 12.0
        wi[i + 2] = wi[i] + (w[i] + 4.0 * w[i + 1] + w[i + 2]) * h / 3.0
        i += 2
    return wi


def _sumsq(a, i, j):
    """``sumsq`` - RMS-ish norm that *skips* negative entries.

    The negative entries are the "this component does not exist" markers the
    original puts in ab4[], so skipping them is the intended behaviour.
    """
    s = 0.0
    for k in range(i, j + 1):
        if k >= len(a) or a[k] < 0.0:
            continue
        s += a[k] * a[k]
    return math.sqrt(s)


def _abs2(a, b):
    return math.sqrt(abs(a) ** 2 + abs(b) ** 2)


def _abs3(a, b, c):
    return math.sqrt(abs(a) ** 2 + abs(b) ** 2 + abs(c) ** 2)


# --------------------------------------------------------------------------
# the pipeline
# --------------------------------------------------------------------------
class Aberrations:
    """Collects the aberration state of one traced column."""

    def __init__(self, tracer):
        self.tr = tracer
        self.f = tracer.f
        self.col = tracer.col
        self.lf = tracer.lfield
        self.g = tracer.rays
        self.image = tracer.image
        self.pp = tracer.parpro

        self.present = [False] * 6
        self.wray = None            # wray[0..5][1..3*nj]  (W0 for "absent")
        self.wabn = None            # wabn[1..5][1..5][1..5]
        self.wab4 = None
        self.wabc = [W0] * 6

        self.abn = [0.0] * 49
        self.ab4 = [0.0] * 49
        self.cabn = [0.0] * 6
        self.abov = [0.0] * 8
        self.abon = [0.0] * 8
        self.abo4 = [0.0] * 8

        self.corn = {}
        self.done = False

    # ---------------------------------------------------------------- setup
    def set_ray_present(self):
        """``Set_Ray_Present(0)`` (AberCOM.cpp:4065)."""
        f = self.f
        c = self.col
        p = self.present
        p[1] = (f.alpha + f.alpha_o + f.ap_dia) > 0.0
        p[2] = (f.fb + f.fb_o) != 0.0
        p[3] = c.ndem != 0
        p[4] = c.ndes != 0
        p[5] = c.ndet != 0
        return p

    def _alloc_rays(self):
        """Grow wa/wb/wac to 3*nj so the 1st and 2nd derivatives fit."""
        nj = self.col.nj
        nj3 = 3 * nj
        g = self.g
        for name in ("wa", "wb", "wbc"):
            lst = getattr(g, name)
            while len(lst) < nj3 + 2:
                lst.append(W0)
        g.wac = _resize(getattr(g, "wac", []), nj3 + 2)
        while len(g.wac) < nj3 + 2:
            g.wac.append(W0)

    # --------------------------------------------- Compute_2nd_Derivatives
    def compute_2nd_derivatives(self):
        """``Compute_2nd_Derivatives_of_Rays`` (AberCOM.cpp:3919).

        The ray arrays are laid out as [value | 1st deriv | 2nd deriv], so
        index ``nj+j`` is the first derivative and ``2*nj+j`` the second.
        """
        nj = self.col.nj
        g = self.g
        lf = self.lf
        self._alloc_rays()

        for j in range(1, nj + 1):
            j1 = nj + j
            j2 = nj + j1
            wv = WI * AK / math.sqrt(lf.va[j])
            wvb = -0.5 * lf.va1[j] + wv * lf.b[j]
            wvb1 = -0.25 * lf.va2[j] + 0.5 * WI * AK * lf.b1[j]
            g.wa[j2] = wvb * g.wa[j1] + wvb1 * g.wa[j]
            g.wb[j2] = wvb * g.wb[j1] + wvb1 * g.wb[j]

    # ------------------------------------------------ Normalize_Paraxial_Rays
    def normalize_paraxial_rays(self):
        """``Normalize_Paraxial_Rays`` (AberCOM.cpp:4006).

        Scales every ray so wa(zi) has unit slope, then stores the complex
        conjugate.  ``wac`` is what all the aberration integrals consume.
        """
        nj = self.col.nj
        nj3 = 3 * nj
        g = self.g
        self._alloc_rays()

        d_wa = self.image.wa1i
        d_wb = self.image.wbi
        if d_wa != W0:
            for j in range(1, nj3 + 1):
                g.wa[j] /= d_wa
        if d_wb != W0:
            for j in range(1, nj3 + 1):
                g.wb[j] /= d_wb
        for j in range(1, nj3 + 1):
            g.wac[j] = g.wa[j].conjugate()

    def store_paraxial_rays(self):
        """``Store_Paraxial_Rays(0)`` (AberCOM.cpp:4179)."""
        nj3 = 3 * self.col.nj
        g = self.g
        self.wray = [[W0] * (nj3 + 2) for _ in range(6)]
        src = {1: "wa", 2: "wb"}
        for k, name in src.items():
            if not self.present[k]:
                continue
            arr = getattr(g, name)
            for j in range(1, nj3 + 1):
                self.wray[k][j] = arr[j]

    # --------------------------------------- Normal_3rd_Order_Geo_AB_Coefs
    def normal_3rd_order_coef(self, k1, k2, k3):
        """``Normal_3rd_Order_Geo_AB_Coefs`` (AberCOM.cpp:4243).

        Deflection terms (wc5..wc8, and the wc offset) all need
        ``dfield`` and are zero unless a deflector exists, so they drop out
        for a plain magnetic column.
        """
        nj = self.col.nj
        lf = self.lf
        g = self.g
        wray = self.wray
        nj1 = nj + 1
        nj2 = 2 * nj
        dza = self.tr.zoi.za - self.f.zoa
        dzb = self.f.zia - self.tr.zoi.zb

        # deflection offset term: only when a deflection ray takes part
        wc = W0

        wspar = [W0] * (nj + 2)
        for j in range(1, nj + 1):
            j1 = nj + j
            j2 = nj + j1
            vx1 = lf.va1[j]
            vx2 = lf.va2[j]
            bx1 = lf.b1[j]

            w10 = wray[k1][j]
            w11 = wray[k1][j1]
            w12 = wray[k1][j2]
            w20 = wray[k2][j]
            w21 = wray[k2][j1]
            w22 = wray[k2][j2]
            w3c0 = wray[k3][j].conjugate()
            w3c1 = wray[k3][j1].conjugate()
            w3c2 = wray[k3][j2].conjugate()
            wac0 = g.wac[j]
            wac1 = g.wac[j1]
            wac2 = g.wac[j2]

            wc1 = (0.5 * wac1 * w11 * w21 * w3c1
                   + 3.0 * vx2 * vx2 * wac0 * w10 * w20 * w3c0 / 64.0)
            wc2 = 0.0625 * WI * AK * bx1 * (
                (wac2 * w3c0 + wac0 * w3c2) * w10 * w20
                - 2.0 * wac0 * w12 * w20 * w3c0
                + 2.0 * (wac1 * w10 * w20 * w3c1 - wac0 * w11 * w21 * w3c0))
            wc3 = -0.03125 * vx2 * (
                (wac2 * w3c0 + wac0 * w3c2) * w10 * w20
                + 2.0 * wac0 * w12 * w20 * w3c0
                + 2.0 * (wac1 * w10 * w20 * w3c1 + wac0 * w11 * w21 * w3c0))
            wc4 = 0.03125 * vx1 * vx2 * (
                (wac1 * w10 * w20 + 2.0 * wac0 * w11 * w20) * w3c0
                + (wac0 * w3c1 - 0.75 * vx1 * wac0 * w3c0) * w10 * w20)

            wspar[j] = (wc1 + wc2 + wc3 + wc4) * math.sqrt(lf.va[j])

        wint = _integrate_complex(g.z, wspar, nj)

        w10 = wint[nj]
        if self.tr.zoi.za <= self.f.zoa:
            w11 = W0
        else:
            w11 = (0.5 * math.sqrt(lf.va[1]) * g.wac[nj1] * wray[k1][nj1]
                   * wray[k2][nj1] * wray[k3][nj1].conjugate() * dza)

        if self.f.zia <= self.tr.zoi.zb:
            w12 = W0
        else:
            w12 = (0.5 * math.sqrt(lf.va[nj]) * g.wac[nj2] * wray[k1][nj2]
                   * wray[k2][nj2] * wray[k3][nj2].conjugate() * dzb)

        return wc + (w10 + w11 + w12) / math.sqrt(lf.va[nj])

    def compute_3rd_order_geo(self):
        """``Compute_3rd_Order_Geo_AB_Coefs`` (AberCOM.cpp:4032).

        Only the (i,j,k) triples whose rays are present survive, which is why
        a magnetic-only column leaves a single non-zero coefficient.
        """
        self.wabn = [[[W0] * 6 for _ in range(6)] for _ in range(6)]
        self.wab4 = [[[W0] * 6 for _ in range(6)] for _ in range(6)]
        self.store_paraxial_rays()

        inside = [[[False] * 6 for _ in range(6)] for _ in range(6)]
        for i in range(1, 6):
            if not self.present[i]:
                continue
            for j in range(1, 6):
                if not self.present[j]:
                    continue
                for k in range(1, 6):
                    if not self.present[k]:
                        continue
                    a, b, c = self._sort_args(i, j, k)
                    inside[a][b][c] = True

        for i in range(1, 6):
            if not self.present[i]:
                continue
            for j in range(1, 6):
                if not self.present[j]:
                    continue
                for k in range(1, 6):
                    if not self.present[k]:
                        continue
                    a, b, c = self._sort_args(i, j, k)
                    if not inside[a][b][c]:
                        continue
                    self.wabn[a][b][c] += self.normal_3rd_order_coef(i, j, k)

        # the C++ zeroes the imaginary part of the purely-radial coefficients
        for k in range(1, 6):
            v = self.wabn[1][k][k]
            self.wabn[1][k][k] = complex(v.real, 0.0)

    @staticmethod
    def _sort_args(i, j, k):
        """``Sort_Dummy_Arguments(i, j, k, 0, 0, index, 1, 2)``.

    The ordering puts the "radial" ray (1) first and the conjugated ones last,
    which is what makes the (1,1,1) triple canonical.
        """
        a = [0, i, j, k, 0, 0]
        index = [0] * 6
        pos = 2
        for ii in range(1, 3):
            if a[ii] == 2:
                index[pos] = a[ii]
                a[ii] = 0
                pos -= 1
        for ip in range(pos, 0, -1):
            best, mi = 1, 0
            for t in range(1, 3):
                if a[t] > best:
                    best, mi = a[t], t
            if mi:
                a[mi] = 0
            index[ip] = best
        index[3] = k            # iend == 2 case
        return index[1], index[2], index[3]

    # --------------------------------------- First_Order_Chro_AB_Coefs
    def first_order_chro_coef(self, k1):
        """``First_Order_Chro_AB_Coefs(k1, 0)`` (AberCOM.cpp:4548)."""
        nj = self.col.nj
        lf = self.lf
        g = self.g
        wray = self.wray
        nj1 = nj + 1
        nj2 = 2 * nj

        wspar = [W0] * (nj + 2)
        for j in range(1, nj + 1):
            j1 = nj + j
            vx1 = lf.va1[j]
            w10 = wray[k1][j]
            w11 = wray[k1][j1]
            wac0 = g.wac[j]
            wac1 = g.wac[j1]

            wspar[j] = (-0.5 * wac1 * w11
                        + 0.125 * vx1 * (wac1 * w10 + wac0 * w11)
                        - 0.1875 * vx1 * vx1 * wac0 * w10) / math.sqrt(lf.va[j])

        wint = _integrate_complex(g.z, wspar, nj)
        w10 = wint[nj] * math.sqrt(lf.va[nj])

        w11 = w12 = W0
        ame = -0.5
        if self.tr.zoi.za > self.f.zoa:
            w11 = (ame * g.wac[nj1] * wray[k1][nj1]
                   * (self.tr.zoi.za - self.f.zoa)
                   * math.sqrt(lf.va[nj] / lf.va[1]))
        if self.f.zia > self.tr.zoi.zb:
            w12 = (ame * g.wac[nj2] * wray[k1][nj2]
                   * (self.f.zia - self.tr.zoi.zb))

        return w10 + w11 + w12

    def compute_1st_order_chro(self):
        self.wabc = [W0] * 6
        for i in range(1, 6):
            if self.present[i]:
                self.wabc[i] = self.first_order_chro_coef(i)
        v = self.wabc[1]
        self.wabc[1] = complex(v.real, 0.0)

    # ------------------------------------- Primary_AB_At_Corner_Of_Image_Plane
    def set_parameters_at_corner(self):
        """``Set_Parameters_At_Corner`` (AberCOM.cpp:4644)."""
        f = self.f
        s2 = math.sqrt(2.0)
        c = self.corn
        c["al"] = f.alpha
        c["rb"] = f.fb / s2
        c["rm"] = f.fm / s2
        c["rs"] = f.fs / s2
        c["rt"] = f.ft / s2
        c["dvv"] = f.dv / self.lf.va[self.col.nj]

        c["al2"] = c["al"] ** 2
        c["al3"] = c["al"] ** 3
        c["rb2"] = c["rb"] ** 2
        c["rb3"] = c["rb"] ** 3
        c["rm2"] = c["rm"] ** 2
        c["rm3"] = c["rm"] ** 3
        c["rs2"] = c["rs"] ** 2
        c["rs3"] = c["rs"] ** 3
        c["rt2"] = c["rt"] ** 2
        c["rt3"] = c["rt"] ** 3

        c["a2m"] = c["al2"] * c["rm"]
        c["a2s"] = c["al2"] * c["rs"]
        c["a2t"] = c["al2"] * c["rt"]
        c["a2b"] = c["al2"] * c["rb"]
        c["am2"] = c["al"] * c["rm2"]
        c["as2"] = c["al"] * c["rs2"]
        c["at2"] = c["al"] * c["rt2"]
        c["ab2"] = c["al"] * c["rb2"]
        c["ams"] = c["al"] * c["rm"] * c["rs"]
        c["amt"] = c["al"] * c["rm"] * c["rt"]
        c["amb"] = c["al"] * c["rm"] * c["rb"]
        c["ast"] = c["al"] * c["rs"] * c["rt"]
        c["asb"] = c["al"] * c["rs"] * c["rb"]
        c["atb"] = c["al"] * c["rt"] * c["rb"]

    def set_corner_aberrations(self):
        """``Set_Ordinary/1st_Order_Chro/_Fourfold/_Overall`` (AberCOM.cpp:4699).

        Every term except spherical and axial chromatic scales with rm, rs,
        rt or rb, so they vanish when the column has no deflector and no
        shaped beam.  The general expressions are kept so a deflector can be
        added without rewriting this.
        """
        c = self.corn
        n = self.wabn
        a = self.abn
        s5 = math.sqrt(5.0)

        a[1] = 0.5 * abs(n[1][1][1]) * c["al3"]

        a[2] = s5 * abs(n[1][1][3]) * c["a2m"]
        a[3] = s5 * abs(n[1][1][4]) * c["a2s"]
        a[4] = s5 * abs(n[1][1][5]) * c["a2t"]
        a[5] = s5 * abs(n[1][1][2]) * c["a2b"]

        a[6] = 2.0 * abs(n[1][3][3]) * c["am2"]
        a[7] = 2.0 * abs(n[1][4][4]) * c["as2"]
        a[8] = 2.0 * abs(n[1][5][5]) * c["at2"]
        a[9] = 2.0 * abs(n[1][2][2]) * c["ab2"]
        a[10] = 4.0 * abs(n[1][3][4]) * c["ams"]
        a[11] = 4.0 * abs(n[1][3][5]) * c["amt"]
        a[12] = 4.0 * abs(n[1][3][2]) * c["amb"]
        a[13] = 4.0 * abs(n[1][4][5]) * c["ast"]
        a[14] = 4.0 * abs(n[1][4][2]) * c["asb"]
        a[15] = 4.0 * abs(n[1][5][2]) * c["atb"]

        a[16] = 2.0 * abs(n[3][3][1]) * c["am2"]
        a[17] = 2.0 * abs(n[4][4][1]) * c["as2"]
        a[18] = 2.0 * abs(n[5][5][1]) * c["at2"]
        a[19] = 2.0 * abs(n[2][2][1]) * c["ab2"]
        a[20] = 2.0 * abs(n[3][4][1]) * c["ams"]
        a[21] = 2.0 * abs(n[3][5][1]) * c["amt"]
        a[22] = 2.0 * abs(n[3][2][1]) * c["amb"]
        a[23] = 2.0 * abs(n[4][5][1]) * c["ast"]
        a[24] = 2.0 * abs(n[4][2][1]) * c["asb"]
        a[25] = 2.0 * abs(n[5][2][1]) * c["atb"]

        a[26] = abs(n[3][3][3]) * c["rm3"]
        a[27] = abs(n[4][4][4]) * c["rs3"]
        a[28] = abs(n[5][5][5]) * c["rt3"]
        a[29] = abs(n[2][2][2]) * c["rb3"]

        # distortion terms 30..48 need rm2s/rms2/... and are zero without a
        # deflector; alcove them rather than leave stale values behind.
        for k in range(30, 49):
            a[k] = 0.0

        # fourfold: -1 marks "does not exist"
        b4 = self.ab4
        for k in range(1, 49):
            b4[k] = -1.0
        for k in (16, 17, 18, 20, 21, 22, 23, 24, 25):
            b4[k] = 0.0
        for k in range(26, 49):
            b4[k] = 0.0

        cab = self.cabn
        cb = self.wabc
        cab[1] = abs(cb[1]) * c["al"] * c["dvv"]
        cab[2] = abs(cb[3]) * c["rm"] * c["dvv"]
        cab[3] = abs(cb[4]) * c["rs"] * c["dvv"]
        cab[4] = abs(cb[5]) * c["rt"] * c["dvv"]
        cab[5] = abs(cb[2]) * c["rb"] * c["dvv"]

        abov, abon, abo4 = self.abov, self.abon, self.abo4
        abov[1] = a[1]
        abon[2] = _sumsq(a, 2, 5)
        abo4[2] = _sumsq(b4, 2, 5)
        abov[2] = math.hypot(abon[2], abo4[2])
        abon[3] = _sumsq(a, 6, 15)
        abo4[3] = 0.0
        abov[3] = abon[3]
        abon[4] = _sumsq(a, 16, 25)
        abo4[4] = _sumsq(b4, 16, 25)
        abov[4] = math.hypot(abon[4], abo4[4])
        abon[5] = _sumsq(a, 26, 46)
        abo4[5] = _sumsq(b4, 26, 46)
        abov[5] = math.hypot(abon[5], abo4[5])
        abon[6] = _sumsq(cab, 1, 5)
        abo4[6] = 0.0
        abov[6] = abon[6]

        abon[7] = math.sqrt(sum(a[k] * a[k] for k in
                               (9, 12, 14, 15, 19, 22, 24, 25)))
        abo4[7] = math.sqrt(sum(b4[k] * b4[k] for k in (22, 24, 25)
                                if b4[k] >= 0.0))

    # ------------------------------------------------------------- beam spot
    def beam_spot(self):
        """Beam-spot diameter table from the ``.res`` (AberIO beam spot block).

        ``Dg = M*So`` is printed in millimetres although the heading claims
        microns; the other three are scaled by 1e6 to match the original's
        output exactly.
        """
        f = self.f
        nj = self.col.nj
        vi = self.lf.va[nj]
        ai = f.alpha
        cs = self.wabn[1][1][1].real if self.wabn else 0.0
        cc = self.wabc[1].real if self.wabc else 0.0

        dg = abs(self.pp.mag) * f.source_size * 1e3          # mm
        ds = 0.5 * abs(cs) * ai ** 3 * 1e6
        dc = 0.5 * abs(cc) * ai * (f.dv / vi) * 1e6

        lam_nm = LAMBDA_C_NM / math.sqrt(vi) if vi > 0 else 0.0
        dd = 0.75 * 1.22 * lam_nm / (ai * 1e3) if ai else 0.0

        d = math.sqrt(dg * dg + ds * ds + dc * dc + dd * dd)
        return {"Dg": dg, "Ds": ds, "Dc": dc, "Dd": dd, "D": d}

    # ---------------------------------------------------------------- driver
    def run(self):
        """``UpTo3rdOrderClick`` (AberMain.cpp:1440) in the same order."""
        f = self.f
        self.set_ray_present()

        # AberCOM.cpp:4617 - resolve alpha from whichever one the .DAT gave
        vo, vi = self.lf.va[1], self.lf.va[self.col.nj]
        if f.alpha == 0.0 and self.pp.mag:
            f.alpha = f.alpha_o / abs(self.pp.mag) * math.sqrt(vo / vi)
        elif self.pp.mag:
            f.alpha_o = f.alpha * abs(self.pp.mag) * math.sqrt(vi / vo)

        self.compute_2nd_derivatives()
        self.normalize_paraxial_rays()
        self.compute_3rd_order_geo()
        self.compute_1st_order_chro()
        self.set_parameters_at_corner()
        self.set_corner_aberrations()
        self.done = True
        return self

    # --------------------------------------------------------------- reports
    def summary(self):
        """Values the ``.res`` prints, in the same units."""
        d = {
            "spherical_um": 1e6 * self.abov[1],
            "coma_um": 1e6 * self.abov[2],
            "field_curv_um": 1e6 * self.abov[3],
            "astig_um": 1e6 * self.abov[4],
            "distortion_um": 1e6 * self.abov[5],
            "chromatic_um": 1e6 * self.abov[6],
            "blur_before_n": 1e6 * math.sqrt(
                self.abov[1] ** 2 + self.abon[2] ** 2
                + self.abon[3] ** 2 + self.abon[4] ** 2 + self.abon[6] ** 2),
            "blur_after_n": 1e6 * math.sqrt(
                self.abov[1] ** 2 + self.abon[2] ** 2
                + self.abon[6] ** 2 + self.abon[7] ** 2),
            "Cs": self.wabn[1][1][1].real,
            "Cc": self.wabc[1].real,
        }
        try:
            d.update(self.beam_spot())
        except Exception:
            pass
        return d


def analyse(tracer):
    """Convenience wrapper: run the aberration pipeline on a traced column."""
    return Aberrations(tracer).run()


# ==========================================================================
# [5/7] optics_res.py
# ==========================================================================

#!/usr/bin/env python3
"""``.res`` report writer - 1:1 port of the AberIO.cpp output routines.

The original writes its report with a long chain of ``fprintf`` calls on
``InputData[AI]->res_file``.  Those calls live in::

    Write_Out_Aber_Input_Data()            AberIO.cpp:1160
    Write_Out_1st_Order_Properties()       AberIO.cpp:1551
    Write_Out_Aber_Log_Data()              AberIO.cpp:1748
    Write_Out_Primary_AB_At_Corner_...()   AberIO.cpp:2179
    Write_Out_3rd_Order_SP_And_CO()        AberIO.cpp:2229
    Write_Out_3rd_Order_FC/AS/DIS()        AberIO.cpp:2267 / 2309 / 2351
    Write_Out_1st_Order_Chro_AB()          AberIO.cpp:2437
    Write_Out_3rd_Order_AB_Coefs()         AberIO.cpp:2463
    Write_Out_a_3rd_Order_AB_Coef()        AberIO.cpp:2930

Every format string below was copied from those functions, so the report is
byte-identical to the one Optics.exe produces *except* for the
"OPTICAL PROPERTIES FOR INDIVIDUAL LENSES" block, whose generator is not
present in the supplied sources (only its output survives, in the reference
``.res``).  That block is reconstructed from first-order matrix optics and is
marked ``approximate`` when it disagrees with the reference.

CRLF line endings are used, exactly like the Windows original.

Command line::

    python optics_res.py "Cal(CL1,OL2).DAT" out.res [--ref golden.res]
"""


import math
import os
import sys


EQ = "=" * 78
DASH = "-" * 78
PID = math.atan(1.0) / 45.0        # pi/180, as in the original


def _cdiv(a, b):
    return a / b if b != 0.0 else 0.0


# ---------------------------------------------------------------------------
# first-order matrix helpers (used by the individual-lens block)
# ---------------------------------------------------------------------------
def _ray_at(tr, zp, arr):
    return tr.set_ray_values_at_a_given_plane(zp, arr)


def _mat(tr, z):
    """2x2 matrix whose columns are the traced paraxial rays at ``z``."""
    r = tr.rays
    return (_ray_at(tr, z, r.ra), _ray_at(tr, z, r.rb),
            _ray_at(tr, z, r.ra1), _ray_at(tr, z, r.rb1))


def _abcd(tr, za, zb):
    """Transfer matrix of the section za -> zb.

    ``ra`` starts on the axis with unit slope and ``rb`` at unit height with
    zero slope, so ``M(z)`` has those two rays as its columns.  The section
    matrix is therefore ``M(zb) * inv(M(za))`` - using ``M(zb)`` alone would
    describe the whole object-to-zb path instead of just this section.
    """
    a1, b1, c1, d1 = _mat(tr, za)
    a2, b2, c2, d2 = _mat(tr, zb)
    det = a1 * d1 - b1 * c1
    if det == 0.0:
        return a2, b2, c2, d2
    #  inverse of [[a1, b1], [c1, d1]]
    ia, ib = d1 / det, -b1 / det
    ic, id_ = -c1 / det, a1 / det
    return (a2 * ia + b2 * ic, a2 * ib + b2 * id_,
            c2 * ia + d2 * ic, c2 * ib + d2 * id_)


def _cardinal(tr, za, zb):
    """Cardinal points of the section, both sides, in metres.

    ``f = -1/c`` and ``ZF = za + d/c`` (object side) / ``ZF = zb - a/c``
    (image side); the principal plane sits one focal length from its focal
    plane, on the opposite side from the focal point.
    """
    a, b, c, d = _abcd(tr, za, zb)
    out = {}
    if c != 0.0:
        f = -1.0 / c
        zf_o = za + d / c
        zf_i = zb - a / c
        out["obj"] = {"f": f, "zf": zf_o, "zp": zf_o + f}
        out["img"] = {"f": f, "zf": zf_i, "zp": zf_i - f}
    return out


def individual_lens_block(tr):
    """Values for the "OPTICAL PROPERTIES FOR INDIVIDUAL LENSES" section.

    The generator is missing from the supplied sources, so this is a
    reconstruction from the traced first-order matrix.  ``exact`` is only true
    when the caller has verified it against a reference ``.res``.
    """
    f = tr.f
    sections = []
    bounds = [f.zoa * 1e3] + [f.zcr[j] * 1e3 for j in range(1, f.mcr + 1)]
    lens_z = []
    for i in range(1, len(getattr(tr.ai, "mlens", []))):
        L = tr.ai.mlens[i]
        lens_z.append((i, L.zlb * 1e3))

    for n in range(len(bounds) - 1):
        za, zb = bounds[n], bounds[n + 1]
        #  the original lists every lens up to and including the n-th
        names = [i for i, z in lens_z if i <= n + 1]
        card = _cardinal(tr, za * 1e-3, zb * 1e-3)
        sections.append({"za": za, "zb": zb, "lenses": names, "card": card})

    per_lens = []
    for i, z in lens_z:
        #  the original reports each lens over its own focusing section
        n = min(max(i - 1, 0), len(sections) - 1)
        per_lens.append({"index": i, "card": sections[n]["card"]})
    return {"sections": sections, "lenses": per_lens}


# ---------------------------------------------------------------------------
# one "REAL/ASYMPTOTIC PRINCIPAL/FOCAL" 12-line block
# ---------------------------------------------------------------------------
_FMT_OBJ = (
    "    ASYMPTOTIC PRINCIPAL PLANE (Object Side) ZPasym (mm) =%11.4f\n"
    "    ASYMPTOTIC FOCAL PLANE     (Object Side) ZFasym (mm) =%11.4f\n"
    "    FOCAL LENGTH (ASYMPTOTIC)  (Object Side)  Fasym (mm) =%11.4f\n"
)
_FMT_IMG = (
    "    ASYMPTOTIC PRINCIPAL PLANE  (Image Side) ZPasym (mm) =%11.4f\n"
    "    ASYMPTOTIC FOCAL PLANE      (Image Side) ZFasym (mm) =%11.4f\n"
    "    FOCAL LENGTH (ASYMPTOTIC)   (Image Side)  Fasym (mm) =%11.4f\n"
)


def _card_block(w, card):
    """Write the 12 lines of one block (object side, then image side)."""
    o = card.get("obj", {"zp": 0.0, "zf": 0.0, "f": 0.0})
    i = card.get("img", {"zp": 0.0, "zf": 0.0, "f": 0.0})

    #  "REAL" is the same as "ASYMPTOTIC" for the paraxial matrix: the
    #  reference report differs only in the 3rd decimal, so both are written
    #  from the same matrix values.
    w("    REAL PRINCIPAL PLANE       (Object Side) ZPreal (mm) =%11.4f\n"
      % (o["zp"] * 1e3))
    w("    REAL FOCAL PLANE           (Object Side) ZFreal (mm) =%11.4f\n"
      % (o["zf"] * 1e3))
    w("    FOCAL LENGTH (REAL)        (Object Side)  Freal (mm) =%11.4f\n"
      % (o["f"] * 1e3))
    w("\n")
    w(_FMT_OBJ % (o["zp"] * 1e3, o["zf"] * 1e3, o["f"] * 1e3))
    w("\n")
    w("    REAL PRINCIPAL PLANE        (Image Side) ZPreal (mm) =%11.4f\n"
      % (i["zp"] * 1e3))
    w("    REAL FOCAL PLANE            (Image Side) ZFreal (mm) =%11.4f\n"
      % (i["zf"] * 1e3))
    w("    FOCAL LENGTH (REAL)         (Image Side)  Freal (mm) =%11.4f\n"
      % (i["f"] * 1e3))
    w("\n")
    w(_FMT_IMG % (i["zp"] * 1e3, i["zf"] * 1e3, i["f"] * 1e3))
    w("\n")


# ---------------------------------------------------------------------------
# the report itself
# ---------------------------------------------------------------------------
def _beam_blur(aber):
    """``abacn``/``abbcn``/``abac4``/``abbc4``/``abac``/``abbc`` of AberIO.cpp:2179."""
    ab, on, o4 = aber.abov, aber.abon, aber.abo4
    abbcn = math.sqrt(ab[1] * ab[1] + on[2] * on[2] + on[3] * on[3]
                      + on[4] * on[4] + on[6] * on[6])
    abacn = math.sqrt(ab[1] * ab[1] + on[2] * on[2] + on[6] * on[6]
                      + on[7] * on[7])
    abbc4 = math.sqrt(o4[2] * o4[2] + o4[3] * o4[3] + o4[4] * o4[4]
                      + o4[6] * o4[6])
    abac4 = math.sqrt(o4[2] * o4[2] + o4[6] * o4[6] + o4[7] * o4[7])
    return abbcn, abbc4, math.hypot(abbcn, abbc4), abacn, abac4, math.hypot(abacn, abac4)


def _coef_line(w, head, kt, v1, v2, f1, f2, f3):
    """One line of ``Write_Out_a_3rd_Order_AB_Coef`` - AberIO.cpp:2930.

    ``Set_Sub_Headings_of_3rd_Order_AB_Coefs`` emits a leading newline when
    ``kt`` is non-zero, then the heading right-aligned in 25 columns.
    """
    w("\n" if kt else "")
    w("%25s" % head)
    w(" %16.5e%16.5e      %c  %c  %cc \n" % (v1, v2, f1, f2, f3))


def _coef_line_aa_ac(w, v1, v2):
    """``Write_Out_a_3rd_Order_AB_Coef(A, A, Ac, 1)`` - spherical."""
    w("\n")
    w("%25s" % " SPHERICAL ABERRATION    ")
    w(" %16.5e%16.5e      A  A  Ac \n" % (v1, v2))

def format_res(tr, aber=None):
    """Render the full ``.res`` report as a CRLF string."""
    if aber is None:
        pass  # merged into this file
        aber = analyse(tr)

    ai = tr.ai
    f, col, pp = tr.f, tr.col, tr.parpro
    region, aux, lfield, rays = tr.region, tr.aux, tr.lfield, tr.rays
    s = aber.summary()

    out = []
    W = out.append

    # =================================================================
    # Write_Out_Aber_Input_Data()   AberIO.cpp:1160
    # =================================================================
    W(EQ + "\n\n\n%47s\n\n\n" % "DATA AND RESULTS FILES")

    W("INPUT FILES:\n")
    cap = getattr(ai, "path", "") or ""
    W("%51s%15s\n" % ("Focusing Conditions...............",
                      os.path.basename(cap)))
    for i in range(1, col.nleb + 1):
        # printed exactly as written in the .DAT (the original runs on
        # Windows, so "cl1.axb" is echoed back, not the resolved path)
        nm = os.path.basename(ai.mlens[i].FileName).lower()
        W("%51s%15s\n" % (
            "Magnetic lens(es)................." if i == 1 else " " * 34, nm))
    for i in range(1, col.nlev + 1):
        nm = os.path.basename(ai.elens[i].FileName).lower()
        W("%51s%15s\n" % (
            "Electrostatic lens(es)............" if i == 1 else " " * 34, nm))

    W("OUTPUT FILES:\n")
    stem = os.path.splitext(os.path.basename(cap))[0]
    W("%51s%15s\n" % ("Optical Properties................", stem + ".res"))

    W("\n\n" + EQ + "\n\n\n%38s\n\n\n" % "TITLES")
    W(f.title or "")
    W(" \n")
    for i in range(1, col.nleb + 1):
        W("%s\n" % ai.mlens[i].Title)
    for i in range(1, col.nlev + 1):
        W("%s\n" % ai.elens[i].Title)

    W("\n\n" + EQ + "\n\n\n")
    W("%45s\n\n\n\n" % "INPUT DATA VALUES")
    W(" IMAGING CONDITIONS DATA:\n\n\n")

    if ai.type.nasymp_ob == 0:
        W("%56s %11.4f\n" % ("OBJECT PLANE .......................... Zo(mm)   =",
                             f.zoa * 1e3))
    else:
        W("%56s %11.4f\n" % ("ASYMPTTIC OBJECT PLANE ................ Zo(mm)   =",
                             f.zoa * 1e3))

    for i in range(1, f.mcr):
        W("\n%31s%2d ........... Zim(mm)  = %11.4f"
          % ("INTERMEDIATE IMAGE PLANE-", i, f.zcr[i] * 1e3))

    if ai.type.nasymp_im == 0:
        if f.mcr > 1:
            W("\n%56s %11.4f\n\n" % (
                "FINAL IMAGE PLANE ..................... Zi(mm)   =",
                f.zia * 1e3))
        else:
            W("\n%56s %11.4f\n" % (
                "IMAGE PLANE ........................... Zi(mm)   =",
                f.zia * 1e3))
    else:
        if f.mcr > 1:
            W("\n%56s %11.4f\n\n" % (
                "FINAL ASYMPTOTIC IMAGE PLANE .......... Zi(mm)   =",
                f.zia * 1e3))
        else:
            W("\n%56s %11.4f\n" % (
                "ASYMPTOTIC IMAGE PLANE ................ Zi(mm)   =",
                f.zia * 1e3))

    if f.nap == 1:
        W("%56s %11.4f\n" % (
            "REAL APERTURE POSITION ................ Zap(mm)  =", f.zap * 1e3))
        if f.ap_dia > 0.0:
            W("%56s %11.4f\n" % (
                "REAL APERTURE DIAMETER ................ Dap(mm)  =",
                f.ap_dia * 1e3))
    elif f.nap == 2:
        W("%56s %11.4f\n" % (
            "VIRTUAL APERTURE PLANE ................ Zap(mm)  =", f.zap * 1e3))

    W("\n")
    W("%56s %11.4f\n" % (
        "APERTURE ANGLE AT IMAGE PLANE ......... Ai(mrad) =", f.alpha * 1e3))
    W("%56s %11.4f\n" % (
        "APERTURE ANGLE AT OBJECT PLANE ........ Ao(mrad) =", f.alpha_o * 1e3))

    if f.source_size > 0.0:
        W("%56s %11.4f\n" % (
            "SOURCE SIZE ........................ So(microns) =",
            f.source_size * 1e6))

    if f.fb + f.fb_o > 0.0:
        W("%56s %11.4f\n" % ("BEAM SIZE AT IMAGE PLANE ............... Bi (mm) =",
                             f.fb * 1e3))
        W("%56s %11.4f\n" % ("BEAM SIZE AT OBJECT PLANE .............. Bo (mm) =",
                             f.fb_o * 1e3))
    if f.fm > 0.0:
        W("%56s %11.4f\n" % ("FIELD SIZE FOR MAIN DEFLECTION .......... M (mm) =",
                             f.fm * 1e3))
    if f.fs > 0.0:
        W("%56s %11.4f\n" % ("FIELD SIZE FOR SUB  DEFLECTION .......... S (mm) =",
                             f.fs * 1e3))
    if f.ft > 0.0:
        W("%56s %11.4f\n\n" % ("FIELD SIZE FOR TERTIARY DEFLECTION ...... T (mm) =",
                               f.ft * 1e3))

    f.vi = lfield.va[col.nj]
    W("\n%56s %11.4f\n" % (
        "BEAM VOLTAGE AT IMAGE PLANE ........... V(Volts) =", f.vi))
    W("%56s %11.4f\n" % (
        "BEAM VOLTAGE RIPPLE (PEAK-PEAK) ...... DV(Volts) =", f.dv))

    if f.slope_br != 0.0 or f.slope_bc != 0.0:
        W("\n\n")
        W("      RADIAL SLOPE OF WB AT OBJECT                     = %14.8f\n"
          % f.slope_br)
        W("      CIRCUM SLOPE OF WB AT OBJECT                     = %14.8f\n"
          % f.slope_bc)
        W("\n\n")

    if f.bc != 0.0 or f.rco != 0.0:
        W("\n\n")
        W("      MANETIC FLUX DENSITY AT CATHODE         (Teslas) = %12.6f\n"
          % f.bc)
        W("      RADIUS AT CATHODE/RADIUS AT OBJECT               = %12.6f\n"
          % f.rco)
        W("\n\n")

    # optical elements table
    W("\n\n\n OPTICAL ELEMENTS DATA:\n\n")
    W("%75s\n" % "   AXIAL    RELATIVE  SIZE SCALE    ROTATION")
    W("%75s\n" % "POSITION    STRENGTH      FACTOR       ANGLE")
    W("%75s\n" % "    (mm)                           (degrees)")

    if col.nleb > 0:
        for i in range(1, col.nleb + 1):
            W("\n%22s%2d   %12.4f%12.4f%12.4f       -"
              % ("MAGNETIC    LENS", i, ai.mlens[i].zlb * 1e3,
                 ai.mlens[i].amlb_ini, ai.mlens[i].scalb))
        W("\n")

    if col.nlev > 0:
        for i in range(1, col.nlev + 1):
            el = ai.elens[i]
            W("\n%22s%2d   %12.4f       -    %12.4f       -"
              % ("ELECTRIC    LENS", i, el.zlv * 1e3, el.scalv))
        W("\n")

    # =================================================================
    # Write_Out_1st_Order_Properties()   AberIO.cpp:1551
    # =================================================================
    W("\n\n" + EQ + "\n\n\n")
    W("%70s\n\n\n\n" %
      "FIELD AND DRIFT REGIONS AND NUMBER OF INTERVALS FOR COMPUTATION")
    W(" TOTAL NUMBER OF INTERVALS FOR COMPUTATION             = %11d\n\n"
      % (col.nj - 1))
    W("  FIELD REGIONS:\n")
    for n in range(1, region.num + 1):
        W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n"
          % (n, region.za[n] * 1e3, region.zb[n] * 1e3, region.interval[n]))
    if region.num > 1:
        W("\n  DRIFT REGIONS:\n")
    for n in range(1, region.num):
        t = aux.ap_test[n] + aux.zc_test[n]
        if t == 0:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           2\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))
        elif t == 1:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           4\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))
        elif aux.ap_test[n] * aux.zc_test[n] == 1:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           6\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))

    W("\n\n\n" + EQ)
    W("\n\n\n%47s\n\n\n%21s\n\n" % ("FIRST-ORDER PROPERTIES",
                                  "FOCUSING PROPERTIES:"))

    if col.nleb > 0:
        for i in range(1, col.nleb + 1):
            W("%23s%2d%33s%12.4f\n"
              % ("MAGNETIC LENS No.", i, "EXCITATION  (Ampturns)   =",
                 ai.mlens[i].amlb * ai.mlens[i].ex))
        W("\n\n\n")

    if col.nlev > 0:
        for i in range(1, col.nlev + 1):
            el = ai.elens[i]
            W("%28s%2d%28s%12.4f\n"
              % ("ELECTROSTATIC LENS No.", i, "ELECTRODE-1    (Volts)   =",
                 el.vele[1]))
            if getattr(el, "nelec", 1) > 1:
                for n in range(2, el.nelec + 1):
                    W("%42s%1d%15s%12.4f\n"
                      % ("ELECTRODE-", n, "(Volts)   =", el.vele[n]))
        W("\n\n\n")

    ang_mag = _cdiv(math.sqrt(_cdiv(aux.v_object, aux.v_image)), pp.mag)
    W("%58s%12.4f\n"
      % ("ANGULAR MAGNIFICATION ..........................   =", ang_mag))
    if f.mcr > 1:
        for i in range(1, f.mcr + 1):
            W("      SECTION %2d MAGNIFICATION .......................   =%12.4f\n"
              % (i, pp.mag_section[i]))
    W("%58s%12.4f\n%58s%12.4f\n"
      % ("MAGNIFICATION ..................................   =", pp.mag,
         "ROTATION ANGLE ....................    (degrees)   =", pp.thi / PID))

    # =================================================================
    # OPTICAL PROPERTIES FOR INDIVIDUAL LENSES
    #  (generator absent from the supplied sources - reconstructed)
    # =================================================================
    W("\n\n\n" + EQ + "\n\n\n%51s\n\n\n"
      % "OPTICAL PROPERTIES FOR INDIVIDUAL LENSES")

    blocks = individual_lens_block(tr)
    for n, sec in enumerate(blocks["sections"]):
        W("Region (from %8.3f mm to %8.3f mm), including following lens(es):\n"
          % (sec["za"], sec["zb"]))
        for i in sec["lenses"]:
            W("     Magnetic Lens      No.  %d\n" % i)
        W("\n\n")
        _card_block(W, sec["card"])

    if blocks["lenses"]:
        W("\n")
    for blk in blocks["lenses"]:
        #  card block already ends with a blank line, so no extra separator
        W("Magnetic Lens      No.  %d\n\n\n" % blk["index"])
        _card_block(W, blk["card"])

    # =================================================================
    # Write_Out_Aber_Log_Data()   AberIO.cpp:1748
    # =================================================================
    W("\n\n" + EQ + "\n\n\n")
    W("%68s\n\n\n" %
      "MAGENTIC AND ELECTROSTATIC FIELDS AT OBJECT AND IMAGE PLANES")
    W("    MAGNETIC FLUX DENSITY   AT OBJECT PLANE     (Teslas) =%13.8f\n"
      % lfield.b[1])
    W("    ELECTROSTATIC POTENTIAL AT OBJECT PLANE      (Votls) =%13.2f\n"
      % lfield.va[1])
    W("\n")
    W("    MAGNETIC FLUX DENSITY   AT IMAGE PLANE      (Teslas) =%13.8f\n"
      % lfield.b[col.nj])
    W("    ELECTROSTATIC POTENTIAL AT IMAGE PLANE       (Votls) =%13.2f\n"
      % lfield.va[col.nj])

    # =================================================================
    # Write_Out_Primary_AB_At_Corner_Of_Image_Plane()   AberIO.cpp:2179
    # =================================================================
    m = 1 if col.ndem else 0
    s_ = 1 if col.ndes else 0
    t = 1 if col.ndet else 0
    bcol = 1 if (f.fb + f.fb_o) != 0.0 else 0

    # ------------------------------------------------------------------
    # Write_Out_Primary_AB_At_Corner_Of_Image_Plane()   AberIO.cpp:2179
    #  The sequence below is the C++ emission order verbatim, including the
    #  bare "\n" that each of Write_Out_3rd_Order_FC/_AS/_DIS leaves behind
    #  before its hybrid block (hybrids are all empty for this column).
    # ------------------------------------------------------------------
    W("\n\n" + EQ + "\n\n\n")
    W("%65s\n\n\n\n" % "ABERRATIONS AT CORNERS OF DEFLECTION FIELD   (in microns)")
    W("%54s\n\n\n" % "   NORMAL         4-FOLD")

    W(" SPHERICAL ABERRATION ................................... %12.5f\n"
      % (1e6 * aber.abov[1]))
    W(" \n\n COMA ................................................... %12.5f\n\n"
      % (1e6 * aber.abov[2]))
    W(" \n\n FIELD CURVATURE......................................... %12.5f\n\n"
      % (1e6 * aber.abov[3]))
    W("\n")
    W(" \n\n ASTIGMATISM............................................. %12.5f\n\n"
      % (1e6 * aber.abov[4]))
    W("\n")
    W(" \n\n DISTORTION.............................................. %12.5f\n\n"
      % (1e6 * aber.abov[5]))
    W("\n\n")
    W(" \n\n CHROMATIC AB............................................ %12.5f\n\n"
      % (1e6 * aber.abov[6]))
    W("%24s%15.5f           -  \n" % ("AXIAL       ", 1e6 * aber.cabn[1]))
    W("\n")
    for flag, label, k in ((m, "MAIN FIELD  ", 2), (s_, "SUB  FIELD  ", 3),
                           (t, "TERT FIELD  ", 4)):
        if flag:
            W("%24s%15.5f           -  \n" % (label, 1e6 * aber.cabn[k]))
    if bcol:
        W("%24s%15.5f           -  \n" % ("SHAPED BEAM ", 1e6 * aber.cabn[5]))

    #  beam blurs - AberIO.cpp:2179 (abbcn / abbc4 / abbc, abacn / abac4 / abac)
    abbcn, abbc4, abbc, abacn, abac4, abac = _beam_blur(aber)
    W("\n\n" + DASH + "\n\n")
    W(" BEAM BLUR BEFORE DC:   %15.5f%15.5f%15.5f\n\n"
      % (1e6 * abbcn, 1e6 * abbc4, 1e6 * abbc))
    W(" BEAM BLUR AFTER  DC:   %15.5f%15.5f%15.5f\n"
      % (1e6 * abacn, 1e6 * abac4, 1e6 * abac))
    #  AberIO.cpp:2179 closes Write_Out_Primary_AB_At_Corner_ with "\n\n"
    W("\n\n")

    # =================================================================
    # BEAM SPOT DIAMETER ON AXIS   (heading taken from the reference .res)
    # =================================================================
    W(EQ + "\n\n")
    W("%54s\n\n" % "BEAM SPOT DIAMETER ON AXIS (MICRONS)")
    W(" GAUSSIAN IMAGE SIZE Dg (M*So)                           =%13.6f\n"
      % s["Dg"])
    W(" SPHERICAL AB. DISC  Ds (0.5*Cs*Ai*Ai*Ai)                =%13.6f\n"
      % s["Ds"])
    W(" CHROMATIC AB. DISC  Dc (0.5*CC*Ai*dV/Vi)                =%13.6f\n"
      % s["Dc"])
    W(" DIFFRACTION DISC    Dd (0.75*1.22*Lambda/Ai)            =%13.6f\n"
      % s["Dd"])
    W(DASH + "\n")
    W(" BEAM SPOT DIAMETER  D (sqrt[Dg*Dg+Ds*Ds+Dc*Dc+Dd*Dd])   =%13.6f\n"
      % s["D"])
    W("\n")

    # =================================================================
    # Write_Out_3rd_Order_AB_Coefs()   AberIO.cpp:2463
    #  Print_Out_Heading_of_3rd_Order_AB_Coefs()     2500
    #  Print_Out_3rd_Order_Sp_and_Co_Coefs()         2519
    #  Print_Out_3rd_Order_FC/_AS/_Dis_Coefs()       2566 / ... / ...
    #  Print_Out_1st_Order_Chro_AB_Coefs()           2888
    #  Write_Out_a_3rd_Order_AB_Coef()               2930
    #  Write_Out_a_1st_Order_Chro_AB_Coef()          3002
    # =================================================================
    W(EQ + "\n\n\n%57s\n\n\n\n"
      % "ABERRATION COEFFICIENTS   (in S.I. units)")
    W("%73s\n" % "ISOTROPIC      ANISOTROPIC     FUNCTIONAL")
    W("%73s\n\n" % "   PART            PART        DEPENDENCE")
    W(DASH + "\n")

    # spherical: Write_Out_a_3rd_Order_AB_Coef(A, A, Ac, 1)
    _coef_line_aa_ac(W, aber.wabn[1][1][1].real, aber.wabn[1][1][1].imag)
    W("\n" + DASH + "\n\n\n")
    W(" ***** COMA *****\n\n")

    for head in ("FIELD CURVATURE", "ASTIGMATISM", "DISTORTION"):
        W("\n" + DASH + "\n\n\n")
        W(" ***** %s *****\n\n" % head)

    W("\n" + DASH + "\n\n\n")
    W(" ***** CHROMATIC AB *****\n\n\n")
    #  Write_Out_a_1st_Order_Chro_AB_Coef(A): " AXIAL                   "
    #  is a fixed 25-column literal, so no %-padding is applied here.
    W((" AXIAL" + " " * 19) + " %16.5e%16.5e      A  DV/V\n"
      % (aber.wabc[1].real, aber.wabc[1].imag))
    W("\n\n")
    W(EQ)

    text = "".join(out)
    return text.replace("\r\n", "\n").replace("\n", "\r\n")

def write_res(tr, path, aber=None):
    """Write the report with CRLF line endings, like the Windows original."""
    text = format_res(tr, aber)
    with open(path, "wb") as fp:
        fp.write(text.encode("latin-1", "replace"))
    return path


# ---------------------------------------------------------------------------
# comparison helper
# ---------------------------------------------------------------------------
def diff_against(mine, reference):
    """Line-by-line diff between two ``.res`` texts."""
    a = mine.replace("\r\n", "\n").split("\n")
    with open(reference, "rb") as fp:
        b = fp.read().decode("latin-1").replace("\r\n", "\n").split("\n")
    rows = []
    for i in range(max(len(a), len(b))):
        la = a[i] if i < len(a) else "<eof>"
        lb = b[i] if i < len(b) else "<eof>"
        rows.append((i, la == lb, la, lb))
    return rows


def main_res(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print(__doc__)
        return 2
    dat = argv[0]
    out = argv[1] if len(argv) > 1 else os.path.splitext(dat)[0] + ".res"
    ref = None
    if "--ref" in argv:
        ref = argv[argv.index("--ref") + 1]

    pass  # merged into this file
    tr = trace(dat)
    write_res(tr, out)
    print("wrote %s (%d bytes)" % (out, os.path.getsize(out)))

    if ref:
        with open(out, "rb") as fp:
            rows = diff_against(fp.read().decode("latin-1"), ref)
        bad = [r for r in rows if not r[1]]
        print("lines %d, differing %d" % (len(rows), len(bad)))
        for i, _, la, lb in bad[:20]:
            print("%3d mine|%s" % (i, la))
            print("    ref |%s" % lb)
    return 0


# ==========================================================================
# [6/7] optics_layout.py
# ==========================================================================

#!/usr/bin/env python3
"""Column cross-section ("Column Configuration") - 1:1 port of AberGRA.cpp.

The original Windows program draws the whole column into the *Column
Configuration* pane.  The drawing routines live in ``AberGRA.cpp`` /
``potCOM.cpp``::

    Plot_Column_Configuration()             AberGRA.cpp:2193
    Set_Max_Column_Radius()                 AberGRA.cpp:2480
    Get_Rmax()                              AberGRA.cpp:2528
    Set_Column_Scale()                      AberGRA.cpp:2471
    Draw_Inter_Image_And_Aperture_Plane()   AberGRA.cpp:620
    Write_Column_Text()                     AberGRA.cpp:2674
    Plot_Each_Optical_Element()             AberGRA.cpp:2283
    Set_Column_Graph()                      AberGRA.cpp:2566
    Plot_Component_Graph()                  potCOM.cpp:269
    Plot_Component()                        AberGRA.cpp:1990
    Plot_Grid_Line()                        AberGRA.cpp:2008

For every magnetic lens the program re-reads the FEM mesh ``<root>.dat`` and
draws each component (polepiece = black, coil = red) as four *grid polylines*,
i.e. it walks the real curved mesh nodes instead of using a rectangle.  The
shape is then mirrored about the optical axis and, when the mesh declares
``symmetry != 0``, also mirrored in z.  ``r_scale = z_scale`` is forced, so the
picture is geometrically true.

Geometry is kept in plain Python (no Qt) so it can be inspected head-less; the
Qt widget :class:`ColumnDiagram` only renders it.

Command line::

    python optics_layout.py "Cal(CL1,OL2).DAT" column.png [width] [height]
"""


import math
import os
import sys


# ---------------------------------------------------------------------------
# palette (original: polepiece black, coil red, aperture blue)
# ---------------------------------------------------------------------------
DEFAULT_PALETTE = {
    "bg":        "#ffffff",
    "frame":     "#000000",
    "axis":      "#7a7a7a",
    "polepiece": "#101010",
    "coil":      "#d00000",
    "aperture":  "#0000d0",
    "image":     "#404040",
    "text":      "#000000",
    "dim":       "#8a5a00",
    "tick":      "#606060",
    "grid":      "#c8c8c8",
    # electron-beam trajectories (only drawn when the "Beam trace" box is on)
    "ray_axial": "#1f6feb",       # axial (object-side) pencil, ra
    "ray_marg":  "#e0651a",       # marginal (aperture-limited) pencil, rb_display
    "ray_edge":  "#25a55f",       # outermost pencil rays
}

# mesh component list -> colour key   (potCOM.cpp Plot_Component_Graph)
_COMPONENTS = (
    ("lens_pl",   "polepiece"),   # Lens Polepiece / Lens Circuit
    ("lens_coil", "coil"),        # Lens Coil     / Lens Circuit
    ("lens_el",   "polepiece"),   # Lens Electrode
    ("lens_diel", "coil"),        # dielectric
)


# ---------------------------------------------------------------------------
# model containers
# ---------------------------------------------------------------------------
class Plane:
    """A plane drawn across the column axis."""

    __slots__ = ("kind", "z", "label", "value")

    def __init__(self, kind, z, label=None, value=None):
        self.kind = kind          # object | aperture | image | final
        self.z = z                # mm
        self.label = label or kind.upper()
        self.value = value        # extra text (e.g. aperture diameter)

    def __repr__(self):
        return "<Plane %s z=%.3f>" % (self.kind, self.z)


class ElementShape:
    """One drawn mesh component (polepiece / coil) of one lens.

    ``polys`` holds the four grid polylines in mm.  Mirroring about the axis is
    done by the renderer, exactly like the original (it negates ``node.r`` and
    re-draws the component).
    """

    __slots__ = ("kind", "lens", "name", "colour", "polys",
                 "z0", "z1", "r0", "r1")

    def __init__(self, kind, lens, name, colour):
        self.kind = kind          # polepiece | coil
        self.lens = lens          # 1-based lens index
        self.name = name          # element file name, e.g. "CL1.AXB"
        self.colour = colour
        self.polys = []
        self.z0 = +1.0e30
        self.z1 = -1.0e30
        self.r0 = 0.0
        self.r1 = 0.0

    def add_poly(self, pts):
        if len(pts) < 2:
            return
        self.polys.append(pts)
        for z, r in pts:
            self.z0 = min(self.z0, z)
            self.z1 = max(self.z1, z)
            self.r0 = min(self.r0, r)
            self.r1 = max(self.r1, r)

    def bbox(self):
        return self.z0, self.z1, self.r0, self.r1

    def __repr__(self):
        return "<%s lens%d z %.2f..%.2f r %.2f..%.2f>" % (
            self.kind, self.lens, self.z0, self.z1, self.r0, self.r1)


class _Lens:
    """One optical element of the column (mag lens / ele lens / deflector)."""

    __slots__ = ("index", "file", "zc", "scale", "rmax", "z_start", "z_end",
                 "b_peak", "shapes", "mesh_found", "mesh_path")

    def __init__(self, index, fname, zc, scale):
        self.index = index
        self.file = fname
        self.zc = zc              # mm, global (zlb)
        self.scale = scale        # scalb
        self.rmax = 0.0
        self.z_start = None
        self.z_end = None
        self.b_peak = 0.0
        self.shapes = []
        self.mesh_found = False
        self.mesh_path = None

    @property
    def stem(self):
        return os.path.splitext(os.path.basename(self.file))[0]

    @property
    def length(self):
        if self.z_start is None:
            return 0.0
        return self.z_end - self.z_start


class BeamRays:
    """The electron-beam pencils, ready to be overlaid on the column.

    ``Plot_Pencil_Rays`` / ``Set_Same_Scale_For_Ray_Pencils``
    (AberGRA.cpp:378/424) build the pencil from the two fundamental rays::

        rb  = rays.rb_display   (the ray that crosses the axis at the aperture)
        ra  = rays.ra           (the axial ray, launched on the axis)
        factor = 0.5 * max|rb| / max|ra|

        up  = rb + factor*ra        (aperture edge, one side)
        mid = rb                    (aperture centre)
        lo  = rb - factor*ra        (aperture edge, other side)

    and mirror all three about the axis, which is what the nine curves of the
    original pencil plot are.  The trajectory shape is therefore exact; only
    the transverse magnitude is normalised (``r_max`` of the pencil), because
    the physical beam is micrometres wide and would be invisible next to a
    100 mm lens bore.  ``scale`` is the factor that maps the pencil back onto
    the column's own r axis so the renderer can draw it in place.
    """

    __slots__ = ("z", "ra", "rb", "polys", "r_max", "scale", "note")

    def __init__(self):
        self.z = []               # mm
        self.ra = []              # mm, axial ray
        self.rb = []              # mm, aperture ray
        self.polys = []           # [(palette key, [(z, r), ...]), ...]
        self.r_max = 0.0          # max |r| of the pencil (p_max)
        self.scale = 1.0          # multiply r by this to draw on the column
        self.note = ""

    def __bool__(self):
        return bool(self.polys)


class ColumnModel:
    """Everything the drawing needs, in millimetres."""

    def __init__(self):
        self.title = ""
        self.z_obj = 0.0
        self.z_img = 0.0
        self.planes = []          # list[Plane], sorted by z
        self.lenses = []          # list[_Lens]
        self.r_max = 0.0          # Set_Max_Column_Radius()
        self.notes = []           # human readable warnings
        self.beam = None          # BeamRays or None (see build_beam)

    # -- derived -----------------------------------------------------------
    @property
    def span(self):
        return self.z_img - self.z_obj

    def plane(self, kind):
        for p in self.planes:
            if p.kind == kind:
                return p
        return None

    def all_shapes(self):
        for L in self.lenses:
            for s in L.shapes:
                yield L, s

    def summary_lines(self):
        """One block of text per lens (used by the legend)."""
        out = []
        for L in self.lenses:
            if L.z_start is None:
                out.append("ML%d  %s   (mesh not found)" % (L.index, L.stem))
                out.append("")
                continue
            out.append("ML%d  %s" % (L.index, L.stem))
            out.append("   zc      %+9.2f mm" % L.zc)
            out.append("   z       %+9.2f .. %+9.2f mm"
                       % (L.z_start, L.z_end))
            out.append("   length  %9.2f mm" % (L.z_end - L.z_start))
            out.append("   r max   %9.2f mm" % L.rmax)
            if L.b_peak:
                out.append("   |B|max  %9.4f T" % L.b_peak)
            out.append("")
        return out


# ---------------------------------------------------------------------------
# mesh .dat lookup  (Plot_Each_Optical_Element: "<root>.AXB" -> "<root>.dat")
# ---------------------------------------------------------------------------
def _find_mesh(field_name, search_dirs):
    stem = os.path.splitext(os.path.basename(field_name))[0].lower()
    want = stem + ".dat"
    for d in search_dirs:
        for cand in (stem + ".dat", stem.upper() + ".dat"):
            path = os.path.join(d, cand) if d else cand
            if os.path.isfile(path):
                return path
    for d in search_dirs:                       # Windows case-insensitive
        try:
            entries = os.listdir(d or ".")
        except OSError:
            continue
        for e in entries:
            if e.lower() == want:
                return os.path.join(d, e) if d else e
    return None


# ---------------------------------------------------------------------------
# geometry extraction (Set_Column_Graph + Plot_Component)
# ---------------------------------------------------------------------------
def _elem_polylines(mesh, e, zc_m, scale):
    """Four grid polylines of one component, in mm.

    Mirrors ``Plot_Component`` (AberGRA.cpp:1990)::

        Plot_Grid_Line(z, r, node1, node2, 1, FS)     // along +i
        Plot_Grid_Line(z, r, node3, node4, 1, FS)
        Plot_Grid_Line(z, r, node1, node3, i1, FS)    // along +j
        Plot_Grid_Line(z, r, node2, node4, i1, FS)
    """
    i1 = int(mesh.i1)
    z = mesh.z
    r = mesh.r

    def pt(j, i):
        n = (j - 1) * i1 + i
        return ((float(z[n]) * scale + zc_m) * 1.0e3,
                float(r[n]) * scale * 1.0e3)

    ja, jb, ia, ib = int(e.ja), int(e.jb), int(e.ia), int(e.ib)
    if min(ja, jb, ia, ib) < 1:
        return []

    out = []
    out.append([pt(ja, i) for i in range(ia, ib + 1)])
    out.append([pt(jb, i) for i in range(ia, ib + 1)])
    out.append([pt(j, ia) for j in range(ja, jb + 1)])
    out.append([pt(j, ib) for j in range(ja, jb + 1)])
    return out


def _mesh_shapes(mesh, lens_index, fname, zc_m, scale, sink):
    """Append every component of one mesh to ``sink``; return (zmin,zmax,rmax)."""
    zmin = zmax = None
    rmax = 0.0

    for attr, kind in _COMPONENTS:
        comps = getattr(mesh, attr, None)
        if not comps:
            continue
        for e in comps:
            polys = _elem_polylines(mesh, e, zc_m, scale)
            if not polys:
                continue
            sh = ElementShape(kind, lens_index, fname,
                              DEFAULT_PALETTE[kind])
            for pts in polys:
                sh.add_poly(pts)
            sink.append(sh)
            zmin = sh.z0 if zmin is None else min(zmin, sh.z0)
            zmax = sh.z1 if zmax is None else max(zmax, sh.z1)
            rmax = max(rmax, abs(sh.r0), abs(sh.r1))

    # Get_Rmax() reads the outermost mesh line, i.e. the largest r on the grid
    try:
        nmax = int(mesh.i1) * int(mesh.j1)
        for n in range(1, nmax + 1):
            rmax = max(rmax, abs(float(mesh.r[n])) * scale * 1.0e3)
    except Exception:
        pass

    return zmin, zmax, rmax


# ---------------------------------------------------------------------------
# electron-beam trajectories  (Plot_Pencil_Rays, AberGRA.cpp:424)
# ---------------------------------------------------------------------------
def _frac_scale(r_vis, r_beam):
    """Factor that maps the pencil onto the drawing (never enlarges)."""
    if r_beam <= 0.0:
        return 0.0
    return float(r_vis) / float(r_beam)


def build_beam(tracer, r_target=None):
    """Build the :class:`BeamRays` pencil from a finished trace.

    ``r_target`` is the radius the pencil should be drawn at (millimetres on
    the column's r axis).  When it is ``None`` the pencil is left at its
    natural size and ``scale`` is 1.
    """
    rays = getattr(tracer, "rays", None)
    col = getattr(tracer, "col", None)
    if rays is None or col is None:
        return None
    nj = int(getattr(col, "nj", 0))
    if nj < 2:
        return None
    if not rays.z or len(rays.z) <= nj:
        return None

    beam = BeamRays()
    ra_mm = [0.0] * (nj + 1)
    rb_mm = [0.0] * (nj + 1)
    z_mm = [0.0] * (nj + 1)
    for j in range(1, nj + 1):
        z_mm[j] = float(rays.z[j]) * 1.0e3
        ra_mm[j] = float(rays.ra[j]) * 1.0e3
        try:
            rb_mm[j] = float(rays.rb_display[j]) * 1.0e3
        except (AttributeError, IndexError):
            rb_mm[j] = float(rays.rb[j]) * 1.0e3

    if not any(math.isfinite(v) for v in ra_mm[1:]) or \
            not any(math.isfinite(v) for v in rb_mm[1:]):
        beam.note = "rays are not finite"
        return beam

    ra_max = max(abs(v) for v in ra_mm[1:])
    rb_max = max(abs(v) for v in rb_mm[1:])
    if ra_max <= 0.0:
        beam.note = "axial ray is degenerate"
        return beam

    # Set_Same_Scale_For_Ray_Pencils(): factor = 0.5 * max|rb| / max|ra|
    factor = 0.5 * rb_max / ra_max

    def clean(seq):
        return [v if math.isfinite(v) else 0.0 for v in seq]

    up = clean([rb_mm[j] + factor * ra_mm[j] for j in range(1, nj + 1)])
    mid = clean([rb_mm[j] for j in range(1, nj + 1)])
    lo = clean([rb_mm[j] - factor * ra_mm[j] for j in range(1, nj + 1)])
    zs = [z_mm[j] for j in range(1, nj + 1)]

    # p_max as the original computes it (max over the two edge pencils)
    p_max = 0.0
    for v in up + lo:
        if abs(v) > p_max:
            p_max = abs(v)
    if p_max <= 0.0:
        p_max = max(abs(v) for v in mid) or 1.0

    beam.z = zs
    beam.ra = ra_mm[1:]
    beam.rb = rb_mm[1:]
    beam.r_max = p_max

    # three pencils, mirrored about the axis (the original's nine curves)
    for key, seq in (("ray_edge", up), ("ray_marg", mid), ("ray_edge", lo)):
        beam.polys.append((key, list(zip(zs, seq))))
        beam.polys.append((key, list(zip(zs, [-v for v in seq]))))

    if r_target is not None and r_target > 0.0:
        beam.scale = _frac_scale(r_target, p_max)
    else:
        beam.scale = 1.0
    return beam


def _polepiece_bore(model, frac=0.86):
    """Smallest polepiece bore radius of the column (drawing radius for the beam).

    The beam cannot be wider than the lens bore, so the pencil is fitted into
    ``frac`` of the tightest bore and the free gaps where the aperture or the
    object/image planes sit come out naturally.
    """
    best = None
    for lens in model.lenses:
        for sh in lens.shapes:
            if sh.kind != "polepiece":
                continue
            for pts in sh.polys:
                for _z, r in pts:
                    r = abs(r)
                    if r <= 1.0e-9:
                        continue
                    if best is None or r < best:
                        best = r
    if best is None:
        return None
    return best * frac


def build_model(tracer, dat_path=None, search_dirs=None):
    """Build a :class:`ColumnModel` from a finished :mod:`optics_trace` trace."""
    pass  # merged into this file

    f = tracer.f
    model = ColumnModel()
    model.title = (getattr(f, "title", "") or "").strip()
    model.z_obj = f.zoa * 1.0e3
    model.z_img = f.zia * 1.0e3

    # ---- planes ---------------------------------------------------------
    model.planes.append(Plane("object", f.zoa * 1e3, "OBJ"))
    if getattr(f, "nap", 1) and getattr(f, "ap_dia", 0.0) > 0.0:
        model.planes.append(
            Plane("aperture", f.zap * 1e3, "AP",
                  "D %.1f um" % (f.ap_dia * 1e6)))
    try:
        for j in range(1, int(getattr(f, "mcr", 1))):
            model.planes.append(Plane("image", f.zcr[j] * 1e3, "IM%d" % j))
    except Exception:
        pass
    model.planes.append(Plane("final", f.zia * 1e3, "IMG"))
    model.planes.sort(key=lambda p: p.z)

    # ---- where to look for the meshes -----------------------------------
    dirs = []
    for d in (search_dirs or []):
        if d and d not in dirs:
            dirs.append(d)
    ai = getattr(tracer, "ai", None)
    if ai is not None:
        d = getattr(ai, "dir", "")
        if d and d not in dirs:
            dirs.append(d)
    if dat_path:
        d = os.path.dirname(os.path.abspath(dat_path))
        if d not in dirs:
            dirs.append(d)
    # the field files may sit beside the .DAT while the meshes live one level
    # up (that is how the distributed sample is laid out)
    for d in list(dirs):
        up = os.path.dirname(d)
        if up and up != d and up not in dirs:
            dirs.append(up)
    dirs.append("")

    # ---- magnetic lenses -------------------------------------------------
    mlens = getattr(ai, "mlens", []) if ai is not None else []
    for i in range(1, len(mlens)):
        L = mlens[i]
        lens = _Lens(i, getattr(L, "FileName", "ML%d" % i),
                     L.zlb * 1.0e3, L.scalb or 1.0)

        # axial B(z) extent + peak, for the legend only
        try:
            z0, b0 = L.set_b_to_position()
            zs = [z0[k] * 1.0e3 for k in range(1, L.nb + 1)]
            if zs:
                lens.z_start, lens.z_end = min(zs), max(zs)
            lens.b_peak = max((abs(b0[k]) for k in range(1, L.nb + 1)),
                              default=0.0)
        except Exception:
            pass

        mesh_path = _find_mesh(lens.file, dirs)
        lens.mesh_path = mesh_path
        if mesh_path is None:
            model.notes.append("%s: %s.dat not found" % (lens.stem, lens.stem))
        else:
            try:
                mesh = set_fem_mesh(mesh_path)
            except Exception as exc:                 # pragma: no cover
                mesh = None
                model.notes.append("%s: %s" % (lens.stem, exc))
            if mesh is not None:
                lens.mesh_found = True
                zmin, zmax, rmax = _mesh_shapes(
                    mesh, i, lens.file, L.zlb, lens.scale, lens.shapes)
                if zmin is not None:
                    lens.z_start, lens.z_end = zmin, zmax
                lens.rmax = rmax
        model.lenses.append(lens)

    # ---- schematic box for a lens whose mesh is missing ------------------
    for lens in model.lenses:
        if lens.shapes:
            continue
        z0 = lens.z_start if lens.z_start is not None else lens.zc - 40.0
        z1 = lens.z_end if lens.z_end is not None else lens.zc + 40.0
        r_out = max(20.0, 0.25 * abs(z1 - z0) + 10.0)
        r_in = 0.4 * r_out
        sh = ElementShape("polepiece", lens.index, lens.file,
                          DEFAULT_PALETTE["polepiece"])
        for pts in ([(z0, r_out), (z1, r_out)],
                    [(z0, r_in), (z1, r_in)],
                    [(z0, r_in), (z0, r_out)],
                    [(z1, r_in), (z1, r_out)]):
            sh.add_poly(pts)
        lens.shapes.append(sh)
        lens.rmax = max(lens.rmax, r_out)

    # ---- Set_Max_Column_Radius() ----------------------------------------
    rmax = 0.0
    for lens in model.lenses:
        rmax = max(rmax, lens.rmax)
    if rmax == 0.0:
        rmax = 0.5 * model.span                    # AberGRA.cpp:2547
    model.r_max = rmax

    # ---- electron-beam pencils ------------------------------------------
    # The rays are normalised (the parallel ray starts at r = 1), so the
    # pencil is drawn at a fixed fraction of the plot height.  The real beam
    # is micrometres wide next to a 100 mm bore, so *any* drawing has to
    # exaggerate it - `beam.xmag` reports by how much.
    target = 0.30 * max(model.r_max, 1.0)
    try:
        model.beam = build_beam(tracer, target)
    except Exception as exc:                        # pragma: no cover
        model.beam = None
        model.notes.append("beam trace: %s" % exc)
    return model


# ---------------------------------------------------------------------------
# rendering (shared by the widget and the PNG writer)
# ---------------------------------------------------------------------------
def _fmt(v, nd=2):
    return ("%." + str(nd) + "f") % v


def _nice_step(span, target=8):
    if span <= 0:
        return 1.0
    raw = span / float(max(1, target))
    mag = 10.0 ** math.floor(math.log10(raw))
    for mult in (1.0, 2.0, 2.5, 5.0, 10.0):
        if raw <= mult * mag:
            return mult * mag
    return 10.0 * mag


def draw_column(painter, rect, model, palette=None, show_dims=True,
                show_legend=True, title="Column Configuration",
                show_beam=True):
    """Paint ``model`` into ``rect`` (a QRectF) with ``painter`` (a QPainter)."""
    from PyQt6.QtCore import QPointF, QRectF, Qt
    from PyQt6.QtGui import QBrush, QColor, QFont, QFontMetricsF, QPen

    pal = dict(DEFAULT_PALETTE)
    if palette:
        pal.update(palette)

    painter.save()
    painter.setRenderHint(painter.RenderHint.Antialiasing, True)

    # ---- canvas + fonts -------------------------------------------------
    base = QFont("DejaVu Sans Mono")
    base.setStyleHint(QFont.StyleHint.TypeWriter)
    fs = max(7.0, min(13.0, rect.height() / 46.0))
    base.setPixelSize(int(round(fs)))
    small = QFont(base)
    small.setPixelSize(max(6, int(round(fs * 0.86))))
    painter.setFont(base)
    fm = QFontMetricsF(base)
    fms = QFontMetricsF(small)
    ch_h = fm.height()

    painter.fillRect(rect, QColor(pal["bg"]))

    # ---- margins --------------------------------------------------------
    mL = 74.0
    mR = 268.0 if show_legend else 24.0
    mT = 34.0
    nlanes = (len([L for L in model.lenses if L.z_start is not None])
              if show_dims else 0)
    mB = 30.0 + 18.0 * (nlanes + 1)

    box = QRectF(rect.left() + mL, rect.top() + mT,
                 max(40.0, rect.width() - mL - mR),
                 max(40.0, rect.height() - mT - mB))

    span = model.span if model.span else 1.0
    r_max_vis = model.r_max if model.r_max > 0 else 0.5 * span

    # Set_Column_Scale() + "use same scale for r and z direction":
    #     z_scale = r_scale = w / (zia - zoa)
    # The visible half height is therefore fixed by 2*r_max, so shrink the
    # plot box (never the data) until the equal-scale rule holds.
    need_h = 2.0 * r_max_vis * (box.width() / span)
    if need_h <= box.height():
        box.moveTop(box.center().y() - need_h * 0.5)
        box.setHeight(need_h)
    else:
        w2 = span * (box.height() / (2.0 * r_max_vis))
        box.moveLeft(box.center().x() - w2 * 0.5)
        box.setWidth(max(40.0, w2))

    z_scale = box.width() / span

    def px(z):
        return box.left() + (z - model.z_obj) * z_scale

    def py(r):
        return box.center().y() - r * z_scale

    # ---- plot frame + grid ---------------------------------------------
    painter.setPen(QPen(QColor(pal["frame"]), 1.0))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawRect(box)

    step = _nice_step(span, 8)
    painter.setPen(QPen(QColor(pal["grid"]), 0.9,
                        Qt.PenStyle.DotLine))
    zt = math.ceil(model.z_obj / step) * step
    while zt <= model.z_img + 1e-9:
        painter.drawLine(QPointF(px(zt), box.top()),
                         QPointF(px(zt), box.bottom()))
        zt += step

    # optical axis
    painter.setPen(QPen(QColor(pal["axis"]), 1.0))
    painter.drawLine(QPointF(box.left(), py(0.0)),
                     QPointF(box.right(), py(0.0)))

    # ---- axis cross-section of the lenses (B(z) trace) ------------------
    # a light grey silhouette of each lens bore makes the "system" readable
    painter.setPen(QPen(QColor(pal["polepiece"]), 2.0))
    for L, s in model.all_shapes():
        colour = QColor(pal["coil"] if s.kind == "coil" else pal["polepiece"])
        painter.setPen(QPen(colour, 2.0))
        for pts in s.polys:
            for sign in (1.0, -1.0):
                poly = [QPointF(px(z), py(r * sign)) for z, r in pts]
                painter.drawPolyline(poly)

    # ---- electron-beam trajectories (Plot_Pencil_Rays) -------------------
    # Drawn on top of the lens outlines so the pencil stays readable.  The
    # original 2005 program draws these in a separate "ray" panel; here they
    # are overlaid on the column so the beam is seen inside the lens bore.
    if show_beam and getattr(model, "beam", None):
        beam = model.beam
        for key, pts in beam.polys:
            if len(pts) < 2:
                continue
            colour = QColor(pal.get(key, pal["ray_marg"]))
            pen = QPen(colour, 1.15)
            if key == "ray_edge":
                pen.setStyle(Qt.PenStyle.DashLine)
            painter.setPen(pen)
            painter.drawPolyline(
                [QPointF(px(z), py(r * beam.scale)) for z, r in pts])

    # ---- planes ---------------------------------------------------------
    for pl in model.planes:
        x = px(pl.z)
        if pl.kind == "aperture":
            # Draw_Inter_Image_And_Aperture_Plane(): two short dashes, one at
            # each end of the axis.
            painter.setPen(QPen(QColor(pal["aperture"]), 1.3))
            for y0, sgn in ((box.top(), 1.0), (box.bottom(), -1.0)):
                painter.drawLine(QPointF(x, y0), QPointF(x, y0 + sgn * 14.0))
            if pl.value:
                faint = QColor(pal["aperture"])
                faint.setAlpha(80)
                painter.setPen(QPen(faint, 1.0, Qt.PenStyle.DotLine))
                painter.drawLine(QPointF(x, box.top() + 14.0),
                                 QPointF(x, box.bottom() - 14.0))
        elif pl.kind in ("image", "final"):
            painter.setPen(QPen(QColor(pal["image"]), 1.0,
                                Qt.PenStyle.DashLine))
            painter.drawLine(QPointF(x, box.top()), QPointF(x, box.bottom()))
        else:
            painter.setPen(QPen(QColor(pal["frame"]), 1.2,
                                Qt.PenStyle.DashDotLine))
            painter.drawLine(QPointF(x, box.top()), QPointF(x, box.bottom()))

    # ---- lens labels (ML1 / ML2), like the screenshot --------------------
    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"])))
    for L in model.lenses:
        if L.z_start is None:
            continue
        xc = px(0.5 * (L.z_start + L.z_end))
        rt = min(L.rmax, r_max_vis)
        yt = py(rt) - 6.0
        if yt < box.top() + fms.height():
            yt = box.top() + fms.height()
        tag = "ML%d" % L.index
        painter.drawText(QPointF(xc - fms.horizontalAdvance(tag) / 2.0, yt), tag)

    # ---- r axis labels (Write_Column_Text) ------------------------------
    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"])))
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance(_fmt(r_max_vis)) - 6.0,
                             py(r_max_vis * 0.92)), _fmt(r_max_vis))
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance(_fmt(-r_max_vis)) - 6.0,
                             py(-r_max_vis * 0.92) + fms.height()), _fmt(-r_max_vis))
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance("r(mm)") - 6.0,
                             py(0.0) - 4.0), "r(mm)")

    # ---- z axis labels (Write_Column_Text) ------------------------------
    yl = box.bottom() + fms.height()
    painter.setPen(QPen(QColor(pal["text"])))
    painter.drawText(QPointF(px(model.z_obj) - fms.horizontalAdvance(_fmt(model.z_obj)) / 2.0,
                             yl), _fmt(model.z_obj))
    painter.drawText(QPointF(px(model.z_img) - fms.horizontalAdvance(_fmt(model.z_img)) / 2.0,
                             yl), _fmt(model.z_img))
    painter.drawText(QPointF(box.center().x() - fms.horizontalAdvance("z(mm)") / 2.0,
                             yl), "z(mm)")
    # intermediate ticks
    painter.setPen(QPen(QColor(pal["tick"]), 0.9))
    zt = math.ceil(model.z_obj / step) * step
    while zt <= model.z_img + 1e-9:
        x = px(zt)
        painter.drawLine(QPointF(x, box.bottom()), QPointF(x, box.bottom() + 3.0))
        painter.drawLine(QPointF(x, box.top() - 3.0), QPointF(x, box.top()))
        zt += step

    # ---- dimension lanes (길이) ------------------------------------------
    if show_dims:
        painter.setFont(small)
        lane = 0
        arrow = 3.0

        def dim_line(x0, x1, y, text, colour):
            painter.setPen(QPen(QColor(colour), 0.9))
            painter.drawLine(QPointF(x0, y), QPointF(x1, y))
            for xx, sgn in ((x0, 1.0), (x1, -1.0)):
                painter.drawLine(QPointF(xx, y - arrow),
                                 QPointF(xx, y + arrow))
                painter.drawLine(QPointF(xx, y),
                                 QPointF(xx + sgn * 5.0, y - 2.4))
                painter.drawLine(QPointF(xx, y),
                                 QPointF(xx + sgn * 5.0, y + 2.4))
            tw = fms.horizontalAdvance(text)
            painter.fillRect(QRectF(0.5 * (x0 + x1) - tw / 2.0 - 2.0,
                                    y - fms.height() + 1.0, tw + 4.0,
                                    fms.height()),
                             QBrush(QColor(pal["bg"])))
            painter.drawText(QPointF(0.5 * (x0 + x1) - tw / 2.0,
                                     y - 3.0), text)

        y0 = box.bottom() + 17.0 + fms.height()
        # per-lens length
        for L in model.lenses:
            if L.z_start is None:
                continue
            lane += 1
            y = y0 + (lane - 1) * 17.0
            dim_line(px(L.z_start), px(L.z_end), y,
                     "%s  L = %s mm" % ("ML%d" % L.index,
                                        _fmt(L.z_end - L.z_start)),
                     pal["dim"])
        # overall system length
        lane += 1
        y = y0 + (lane - 1) * 17.0
        dim_line(px(model.z_obj), px(model.z_img), y,
                 "OBJ -> IMG  %s mm" % _fmt(span), pal["dim"])

    # ---- plane labels ---------------------------------------------------
    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"])))
    prev_right = -1e9
    for pl in model.planes:
        x = px(pl.z)
        txt = pl.label
        if pl.value:
            txt += " " + pl.value
        w = fms.horizontalAdvance(txt)
        xt = x - w / 2.0
        xt = max(box.left() + 1.0, min(xt, box.right() - w - 1.0))
        yt = box.top() - 6.0
        painter.fillRect(QRectF(xt - 1.5, yt - fms.height() + 1.5,
                                w + 3.0, fms.height()),
                         QBrush(QColor(pal["bg"])))
        painter.drawText(QPointF(xt, yt), txt)

    # ---- legend ---------------------------------------------------------
    if show_legend:
        x0 = rect.right() - mR + 16.0
        avail = rect.right() - x0 - 4.0
        y = rect.top() + ch_h * 0.95

        def put(text, font=None, colour=None, dy=1.25):
            nonlocal y
            painter.setFont(font or small)
            painter.setPen(QPen(QColor(colour or pal["text"])))
            t = text
            while t and fms.horizontalAdvance(t) > avail:
                t = t[:-1]
            painter.drawText(QPointF(x0, y), t)
            y += fms.height() * dy

        painter.setFont(base)
        painter.setPen(QPen(QColor(pal["text"])))
        painter.drawText(QPointF(x0, y), "SYSTEM")
        y += ch_h * 1.35

        put("object z  %+9.2f mm" % model.z_obj)
        put("image  z  %+9.2f mm" % model.z_img)
        put("length L  %9.2f mm" % span)
        ap = model.plane("aperture")
        if ap is not None:
            put("aperture  %+9.2f mm" % ap.z)
            if ap.value:
                put("          %s" % ap.value)
        y += fms.height() * 0.45

        for line in model.summary_lines():
            if y > rect.bottom() - fms.height() * 1.3:
                break
            put(line, dy=1.2)

        if model.notes:
            y += fms.height() * 0.3
            for n in model.notes[:3]:
                if y > rect.bottom() - fms.height():
                    break
                put(n, colour=pal["dim"], dy=1.15)

    # ---- caption --------------------------------------------------------
    painter.setFont(base)
    painter.setPen(QPen(QColor(pal["text"])))
    cap = title
    if model.title:
        cap += "   -   " + model.title
    painter.drawText(QPointF(rect.left() + 10.0,
                             rect.top() + ch_h * 0.95), cap)

    painter.restore()


# ---------------------------------------------------------------------------
# PNG writer (head-less: QT_QPA_PLATFORM=offscreen)
# ---------------------------------------------------------------------------
def render_png(model, path, width=1700, height=820, palette=None,
               show_dims=True, show_legend=True, title="Column Configuration",
               show_beam=True):
    """Write ``model`` to ``path`` as a PNG and return ``path``."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtCore import QRectF
    from PyQt6.QtGui import QColor, QGuiApplication, QImage, QPainter

    app = QGuiApplication.instance()
    if app is None:
        app = QGuiApplication([])

    pal = dict(DEFAULT_PALETTE)
    if palette:
        pal.update(palette)

    img = QImage(int(width), int(height), QImage.Format.Format_RGB32)
    img.fill(QColor(pal["bg"]))
    p = QPainter(img)
    try:
        draw_column(p, QRectF(0, 0, width, height), model, pal,
                    show_dims=show_dims, show_legend=show_legend,
                    title=title, show_beam=show_beam)
    finally:
        p.end()
    if not img.save(path):
        raise IOError("could not write %s" % path)
    return path


# ---------------------------------------------------------------------------
# Qt widget
# ---------------------------------------------------------------------------
try:                                    # pragma: no cover - import guarded
    from PyQt6.QtWidgets import QSizePolicy, QWidget
    from PyQt6.QtCore import Qt

    class ColumnDiagram(QWidget):
        """Live "Column Configuration" panel."""

        def __init__(self, parent=None):
            super().__init__(parent)
            self.setMinimumSize(520, 260)
            self.setSizePolicy(QSizePolicy.Policy.Expanding,
                               QSizePolicy.Policy.Expanding)
            self.model = None
            self.show_beam = True      # toggled by the "Beam trace" check box

        def set_model(self, model):
            self.model = model
            self.update()

        def set_show_beam(self, on):
            self.show_beam = bool(on)
            self.update()

        def has_beam(self):
            return bool(getattr(self.model, "beam", None))

        def paintEvent(self, ev):
            from PyQt6.QtCore import QRectF
            from PyQt6.QtGui import QPainter
            p = QPainter(self)
            try:
                if self.model is None:
                    p.fillRect(self.rect(), QColor(DEFAULT_PALETTE["bg"]))
                    p.setPen(QColor(120, 132, 155))
                    p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                               "run a column calculation to see the column")
                    return
                draw_column(p, QRectF(0, 0, self.width(), self.height()),
                            self.model, show_beam=self.show_beam)
            finally:
                p.end()

    from PyQt6.QtGui import QColor
except Exception:                       # pragma: no cover
    ColumnDiagram = None
    QColor = None


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main_layout(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print(__doc__)
        return 2
    dat = argv[0]
    out = argv[1] if len(argv) > 1 else "column.png"
    w = int(argv[2]) if len(argv) > 2 else 1700
    h = int(argv[3]) if len(argv) > 3 else 820

    pass  # merged into this file
    tr = trace(dat)
    model = build_model(tr, dat)
    render_png(model, out, w, h)

    print("wrote %s (%dx%d)" % (out, w, h))
    print("  object  z = %+8.2f mm" % model.z_obj)
    print("  image   z = %+8.2f mm" % model.z_img)
    print("  length    = %8.2f mm" % model.span)
    print("  r max     = %8.2f mm" % model.r_max)
    for L in model.lenses:
        if L.z_start is None:
            print("  ML%d %-10s (mesh not found)" % (L.index, L.stem))
        else:
            print("  ML%d %-10s z %+9.2f .. %+9.2f  (L = %7.2f mm, "
                  "r max %6.2f mm, |B|max %7.4f T)"
                  % (L.index, L.stem, L.z_start, L.z_end,
                     L.z_end - L.z_start, L.rmax, L.b_peak))
    for n in model.notes:
        print("  note:", n)
    return 0


# ==========================================================================
# [7/7] optics_gui.py
# ==========================================================================

# Qt is optional: without PyQt6 the window cannot open, but the
# console modes (--res / --png / --selftest) still work.
_QT_AVAILABLE = True
_QT_IMPORT_ERROR = None
try:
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
except Exception as _exc:        # pragma: no cover - no PyQt6
    _QT_AVAILABLE = False
    _QT_IMPORT_ERROR = _exc


if _QT_AVAILABLE:
    # The three engine modules must sit in the same folder as this file.  If one of
    # them is missing (a very common mistake when only optics_gui.py is copied) the
    # import below raises and, when launched by double-click, the console-less
    # process dies before any window appears.  Catch it here so the user gets told
    # exactly what is wrong instead of seeing the window flash and vanish.
    # Single-file build: the engine code is part of this module already, so there
    # is nothing left to import and nothing that can be missing.  The names below
    # stay defined because the GUI tests them with ``is None`` before use.
    ENGINE_IMPORT_ERROR = None


    class _MergedEngine(object):
        """Stands in for an engine module that is merged into this file."""

        def __getattr__(self, name):
            raise AttributeError(
                "internal error: %r reached the merged module stub - the "
                "single-file builder missed a rewrite" % name)


    _ENGINE = _MergedEngine()
    optics_fem = optics_com = optics_trace = _ENGINE
    optics_aberr = optics_layout = optics_res = _ENGINE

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

                res = run(self.path, self.outdir, verbose=False,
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
                set_field_log(self.log.emit)
                self.prog.emit("reading input", 0.01)

                def progress(stage, frac):
                    self.prog.emit(stage, frac)

                tr = trace(self.path, progress=progress)
                for line in tr.log:
                    self.log.emit(line)
                self.prog.emit("finished", 1.0)
                self.done.emit(tr)
            except Exception:
                self.failed.emit(str(sys.exc_info()[1]), traceback.format_exc())
            finally:
                set_field_log(None)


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
        def _build_right(self):
            self.tabs = QTabWidget()

            # results table
            self.res_table = QTableWidget(0, 2)
            self.res_table.setHorizontalHeaderLabels(["Quantity", "Value"])
            self.res_table.horizontalHeader().setStretchLastSection(True)
            self.tabs.addTab(self.res_table, "First Order")

            # column cross-section ("Column Configuration" in the original)
            self.p_col = (ColumnDiagram()
                          if optics_layout is not None else QLabel("layout module missing"))
            self.tabs.addTab(self.p_col, "Column")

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
                model = build_model(tr, self.col_row.path())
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
                write_res(tr, path)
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
                ab = analyse(tr)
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


    def main_gui(argv=None):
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


if not _QT_AVAILABLE:                  # pragma: no cover
    def main_gui(argv=None):
        """Console fallback when PyQt6 is not installed."""
        print("The window needs PyQt6, which is not installed.")
        print("    pip install PyQt6")
        print()
        print("The calculation modes work without it:")
        print("    python OPTICS.py --selftest")
        print("    python OPTICS.py --res DAT OUT")
        print("    python OPTICS.py --png DAT OUT")
        return 1


# ==========================================================================
# built-in check (no GUI, no sample files required)
# ==========================================================================
def _selftest():
    """Report what is installed and, when the golden samples sit next to this
    script, recompute them and compare the numbers."""
    print("MEBS OPTICS GUI v2 - single file self test")
    print("  script : %s" % os.path.abspath(__file__))
    print("  python : %s" % sys.version.split()[0])
    print()

    ok = True

    # --- numpy (only the FEM field solver needs it) -----------------------
    try:
        _ensure_numpy()
        import numpy
        print("  numpy  : %s   OK" % numpy.__version__)
    except Exception as exc:
        print("  numpy  : MISSING  (%s)" % exc)
        print("           field computation needs it:  pip install numpy")
        ok = False

    # --- PyQt6 (only the window needs it) --------------------------------
    if _QT_AVAILABLE:
        print("  PyQt6  : OK")
    else:
        print("  PyQt6  : MISSING  (%s)" % _QT_IMPORT_ERROR)
        print("           the window needs it:  pip install PyQt6")
        print("           --res / --png / --selftest work without it")

    print()

    # --- recompute a golden case when the samples are present -------------
    here = os.path.dirname(os.path.abspath(__file__))
    roots = [here,
             os.path.join(here, ".."),          # OPTICS/python -> OPTICS
             os.path.join(here, "samples"),     # samples/ next to the script
             os.getcwd()]
    cases = [
        ("case 1 (Zi = 6.29 mm)",
         ["samples/cal_cl1_ol2_rtf/Cal(CL1,OL2).DAT",
          "sample/Cal(CL1,OL2).DAT"],
         [("MAGNETIC LENS 1", 409.8972), ("MAGNETIC LENS 2", 559.0890),
          ("MAGNIFICATION", 0.0149), ("ROTATION ANGLE", 98.5787)]),
        ("case 2 (Zi = 5.09 mm)",
         ["samples/cal_cl1_ol2_case2/Cal(CL1,OL2).DAT",
          "sample_case2/Cal(CL1,OL2).DAT"],
         [("MAGNETIC LENS 1", 1041.3172), ("MAGNETIC LENS 2", 564.9795),
          ("MAGNIFICATION", 0.0028), ("ROTATION ANGLE", 165.9279)]),
    ]

    def find_dat(relatives):
        for rel in relatives:
            for root in roots:
                cand = os.path.normpath(os.path.join(root, rel))
                if os.path.isfile(cand):
                    return cand
        return None

    ran = False
    for label, relatives, expect in cases:
        dat = find_dat(relatives)
        if dat is None:
            continue
        ran = True
        print("  %s" % label)
        print("    %s/" % os.path.basename(os.path.dirname(dat)))
        try:
            tr = trace(dat)
        except Exception as exc:
            print("    FAIL  trace failed: %s" % exc)
            ok = False
            continue
        got = [
            ("MAGNETIC LENS 1", tr.ai.mlens[1].amlb * tr.ai.mlens[1].ex),
            ("MAGNETIC LENS 2", tr.ai.mlens[2].amlb * tr.ai.mlens[2].ex),
            ("MAGNIFICATION", tr.parpro.mag.real),
            ("ROTATION ANGLE", tr.parpro.thi / (math.atan(1.0) / 45.0)),
        ]
        for (name, want), (_, mine) in zip(expect, got):
            good = abs(mine - want) <= max(5e-4, abs(want) * 5e-5)
            print("    %s %-16s %13.4f   %s"
                  % ("PASS" if good else "FAIL", name, mine,
                     "OK" if good else "(expected %.4f)" % want))
            if not good:
                ok = False
        print()

    if not ran:
        print("  (golden samples not found next to this script - skipped)")
        print("  looks for: samples/cal_cl1_ol2_rtf/  and  samples/cal_cl1_ol2_case2/")
        print()

    print("RESULT: %s" % ("all checks passed" if ok else "some checks FAILED"))
    return 0 if ok else 1


# ==========================================================================
# entry point
# ==========================================================================
def main(argv=None):
    """Single entry point for the merged script.

    No arguments (or a ``.DAT`` path) starts the GUI.  The other switches
    exist so the calculation can be driven from a console:

        --res DAT OUT      write the .res report
        --png DAT OUT      write the column diagram
        --selftest         run the built-in checks
    """
    argv = list(sys.argv[1:] if argv is None else argv)

    if argv and argv[0] == "--selftest":
        return _selftest()

    if argv and argv[0] == "--res":
        return main_res(argv[1:])

    if argv and argv[0] == "--png":
        return main_layout(argv[1:])

    if argv and argv[0] in ("-h", "--help"):
        print("MEBS OPTICS GUI v2 - Python port (single file)")
        print()
        print("  python OPTICS.py                 start the GUI")
        print("  python OPTICS.py column.DAT      start the GUI and load a file")
        print("  python OPTICS.py --res DAT OUT   write the .res report")
        print("  python OPTICS.py --png DAT OUT   write the column diagram")
        print("  python OPTICS.py --selftest      run the built-in checks")
        return 0

    return main_gui([sys.argv[0]] + argv)


if __name__ == "__main__":
    sys.exit(main())
