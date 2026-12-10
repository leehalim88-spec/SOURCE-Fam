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
from __future__ import annotations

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
