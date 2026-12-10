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
from __future__ import annotations

import math
import os

from optics_fem import OpticsError, bc_trim, check_valid_data, set_substrings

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
    from optics_fem import decode_input_bytes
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
        import optics_fem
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
        res = optics_fem.run(mesh_path, progress=cb)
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
