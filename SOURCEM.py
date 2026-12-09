#!/usr/bin/env python3
"""
*******************************************************
*                                                     *
*                       SOURCE                        *
*                                                     *
*                     Version 1.5                     *
*                                                     *
* For Analyzing and Designing Electron or Ion Sources *
*                                                     *
*  Copyright (c) Munro's Electron Beam Software Ltd   *
*                    February 1999                    *
*******************************************************

======================================================================

                             Program SOURCEM

   For plotting the finite element mesh layout of electron or ion source

======================================================================

Python port of SOURCEM.cpp, following the original C line-by-line so that
the drawing it produces agrees with the reference implementation.

Note on conventions
-------------------
The Fortran/C original uses 1-based "pointer offset" arrays, e.g.
    p = malloc(nh-nl+1);  return p - nl;      /* p[nl..nh] */
In Python every such array is a plain list of length (nh+1) and is
indexed 1..nh exactly like the C code, so all index expressions can be
kept unchanged.

Note on graphics
----------------
The original links against ``plot.h``, the MEBS X11 / pen-plotter
library, and draws through these primitives:

    eminit, emwind, empen, emmove, emdraw, emtext, emfin

That library cannot run in a headless environment, so it is replaced here
by :class:`Recorder`, which emits exactly the same primitive calls in the
same order.  Because the recorder records rather than rasterises, the port
can be checked bit-for-bit against a C build linked to a recording stub:
both write the same drawing log.
"""

import math
import os
import sys

# ----------------------------------------------------------------------
# global parameters
# ----------------------------------------------------------------------

MMAX = 100                  # maximum permitted number of electrode blocks


# ----------------------------------------------------------------------
# pen colours (same numbering as plot.h)
# ----------------------------------------------------------------------

BLACK = 1
RED = 2
GREEN = 3
BLUE = 4
CYAN = 5
MAGENTA = 6
YELLOW = 7
WHITE = 8
THICK_BLACK = 9
THICK_RED = 10
THICK_GREEN = 11
THICK_BLUE = 12
THICK_CYAN = 13
THICK_MAGENTA = 14
THICK_YELLOW = 15

# eminit() page fractions.  The real plot.h derives these from the
# graphical terminal or plotter; a fixed page keeps the numbers
# reproducible.
PAGE_WIDTH = 0.24
PAGE_HEIGHT = 0.18


class Recorder:
    """Replacement for plot.h.

    Records every drawing primitive in call order.  ``log`` holds the text
    form (the same lines the C recording stub writes) and ``ops`` holds the
    structured form.
    """

    def __init__(self):
        self.reset()

    def reset(self):
        self.log = []
        self.ops = []
        self.pen = BLACK
        self.window = None
        self.init_done = False

    def _w(self, s):
        self.log.append(s)

    def eminit(self, igt, ihp, ips):
        width, height = PAGE_WIDTH, PAGE_HEIGHT
        self.init_done = True
        self.ops.append({"op": "init", "igt": igt, "ihp": ihp, "ips": ips,
                         "width": width, "height": height})
        self._w("init %d %d %d %.17g %.17g" % (igt, ihp, ips, width, height))
        return width, height

    def emwind(self, xmin, xmax, ymin, ymax):
        self.window = {"zmin": xmin, "zmax": xmax,
                       "rmin": ymin, "rmax": ymax}
        self.ops.append({"op": "window", "zmin": xmin, "zmax": xmax,
                         "rmin": ymin, "rmax": ymax})
        self._w("wind %.17g %.17g %.17g %.17g" % (xmin, xmax, ymin, ymax))

    def empen(self, colour):
        self.pen = colour
        self.ops.append({"op": "pen", "pen": colour})
        self._w("pen %d" % colour)

    def emmove(self, x, y):
        self.ops.append({"op": "move", "x": x, "y": y, "color": self.pen})
        self._w("move %.17g %.17g" % (x, y))

    def emdraw(self, x, y):
        self.ops.append({"op": "draw", "x": x, "y": y, "color": self.pen})
        self._w("draw %.17g %.17g" % (x, y))

    def emtext(self, icol, irow, s):
        self.ops.append({"op": "text", "col": icol, "row": irow,
                         "text": s, "color": self.pen})
        self._w("text %d %d %s" % (icol, irow, s))

    def emfin(self):
        self.ops.append({"op": "fin"})
        self._w("fin")


em = Recorder()


# ======================================================================
# global structures
# ======================================================================

class ArrayDimensions:
    def __init__(self):
        self.imax = 0
        self.jmax = 0
        self.imm = 0
        self.jmm = 0
        self.ijm = 0
        self.ijmm = 0


class TitleData:
    def __init__(self):
        self.title = ''
        self.root = ''
        self.keywords = [''] * 48


class ParametersData:
    def __init__(self):
        self.units = 'm'
        self.pi = 0.0


class MeshData:
    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None


class SourceCoordinateData:
    def __init__(self):
        self.z = None
        self.r = None
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.jcolumn = 0
        self.irow = 0
        self.mp = None
        self.np = None


class PlotParameters:
    def __init__(self):
        self.width = 0.0
        self.height = 0.0
        self.zcen = 0.0
        self.rcen = 0.0
        self.scale = 0.0
        self.zmin = 0.0
        self.zmax = 0.0
        self.rmin = 0.0
        self.rmax = 0.0
        self.igt = 0
        self.ihp = 0
        self.ips = 0
        self.imesh = 0
        self.jae = [0] * (MMAX + 1)
        self.jbe = [0] * (MMAX + 1)
        self.iae = [0] * (MMAX + 1)
        self.ibe = [0] * (MMAX + 1)
        self.jad = [0] * (MMAX + 1)
        self.jbd = [0] * (MMAX + 1)
        self.iad = [0] * (MMAX + 1)
        self.ibd = [0] * (MMAX + 1)


class PlotBoundaryParameters:
    def __init__(self):
        self.ya = 0.0
        self.yb = 0.0


# ----------------------------------------------------------------------
# global instances
# ----------------------------------------------------------------------

arrd = ArrayDimensions()
title = TitleData()
param = ParametersData()
mesh = MeshData()
coor = SourceCoordinateData()
plot = PlotParameters()
boun = PlotBoundaryParameters()

dat_file = None


# ======================================================================
# small helpers
# ======================================================================

class SourceError(Exception):
    pass


def out(s):
    """printf(): write the text exactly as the C format string gives it."""
    sys.stdout.write(s)


def say(s=""):
    sys.stdout.write(s + "\n")


def error_message(s):
    out("\nError - ")
    out(s)
    out("\n")
    sys.exit(1)


def cdiv(a, b):
    """C/IEEE division: a/b -> +/-inf or NaN instead of raising."""
    try:
        return a / b
    except ZeroDivisionError:
        if a != a or a == 0.0:
            return float('nan')
        neg = math.copysign(1.0, a) * math.copysign(1.0, b) < 0.0
        return float('-inf') if neg else float('inf')


def csqrt(x):
    """C sqrt(): square root of a negative number is NaN, not an error."""
    try:
        return math.sqrt(x)
    except ValueError:
        return float('nan')


# ======================================================================
# file helpers
# ======================================================================

class TextFile:
    """A C FILE* for text input, reproducing fgets() truncation."""

    def __init__(self, path):
        self.path = path
        with open(path, 'r', errors='replace', newline='') as f:
            self.lines = f.readlines()
        self.pos = 0

    def fgets(self, maxlen):
        """fgets(buf, maxlen, fp): at most maxlen-1 chars, None at EOF."""
        if self.pos >= len(self.lines):
            return None
        line = self.lines[self.pos]
        self.pos += 1
        if len(line) > maxlen - 1:
            line = line[:maxlen - 1]
        return line

    def rewind(self):
        self.pos = 0

    def close(self):
        pass


def open_one_file(root, extension, mode):
    filename = root + "." + extension
    io = " input" if mode[0] == 'r' else "output"

    try:
        fh = TextFile(filename)
    except IOError:
        out("\n***** Error - can't open %s file:  %s \n" % (io, filename))
        sys.exit(1)

    out("     %s    (%6s) \n" % (filename, io))
    return fh


def _in_idle():
    """True when started by IDLE's Run Module, which has no console."""
    return type(sys.stdout).__module__.startswith("idlelib")


def _can_type():
    """True when there is somewhere to type an answer.

    IDLE has no command line but does hand stdin to the shell window, so
    it counts.  A program started from a pipe or from a double-clicked
    file has nothing to read from, and must not block on input().
    """
    if _in_idle():
        return True
    try:
        return sys.stdin is not None and sys.stdin.isatty()
    except Exception:
        return False


def pick_dat_file(initial=None):
    """Show the native file dialog for the project's .dat file.

    Returns the chosen path, or None when the dialog is unavailable (a
    headless machine, or a Python built without tkinter) or the operator
    cancels it.  SOURCEM reads only the .dat file, so picking it is the
    whole job.
    """
    try:
        import tkinter
        from tkinter import filedialog
    except Exception:
        return None

    # IDLE keeps a Tk root of its own.  Reusing it instead of opening a
    # second interpreter makes the dialog a child of that window, so it
    # comes up in front of the editor rather than behind it.
    made_win = False
    win = None
    try:
        win = tkinter._default_root
    except Exception:
        win = None

    try:
        if win is None:
            win = tkinter.Tk()
            made_win = True
            win.withdraw()
        try:
            win.attributes("-topmost", True)
        except Exception:
            pass
        try:
            win.update()
        except Exception:
            pass

        options = {"title": "Select the project's .dat file",
                   "parent": win,
                   "filetypes": [("SOURCE data", "*.dat"),
                                 ("All files", "*.*")]}
        if initial and os.path.isdir(initial):
            options["initialdir"] = initial

        return filedialog.askopenfilename(**options) or None
    except Exception:
        return None
    finally:
        if made_win and win is not None:
            try:
                win.destroy()
            except Exception:
                pass


def ask_for_root_filename(default=None):
    """ask_for_root_filename: which project to draw, the way C does.

    The C original prompts for the root filename.  This port has to ask
    as well: taking whichever .dat happens to be found first would plot
    data the operator never asked for.  From IDLE there is no command
    line, so the file dialog is offered instead.
    """
    if _in_idle():
        path = pick_dat_file()
        if path:
            if path.lower().endswith(".dat"):
                path = path[:-4]
            return path

    if not _can_type():
        return default

    out("\nEnter Root Filename:   ")
    sys.stdout.flush()

    tries = 0
    while tries < 5:
        tries += 1
        try:
            typed = input()
        except (EOFError, KeyboardInterrupt):
            out("\n")
            return default

        typed = typed.strip().strip('"').strip("'")
        if not typed:
            return default

        if typed.lower().endswith(".dat"):
            typed = typed[:-4]

        if os.path.isfile(typed + ".dat"):
            return typed

        out("\n  No %s.dat was found.  Try again.\n\n" % typed)
        out("Enter Root Filename:   ")
        sys.stdout.flush()

    return default


def open_data_files(argv):
    global dat_file

    if len(argv) > 1:
        title.root = argv[1]
        if title.root.lower().endswith(".dat"):
            title.root = title.root[:-4]
    else:
        title.root = ask_for_root_filename('') or ''

    out("\nOpening files:\n")

    dat_file = open_one_file(title.root, "dat", "r")

    # set the default name of title as root filename
    title.title = title.root


# ======================================================================
# keywords
# ======================================================================

def set_keywords():
    title.keywords[1] = "title"
    title.keywords[2] = "units"
    title.keywords[3] = "unit"
    title.keywords[4] = "rotational symmetry"
    title.keywords[5] = "planar symmetry"
    title.keywords[6] = "with axis"
    title.keywords[7] = "without axis"
    title.keywords[8] = "electrostatic lens"
    title.keywords[9] = "cathode"
    title.keywords[10] = "ion emission"
    title.keywords[11] = "gas ion emission"
    title.keywords[12] = "liquid metal ion emission"
    title.keywords[13] = "magnetic lens"
    title.keywords[14] = "space charge"
    title.keywords[15] = "relativity"
    title.keywords[16] = "energy spread"
    title.keywords[17] = "iccg accuracy"
    title.keywords[18] = "emission edge definition"
    title.keywords[19] = "save trajectories"
    title.keywords[20] = "exit plane"
    title.keywords[21] = "entrance plane"
    title.keywords[22] = "region"
    title.keywords[23] = "temperature"
    title.keywords[24] = "work function"
    title.keywords[25] = "richardson constant"
    title.keywords[26] = "emission ability"
    title.keywords[27] = "mass"
    title.keywords[28] = "charge"
    title.keywords[29] = "heat of evaporation"
    title.keywords[30] = "ionisation potential"
    title.keywords[31] = "ionization potential"
    title.keywords[32] = "lmis coefficient"
    title.keywords[33] = "tip radius"
    title.keywords[34] = "protrusion length"
    title.keywords[35] = "shape factor"
    title.keywords[36] = "emission current"
    title.keywords[37] = "liquid density"
    title.keywords[38] = "surface tension"
    title.keywords[39] = "axial flux densities"
    title.keywords[40] = "position"
    title.keywords[41] = "excitation"
    title.keywords[42] = "rays"
    title.keywords[43] = "cycles"
    title.keywords[44] = "time step factor"
    title.keywords[45] = "convergence"
    title.keywords[46] = "damping"
    title.keywords[47] = "mesh"


def reset_ctest(ctest0, k):
    """reset_ctest: drop a // comment, strip leading blanks, lower case.

    The C routine walks the line with ``isspace`` and stops at the first
    character that is not a space -- which includes the terminating NUL.
    That is why a line holding only blanks (or only a // comment) comes
    out empty, and why the caller skips it.
    """
    chars = list(ctest0)

    for i in range(0, k):
        if _ch(chars, i) == '/' and _ch(chars, i + 1) == '/':
            if i < len(chars):
                chars[i] = '\0'
            for j in range(i + 1, k + 1):
                if j < len(chars):
                    chars[j] = ' '
            break

    # number of spaces at the beginning of the line
    ispace = 0
    for i in range(0, k + 1):
        ispace = i
        if not _ch(chars, i).isspace():
            break

    # remove the leading spaces and change to lower case
    res = []
    for i in range(0, k - ispace + 1):
        res.append(_ch(chars, i + ispace).lower())
    return _cstr(res)


def check_keywords(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keywords[i]
        if ctest.startswith(kw):
            return i
    return 0


def check_spelling_of_keywords():
    line = 0
    icheck = 0

    while True:
        ctest0 = dat_file.fgets(132)
        if ctest0 is None:
            break
        line += 1
        ctest = reset_ctest(ctest0, 132)
        icheck = check_keywords(ctest, 1, 47)

        if len(ctest) == 0:
            continue

        if icheck == 0:
            out("\nWrong spelling of Keyword at Line %d in .dat file\n" % line)
            sys.exit(1)
        elif icheck == 47:
            break

    if icheck != 47:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.rewind()


# ======================================================================
# low level reading
# ======================================================================

def _ch(s, i):
    """line[i] as C sees it: NUL past the end of the string."""
    return s[i] if 0 <= i < len(s) else '\0'


_FLOAT = None


def _scan_double(s, i):
    """sscanf(s+i, "%lg%n"): return (value, chars_consumed) or None.

    Matches the C library: optional whitespace, an optional sign, digits
    with an optional point, and an optional exponent.
    """
    global _FLOAT
    if _FLOAT is None:
        import re
        _FLOAT = re.compile(r'[ \t\n\r\f\v]*([+-]?(?:\d+\.?\d*|\.\d+)'
                            r'(?:[eE][+-]?\d+)?)')
    m = _FLOAT.match(s, i)
    if not m:
        return None
    return float(m.group(1)), m.end() - i


def read_line(unit, value):
    """read_line: parse the next line into value[1..nvalues]."""
    a = unit.fgets(250)
    if a is None:
        a = ''

    nvalues = 0
    nindex = 0

    k = 1
    while k < 250:
        r = _scan_double(a, nindex)
        if r is None:
            break
        v, nc = r
        value[k] = v
        nindex += nc
        nvalues += 1
        k += 1

    return nvalues


def find_line(fp, key_word):
    """find_line: rewind, then find the line starting with key_word.

    Returns (line_number, line, it); line_number is 0 when not found and
    ``it`` is the length of the keyword plus its leading indentation.
    """
    fp.rewind()

    length = len(key_word)
    if length > 30:
        error_message("key word too long")
    it = length

    line_number = 0
    found = False
    line = ''

    while True:
        line = fp.fgets(132)
        if line is None:
            break
        line_number += 1

        ispace = 0
        i = 0
        while i <= 132:
            ispace = i
            if not _ch(line, i).isspace():
                break
            i += 1

        word = []
        for i in range(length):
            word.append(_ch(line, i + ispace).lower())

        if key_word == ''.join(word)[:length]:
            it += ispace
            found = True
            break

    if found:
        return line_number, line, it
    return 0, line, it


def set_array_dimensions():
    value = [0.0] * 250

    line_number, line, it = find_line(dat_file, "mesh")
    if line_number == 0:
        error_message("Keyword <<Mesh>> has not been specified")

    # read maximum mesh line number jmax in z direction
    nvalues = read_line(dat_file, value)
    arrd.jmax = int(value[nvalues])

    # read maximum mesh line number imax in r direction
    while True:
        nvalues = read_line(dat_file, value)
        if nvalues == 0:
            break
        arrd.imax = int(value[1])

    dat_file.rewind()

    # set some relevant array dimensions
    arrd.imm = 2 * arrd.imax - 1     # max mesh point number in r direction
    arrd.jmm = 2 * arrd.jmax - 1     # max mesh point number in z direction
    arrd.ijm = arrd.imax * arrd.jmax     # max total mesh line number
    arrd.ijmm = arrd.imm * arrd.jmm      # max total mesh point number


# ======================================================================
# vector allocation (all 1-based, index 0 unused)
# ======================================================================

def new_int_vector(nl, nh):
    if nl != 0:
        raise ValueError("new_int_vector: only nl=0 supported")
    return [0] * (nh + 1)


def new_double_vector(nl, nh):
    if nl != 0:
        raise ValueError("new_double_vector: only nl=0 supported")
    return [0.0] * (nh + 1)


def delete_int_vector(p, nl):
    pass


def delete_double_vector(p, nl):
    pass


def allocate_memory():
    out("\nAllocating memory for arrays\n")

    mesh.z = new_double_vector(0, arrd.ijm + 1)
    mesh.r = new_double_vector(0, arrd.ijm + 1)
    mesh.rcz = new_double_vector(0, arrd.ijm + 1)
    mesh.rcr = new_double_vector(0, arrd.ijm + 1)

    coor.z = new_double_vector(0, arrd.ijmm + 1)
    coor.r = new_double_vector(0, arrd.ijmm + 1)
    coor.mp = new_int_vector(0, arrd.jmax + 1)
    coor.np = new_int_vector(0, arrd.imax + 1)


# ======================================================================
# Step 1 - reading the data
# ======================================================================

def _find_first_non_blank(line, it):
    """The C loop `for (i1 = it+1; i1 <= length; ++i1) if (!isspace) break;`."""
    length = len(line)
    for i in range(it + 1, length + 1):
        if not _ch(line, i).isspace():
            return i
    return length + 1


def _cstr(chars):
    """Return the C string view of a char list: up to the first NUL."""
    out_chars = []
    for c in chars:
        if c == '\0':
            break
        out_chars.append(c)
    return ''.join(out_chars)


def read_title():
    # The C routine does not clear title.title first: open_data_files has
    # already copied the root filename into it, and that is what stays
    # when the .dat file has no TITLE keyword.

    line_number, line, it = find_line(dat_file, "title")

    if line_number:
        length = len(line)
        i1 = _find_first_non_blank(line, it)

        # title.title[i-i1] = line[i] for i = i1..length, then a newline
        # one past the end.  line[length] is the closing NUL, so the copy
        # itself terminates the string and the extra newline stays hidden.
        # The newline that fgets kept is part of the title, which is why
        # the plot labels end in one.
        chars = []
        for i in range(i1, length + 1):
            chars.append(_ch(line, i))
        chars.append('\n')

        title.title = _cstr(chars)


def read_units():
    param.units = 'm'

    line_number, line, it = find_line(dat_file, "units")
    ifound1 = 0
    if line_number == 0:
        ifound1, line, it = find_line(dat_file, "unit")

    if line_number or ifound1:
        length = len(line)

        i1 = length + 1
        for i in range(it + 1, length + 1):
            i1 = i
            if not _ch(line, i).isspace():
                break
        else:
            i1 = length + 1

        term = []
        for i in range(i1, length + 1):
            term.append(_ch(line, i).lower())
        term = ''.join(term)

        if term[:2] == "mm":
            param.units = 'm'
        elif term[:6] == "micron":
            param.units = 'u'
        else:
            error_message("UNITS can only be specifies as mm or microns")


# ======================================================================
# reading the finite element mesh
# ======================================================================

def read_one_table_data(aux, m, n, unit):
    """read_one_table_data: read one table of mesh coordinates.

    Returns (ncolumn, nrow); ``m`` and ``n`` hold the principal mesh line
    numbers, ``aux`` the coordinates converted to metres.
    """
    value = new_double_vector(0, arrd.jmax + 1)

    # read mesh line numbers in z direction
    # (nvalues = number of columns of data)
    nvalues = read_line(unit, value)

    if nvalues < 2:
        error_message("Too few principal mesh lines in z direction")
    if nvalues > arrd.jmax:
        error_message("Too many principal mesh lines in z direction")

    ncolumn = nvalues
    for j in range(1, ncolumn + 1):
        m[j] = int(value[j])

    # read n[] = principal mesh line numbers in the r direction
    #      nrow = number of rows in mesh data table
    #      aux[] = coordinates at principal mesh points
    nrow = 0

    while True:
        nvalues = read_line(unit, value)
        if nvalues == 0:
            break

        if nvalues != ncolumn + 1:
            error_message("Wrong number of coordinates in data table")

        nrow += 1
        if nrow > arrd.imax:
            error_message("Too many rows of coordinates in data table")

        n[nrow] = int(value[1])

        # coords converted to metres
        for j in range(1, ncolumn + 1):
            if param.units == 'u':
                aux[(j - 1) * arrd.imax + nrow] = 1.e-6 * value[j + 1]
            else:
                aux[(j - 1) * arrd.imax + nrow] = 1.e-3 * value[j + 1]

    delete_double_vector(value, 0)

    return ncolumn, nrow


def check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2):
    """check_principal_mesh_numbers: the two tables must agree exactly."""
    if ncolumn2 != ncolumn:
        error_message("different column numbers in two input data tables")

    if nrow2 != nrow:
        error_message("different row numbers in two input data tables")

    for i in range(1, ncolumn + 1):
        if m2[i] != m[i]:
            error_message("different principal mesh numbers in two input "
                          "data tables")

    for i in range(1, nrow + 1):
        if n2[i] != n[i]:
            error_message("different principal mesh numbers in two input "
                          "data tables")


def read_mesh_data():
    m = new_int_vector(0, arrd.jmax + 1)
    n = new_int_vector(0, arrd.imax + 1)

    # find a line starting with "mesh"
    line_number, line, it = find_line(dat_file, "mesh")
    if line_number == 0:
        error_message("cannot find MESH as the beginning of FE mesh tables")

    # read mesh.z[] = z-coordinates at principal mesh points
    mcolumn, mrow = read_one_table_data(mesh.z, coor.mp, coor.np, dat_file)

    # read mesh.r[] = r-coordinates at principal mesh points
    ncolumn, nrow = read_one_table_data(mesh.r, m, n, dat_file)

    check_principal_mesh_numbers(coor.mp, coor.np, m, n,
                                 mcolumn, mrow, ncolumn, nrow)

    # read mesh.rcz[] = radii of curvature in z at principal mesh points
    ncolumn, nrow = read_one_table_data(mesh.rcz, m, n, dat_file)

    check_principal_mesh_numbers(coor.mp, coor.np, m, n,
                                 mcolumn, mrow, ncolumn, nrow)

    # read mesh.rcr[] = radii of curvature in r at principal mesh points
    ncolumn, nrow = read_one_table_data(mesh.rcr, m, n, dat_file)

    check_principal_mesh_numbers(coor.mp, coor.np, m, n,
                                 mcolumn, mrow, ncolumn, nrow)

    coor.jcolumn = ncolumn
    coor.irow = nrow

    # check and reset values of mesh.z and mesh.r near the axis,
    # when rcz near the axis != 0
    for j in range(1, ncolumn + 1):
        iaxis = (j - 1) * arrd.imax + nrow
        rc = mesh.rcz[iaxis - 1]          # radius of curvature
        if rc != 0.0:
            if j == 1:
                zc0 = mesh.z[iaxis] - rc  # z position of curvature centre
            signrc = 1.0 if rc > 0.0 else -1.0

            # reset z and r coordinates on one principal line above the
            # axis to make sure this point is exactly on the circle
            zc = mesh.z[iaxis] - rc       # z position of curvature centre

            if abs(zc - zc0) < 0.05 * abs(rc):
                if mesh.r[iaxis - 1] > abs(rc):
                    mesh.r[iaxis - 1] = abs(rc)
                mesh.z[iaxis - 1] = (zc0 + csqrt(rc * rc
                                                 - mesh.r[iaxis - 1]
                                                 * mesh.r[iaxis - 1])
                                     * signrc)

    # set number of finite elements in z and r directions
    coor.il = n[nrow] - 1
    coor.jl = m[ncolumn] - 1

    if coor.il > arrd.imax:
        error_message("Too many mesh lines in r direction")
    if coor.jl > arrd.jmax:
        error_message("Too many mesh lines in z direction")

    # set number of mesh points in z and r directions
    coor.ip = 2 * coor.il + 1
    coor.jp = 2 * coor.jl + 1

    # set z and r coordinates for each principal block of the mesh
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_z_and_r_coordinates(coor.mp, coor.np, i, j, nrow)

    # compact coordinate values in z[] and r[]
    compact_coordinate_values(coor.z, coor.ip, coor.jp)
    compact_coordinate_values(coor.r, coor.ip, coor.jp)

    # set r coordinates at the axis exactly to zero
    ipjp = coor.ip * coor.jp
    i = coor.ip
    while i <= ipjp:
        coor.r[i] = 0.0
        i += coor.ip

    delete_int_vector(m, 0)
    delete_int_vector(n, 0)


def set_z_and_r_coordinates(m, n, i, j, nrow):
    """set_z_and_r_coordinates: one principal block of the mesh."""

    # set mesh point numbers (ia, ib, ja, jb) on four edges of the block
    ia = 2 * n[i - 1] - 1        # mesh point number i on upper edge
    ib = 2 * n[i] - 1            # mesh point number i on lower edge
    ja = 2 * m[j - 1] - 1        # mesh point number j on  left edge
    jb = 2 * m[j] - 1            # mesh point number j on right edge

    # if the radii of curvature near the axis are both positive and
    # concentric, set the factor ax for exponential interpolation
    iaxis = (j - 2) * arrd.imax + nrow
    rc1 = mesh.rcz[iaxis - 1]
    rc2 = mesh.rcz[arrd.imax + iaxis - 1]
    fjba = 1.0 / float(jb - ja)
    ax = 0.0
    if rc1 > 0.0 and rc2 > 0.0:
        z10 = mesh.z[iaxis] - rc1
        z20 = mesh.z[arrd.imax + iaxis] - rc2
        if abs(z10 - z20) < 0.001 * rc2:
            ax = math.pow((rc2 / rc1), fjba)

    # set z and r coordinates at four vertices of the block
    iaa = (j - 2) * arrd.imax + i - 1   # upper left vertex
    iba = (j - 2) * arrd.imax + i       # lower left vertex
    iab = (j - 1) * arrd.imax + i - 1   # upper right vertex
    ibb = (j - 1) * arrd.imax + i       # lower right vertex

    zaa = mesh.z[iaa]
    zba = mesh.z[iba]
    zab = mesh.z[iab]
    zbb = mesh.z[ibb]

    raa = mesh.r[iaa]
    rba = mesh.r[iba]
    rab = mesh.r[iab]
    rbb = mesh.r[ibb]

    # set radii of curvature at four sides of the block
    rcl = mesh.rcz[iaa]      # radius of curvature on  left edge
    rcr = mesh.rcz[iab]      # radius of curvature on right edge

    rct = mesh.rcr[iaa]      # radius of curvature on upper edge
    rcb = mesh.rcr[iba]      # radius of curvature on lower edge

    # set z and r coordinates of mesh points in the block
    # using Coons patch
    set_mesh_point_coordinates(coor.z, coor.r, zba, rba, zaa, raa,
                               zbb, rbb, zab, rab, rcl, rcr, rct, rcb,
                               rc1, rc2, ax, ja, jb, ia, ib)


def set_mesh_point_coordinates(z, r, za, ra, zb, rb, zc, rc, zd, rd,
                               rcl, rcr, rct, rcb, rc1, rc2, ax,
                               ja, jb, ia, ib):
    """set_mesh_point_coordinates: Coons patch inside one block.

    a, b, c, d are lower-left, upper-left, lower-right and upper-right
    vertices respectively.  rcl, rcr, rct, rcb are radii of curvature for
    the left, right, upper and lower boundaries.  rc1, rc2 are the radii
    of curvature near the axis, and ax the exponential factor.
    """
    fjba = float(jb - ja)
    fiba = float(ib - ia)

    # p1(t), p2(t), p3(t), p4(t) (t = 0-1) are Coons patch functions
    # p10, p11, p30, p31 are the values at four vertices
    p1x0, p1y0 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 0.0, -1.0)
    p1x1, p1y1 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 1.0, -1.0)
    p3x0, p3y0 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 0.0, -1.0)
    p3x1, p3y1 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 1.0, -1.0)

    rc21 = rc2 - rc1

    for j in range(ja, jb + 1):
        if ax == 0.0:
            u = float(j - ja) / fjba
        else:
            if (j - ja) == 2 * ((j - ja) // 2):
                rx = rc1 * math.pow(ax, float(j - ja))
            else:
                rx = 0.5 * rc1 * (math.pow(ax, float(j - ja - 1))
                                  + math.pow(ax, float(j - ja + 1)))
            u = (rx - rc1) / rc21

        p1x, p1y = straight_line_or_circle_arc(za, ra, zc, rc, rcb, u, -1.0)
        p3x, p3y = straight_line_or_circle_arc(zb, rb, zd, rd, rct, u, -1.0)

        for i in range(ia, ib + 1):
            v = 1.0 - float(i - ia) / fiba
            p2x, p2y = straight_line_or_circle_arc(za, ra, zb, rb, rcl,
                                                   v, 1.0)
            p4x, p4y = straight_line_or_circle_arc(zc, rc, zd, rd, rcr,
                                                   v, 1.0)

            z[(j - 1) * arrd.imm + i] = (
                (1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                - (1.0 - u) * (1.0 - v) * p1x0 - u * (1 - v) * p1x1
                - (1.0 - u) * v * p3x0 - u * v * p3x1)
            r[(j - 1) * arrd.imm + i] = (
                (1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                - (1.0 - u) * (1.0 - v) * p1y0 - u * (1 - v) * p1y1
                - (1.0 - u) * v * p3y0 - u * v * p3y1)


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    """straight_line_or_circle_arc: the point at parameter t.

    Returns (px, py).  A straight line when rc == 0, otherwise the arc of
    that radius through the two points.
    """
    param.pi = 4.0 * math.atan(1.0)

    # for the straight line (rc == 0)
    if rc == 0.0:
        px = x1 + (x2 - x1) * t
        py = y1 + (y2 - y1) * t
        return px, py

    # for the circle arc (rc != 0)
    signrc = 1.0 if rc > 0.0 else -1.0
    xm = 0.5 * (x1 + x2)
    ym = 0.5 * (y1 + y2)
    dx = x2 - x1
    dy = y2 - y1
    ds = math.sqrt(dx * dx + dy * dy)
    s0 = rc * rc - 0.25 * ds * ds
    if s0 < 0.0:
        error_message("Radius of curvature too small")
    else:
        s0 = math.sqrt(s0)
    xc = xm - signrc * slt * s0 * dy / ds  # z position of curvature centre
    yc = ym + signrc * slt * s0 * dx / ds  # r position of curvature centre
    theta1 = arctan2(y1 - yc, x1 - xc)     # angle with z-axis at one end
    theta2 = arctan2(y2 - yc, x2 - xc)     # angle with z-axis at other end

    if abs(theta2 - theta1) > 1.01 * param.pi:
        if theta1 < 0.0:
            theta1 += 2. * param.pi
        if theta2 < 0.0:
            theta2 += 2. * param.pi
    elif abs(theta2 - theta1) >= 0.99 * param.pi:
        if slt > 0.0:
            if rc > 0.0 and theta1 > 0.0:
                theta1 -= 2.0 * param.pi
            if rc < 0.0 and theta1 < 0.0:
                theta1 += 2.0 * param.pi
        if slt < 0.0:
            if rc > 0.0 and theta1 < 0.0:
                theta1 += 2.0 * param.pi
            if rc < 0.0 and theta1 > 0.0:
                theta1 -= 2.0 * param.pi

    theta = theta1 + (theta2 - theta1) * t
    px = xc + abs(rc) * math.cos(theta)
    py = yc + abs(rc) * math.sin(theta)
    return px, py


def arctan2(y, x):
    if y == 0.0 and x == 0.0:
        t = 0.0
    elif y == 0.0:
        t = 0.0 if x > 0.0 else param.pi
    else:
        t = math.atan2(y, x)
    return t


def compact_coordinate_values(z, ip, jp):
    """compact_coordinate_values: z[imm*jmm] -> z[ip*jp]."""
    k = 0
    for j in range(1, jp + 1):
        l = (j - 1) * arrd.imm
        for i in range(1, ip + 1):
            l += 1
            k += 1
            z[k] = z[l]


# ======================================================================
# plotting the mesh layout
# ======================================================================

def plot_mesh_layout():
    read_plot_data()

    initialise_graphics()

    plot_finite_element_mesh()

    plot_electrodes_and_dielectrics()

    write_scale_value()

    write_title()

    em.emfin()


# ----------------------------------------------------------------------
# the operator's plot settings
# ----------------------------------------------------------------------

_interactive = True
_answers = None


def set_interactive(flag):
    global _interactive
    _interactive = flag


def set_answers(answers):
    """Answer the plot questions from a list instead of the keyboard."""
    global _answers
    _answers = list(answers) if answers else None


def _next_answer():
    if not _answers:
        return None
    return _answers.pop(0)


def _fmt_g(x):
    """C's %lg: six significant digits, trailing zeros dropped."""
    return '%g' % float(x)


def getline(maxlen):
    """getline: one line from the keyboard, or None at end of input.

    The C routine returns 0 when fgets hits end of file, and its caller
    then computes ``0 - 1``, which tests as non-zero and sends it back to
    sscanf() on a stale buffer.  Nothing is left to read at that point, so
    returning None lets the callers keep the default answer instead of
    spinning forever.
    """
    line = sys.stdin.readline()
    if line == '':
        return None
    if len(line) > maxlen - 1:
        line = line[:maxlen - 1]
    return line


def read_key(old_value):
    """read_key: the first letter typed, or old_value for an empty line.

    ``old_value`` is a one-character string; the C routine takes and
    returns the ASCII code, but every comparison is against a character
    constant, so characters are used here.
    """
    answer = _next_answer()
    if answer is not None:
        if answer == '':
            return old_value
        return answer[0].lower()

    if not _interactive:
        return old_value

    out("Enter a letter or press ENTER to accept %s:  " % old_value)
    sys.stdout.flush()

    line = getline(100)

    # C compares strlen(line)-1 with zero: an empty line keeps the default
    if line is None or len(line) - 1 == 0:
        return old_value
    return line[0].lower()


def get_double(old_value):
    """get_double: a number from the keyboard, or old_value for ENTER."""
    answer = _next_answer()
    if answer is not None:
        if answer == '':
            return old_value
        r = _scan_double(str(answer), 0)
        return old_value if r is None else r[0]

    if not _interactive:
        return old_value

    i = 0
    while True:
        out("Enter a number or press ENTER to accept %s:  "
            % _fmt_g(old_value))
        sys.stdout.flush()

        line = getline(100)

        # an empty line, or nothing left to read, accepts the default
        if line is None or len(line) - 1 == 0:
            return old_value

        r = _scan_double(line, 0)
        if r is not None:
            return r[0]

        i += 1
        if i > 4:
            out("\n\nERROR: expecting a double number as input, "
                "try again\n\n")
            i = 0


def read_plot_data():
    # set recommended values of centre coordinates and scale
    zc, rc, scale0 = set_recommended_value()

    # read coordinates at centre of plot
    if param.units == 'u':
        out("\nEnter z-coordinate of centre of plot (in microns):\n")
        plot.zcen = 1.e-6 * get_double(1.e6 * zc)

        out("\nEnter r-coordinate of centre of plot (in microns):\n")
        plot.rcen = 1.e-6 * get_double(1.e6 * rc)
    else:
        out("\nEnter z-coordinate of centre of plot (in mm):\n")
        plot.zcen = 1.e-3 * get_double(1.e3 * zc)

        out("\nEnter r-coordinate of centre of plot (in mm):\n")
        plot.rcen = 1.e-3 * get_double(1.e3 * rc)

    # read scale value
    out("\nEnter plot scale:\n")
    plot.scale = get_double(scale0)

    # read mesh type (fine mesh or coarse mesh)
    out("\nEnter F for plotting fine mesh, C for plotting coarse mesh:\n")
    while True:
        key = read_key('f')
        if key == 'f':
            plot.imesh = 1
        if key == 'c':
            plot.imesh = 2
        if key in ('f', 'c'):
            break

    # read plot types (graphics terminal or pen plotter)
    out("\nDo you require screen output ? (y/n)\n")
    while True:
        key = read_key('y')
        if key == 'y':
            plot.igt = 1
        if key == 'n':
            plot.igt = 0
        if key in ('n', 'y'):
            break

    out("\nDo you require plotter output ? "
        "(h = HPGL, p = PostScript or n = None)\n")
    while True:
        plot.ihp = 0
        plot.ips = 0
        key = read_key('n')
        if key in ('y', 'h'):
            plot.ihp = 1
        if key == 'p':
            plot.ips = 1
        if key in ('n', 'y', 'h', 'p'):
            break


def set_recommended_value():
    """set_recommended_value: (zc, rc, scale0) for the whole mesh."""

    # get the minimum and maximum values of z and r
    zmin = coor.z[1]
    zmax = coor.z[1]
    rmin = coor.r[1]
    rmax = coor.r[1]

    for i in range(1, coor.ip * coor.jp + 1):
        if zmin > coor.z[i]:
            zmin = coor.z[i]
        if zmax < coor.z[i]:
            zmax = coor.z[i]
        if rmin > coor.r[i]:
            rmin = coor.r[i]
        if rmax < coor.r[i]:
            rmax = coor.r[i]

    # set centre coordinate zc and rc
    zc = 0.5 * (zmin + zmax)
    rc = 0.5 * (rmin + rmax)

    # set scale value scale0
    width = 0.24
    height = 0.18

    zscale = 0.8 * width / (zmax - zmin)
    rscale = 0.8 * height / (rmax - rmin)

    scale = zscale if zscale < rscale else rscale

    scale = round_scale(scale)

    return zc, rc, scale


def round_scale(scale):
    """round_scale: snap a scale factor to a round number."""
    test = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0,
            6.0, 7.0, 8.0, 9.0, 10.0]
    i = 0

    scale = abs(scale)

    c = scale

    while c > 10.0:
        c /= 10.0
    while c < 1.0:
        c *= 10.0

    while c > test[i + 1]:
        i += 1

    factor = test[i] / c

    scale *= factor
    return scale


# ----------------------------------------------------------------------
# drawing primitives
# ----------------------------------------------------------------------

def initialise_graphics():
    """initialise_graphics: set up the plotter window and draw the box."""

    # initialize graphics hardware
    plot.width, plot.height = em.eminit(plot.igt, plot.ihp, plot.ips)

    # set coordinates of plotter window
    wscale = plot.width / plot.scale
    hscale = plot.height / plot.scale
    plot.zmin = plot.zcen - 0.5 * wscale
    plot.zmax = plot.zcen + 0.5 * wscale
    plot.rmin = plot.rcen - 0.5 * hscale
    plot.rmax = plot.rcen + 0.5 * hscale

    # set plot boundary parameter
    boun.ya = plot.rmin + 0.075 * hscale
    boun.yb = plot.rmax - 0.075 * hscale

    # set plotter window
    em.emwind(plot.zmin, plot.zmax, plot.rmin, plot.rmax)

    # draw box around plot
    em.empen(BLACK)
    plot_box(plot.zmin, plot.zmax, plot.rmin, plot.rmax)


def plot_box(xmin, xmax, ymin, ymax):
    """plot_box: the frame around the plot."""
    em.emmove(xmin, ymin)
    em.emdraw(xmax, ymin)
    em.emdraw(xmax, ymax)
    em.emdraw(xmin, ymax)
    em.emdraw(xmin, ymin)


def plot_finite_element_mesh():
    """plot_finite_element_mesh: draw the whole finite element mesh."""

    em.empen(CYAN)
    if plot.imesh == 1:
        plot_mesh_lines(1, coor.jp, 1, coor.ip)
    else:
        for n in range(1, coor.irow + 1):
            i = 2 * coor.np[n] - 1
            plot_mesh_lines(1, coor.jp, i, i)

        for m in range(1, coor.jcolumn + 1):
            j = 2 * coor.mp[m] - 1
            plot_mesh_lines(j, j, 1, coor.ip)


def plot_mesh_lines(ja, jb, ia, ib):
    """plot_mesh_lines: draw the mesh lines inside one block."""
    kmax = arrd.imm if arrd.imm > arrd.jmm else arrd.jmm

    x = new_double_vector(0, kmax + 1)
    y = new_double_vector(0, kmax + 1)

    # loop in the z direction and plot the vertical lines
    for j in range(ja, jb + 1):
        m = (j - 1) * coor.ip
        for i in range(ia, ib + 1):
            x[i] = coor.z[m + i]
            y[i] = coor.r[m + i]
        plot_line(x, y, ia, ib)

    # loop in the r direction and plot the horizontal lines
    for i in range(ia, ib + 1):
        for j in range(ja, jb + 1):
            m = (j - 1) * coor.ip + i
            x[j] = coor.z[m]
            y[j] = coor.r[m]
        plot_line(x, y, ja, jb)

    delete_double_vector(x, 0)
    delete_double_vector(y, 0)


def plot_line(x, y, n1, n2):
    """plot_line: draw one polyline, clipped to the plot boundary."""

    em.emmove(x[n1], y[n1])

    for n in range(n1 + 1, n2 + 1):
        if y[n] < boun.ya:
            if y[n - 1] >= boun.ya:
                yp = boun.ya
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) \
                    / (y[n] - y[n - 1])
                em.emdraw(xp, yp)
        elif y[n] > boun.yb:
            if y[n - 1] <= boun.yb:
                yp = boun.yb
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) \
                    / (y[n] - y[n - 1])
                em.emdraw(xp, yp)
        else:
            if y[n - 1] < boun.ya:
                yp = boun.ya
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) \
                    / (y[n] - y[n - 1])
                em.emmove(xp, yp)
            elif y[n - 1] > boun.yb:
                yp = boun.yb
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) \
                    / (y[n] - y[n - 1])
                em.emmove(xp, yp)
            else:
                em.emdraw(x[n], y[n])


def plot_electrodes_and_dielectrics():
    """plot_electrodes_and_dielectrics: draw electrodes and dielectrics."""
    value = [0.0] * 50
    ne = 0
    nd = 0

    # read positions of electrodes and dielectrics
    while True:
        nvalues = read_line(dat_file, value)

        if nvalues != 0:
            ne += 1
            ja = int(value[1])
            jb = int(value[2])
            ia = int(value[3])
            ib = int(value[4])
            if ne <= MMAX:
                plot.jae[ne] = ja + ja - 1
                plot.jbe[ne] = jb + jb - 1
                plot.iae[ne] = ia + ia - 1
                plot.ibe[ne] = ib + ib - 1
            else:
                error_message("Too many electrode blocks")
        else:
            break

    while True:
        nvalues = read_line(dat_file, value)

        if nvalues != 0:
            nd += 1
            ja = int(value[1])
            jb = int(value[2])
            ia = int(value[3])
            ib = int(value[4])
            if nd <= MMAX:
                plot.jad[nd] = ja + ja - 1
                plot.jbd[nd] = jb + jb - 1
                plot.iad[nd] = ia + ia - 1
                plot.ibd[nd] = ib + ib - 1
            else:
                error_message("Too many dieletric blocks")
        else:
            break

    # plot dielectrics
    em.empen(THICK_RED)

    for n in range(1, nd + 1):
        plot_mesh_lines(plot.jad[n], plot.jad[n], plot.iad[n], plot.ibd[n])
        plot_mesh_lines(plot.jad[n], plot.jbd[n], plot.ibd[n], plot.ibd[n])
        plot_mesh_lines(plot.jbd[n], plot.jbd[n], plot.iad[n], plot.ibd[n])
        plot_mesh_lines(plot.jad[n], plot.jbd[n], plot.iad[n], plot.iad[n])

    # plot electrodes
    em.empen(THICK_BLACK)

    for n in range(1, ne + 1):
        plot_mesh_lines(plot.jae[n], plot.jae[n], plot.iae[n], plot.ibe[n])
        plot_mesh_lines(plot.jae[n], plot.jbe[n], plot.ibe[n], plot.ibe[n])
        plot_mesh_lines(plot.jbe[n], plot.jbe[n], plot.iae[n], plot.ibe[n])
        plot_mesh_lines(plot.jae[n], plot.jbe[n], plot.iae[n], plot.iae[n])


def write_scale_value():
    """write_scale_value: the scale bar and its label."""

    # set the coordinates for the scale bar
    swidth = 0.2
    svalue0 = 1000. * swidth * plot.width / plot.scale
    svalue = real_close_to_a_factor_of_integer(svalue0)
    swidth = svalue * plot.scale / (1000. * plot.width)

    wscale = plot.width / plot.scale
    hscale = plot.height / plot.scale
    x1 = plot.zcen + 0.5 * swidth * wscale
    x2 = plot.zcen - 0.5 * swidth * wscale
    y1 = plot.rmin + 0.01 * hscale
    y2 = plot.rmin + 0.03 * hscale

    # plot scale bar
    em.empen(BLACK)
    em.emmove(x1, y2)
    em.emdraw(x1, y1)
    em.emdraw(x2, y1)
    em.emdraw(x2, y2)

    # set scale value in a string c
    if param.units == 'u':
        svalue = 1.e6 * swidth * plot.width / plot.scale
        c = "%8.3f um" % svalue
    else:
        svalue = 1.e3 * swidth * plot.width / plot.scale
        c = "%8.3f mm" % svalue

    # plot scale value
    icol = 41 - len(c) // 2
    irow = 2

    em.emtext(icol, irow, c)


def real_close_to_a_factor_of_integer(x):
    """real_close_to_a_factor_of_integer: a round value near x."""

    # check if x is in the range between 1 and 10
    x0 = x
    s = 1.0
    while True:
        if 1.0 <= x0 <= 10.0:
            break
        if x0 < 1.0:
            x0 = 10.0 * x0
            s = 0.1 * s

        if x0 > 10.0:
            x0 = 0.1 * x0
            s = 10.0 * s

    lx = int(x0)
    xl = float(lx)

    if x0 <= xl + 0.25:
        value = xl * s
    elif x0 < xl + 0.75:
        value = (xl + 0.5) * s
    else:
        value = (xl + 1.0) * s

    return value


def write_title():
    """write_title: the title along the bottom of the plot."""
    em.empen(BLACK)

    # calculate starting position for writing out title
    icol = 41 - len(title.title) // 2
    irow = 39

    # write title on plot
    em.emtext(icol, irow, title.title)


# ======================================================================
# heading
# ======================================================================

def display_heading():
    out("\n\n")

    out("     ******************************************************************\n")
    out("     *                                                                *\n")
    out("     *                          SOURCE V1.5                           *\n")
    out("     *                                                                *\n")
    out("     * Electron and Ion Source Design Software Using Second-Order FEM *\n")
    out("     *                                                                *\n")
    out("     * Copyright (C) Munro's Electron Beam Software Ltd February 1999 *\n")
    out("     *                                                                *\n")
    out("     ******************************************************************\n")

    out("\n\n")

    out("         Program SOURCEM   For Plotting Finite Element Mesh Layout\n")
    out("         ---------------   ---------------------------------------\n")
    out("                           of Electron or Ion Sources\n")
    out("                           --------------------------\n")

    out("\n\n")


# ======================================================================
# drawing log
# ======================================================================

def write_plot_log(path):
    """Write the recorded primitives, one per line, as the stub does."""
    with open(path, "w", newline='\n') as f:
        for line in em.log:
            f.write(line + "\n")


# ======================================================================
# main program
# ======================================================================

def main(argv=None):
    if argv is None:
        argv = sys.argv

    display_heading()

    open_data_files(argv)

    set_keywords()

    check_spelling_of_keywords()

    set_array_dimensions()

    allocate_memory()

    read_title()

    read_units()

    read_mesh_data()

    plot_mesh_layout()

    # The C build's recording stub writes its log to $PLOT_LOG; doing the
    # same here lets the two drawings be compared line for line.
    log_path = os.environ.get("PLOT_LOG")
    if log_path:
        write_plot_log(log_path)

    return 0


if __name__ == "__main__":
    sys.exit(main())
