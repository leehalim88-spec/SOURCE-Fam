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

                             Program SOURCEB

              for computing and plotting the brightness function
                           versus beam half angles

   The main parameters are defined as follows:

   NMAX  = maximum permitted number of trajectories
   MMAX  = number of intervals + 1

======================================================================

Python port of SOURCEB.cpp.

The original links against ``plot.h``, the MEBS X11 / pen-plotter
graphics library, and draws through these primitives:

    eminit, emwind, empen, emmove, emdraw, emtext, emfin

That library cannot run in a headless environment, so it is replaced here
by :class:`Recorder`, which emits exactly the same primitive calls in the
same order, and turns every call into a drawing op for the plotting
window.  Because the recorder records rather than rasterises, the port is
verified bit-for-bit against a C build linked to a recording stub: both
write the same ``plot.log``, and both write the same ``.bri`` table.

What the program does
---------------------
SOURCEB reads the optical properties that SOURCEA wrote into
``<root>.opt``, together with ``<root>.dat`` and ``<root>.par``, and

  * fits the aberration coefficient that the exit slopes imply,
  * integrates the current contained in each trajectory,
  * composes a table of brightness against beam half angle, taking the
    spherical and chromatic discs into account, and
  * plots brightness against beam half angle.

Inputs and output
-----------------
    <root>.dat   input data        (required)
    <root>.par   potentials        (required, written by SOURCEV)
    <root>.opt   optical properties(required, written by SOURCEA)
    <root>.bri   brightness table  (written)

The .par file holds the cathode temperature and the energy spread that are
needed here, which is why it is required even though SOURCEB does not use
the potentials themselves.

Usage
-----
    python3 SOURCEB.py                             # bundled example
    python3 SOURCEB.py examples/example1           # a named project
    python3 SOURCEB.py examples/example1 --scene out.json
    python3 SOURCEB.py --list                      # what can be plotted
    python3 SOURCEB.py --help                      # full help

The remaining arguments replace the interactive prompts of the original
(maximum angle, table increment, plot ranges, output device); with none of
them the recommended values are accepted, which is what pressing ENTER at
every prompt does.
"""

import atexit
import base64
import json
import math
import os
import re
import shutil
import struct
import sys
import tempfile
import zlib


# ----------------------------------------------------------------------
# the original's compile-time limits
# ----------------------------------------------------------------------

NMAX = 4001     # maximum permitted number of trajectories
MMAX = 2001     # number of intervals + 1


# ----------------------------------------------------------------------
# global structures (same fields, same meaning, as the C structs)
# ----------------------------------------------------------------------

class TitleData:
    def __init__(self):
        self.title = ""                 # char title[133]
        self.keywords = [""] * 48       # char keywords[48][26]


class SourceParameters:
    def __init__(self):
        self.va = self.tc = self.dv = self.dcr = self.zcr = 0.0
        self.cs3 = self.cs5 = self.cc0 = self.cc1 = self.csa = 0.0
        self.zc = self.rc = self.cj = None
        self.zx = self.sx = self.slg = self.slx = None
        self.cisa = self.alpha = None
        self.lt0 = 0
        self.sym = 1
        self.lmis = 'n'
        self.units = 'm'
        self.root = ""


class TableValues:
    def __init__(self):
        self.alref = 0.0
        self.alpha = self.cisa = self.beta = None
        self.alphai = self.betai = None
        self.lt = 0


class PlotParameters:
    def __init__(self):
        self.width = self.height = 0.0
        self.zcen = self.rcen = 0.0
        self.zscale = self.rscale = 0.0
        self.zmin = self.zmax = self.rmin = self.rmax = 0.0
        self.xmin = self.xmax = self.ymin = self.ymax = 0.0
        self.intz = self.intr = 0
        self.igt = 1
        self.ihp = 0
        self.ips = 0


class BoundaryParameters:
    def __init__(self):
        self.ya = 0.0
        self.yb = 0.0


title = TitleData()
param = SourceParameters()
table = TableValues()
plot = PlotParameters()
boun = BoundaryParameters()

# file handles
dat_file = None
par_file = None
opt_file = None
bri_file = None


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

COLOR_NAMES = {
    BLACK: "black", RED: "red", GREEN: "green", BLUE: "blue",
    CYAN: "cyan", MAGENTA: "magenta", YELLOW: "yellow", WHITE: "white",
    THICK_BLACK: "black", THICK_RED: "red", THICK_GREEN: "green",
    THICK_BLUE: "blue", THICK_CYAN: "cyan", THICK_MAGENTA: "magenta",
    THICK_YELLOW: "yellow",
}

# The window cannot ask an X11 or plotter library for ink, so the pens are
# spelled out: the colour, and how heavily it is drawn.
PEN_STYLE = {
    BLACK:         ("#111111", 1.2),
    RED:           ("#d21f1f", 1.2),
    GREEN:         ("#0a9e2e", 1.2),
    BLUE:          ("#1b45d8", 1.2),
    CYAN:          ("#0aa6b8", 1.2),
    MAGENTA:       ("#b8149e", 1.2),
    YELLOW:        ("#c9a300", 1.2),
    WHITE:         ("#8a8a8a", 1.2),
    THICK_BLACK:   ("#111111", 2.4),
    THICK_RED:     ("#d21f1f", 2.4),
    THICK_GREEN:   ("#0a9e2e", 2.4),
    THICK_BLUE:    ("#1b45d8", 2.4),
    THICK_CYAN:    ("#0aa6b8", 2.4),
    THICK_MAGENTA: ("#b8149e", 2.4),
    THICK_YELLOW:  ("#c9a300", 2.4),
}

# emtext() places a string on a character grid rather than at a point, so
# the drawing is replayed against the same 80 x 40 grid the C library uses.
COLS = 80
ROWS = 40

# eminit() page fractions.  The real plot.h derives these from the graphical
# terminal or plotter; the window uses a fixed 4:3 page so the numbers are
# reproducible.
PAGE_WIDTH = 0.24
PAGE_HEIGHT = 0.18


class Recorder:
    """Replacement for plot.h.

    Records every drawing primitive in call order.  ``log`` holds the text
    form (identical to the C recording stub) and ``ops`` holds the
    structured form consumed by the plotting window.
    """

    def __init__(self):
        self.log = []
        self.ops = []
        self.pen = BLACK
        self.window = None
        self.init_done = False

    # -- text form --------------------------------------------------

    def _w(self, s):
        self.log.append(s)

    # -- primitives -------------------------------------------------

    def eminit(self, igt, ihp, ips):
        """eminit: return the page fractions the C library writes back."""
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
        self.ops.append({"op": "pen",
                         "color": COLOR_NAMES.get(colour, "black"),
                         "pen": colour})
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

    # -- export -----------------------------------------------------

    def scene(self, meta):
        return {
            "meta": meta,
            "page": {"width": PAGE_WIDTH, "height": PAGE_HEIGHT},
            "window": self.window,
            "ops": self.ops,
        }


em = Recorder()


# ----------------------------------------------------------------------
# console output
#
# The C original talks to the operator on stdout.  Everything printed is
# also kept in ``console`` so the window can show the session transcript
# beside the drawing.
# ----------------------------------------------------------------------

console = []


def say(s=""):
    console.append(s)
    sys.stdout.write(s + "\n")


class SourceError(Exception):
    """Raised where the C original calls exit(1)."""

    def __init__(self, message, reported=False):
        Exception.__init__(self, message)
        self.reported = reported


def error_message(s):
    sys.stdout.write("\nError - ")
    sys.stdout.write(s)
    sys.stdout.write("\n")
    raise SourceError(s, reported=True)


# ----------------------------------------------------------------------
# reading text files
#
# Two C idioms have no direct Python equivalent and both matter for the
# numbers that come out:
#
#   sscanf(a+nindex, "%lg%n", &value[k], &nc)
#       parses a number from a *position* in the line and reports where it
#       stopped, so it neither splits on whitespace nor stops at the first
#       non-number.  ``parse_numbers`` reproduces that.
#
#   fgets(line)
#       keeps the newline, and several readers measure strlen(line) or use
#       line[11] / line+36.  ``TextFile.readline`` therefore keeps the
#       line terminator.
# ----------------------------------------------------------------------

class TextFile:
    """A text file that behaves like a C FILE * for line input."""

    def __init__(self, fh, name):
        self.fh = fh
        self.name = name
        self.line_number = 0

    def readline(self):
        """fgets: one line including its terminator, or '' at end of file."""
        if self.fh is None:
            return ''
        line = self.fh.readline()
        if line == '':
            return ''
        self.line_number += 1
        return line

    def write(self, s):
        self.fh.write(s)

    def rewind(self):
        if self.fh is not None:
            self.fh.seek(0)
        self.line_number = 0

    def close(self):
        if self.fh is not None:
            self.fh.close()

    def __getattr__(self, name):
        return getattr(self.fh, name)


_NUMBER_RE = re.compile(
    r'[+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?|inf|nan)',
    re.IGNORECASE)


def parse_numbers(s, start=0):
    """sscanf(s+start, "%lg%n") in a loop: the numbers from a position on."""
    out = []
    i = start
    n = len(s)
    while i < n:
        while i < n and s[i].isspace():
            i += 1
        if i >= n:
            break
        m = _NUMBER_RE.match(s, i)
        if m is None:
            break
        out.append(float(m.group(0)))
        i = m.end()
    return out


# set when read_line() reached the end of the file, so a caller that
# loops until it sees a particular number of values cannot spin for ever.
_read_line_eof = False


def read_line(unit, value=None):
    """Read the next line of data; return (nvalues, value) with 1-based data.

    ``value`` is filled from index 1 upwards, as in the C original, so the
    callers read value[1], value[2], ... unchanged.
    """
    if value is None:
        value = [0.0] * 51

    global _read_line_eof
    a = unit.readline()
    _read_line_eof = (a == '')          # fgets returned NULL at end of file

    nvalues = 0
    nindex = 0
    for k in range(1, 50):
        # sscanf(a+nindex, "%lg%n"): the number that starts at nindex,
        # together with how far the parse got, so the next one follows on
        while nindex < len(a) and a[nindex].isspace():
            nindex += 1
        m = _NUMBER_RE.match(a, nindex) if nindex < len(a) else None
        if m is None:
            break
        value[k] = float(m.group(0))
        nindex = m.end()
        nvalues += 1

    return nvalues, value


def find_line(fp, key_word, line_out=None):
    """find_line: return (line_number, line) for the first line matching.

    Returns (0, None) when the key word does not occur.
    """
    length = len(key_word)
    if length > 40:
        error_message("key word too long")

    line_number = 0
    while True:
        line = fp.readline()
        if line == '':
            break
        line_number += 1

        ispace = 0
        while ispace <= 132 and ispace < len(line) and line[ispace].isspace():
            ispace += 1
        if ispace >= len(line):
            ispace = 0

        word = line[ispace:ispace + length].lower()
        if word == key_word[:len(word)] and len(word) == length:
            return line_number, line

    return 0, None


def reset_ctest(ctest0, k):
    """reset_ctest: drop any // comment, then strip and lower-case."""
    ctest0 = list(ctest0) + ['\0'] * (k + 4)

    # check if there are double slashes in the line, and remove what follows
    for i in range(k):
        if ctest0[i] == '/' and ctest0[i + 1] == '/':
            ctest0[i] = '\0'
            for j in range(i + 1, k + 1):
                ctest0[j] = ' '
            break

    # set the number of spaces at the beginning of the line
    ispace = 0
    for i in range(k + 1):
        ispace = i
        if not ctest0[i].isspace():
            break

    # remove spaces at the beginning of the line and change to lower case
    out = []
    for i in range(k - ispace + 1):
        ch = ctest0[i + ispace]
        if ch == '\0':
            break
        out.append(ch.lower())
    return ''.join(out)


def check_keywords(ctest, it):
    """check_keywords: the index of the key word the line starts with."""
    for i in range(1, it + 1):
        length = len(title.keywords[i])
        if ctest[:length] == title.keywords[i]:
            return i
    return 0


# ----------------------------------------------------------------------
# the heading
# ----------------------------------------------------------------------

def display_heading():
    say()
    say()
    say("     ******************************************************************")
    say("     *                                                                *")
    say("     *                          SOURCE V1.5                           *")
    say("     *                                                                *")
    say("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    say("     *                                                                *")
    say("     * Copyright (C) Munro's Electron Beam Software Ltd February 1999 *")
    say("     *                                                                *")
    say("     ******************************************************************")
    say()
    say()
    say("      Program SOURCEB  For Computing and Plotting Brightness Function")
    say("      ---------------  ----------------------------------------------")
    say("                       versus Beam Half Angles")
    say("                       -----------------------")
    say()
    say()


# ----------------------------------------------------------------------
# opening the data files
# ----------------------------------------------------------------------

def open_one_file(root, extension, mode):
    filename = root + "." + extension
    io = " input" if mode[0] == 'r' else "output"

    try:
        fh = open(filename, mode, newline='')
    except IOError:
        say("\n***** Error - can't open %s file:  %s " % (io, filename))
        raise SourceError("cannot open " + filename)

    say("     %s    (%6s) " % (filename, io))
    return TextFile(fh, filename)


def open_data_files(root=None):
    global dat_file, par_file, opt_file, bri_file

    if root is not None:
        param.root = root
    else:
        say()
        say("Enter Electron Source (or Lens) Root Filename:   ")
        try:
            param.root = input().rstrip("\r\n")
        except (EOFError, KeyboardInterrupt):
            raise SourceError("no root name given")

    say("\nOpening files:")

    dat_file = open_one_file(param.root, "dat", "r")
    par_file = open_one_file(param.root, "par", "r")
    opt_file = open_one_file(param.root, "opt", "r")
    bri_file = open_one_file(param.root, "bri", "w")

    # set the default name of title as root filename
    title.title = param.root


# ----------------------------------------------------------------------
# keywords
# ----------------------------------------------------------------------

KEYWORDS = {
    1: "title", 2: "units", 3: "unit", 4: "rotational symmetry",
    5: "planar symmetry", 6: "with axis", 7: "without axis",
    8: "electrostatic lens", 9: "cathode", 10: "ion emission",
    11: "gas ion emission", 12: "liquid metal ion emission",
    13: "magnetic lens", 14: "space charge", 15: "relativity",
    16: "energy spread", 17: "iccg accuracy",
    18: "emission edge definition", 19: "save trajectories",
    20: "exit plane", 21: "entrance plane", 22: "region",
    23: "temperature", 24: "work function",
    25: "richardson constant", 26: "emission ability", 27: "mass",
    28: "charge", 29: "heat of evaporation", 30: "ionisation potential",
    31: "ionization potential", 32: "lmis coefficient", 33: "tip radius",
    34: "protrusion length", 35: "shape factor", 36: "emission current",
    37: "liquid density", 38: "surface tension", 39: "axial flux densities",
    40: "position", 41: "excitation", 42: "rays", 43: "cycles",
    44: "time step factor", 45: "convergence", 46: "damping", 47: "mesh",
}


def set_keywords():
    for i, word in KEYWORDS.items():
        title.keywords[i] = word


def check_spelling_of_keywords():
    line = 0
    icheck = 0

    while True:
        ctest0 = dat_file.readline()
        if ctest0 == '':
            break
        line += 1
        ctest = reset_ctest(ctest0, 132)
        icheck = check_keywords(ctest, 47)

        if len(ctest) == 0:
            continue

        if icheck == 0:
            say()
            say("Wrong spelling of Keyword at Line %d in .dat file" % line)
            raise SourceError("bad keyword")
        elif icheck == 47:
            break

    if icheck != 47:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.rewind()


# ----------------------------------------------------------------------
# memory
#
# The C original mallocs flat vectors addressed from 1 upwards.  Python
# lists are allocated here instead, with index 0 left unused so the rest of
# the port can read value[1], value[2], ... exactly as the C does.
# ----------------------------------------------------------------------

def new_double_vector(nl, nh):
    return [0.0] * (nh - nl + 2)


def delete_double_vector(p, nl):
    del p


def allocate_memory():
    say()
    say("Allocating memory for arrays")

    param.zc = new_double_vector(0, NMAX + 1)
    param.rc = new_double_vector(0, NMAX + 1)
    param.cj = new_double_vector(0, NMAX + 1)
    param.zx = new_double_vector(0, NMAX + 1)
    param.sx = new_double_vector(0, NMAX + 1)
    param.slg = new_double_vector(0, NMAX + 1)
    param.slx = new_double_vector(0, NMAX + 1)
    param.cisa = new_double_vector(0, NMAX + 1)
    param.alpha = new_double_vector(0, NMAX + 1)

    table.alpha = new_double_vector(0, NMAX + 2)
    table.cisa = new_double_vector(0, NMAX + 2)
    table.beta = new_double_vector(0, NMAX + 2)

    table.alphai = new_double_vector(0, MMAX + 1)
    table.betai = new_double_vector(0, MMAX + 1)


# ----------------------------------------------------------------------
# reading the title and the source parameters
# ----------------------------------------------------------------------

def read_title():
    title.title = par_file.readline()

    # skip over six lines on par_file
    for _ in range(6):
        read_line(par_file)


def read_rotational_symmetry():
    ifound, _line = find_line(dat_file, "rotational symmetry")
    if ifound:
        param.sym = 1
    dat_file.rewind()


def read_planar_symmetry():
    ifound, _line = find_line(dat_file, "planar symmetry")
    if ifound:
        param.sym = 0
    dat_file.rewind()


def read_liquid_metal_ion_emission():
    ifound, _line = find_line(dat_file, "liquid metal ion emission")
    param.lmis = 'y' if ifound else 'n'
    dat_file.rewind()


def _last_twelve(line):
    """sscanf(line+strlen(line)-12, "%lg"): the number at the line's end."""
    start = len(line) - 12
    if start < 0:
        start = 0
    numbers = parse_numbers(line, start)
    return numbers[0] if numbers else None


def read_cathode_temperature():
    # find a line starting with "temperature"
    ifound, line = find_line(par_file, "temperature")

    if ifound:
        value = _last_twelve(line)
        if value is not None:
            param.tc = value
    else:
        error_message("Cathode Temperature has not been specified")

    par_file.rewind()


def read_energy_spread():
    # find a line starting with "energy spread"
    ifound, line = find_line(par_file, "energy spread")

    if ifound:
        value = _last_twelve(line)
        if value is not None:
            param.dv = value
    else:
        error_message("Energy Spread has not been specified")

    par_file.rewind()


def _after_36(line):
    """sscanf(line+36, "%lg"): the number that follows the label."""
    numbers = parse_numbers(line, 36)
    return numbers[0] if numbers else None


def read_source_parameters():
    """Read the source parameters computed by Program SOURCEV and SOURCEA."""
    slg2 = new_double_vector(0, NMAX + 2)
    dsxg = new_double_vector(0, NMAX + 2)
    ax = [0.0] * 4

    # read if it is a rotational symmetry source or a planar source
    param.sym = 1              # set param.sym = 1 for rotational symmetry

    read_rotational_symmetry()
    read_planar_symmetry()

    read_liquid_metal_ion_emission()

    # read final potential va of source
    l = 0
    vcat = 0.0
    while True:
        nvalues, value = read_line(par_file)
        if _read_line_eof:
            # The C original spins for ever here, because fgets leaves the
            # buffer untouched at end of file and read_line keeps reporting
            # the old count.  A .par without the "1" marker line means the
            # file was cut short, so say so instead of hanging.
            say()
            say("***** Error - the .par file ends inside the axial "
                "potential table")
            say("              Expected the marker line that closes the "
                "table.")
            raise SourceError("unexpected end of par file")
        if l == 0:
            vcat = value[2]
        if nvalues == 2:
            param.va = value[2] - vcat
        l += 1
        if nvalues == 1:
            break

    # read cathode temperature and energy spread from par_file
    if param.lmis == 'n':
        read_cathode_temperature()
    read_energy_spread()

    # read optical properties of source from opt_file

    # skip over 7 lines
    for _ in range(7):
        read_line(opt_file)

    value = _after_36(opt_file.readline())
    if value is not None:
        param.dcr = value
    param.dcr *= 1.e-6                       # in metres
    read_line(opt_file)

    value = _after_36(opt_file.readline())
    if value is not None:
        param.zcr = value                    # in either mm or um
    read_line(opt_file)

    value = _after_36(opt_file.readline())
    if value is not None:
        param.cs3 = value
    param.cs3 *= 1.e-3                       # in metres

    value = _after_36(opt_file.readline())
    if value is not None:
        param.cs5 = value
    param.cs5 *= 1.e-3                       # in metres
    read_line(opt_file)

    value = _after_36(opt_file.readline())
    if value is not None:
        param.cc0 = value
    param.cc0 *= 1.e-3                       # in metres

    value = _after_36(opt_file.readline())
    if value is not None:
        param.cc1 = value
    param.cc1 *= 1.e-3                       # in metres

    # read trajectory parameters at the exit plane of source

    # skip over 8 lines
    for _ in range(8):
        read_line(opt_file)

    line = opt_file.readline()
    param.units = line[11] if len(line) > 11 else 'm'
    param.zcr = (1.e-3 * param.zcr if param.units == 'm'
                 else 1.e-6 * param.zcr)     # in metres

    read_line(opt_file)

    lt = 0
    while True:
        nvalues, value = read_line(opt_file)
        if nvalues == 5:
            lt += 1
            if param.units == 'u':
                param.zc[lt] = 1.e-6 * value[1]
                param.rc[lt] = 1.e-6 * value[2]
                param.zx[lt] = 1.e-6 * value[4]
            else:
                param.zc[lt] = 1.e-3 * value[1]
                param.rc[lt] = 1.e-3 * value[2]
                param.zx[lt] = 1.e-3 * value[4]
            param.cj[lt] = 1.e4 * value[3]
            param.sx[lt] = value[5]
        else:
            break

    # set maximum values of sx
    #
    # The C loop keeps the running maximum in ``sxmax`` and notes the
    # trajectory it belongs to; that index is where the beam actually ends,
    # so everything after it is discarded.
    dslg = (param.sx[1] + param.sx[2] + param.sx[3]) / 6.0
    sxmax = 0.0
    for l in range(1, lt + 1):
        if param.sx[l] * dslg > 0.0 and math.fabs(param.sx[l]) > sxmax:
            sxmax = math.fabs(param.sx[l])
            param.lt0 = l

    # if param.lt0 < 8, write the error message
    if param.lt0 < 8:
        error_message("Not enough rays in computing brightness, "
                      "re-run SOURCEA with more rays")

    # set gaussian beam slopes slg
    for l in range(1, param.lt0 + 1):
        param.slg[l] = float(l) * math.fabs(dslg)
        slg2[l] = param.slg[l] * param.slg[l]
        dsxg[l] = (math.fabs(param.sx[l]) - param.slg[l]) / param.slg[l]

    # compute aberration coefficient in angle csa and correct beam slopes
    # with the aberration coefficient csa
    least_fit_polynomial(dsxg, slg2, ax, param.lt0, 2)
    param.csa = ax[2]

    param.slx[0] = 0.0
    for l in range(1, param.lt0 + 1):
        param.slx[l] = param.slg[l] * (1.0 + param.csa * param.slg[l]
                                       * param.slg[l])
        if math.fabs(param.slx[l]) < math.fabs(param.slx[l - 1]):
            param.lt0 = l - 1
            break


# ----------------------------------------------------------------------
# least squares polynomial fit, and the matrix solver it needs
# ----------------------------------------------------------------------

def least_fit_polynomial(z, s, a, l, n):
    """least_fit_polynomial: polynomial coefficients by least squares."""
    xn = [0.0] * 16          # C: double xn[10], written from 1
    yn = [0.0] * 6           # C: double yn[4], written from 1

    # set arrays xn and yn
    k = 0
    for i in range(1, n + 1):
        ysum = 0.0
        for j in range(1, l + 1):
            ysum += z[j] * math.pow(s[j], float(i - 1))
        yn[i] = ysum
        for m in range(1, n + 1):
            k += 1
            xsum = 0.0
            for j in range(1, l + 1):
                xsum += math.pow(s[j], float(i + m - 2))
            xn[k] = xsum

    # solve full matrix equation using Gaussian elimination method
    solve_full_matrix_equation(xn, yn, n)

    # set values yn to array a
    for i in range(1, n + 1):
        a[i] = yn[i]


def solve_full_matrix_equation(a, b, ll):
    """solve_full_matrix_equation: Gaussian elimination + substitution."""
    l0 = ll - 1
    l2 = ll * ll

    # step 1 - gaussian elimination
    ia = -ll

    for l in range(1, l0 + 1):
        ia += ll
        i1 = ia + l
        i2 = ia + ll
        x = a[i1]
        if x == 0.0:
            error_message("diagonal element of matrix is zero ")

        for i in range(i1, i2 + 1):
            a[i] = a[i] / x

        b[l] = b[l] / x
        la = l + 1
        ma = (l - 1) * ll

        for k in range(la, ll + 1):
            ma += ll
            y = a[ma + l]
            for n in range(l, ll + 1):
                a[n + ma] -= y * a[ia + n]
            b[k] = b[k] - y * b[l]

    # step 2 - backward substitution
    b[ll] = b[ll] / a[l2]
    la = ll
    for l in range(1, l0 + 1):
        la -= 1
        lb = la * ll
        lc = lb - l + 1
        x = b[la]
        i = la
        for k in range(lc, lb + 1):
            i += 1
            x -= a[k] * b[i]

        # reset appropriate element of b to store the solutions
        b[la] = x


# ----------------------------------------------------------------------
# computing and plotting the brightness
# ----------------------------------------------------------------------

def compute_and_plot_brightness(options):
    compute_current_contained()
    compute_brightness_table(options)
    plot_brightness_funtion(options)


def compute_current_contained():
    """compute_current_contained: current/solid angle in each trajectory."""
    ci = [0.0] * (NMAX + 2)

    # loop for each trajectory slope
    pi = 4.0 * math.atan(1.0)
    for l in range(1, param.lt0 + 1):
        # compute current for each trajectory
        if param.sym:
            if l == 1:
                ci[l] = pi * param.rc[l] * param.rc[l] * param.cj[l]
            else:
                dr = param.rc[l] - param.rc[l - 1]
                dz = param.zc[l] - param.zc[l - 1]
                dl = math.sqrt(dz * dz + dr * dr)
                ci[l] = (ci[l - 1]
                         + pi * (param.rc[l] + param.rc[l - 1]) * dl
                         * param.cj[l])
        else:
            if l == 1:
                ci[l] = 2.0 * param.rc[l] * param.cj[l]
            else:
                dr = param.rc[l] - param.rc[l - 1]
                dz = param.zc[l] - param.zc[l - 1]
                dl = math.sqrt(dz * dz + dr * dr)
                ci[l] = ci[l - 1] + 2.0 * dl * param.cj[l]

        # compute current/solid angle
        param.alpha[l] = math.atan(param.slx[l])
        param.cisa[l] = ci[l] / (2.0 * pi * (1.0 - math.cos(param.alpha[l])))


def compute_brightness_table(options):
    """compute_brightness_table: a table of brightness values."""
    aux1 = new_double_vector(0, 2 * NMAX + 1)
    aux2 = new_double_vector(0, 2 * NMAX + 1)
    alpha2 = new_double_vector(0, NMAX + 2)
    slgl = new_double_vector(0, NMAX + 2)

    say()
    say("We are now composing a table of brightness values")

    # set two auxiliary arrays for storing angle and current/solid angle,
    # with the angle values chosen from negative to positive
    k = 0
    for l in range(param.lt0, 0, -1):
        k += 1
        aux1[k] = -param.alpha[l] * param.alpha[l]
        aux2[k] = param.cisa[l]

    for l in range(1, param.lt0 + 1):
        k += 1
        aux1[k] = param.alpha[l] * param.alpha[l]
        aux2[k] = param.cisa[l]

    # enter maximum beam half angle and increment
    alpham0 = param.alpha[param.lt0]

    while True:
        say()
        say("Enter maximum alpha      (in mrad):")
        table.alref = 1.e-3 * get_double(1.e3 * alpham0,
                                         options.get('alref'))
        if table.alref > alpham0:
            table.alref = alpham0
        if table.alref > 0.0:
            break
        say()
        say("maximum alpha can not be zero or negative, reset please!")

    nal = 1
    ni = 0
    while True:
        say()
        say("Enter increment of alpha (in mrad):")
        dalpha = 1.e-3 * get_double(1.e3 * table.alref / 100.,
                                    options.get('dalpha'))

        if dalpha > 0:
            ni = int(table.alref / dalpha + 1.0)
            if ni <= NMAX:
                break
            say()
            say("Increment is set too small, reset please!")

    # set values of beam half angle alpha to be used in the table
    while True:
        table.alpha[1] = 0.0
        for l in range(2, NMAX + 1):
            table.alpha[l] = table.alpha[l - 1] + dalpha
            if table.alpha[l] > alpham0:
                break
            table.lt = l

        # check if there are enough points
        if table.lt <= (NMAX - 1) // 2:
            dalpha *= 0.5
            nal *= 2
            ni = 2 * (ni - 1) + 1
            continue
        break

    # interpolate values of current/solid angle at points alpha0[l]
    # using cubic spline method
    for l in range(1, table.lt + 1):
        alpha2[l] = table.alpha[l] * table.alpha[l]

    interpolate_using_cubic_spline(alpha2, table.cisa, table.lt,
                                  aux1, aux2, 2 * param.lt0)

    # set the corresponding gaussian angle alphag[l]
    slx0 = math.tan(table.alpha[2])
    slg0 = slx0 * (1.0 - param.csa * slx0 * slx0)
    for l in range(1, table.lt + 1):
        slgl[l] = float(l - 1) * slg0

    # write title, source parameters and brightness table on bri_file
    write_brightness_header()

    pi = 4.0 * math.atan(1.0)
    sdvv = math.sqrt(param.dv / param.va)
    for l in range(1, table.lt + 1):
        cjc = table.cisa[l] * 2.0 * pi * (1.0 - math.cos(table.alpha[l]))
        dcs = 0.0 if l == 1 else set_diameter_of_spherical_disc(slgl[l])
        dcc = 2.0 * math.fabs((param.cc0 + param.cc1 * sdvv) * sdvv) * slgl[l]
        deff2 = param.dcr * param.dcr + dcs * dcs + dcc * dcc
        deff = math.sqrt(deff2)
        if param.sym:
            table.beta[l] = 1.e-4 * table.cisa[l] / (0.25 * pi * deff2)
        else:
            table.beta[l] = 1.e-4 * table.cisa[l] / deff
        nal0 = nal * (l // nal)
        if l <= ni and (l - 1) == nal0:
            bri_file.write(
                "%8.3f%12.4e%15.5f%15.5f%15.5f%12.4e\n"
                % (1.e3 * table.alpha[l], 1.e6 * cjc, 1.e6 * math.fabs(dcs),
                   1.e6 * math.fabs(dcc), 1.e6 * math.fabs(deff),
                   table.beta[l]))


def write_brightness_header():
    """The block of parameters that precedes the table in the .bri file."""
    f = bri_file

    f.write(title.title)
    f.write("\n\n")

    if param.lmis == 'n':
        f.write("\nCathode temperature         Tc ( K) = %12.1f\n" % param.tc)
    else:
        f.write("\nLiquid metal ion source\n")

    f.write("\nEnergy spread               dV (eV) = %15.4f\n" % param.dv)
    f.write("\nDiameter of crossover   Dcross (um) = %17.6f\n"
            % (1.e6 * param.dcr))

    if param.units == 'u':
        f.write("\nPosition of crossover   Zcross (um) = %17.6f\n"
                % (1.e6 * param.zcr))
    else:
        f.write("\nPosition of crossover   Zcross (mm) = %17.6f\n"
                % (1.e3 * param.zcr))

    f.write("\nSpherical ab coeficient     Cs (mm) = %15.4f\n"
            % (1.e3 * param.cs3))
    f.write("\n                           Cs5 (mm) = %15.4e\n"
            % (1.e3 * param.cs5))
    f.write("\nChromatic ab coeficient Cc(1/2)(mm) = %15.4f\n"
            % (1.e3 * param.cc0))
    f.write("\n                         Cc(1) (mm) = %15.4f\n"
            % (1.e3 * param.cc1))

    f.write("\n\n")
    f.write("Computed Brightness as a Function of Beam Half Angles\n\n\n")
    f.write("    Beam        Beam         Sph ab")
    f.write("       Chrom ab      Effective   Effective\n")
    f.write("    half     current           disc")
    f.write("           disc      crossover  brightness\n")
    f.write("   angle                   diameter")
    f.write("       diameter       diameter\n\n")
    if param.sym:
        f.write("  (mrad)  (microamp)           (um)")
    else:
        f.write("  (mrad)      (uA/m)           (um)")
    f.write("           (um)           (um)  (A/cm2/sr)\n\n")


# ----------------------------------------------------------------------
# cubic spline interpolation
# ----------------------------------------------------------------------

def interpolate_using_cubic_spline(xi, yi, ni, x, y, n):
    """interpolate_using_cubic_spline: interpolate (x,y) at the points xi.

    The C original drives this with two goto labels, ``loop1`` (advance to
    the next interval and rebuild its coefficients) and ``loop2`` (fill in
    as many points as that interval covers).  The same two loops are kept
    here, as nested whiles, so the arithmetic order is unchanged.
    """
    s = new_double_vector(0, NMAX + 2)
    t = new_double_vector(0, NMAX + 2)
    u = new_double_vector(0, NMAX + 2)

    # calculate cubic spline coefficients s[]
    calculate_cubic_spline_coefficients(x, y, n, s, t, u)

    i = 1
    j = 0

    while True:
        # loop1: advance j, and build the coefficients for interval j
        j += 1
        h = x[j + 1] - x[j]
        a = s[j] / (6.0 * h)
        b = s[j + 1] / (6.0 * h)
        c = y[j] / h - s[j] * h / 6.0
        d = y[j + 1] / h - s[j + 1] * h / 6.0
        jp = j + 1

        while True:
            # loop2
            if x[1] < xi[i] < x[n]:
                # if xi[i] is less than x[j+1], calculate yi[i]
                if xi[i] <= x[jp]:
                    d1 = x[jp] - xi[i]
                    d2 = xi[i] - x[j]
                    yi[i] = a * d1 * d1 * d1 + b * d2 * d2 * d2 + c * d1 + d * d2
                else:
                    break            # goto loop1: next interval
            else:
                if xi[i] <= x[1]:
                    yi[i] = y[1]
                if xi[i] >= x[n]:
                    yi[i] = y[n]

            # increment i by 1
            i += 1
            if i > ni:
                return
            # goto loop2


def calculate_cubic_spline_coefficients(x, y, n, s, t, u):
    """calculate_cubic_spline_coefficients: coefficients s, t, u."""
    # set coefficients u
    n1 = n - 1
    for i in range(1, n1 + 1):
        u[i] = x[i + 1] - x[i]

    # set coefficients s and t of symmetric matrix equation
    for i in range(2, n1 + 1):
        s[i] = 6.0 * ((y[i + 1] - y[i]) / u[i] - (y[i] - y[i - 1]) / u[i - 1])
        t[i] = 2.0 * (u[i - 1] + u[i])

    # solve symmetric matrix equation

    # step 1 - gaussian elimination
    for i in range(3, n1 + 1):
        i0 = i - 1
        p = u[i0] / t[i0]
        s[i] = s[i] - p * s[i0]
        t[i] = t[i] - p * u[i0]

    # step 2 - backward substitution
    s[n1] = s[n1] / t[n1]
    n2 = n - 2
    for j in range(2, n2 + 1):
        i = n - j
        s[i] = (s[i] - u[i] * s[i + 1]) / t[i]

    # insert the zero end curvature conditions s[1] = s[n] = 0.0
    s[1] = 0.0
    s[n] = 0.0


def set_diameter_of_spherical_disc(slope):
    """The minimum spot diameter from the 3rd- and 5th-order Cs terms."""
    # set some variables
    sl2 = slope * slope
    sl3 = slope * sl2
    a3 = param.cs3 * sl3
    a5 = param.cs5 * sl3 * sl2

    # compute the coefficient c for the minimum diameter of the spherical
    # disc using Newton's iteration method
    c = 0.5
    while True:
        dab = 4.0 * (a3 + 2.0 * a5 * c * c) * c * c * c
        dc = ((a3 * (c + c - 1.0)
               + a5 * (((4.0 * c - 3.0) * c + 2.0) * c - 1.0))
              / (2.0 * a3 + a5 * ((12.0 * c - 6.0) * c + 2.0)))
        if math.fabs(dc) <= 1.e-6:
            break
        c -= dc

    return dab


# ----------------------------------------------------------------------
# plotting brightness against beam half angle
# ----------------------------------------------------------------------

def plot_brightness_funtion(options):
    read_plot_data(options)

    initialise_graphics()

    plot_brightness_curve()

    write_title()

    em.emfin()


def read_plot_data(options):
    """read_plot_data: the plot window, from the operator or the defaults."""
    say()
    say("We are now plotting a diagram of brightness vs beam half angle")

    # interpolate brightness at equally spaced positions of alpha
    # using cubic spline method
    interpolate_brightness_distribution()

    # find minimum and maximum values of bx
    bxmax = find_maximum_values(table.beta)

    # enter plotting range of z
    say()
    say("Enter plotting maximum alpha on horizontal axis (in mrad):")
    plot.xmax = 1.e-3 * get_double(1.e3 * table.alref, options.get('xmax'))

    plot.xmin = 0.0

    say()
    say("Enter number of intervals on horizontal axis")
    plot.intz = get_int(10, options.get('intz'))

    say()
    say("Enter plotting maximum Beta on vertical axis (in A/cm2/sr):")
    plot.ymax = get_double(bxmax, options.get('ymax'))

    plot.ymin = 0.0

    say()
    say("Enter number of intervals on vertical axis:")
    plot.intr = get_int(10, options.get('intr'))

    # set centre position zcen and rcen
    # scale factor in z and r direction
    plot.zcen = 0.5 * (plot.xmin + plot.xmax)
    plot.rcen = 0.5 * (plot.ymin + plot.ymax)

    width = 0.24
    height = 0.18

    plot.zscale = 0.75 * width / (plot.xmax - plot.xmin)
    plot.rscale = 0.75 * height / (plot.ymax - plot.ymin)

    # read plot types (graphics terminal or pen plotter)
    say()
    say("Do you require screen output ? (y/n)")

    key = read_key('y', options.get('screen'))
    while True:
        if key == 'y':
            plot.igt = 1
            break
        if key == 'n':
            plot.igt = 0
            break
        key = read_key('y', options.get('screen'))

    say()
    say("Do you require plotter output ? "
        "(h = HPGL, p = PostScript or n = None)")

    plot.ihp = 0
    plot.ips = 0
    key = read_key('n', options.get('plotter'))
    while True:
        plot.ihp = 0
        plot.ips = 0
        if key in ('y', 'h'):
            plot.ihp = 1
        if key == 'p':
            plot.ips = 1
        if key in ('n', 'y', 'h', 'p'):
            break
        key = read_key('n', options.get('plotter'))


def interpolate_brightness_distribution():
    """Interpolate the brightness at equally spaced alpha positions.

    The alpha axis is divided into MMAX-1 equal intervals between
    alpha[1] and alpha[lt], and a cubic spline gives the value at each
    point.  This is what the plotted curve is drawn from.
    """
    # divide alpha axis in the range from alpha[1] to alpha[lt]
    # into MMAX-1 equal intervals
    h = (table.alpha[table.lt] - table.alpha[1]) / float(MMAX - 1)
    table.alphai[1] = table.alpha[1]
    for i in range(2, MMAX):
        table.alphai[i] = table.alphai[i - 1] + h
    table.alphai[MMAX] = table.alpha[table.lt]

    # calculate the brightness values at each position of alphai
    # using a cubic spline curve as an interpolating function
    interpolate_using_cubic_spline(table.alphai, table.betai, MMAX,
                                   table.alpha, table.beta, table.lt)


def find_maximum_values(z):
    """find_maximum_values: the largest value in z[1..table.lt]."""
    zmax = z[table.lt]

    for i in range(1, table.lt):
        if zmax < z[i]:
            zmax = z[i]

    return zmax


# ----------------------------------------------------------------------
# graphics
# ----------------------------------------------------------------------

def initialise_graphics():
    """initialise_graphics: set the plotter window and draw the box."""
    # initialize graphics hardware
    plot.width, plot.height = em.eminit(plot.igt, plot.ihp, plot.ips)

    # set coordinates of plotter window
    wscale = plot.width / plot.zscale
    hscale = plot.height / plot.rscale
    plot.zmin = plot.zcen - 0.525 * wscale
    plot.zmax = plot.zcen + 0.525 * wscale
    plot.rmin = plot.rcen - 0.525 * hscale
    plot.rmax = plot.rcen + 0.525 * hscale

    # set plot boundary parameter
    boun.ya = plot.rmin + 0.075 * hscale
    boun.yb = plot.rmax - 0.075 * hscale

    # set plotter window
    em.emwind(plot.zmin, plot.zmax, plot.rmin, plot.rmax)

    # draw box around plot
    em.empen(BLACK)
    plot_box(plot.zmin, plot.zmax, plot.rmin, plot.rmax)


def plot_box(xmin, xmax, ymin, ymax):
    """plot_box: draw a box around the plot."""
    em.emmove(xmin, ymin)
    em.emdraw(xmax, ymin)
    em.emdraw(xmax, ymax)
    em.emdraw(xmin, ymax)
    em.emdraw(xmin, ymin)


def _clip_x(x0, x1, y0, y1, yp):
    """Where the segment (x0,y0)-(x1,y1) crosses the height yp."""
    return x0 + (x1 - x0) * (yp - y0) / (y1 - y0)


def plot_line(x, y, n1, n2):
    """plot_line: draw one line joining a set of points, clipped to bounds."""
    em.emmove(x[n1], y[n1])

    for n in range(n1 + 1, n2 + 1):
        if y[n] < boun.ya:
            if y[n - 1] >= boun.ya:
                yp = boun.ya
                xp = _clip_x(x[n - 1], x[n], y[n - 1], y[n], yp)
                em.emdraw(xp, yp)
        elif y[n] > boun.yb:
            if y[n - 1] <= boun.yb:
                yp = boun.yb
                xp = _clip_x(x[n - 1], x[n], y[n - 1], y[n], yp)
                em.emdraw(xp, yp)
        else:
            if y[n - 1] < boun.ya:
                yp = boun.ya
                xp = _clip_x(x[n - 1], x[n], y[n - 1], y[n], yp)
                em.emmove(xp, yp)
            elif y[n - 1] > boun.yb:
                yp = boun.yb
                xp = _clip_x(x[n - 1], x[n], y[n - 1], y[n], yp)
                em.emmove(xp, yp)
            else:
                em.emdraw(x[n], y[n])


def plot_brightness_curve():
    """plot_brightness_curve: axes, then the brightness curve itself."""

    # plot axes
    dz = 0.01 * (plot.xmax - plot.xmin)
    dr = 0.01 * (plot.ymax - plot.ymin)

    em.empen(BLACK)
    plot_axis(plot.xmin, plot.xmax, plot.ymin, dr, plot.intz, 0)
    plot_axis(plot.xmin, plot.xmax, plot.ymax, -dr, plot.intz, 0)
    plot_axis(plot.ymin, plot.ymax, plot.xmin, dz, plot.intr, 1)
    plot_axis(plot.ymin, plot.ymax, plot.xmax, -dz, plot.intr, 1)

    # plot brightness curve
    em.empen(THICK_RED)
    plot_line(table.alphai, table.betai, 1, MMAX)

    # write out z and v values
    em.empen(BLACK)
    em.emtext(31, 4, "Beam half angle (mrad)")

    em.emtext(4, 4, "%10.3f" % (1000. * plot.xmin))
    em.emtext(65, 4, "%10.3f" % (1000. * plot.xmax))

    em.emtext(1, 22, "Brightness")
    em.emtext(1, 20, " A/cm2/sr")

    em.emtext(1, 6, "%9.2e" % plot.ymin)
    em.emtext(1, 35, "%9.2e" % plot.ymax)


def plot_axis(x1, x2, y, dy, intx, k):
    """plot_axis: draw either the horizontal (k=0) or vertical (k=1) axis."""
    dx = (x2 - x1) / float(intx)

    if k == 0:
        em.emmove(x1, y)
        em.emdraw(x1, y + dy)
        x = x1
        for _i in range(1, intx + 1):
            em.emmove(x, y)
            x = x + dx
            em.emdraw(x, y)
            em.emdraw(x, y + dy)
    else:
        em.emmove(y, x1)
        em.emdraw(y + dy, x1)
        x = x1
        for _i in range(1, intx + 1):
            em.emmove(y, x)
            x = x + dx
            em.emdraw(y, x)
            em.emdraw(y + dy, x)


def write_title():
    """write_title: write the title across the top of the plot."""
    em.empen(BLACK)

    # calculate starting position for writing out title
    #
    # strlen(title.title)/2 is integer division in the C original, and
    # title.title still carries the newline fgets() left on it, so the two
    # facts together decide the column: dropping either shifts the title.
    icol = 41 - len(title.title) // 2
    irow = 39

    # write title on plot
    em.emtext(icol, irow, title.title)


# ----------------------------------------------------------------------
# keyboard input
#
# The C original reads answers from stdin, showing the value ENTER would
# accept.  The options dict carries the same answers when the program is
# driven non-interactively (the CLI flags, and the regression test), so the
# code below asks only when no answer was supplied.
# ----------------------------------------------------------------------

_interactive = True


def _set_interactive(flag):
    global _interactive
    _interactive = flag


def read_key(old_value, answer=None):
    """read_key: the ASCII value of the first letter typed, or old_value."""
    if answer is not None:
        return answer
    if not _interactive:
        return old_value

    sys.stdout.write("Enter a letter or press ENTER to accept %c:  "
                     % old_value)
    sys.stdout.flush()

    line = sys.stdin.readline()
    if line == '':
        return old_value
    if len(line) - 1 == 0:
        return old_value
    return line[0].lower()


def get_double(old_value, answer=None):
    """get_double: a number from the keyboard, or old_value for ENTER."""
    if answer is not None:
        return answer
    if not _interactive:
        return old_value

    tries = 0
    while True:
        if tries == 0:
            sys.stdout.write("Enter a number or press ENTER to accept %s:  "
                             % _g(old_value))
        sys.stdout.flush()

        line = sys.stdin.readline()
        if line == '' or len(line) - 1 == 0:
            return old_value

        numbers = parse_numbers(line)
        if numbers:
            return numbers[0]

        tries += 1
        if tries > 4:
            sys.stdout.write(
                "\n\nERROR: expecting a double number as input, try again\n\n")
            tries = 0
            sys.stdout.write("Enter a number or press ENTER to accept %s:  "
                             % _g(old_value))


def get_int(old_value, answer=None):
    """get_int: an integer from the keyboard, or old_value for ENTER."""
    if answer is not None:
        return int(answer)
    if not _interactive:
        return old_value

    x = get_double(float(old_value))
    return int(x)


def _g(value):
    """%lg: the C way of printing a double, shortest round-trip form."""
    return "%.17g" % value if value != int(value) else "%d" % int(value)


# ----------------------------------------------------------------------
# A demonstration project, packed into this file.
#
# SOURCEB needs three input files to show anything, and the usual first run
# is a lone copy of this script with nothing beside it.  Rather than
# stopping with an error, a small example is carried here so the program
# always has something to show.  Each entry is a zlib-compressed file.
# ----------------------------------------------------------------------

_DEMO = {
    "dat": (
        "eNrlVEtugzAQ3fsUvkCRHUp7gKy7IVRdW86EWMU2giESt69/MWQRknZbFk/WPM/7gESjsAO6eg5K"
        "926yrxvaToZ8GoXjmtea7AWe7REIpTW0ypo1TTkLWDm2Ad3DIHAasgPnjDnmyw7f9DQZiXmdF36l"
        "VvIshuPoptKaEYVB+sbIoRcSqKfaYCvmm0xXw/0sO7hlSm/XKA10ROjpSUi0g5uzoiz9hjUXcKJG"
        "5oisYGxHaugEqovCeSVmDaktCh9adHSctQYcZvIB45mkGAGr5UXsIpYxjAvJo0eYBnwtQvyA70WI"
        "XJAo8fBa9Hh87Tm1X3VIy/cxduDBdQNTh7C1gTcd7iP5y3fYkKPPua6/w9a1/9ShWn4GucJLyRwX"
        "esQaueOOMU+RVGpxCg3yzF+NIl4vy6Vtp5lOZXU9ud104nn2A/S94AU="
    ),
    "par": (
        "eNq1nF1vo0eOhe/1K3SzQGcW0RTJIqsqwF4EnQywOx8bdGeywNwEGlvpGGvLDVkeJP9+WLIlHfLt"
        "3tkBdh0g7aSLqvfUw2KxjmS/v3v4eL9bv333/frD8361Wn39y932fv3x8bjbH+d3t3dPx8PdX5+P"
        "d4/79d1+vbvf3RwP/v3T4/PhZrdardd/efNwd39/97A7HnZPX6zh64c3PzzeH5++mKP8q2zK+Sv+"
        "Vym7fy3lPIj1Okg2omJNqKjNQXQepPBKfVO1NDbrhRkHNXgl2lSj1qxwMfNB/DKIwjPxhqwNKUaj"
        "MQ7CZ+LN8FciK0V7wUH4TLLplf2xRx9UcRA+U910qtxqtV7pOojDM+mmd2pltFaFcRDDINv0Mkqj"
        "rsRhUIVBzQdV6j5XGYqDLCxmb0Vo0JBmOKgXXEz/cwyToTank5dBEh6cNv4saqqs2nAQh0Gsc6pC"
        "SmFQDYOkD+5Feh1hOguDVHwhVVxcx0Hxwa137sq9SbkOqunBfZ4xfD5mwUEaskDEPFu0FVwC3VDI"
        "p95GU6XSbeAgCzlePQVKrUIVlsDCOtUNkf/1qL5choNiPrXO5PuAq8GgtpGQT7U1JvFXaoyDumI+"
        "UR/Ns7Nbh2fqAYttBkmT2tl3DA4aikln1f/aX9wUphtpB/vrsA2Xx/UyiLxEwCuNje+mQqP4jAUH"
        "YRYM31JMpKU6rOsgz8VQC4oSSdc6ZKZKPQ9qMX1pcOnSWet1EIda4INc2RAbPiEOiknH1TPKU45P"
        "6fs6aNa2kONlkFV/KFIcNOJGcLq+WazSuA6qswBipWOq4nWHuF0Hacrx2nhWlO4jcZCcv15LGrOv"
        "XNNBOMhev9rrvvPknSWxwCtZms5rQBVpniyEg9J0XaizV2DrOChOZ6U1zwuXB6/U0nTmtZdaL77u"
        "OMgXF1/JTFr3tcNX6htnDs9kE1zzgkAFB9k5DV6qOs8955tYgN3YUHhwLwSlee2RUXFQO8/3Mmju"
        "cROv0dcl4JKSzrdB9YPFCuSTD2oD1flK1+Yp4Hv9OojSincv4S7PqBcc1Buq66qje6HzonEd5GcL"
        "oTpPy97NS3QVHOTFGKfzv642vNTBIAm1wAeNUwVrVa/s2Et0YDdKJy8YvqAFB2lgN6j7Ue6jYLew"
        "l+jAzk+WWR99KxgOikk3ZoFSMwXAPEs0qhvVOwIvP54sOCi2IUO9ovg5xuW6ObltOLDzDqM6g9aa"
        "4qAe2Pky+Rd7SsErzVIa1HnLo9URq+KgEdgN33deW30jwysNrypBna+mmq83PJOU1D/Fnu5l0P/V"
        "F3l/6lWa/M8/br0XfX9qQdffbQ9bbz53h6f1Vz7i3/cfn4/rb7bH7VerL69fq9W7x+N2trHe1b7/"
        "9WG2q7++vsRq9ef93fHpOhM0tKtT8/p2e/z58Xa3frf7MBvhN3/cPf28/sPdfrf+0/PDX3eHU9v7"
        "by9PWV6K5Cnu+93Dx91he3w+7D6t6c3vvzjHeeMwl2+G/dfj4b/Xv3ve35za7k9E7X44h507zxn2"
        "7u7m5+3h9slj3j7un47b/XEO/vq3Nw+/+Q3/9vf+r2uYvcy2+vbh7unJp/lxd/th9+Pt7qc7X4tP"
        "THuZrngmzLj97vDBV/DjYbe9/Yy48Jg+36jdOezuncPf/GJxd7P+9qef/ELxyehz4H/+abV6/3Hr"
        "pN+6ug+7/2WM//uFzfrxp/W77a9P6zd/ftrdfvG5ECc2gTn29fvj7uP6d9ub4+Phf5zFJYnMpfjl"
        "7rj+7n673302d988PFyXQl6XfvX28cGTdXfrefX07DelkLHnvF1974l7vz5zWr99Phx2+6T/zddh"
        "pUll9LlPHObD88M1eHu4Wd/v9h+OP18i9w8R0ukrbdy/fPn28fFwe7ffHndP/1Tku38i0rf1L//w"
        "cXEh5xXgdFT9Pz/up+ec/PZ/812w23tyfns4PB6c4Or0zUy6T4LKWeSsbKz/5Rr1rb/k/ePH3T+I"
        "8tunR/kjvFam82Tf7PZPd8df19/Axf2rWYu+9qX8Ayzlu+3t3fOU+B8/3ry+xun/earNZfju8TBD"
        "V2EN4vfnwnL6/6eKOL+8MM/vX+7851Vefu/3dTZ93XoVr+LnwNMpfQ6c7dZnAr/0gnQ68s6Bp9P9"
        "/CIT1TnQj7OeAhVnPJ2c5+8JZvS2saRAxhkVNFaBGb3r5xQYNBpoVNTo15caA3vQ2ECjocbZ9KfA"
        "oLGDxo4a/Q4zUiBqJOQ4UKN4i5kCUSMBRwoc/e6RODbUSMCRAkcXmTQ21EjAkQJH7wUTxxY0AkcK"
        "HElNUmDQCBwpcPRrpsVACxqBIwWOpZWEw4JG4EiBY+GccoYaGTgScvQGUPOjokYGjowcyS8s6VEV"
        "NTJwZOToV/mSVlVRIwNHRo7eh7b0qBo0AkdGjr5SmhJAg0bgyMiRmud5DKxBI3Bk5EiNR8rVGjQC"
        "R0aOMxsoBaJGAY4cOFrN26qiRgGOEjiaX5NioKBGAY4SOPr1MC2OoEYBjhI4KllaHAkagaMEjrXV"
        "lOQSNAJHCRz95pkyh4NG4CiBo/RcOjhoBI4SOErNpxWjxgocJXCUUvOMqLECxxo4slE6Owg1VuBY"
        "A0ffnSkBCDVW4FgDR2qWZwwagWMNHEkkzxg0AscaOJaRNZagETjWwLHUrLEEjcCxBo7eg+QZUaMC"
        "x4ocy7DAMXaeHggcFTmWPkLNWecZgaMixzJ9oBSIGhU4KnIsNsKhs06rqsBRkWPRUTgGBo4KHBU5"
        "ThrpUUPmKHBU5Fh8P1IKDBqBoyJHPx67pkDUaMBRA0fqPc0Y9qMBRwscvedqKRA1GnA04Oj9WG8p"
        "AULNMeBowNFG7y2lXKhyBhwNONpo3dKjhrpqwNGAow3rllY1VHIDjmaoUbsljeHsMOBoHTXWbinl"
        "wmnVgKMN1CjdEsdwPjbg2Apq5G5pVcOJ3IBjCxxpOSNqbMCxBY5lGRg0AseGHPtYLE7ocxpwbMix"
        "9x6q3Dp1Vg04NuTYPXPSRg69XAOODTl2/yfVnNA9drwzIsfuWzxpDP1qB44dOfZZ41MgauzAsSNH"
        "vz229KihJ+/AsSPH7jUnrWq4BXTg2ANHrzlpxnDv6MCxB45+eKQZw02nA8eOHJvfkFKSh7tVB44d"
        "OTbvj1IChNvcAI4dOTY/rVIFCPfHARwHcmy+I9PuCDfWARwHcmw6OK1quCMP4DiQY5sHewoMGoHj"
        "QI5NRk2LE3yAARwHcvTbg6ZcDc7DAI4jcKSRC3LwOgZwHIFjGXl3gLtCwcMZyHEeV/ZZP4fAz6Hg"
        "59h8z/4cKAs/h8DPoeDnzLcvLl6HLPwcAj+Hgp9jVtvlpiMLP4fAz6Hg5/h8/ZKrsvBzCPwcCn6O"
        "Wbl2VrLwcwj8HAp+jnljVZLGHjR20Igc1TvWHIgar34OBT9nfl5j8aiokYAj+jmm824XAxtqJOCI"
        "fo4pXf0cWfg5BH4OBT/H6lCuKTBoBI7o5zh/k8SxBY3AEf0cq9pqmtGCRuCIfo53WVd3RRZ+DoGf"
        "Q8HPmW/0X3wAWfg5BH4OBT/HLx2eGykQNTJwRD/HpHPRGKiokYEj+jkm5j1fCkSNDBzRzzGptaZH"
        "1aAROKKfM+fLi6NBI3BEP8fErzoJRw0agSP6OV4AOqfMqUEjcEQ/x9hb3RyIGgU4op8zH7qnlKuo"
        "UYAj+jnGwnlbCWoU4Ih+jjGJplUV1CjAEf0cI2/KewoMGoEj+jlGbVHJJWgEjujnGGmzFMhBI3BE"
        "P8dIFgWZg0bgiH6O3/JK5siosQJH9HOMCo08I2qswBH9HCtd8u4g1FiBI/o5fgmtIweixgoc0c+x"
        "Uj0yBQaNwBH9HPPLdUlHAAWNwBH9HC9MfhGMgSVoBI7o5+gYRKnmlKAROKKfo2N+/CkFokYFjujn"
        "6NAqOGP0cwj8HAp+jg7hISkwzAgc0c/xFqBfXGtZ+DkEfg4FP0dPH/VMgbiqChzRz9Huy5MeNXBU"
        "4Ih+jnbRmmYMmaPAEf0c7UT5UUOuKnBEP0f93tnzo6JGA47o53jhYEszhv1owBH9HG3Ss8ZQAQw4"
        "op/jR1Xl9Kih5hhwRD9HbZS8OKHKGXBEP0e9Qy4UA0NdNeCIfo7OtiMleajkBhzRz1Ev5YNTYNAI"
        "HNHPmW8hLAJRYwOO6Od4+o1wlK/T+diAI/o5qtULXQpEjQ04op/jDTJTWpzQAzTgiH6OzneDRwoM"
        "GoEj+jk6PyDcYmDocxpwRD9H/bmsp8CgETiin6PV+5WUq6GXa8AR/Rzf/sIp5UL32IEj+jlexLyb"
        "j4GhX+3AEf0cFdWeFid0yB04op/j9xXmlDmhJ+/AEf0cldLzqoZbQAeO6Ocod6WUcuHe0YEj+jnK"
        "RpZwhJtOB47o5yh785JyNdytOnBEP0dPHx5NgahxAEf0c5SG39FiYLg/DuCIfs58L3CkxQk31gEc"
        "0c/xJa25koc78gCO6Of4SU2SA4NG4Ih+js4PoqdHDT7AAI7o52hptafFCc7DAI7o52jx5Um7I3gd"
        "Aziin6PektWU5OCuMPg5FPwcH6ISNAY/h8HP4eDneM/ZLoG88HMY/BwOfk4dtV76HF74OQx+Dgc/"
        "p3oP2PKMjDNeOHLwc7w5HCUHBo0GGoFj9TW9vAHNCz+Hwc/h4Oc4fbkUK174OQx+Dgc/p84fxkiL"
        "01Hj1c/h4Of40XF1dHnh5zD4ORz8HN/+ZulRG2ok4Ih+zvxpprw4DTUScEQ/p5qfrAlHCxqBI/o5"
        "fq0oF1+OF34Og5/Dwc+p3iJTWhwLGoEj+jnV2w5Kj2pBI3BEP6cq18uhwws/h8HP4eDn1Dr48rkO"
        "Xvg5DH4OBz9nFseWcChqZOCIfo5DvFr6vPBzGPwcDn5OldFqyhwNGoEj+jlVTEcODBqBI/o5VaRq"
        "SoAaNAJH9HOqeCHpKTBoBI7o51SeH19KgahRgCP6OZX9cj9SIGoU4Ih+TmW/I6fFEdQowBH9nEqt"
        "X/wcXvg5DH4OBz+negugKcklaASO6OdU8tKRA4NG4Ih+TvWbbk+5ykEjcEQ/pxbPzMSRg0bgiH5O"
        "LVxrWhxGjRU4op8jflguHhU1VuCIfo4ME0kzEmqswBH9HJ+de9JIqLECR/RzZPiRm3YHBY3AEf0c"
        "XzTmVHMoaASO6Of4DZlz6ShBI3BEP8fR0EiZU4JG4Ih+jvj5mPdjQY0KHNHP8e/ijNHPYfBzOPg5"
        "Mu+EOTDMCBzRz/G8ZeEUiBoVOKKfI+alXFIgrqoCR/RzxLxh1RgYOCpwRD9HptlRUmDQCBzRzxHX"
        "0C0FBo3AEf0cLynXdx944ecw+Dkc/BypZpJmDPvRgCP6OV64ShspEDUacEQ/R2SopAQINceAI/o5"
        "4jxKSoBQ5Qw4op/jF9baU2CoqwYc0c/xwjFyroZKbsAR/RwfVPPihLPDgCP6OTI/a51whNOqAUf0"
        "c/zkUk6B4XxswBH9HCHwOnjh5zD4ORz8HPHTitO2Cj1AA47o50hJNWeduo4GHNHPkVJboxgY+pwG"
        "HNHPEW9zLXEMnVUDjujn8GjDEsfQyzXgiH4Oz59pTKsauscOHNHPYb/nU5ox9KsdOKKfw/OjRElj"
        "6JA7cEQ/Z/44AadVDT15B47o5/A8dNK2CreADhzRz+HWrh8l4oWfw+DncPBzuFVtacZw0+nAEf0c"
        "7zo5V4Bwt+rAEf0cb3pLrqvhNjeAI/o5bH6DTKsa7o8DOKKfMz+FPHIgahzAEf0c1vkT9ykQNQ7g"
        "iH4Oe0ZLnjFoBI7o57Afzzlzgg8wgCP6OTw/hJhWNTgPAziin+NXuXhHXievYwBH9HP89si5koO7"
        "IuDncPBzWAaFm070cwT8HAl+DotetxUt/BwBP0eCn+NXwnrxOmjh5wj4ORL8nKmw5UDGGS8cJfg5"
        "zFIvBZkWfo6AnyPBz/FKpZxm7EFjA43IkfRaHmnh5wj4ORL8HPZD5/IWGy38HAE/R4Kfw8WLTsLR"
        "USMBR/RzuMj1M/O08HME/BwJfs7solqasaFGAo7o59DcNpwCg0bgiH4OTasjrWoLGoEj+jnUvViO"
        "GGhBI3BEP4f6dB9TYNAIHNHPmd9fKgAt/BwBP0eCn0O+9pJW1VAjA0f0c8hbckuZo6iRgSP6OdQK"
        "c9odihoZOKKfM39VQMkzBo3AEf0cMm9YUgJo0Agc0c8hHdc3vGjh5wj4ORL8nPmjSCVlTg0agSP6"
        "OTR/LYelQNQowBH9nNMv4kgcK2oU4Ih+DvkRoGlVBTUKcEQ/h/xuzWlVBTUKcEQ/h+Yn39PiSNAI"
        "HNHPIZmuZQoMGoEj+jleDa6fQ6aFnyPg50jwc7zL0ZYDg0bgiH6Of8c9rSqjxgoc0c/xbVzy7mDU"
        "WIEj+jmzVPZUAQg1VuCIfg7NsyPNSKixAkf0c7zC15JnDBqBI/o5VPwYTQlAQSNwRD/HzxHKCVCC"
        "RuCIfg4VKZq2VQkagSP6OafHStuqoEYFjujnFL/nNJwx+jkCfo4EP+f0W5xaCgwzAkf0c8oo1DQF"
        "okYFjujnlG7LGXFVFTiin1O6sCWNgaMCR/RzShs9NA/rlDkKHNHPKc00nI/rlKsKHNHPKfPX5uRA"
        "1GjAEf2c4gc+SQwM+9GAI/o5Zf7+s6QxVAADjujnFBNrIwWiRgOO6OcUK7EJXKcqZ8AR/Zziy11T"
        "YKirBhzRzyk6d2cKDBqBI/o5p7eR84xBI3BEP6fU84tA4IvGvwPfG0kW"
    ),
    "opt": (
        "eNqFlT1z2zAMhnf9Co5OWjMEQPCjdx16TpYuzcWZsqmKUqsXWz5ZzjX/vqC+nLaxSi+mRDzEixew"
        "19V2/1yq1d29+nHcZbK+7duqyJ/VbVPvy6atyoOqn9S6PjZFqT7Jgesq35Zt2aTHL1XTHuVw0dSH"
        "Q/0iDxfH7YX6rLoFkbX1wSNn2W19qNqq3p2J2p6iFLKGEI3xWbbeb8qmSyf/roq6fHqqiqrctWpB"
        "zePFFGV1CMEAmfKDoUydWwtuN1PQEnUkcsGgBGGWrTZNvc1F+z9XwRW+jbIQXHDpKjNzlQJ1yk+C"
        "GC0ydvll62cpbSrEvajbirgmf/0rvo9yDtFHLpcp6qEr17mwKUHQwEiOSe4CsWuVt5v6USw+Nk2S"
        "c13ukhPl4aO6b/KfZdHWzatajVYcVL57VDe/qlZ1aR6S50o9FD2mu0bd/bH7Wiy+XBXby0u86HPp"
        "M+1fjqvXfLNsX/dl1tXNaDOsfoeWA8lSymuIHqLIhq4M3qG1FJIgtbQ6mojsbKpKR36XZiM4Wb6j"
        "IQFMtGisNRF6WtRIEQDMPM2T537ndAzWmYkWoo9iU08DTT6gnJPXeJ4WO51JqdM+GudOSqUhPU+0"
        "aA3KZ44GGrGT6hONIb5RKj0nygaadBNJ4mznabYX2ikF+XpygSJGi4MLpImZyf8nN49m8JS1l2T8"
        "RJPUvCE7eooQnbVxnhadGzxljd75MNEMR8RRKWsCCp54jiYZAA6eWsktAA800MExGOae5rQTCY5g"
        "njY0LyUaYCQ70bxYAOx7WtDgKHpn5mne2MFTkk4O9kRjTibYsXt9iM5YnKdFHnfSr/KjHCYaxYCp"
        "UEO/AYtOHi1/l0Y6AXqlqFOd3URDMgYZplmwzIBunmbtOKfSe+gAJ5rMRaRAI42lReRfYZ6Wpqff"
        "eZks9jQURsZcRol8oplEc1aGYTJJaNlvQN6C0A=="
    ),
}


def _unpack_demo():
    """Write the bundled example to a temporary folder and return its root.

    The folder is deleted when the program ends, and nothing is written
    beside the script, so a folder the operator cannot write to still works.
    """
    folder = tempfile.mkdtemp(prefix="sourceb_demo_")
    atexit.register(shutil.rmtree, folder, True)

    root = os.path.join(folder, "example1")
    for extension, payload in _DEMO.items():
        with open(root + "." + extension, "wb") as fh:
            fh.write(zlib.decompress(base64.b64decode(payload)))
    return root


USAGE = """\
SOURCEB - compute and plot the brightness function of a source

usage:
  python3 SOURCEB.py [<root>] [options]

With no <root>, SOURCEB asks which project to compute, exactly as the C
original prompts for the root filename.  From IDLE, where there is no
command line, a .dat file dialog is offered instead.  Pressing ENTER with
nothing typed uses the first project it found; if none was found, the
bundled example stands in so the program never dead-ends.

<root> is the project name without a file extension, not a file name.
SOURCEB reads three files and writes one:

  dat   input data            (required)
  par   potentials            (required, written by SOURCEV)
  opt   optical properties    (required, written by SOURCEA)
  bri   brightness table      (written)

The .par file supplies the cathode temperature and the energy spread, so
it is needed here even though SOURCEB does not use the potentials.

examples:

  python3 SOURCEB.py                         use the bundled example
  python3 SOURCEB.py examples/example1       a named project
  python3 SOURCEB.py examples/example1 --scene out.json

options:
  --scene FILE    also write a drawing for viewer.html
  --log FILE      write the drawing-primitive log
  --png FILE      save the plot as a PNG image
  --no-window     do not open the plot window (for scripts)
  --alref M       maximum beam half angle in the table, in mrad
  --dalpha M      increment of the beam half angle, in mrad
  --xmax M        maximum alpha on the horizontal axis, in mrad
  --intz N        number of intervals on the horizontal axis
  --ymax B        maximum brightness on the vertical axis, in A/cm2/sr
  --intr N        number of intervals on the vertical axis
  --screen y|n    screen output
  --plotter n|h|p plotter output: none, HPGL or PostScript
  --list          list the projects that can be found, then stop
  -h, --help      show this message

  Every option replaces one prompt of the original.  With none of them the
  recommended value is taken, which is what pressing ENTER at every prompt
  does.

the window:

  The plot is shown in a window of its own, so no X11 or plot.h is needed.
    mouse wheel   zoom
    drag          pan
    Escape        close
  Without a display (or without tkinter) the plot is written to a PNG file
  beside the current folder instead, which can be opened by any viewer.

running from an editor:

  IDLE and other editors cannot pass a command line.  Run the file and it
  uses a project it finds; if there is none, it plots a small example that
  is packed into this file, so the window always shows something.
"""


def print_usage(stream):
    stream.write(USAGE)


# ----------------------------------------------------------------------
# finding a project
# ----------------------------------------------------------------------

def _project_label(path_no_ext, cwd):
    """How to show a project: relative when that is shorter, else absolute."""
    try:
        rel = os.path.relpath(path_no_ext, cwd)
    except ValueError:
        # different drive on Windows: a relative path is impossible
        return path_no_ext
    if rel == os.pardir or rel.startswith(os.pardir + os.sep):
        return path_no_ext
    return rel


# directories that never hold source data but can be large or slow to walk
_SKIP_DIRS = {".git", "__pycache__", "node_modules", "venv", ".venv",
              "site-packages", "AppData", "Windows", "Program Files",
              "Program Files (x86)"}

# what a usable project has to consist of
_REQUIRED = ("dat", "par", "opt")


def _scan_dir(top, cwd, max_depth, out, used):
    """Add every project under `top` to `out`, at most max_depth deep."""
    queue = [(top, 0)]
    while queue:
        d, depth = queue.pop(0)
        try:
            names = sorted(os.listdir(d))
        except OSError:
            continue

        for name in names:
            full = os.path.join(d, name)

            if os.path.isdir(full):
                if depth >= max_depth:
                    continue
                if name.startswith(".") or name in _SKIP_DIRS:
                    continue
                queue.append((full, depth + 1))
                continue

            if not name.lower().endswith(".dat"):
                continue

            stem = os.path.join(d, name[:-4])
            if not all(os.path.isfile(stem + "." + e) for e in _REQUIRED):
                continue

            # the same project can be found from more than one starting
            # point; keep the first sighting only
            key = os.path.realpath(full)
            if key in used:
                continue
            used.add(key)

            out.append((_project_label(stem, cwd), full))


def _script_dir():
    """The folder holding this script.

    ``__file__`` is absent when the code is fed to exec() by a host such as
    some editors, so fall back to the working directory rather than raising
    a NameError on the way to the file dialog.
    """
    path = globals().get("__file__")
    if not path:
        return os.getcwd()
    return os.path.dirname(os.path.abspath(path))


def _searched_folders():
    here = _script_dir()
    cwd = os.getcwd()
    out = []
    for d in (cwd, here):
        d = os.path.normpath(d)
        if d not in out:
            out.append(d)
    return out


def find_projects():
    """Return [(root, dat_path)] for every usable project.

    Order matters: the current directory is searched first, then the folder
    holding this script, so a project beside the script always wins over
    one further away.
    """
    cwd = os.getcwd()
    out = []
    used = set()
    for d in _searched_folders():
        if os.path.isdir(d):
            _scan_dir(d, cwd, 3, out, used)
    return out


def _collect_extension(top, extension, max_depth):
    """Return every file with `extension` under `top`, at most max_depth deep."""
    found = []
    queue = [(top, 0)]
    while queue:
        d, depth = queue.pop(0)
        try:
            names = sorted(os.listdir(d))
        except OSError:
            continue
        for name in names:
            full = os.path.join(d, name)
            if os.path.isdir(full):
                if depth >= max_depth:
                    continue
                if name.startswith(".") or name in _SKIP_DIRS:
                    continue
                queue.append((full, depth + 1))
            elif name.lower().endswith(extension):
                found.append(full)
    return found


def explain_missing_project(stream=sys.stdout):
    """Say what is missing, instead of only that something is.

    "No project found" is not much help when the operator has been
    collecting data files: SOURCEB needs three of them per project, and the
    ones it does not read are the ones people forget.
    """
    stream.write("SOURCEB: no usable project was found.\n\n")

    stream.write("A project is three files with the same name in one "
                 "folder:\n")
    stream.write("    <root>.dat   the input data        (you write this)\n")
    stream.write("    <root>.par   the potentials        (SOURCEV makes "
                 "it)\n")
    stream.write("    <root>.opt   optical properties    (SOURCEA makes "
                 "it)\n\n")

    folders = _searched_folders()
    stream.write("Searched:\n")
    for d in folders:
        stream.write("    %s\n" % d)
    stream.write("\n")

    dat_files = []
    for d in folders:
        dat_files.extend(_collect_extension(d, ".dat", 3))

    seen = set()
    unique = []
    for path in dat_files:
        key = os.path.realpath(path)
        if key not in seen:
            seen.add(key)
            unique.append(path)

    if not unique:
        stream.write("No .dat file was found in the folders above.\n")
        stream.write("Put your data files beside this script, or name one:\n")
        stream.write("    python3 SOURCEB.py <root>\n")
        return

    stream.write("Found these .dat files:\n")
    for path in unique:
        stem = path[:-4]
        missing = [e for e in _REQUIRED[1:]
                   if not os.path.isfile(stem + "." + e)]
        if missing:
            stream.write("    %s    <- no matching %s\n"
                         % (path, " / ".join("." + e for e in missing)))
        else:
            stream.write("    %s\n" % path)
    stream.write("\n")

    lonely = [p for p in unique
              if any(not os.path.isfile(p[:-4] + "." + e)
                     for e in _REQUIRED[1:])]
    if lonely:
        missing = [e for e in _REQUIRED[1:]
                   if not os.path.isfile(lonely[0][:-4] + "." + e)]
        stream.write("The %s file is missing, and that is the whole "
                     "problem.\n" % " and ".join("." + e for e in missing))
        stream.write("SOURCEB reads what SOURCEV and SOURCEA computed, so "
                     "those two\nmust be run on the same project first:\n\n")
        stream.write("    python SOURCEV.py %s\n" % (lonely[0][:-4],))
        stream.write("    python SOURCEA.py %s\n" % (lonely[0][:-4],))
        stream.write("\nThen compute the brightness:\n")
        stream.write("    python SOURCEB.py %s\n" % (lonely[0][:-4],))
    else:
        stream.write("All three files exist, so name the project "
                     "explicitly:\n")
        stream.write("    python SOURCEB.py <root>\n")


def list_projects():
    projects = find_projects()
    if not projects:
        explain_missing_project()
        return 1

    sys.stdout.write("Projects that can be used:\n")
    for root, _ in projects:
        sys.stdout.write("  %s\n" % root)
    sys.stdout.write("\nPick one with:  python3 SOURCEB.py <root>\n")
    return 0


def _known_extension(s):
    low = s.lower()
    for ext in (".dat", ".pot", ".par", ".opt", ".bri", ".con", ".ray"):
        if low.endswith(ext):
            return True
    return False


def resolve_project(name):
    """Turn whatever the operator supplied into a project root.

    Accepts a project stem, the folder holding it, or the path of one of
    its files, so "examples/example1", "examples/example1.dat" and
    "C:/work/gun" all work.
    """
    if not name:
        return None

    s = name.strip().strip('"').strip("'")
    if not s:
        return None

    s = os.path.expanduser(s)
    if _known_extension(s):
        s = s.rsplit(".", 1)[0]

    # a folder: take the first project inside it
    if os.path.isdir(s):
        found = []
        _scan_dir(os.path.normpath(s), os.getcwd(), 1, found, set())
        return found[0][0] if found else None

    if all(os.path.isfile(s + "." + e) for e in _REQUIRED):
        return s

    # a bare name that is not beside the current directory, but is beside
    # the script, is the usual case when started from an editor
    here = _script_dir()
    candidate = os.path.join(here, s)
    if all(os.path.isfile(candidate + "." + e) for e in _REQUIRED):
        return candidate

    # The list printed when asking shows "examples/example2" for a project
    # in a subfolder, and people then type just "example2".  Match on the
    # file name alone so both spellings work.
    wanted = os.path.basename(s)
    for label, _dat in find_projects():
        if os.path.basename(label) == wanted:
            return label

    # nothing matched: hand it back so the reader reports exactly which
    # file is missing rather than a guess
    return s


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
    cancels it.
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
        # the window has to be realised before a dialog can be raised above
        # it, otherwise the dialog can open behind the editor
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


def _missing_parts(root):
    """Which of the files a project needs are still absent."""
    return [e for e in _REQUIRED if not os.path.isfile(root + "." + e)]


def _list_projects_on(stream, projects):
    """Name the projects that are ready to use, one per line."""
    if not projects:
        return
    stream.write("Projects ready to use:\n")
    for name, _ in projects:
        stream.write("    %s\n" % name)
    stream.write("\n")


def ask_for_project(initial=None, projects=None, default=None):
    """Ask which project to compute, the way the C original does.

    The original prompts for the root filename at this point.  This port
    has to ask as well: taking whichever project happens to be found first
    is a guess, and a guess computes data the operator never asked for.
    """
    projects = projects or []

    # From IDLE there is no command line to type on, so offer the dialog.
    if _in_idle():
        path = pick_dat_file(initial)
        if path:
            return resolve_project(path)

    if not _can_type():
        return default

    if not projects:
        explain_missing_project()

    _list_projects_on(sys.stdout, projects)

    sys.stdout.write("Enter the root filename of the project to compute.\n")
    if default:
        sys.stdout.write("Press ENTER to accept %s\n" % default)
    else:
        sys.stdout.write("For example:  X-ray   or   examples/example1\n")
    sys.stdout.flush()

    tries = 0
    while tries < 5:
        tries += 1
        try:
            typed = input("Root filename: ")
        except (EOFError, KeyboardInterrupt):
            sys.stdout.write("\n")
            return default

        typed = typed.strip().strip('"').strip("'")
        if not typed:
            return default

        chosen = resolve_project(typed)

        if chosen is None or "dat" in _missing_parts(chosen):
            # Nothing to read: ask again rather than compute something
            # else, which is what the operator would not expect.
            sys.stdout.write("\n  No %s.dat was found.  Try again.\n\n"
                             % (chosen or typed))
            sys.stdout.flush()
            continue

        missing = _missing_parts(chosen)
        if not missing:
            return chosen

        # The name was understood but its partners are absent.  Say which,
        # and how to make them, instead of quietly using another project.
        sys.stdout.write("\n%s.dat is there, but this project also needs:"
                         "\n" % chosen)
        for extension in missing:
            sys.stdout.write("    %s.%s\n" % (chosen, extension))
        sys.stdout.write(
            "\nSOURCEB reads what SOURCEV and SOURCEA computed, so run\n"
            "those two on this project first:\n")
        sys.stdout.write("    python3 SOURCEV.py %s\n" % chosen)
        sys.stdout.write("    python3 SOURCEA.py %s\n\n" % chosen)
        sys.stdout.flush()
        return chosen

    return default


# ----------------------------------------------------------------------
# the plotting window
#
# The C original drew through plot.h onto an X11 display or a plotter.
# Here the same recorded primitives are replayed onto a Tk canvas, so the
# program shows a window of its own without needing plot.h or X11.
# ----------------------------------------------------------------------

# the paper is the page rectangle eminit() reports (0.24 x 0.18), so a
# full view has the same 4:3 shape the viewer uses
PAPER_RATIO = PAGE_HEIGHT / PAGE_WIDTH


class Paper:
    """Map the drawing onto pixels for a given view of the page."""

    def __init__(self, scene, width, height, view=None):
        self.scene = scene
        self.width = float(width)
        self.height = float(height)
        win = scene.get("window") or {}
        self.zmin = win.get("zmin", 0.0)
        self.rmin = win.get("rmin", 0.0)
        self.dz = win.get("zmax", 1.0) - self.zmin
        self.dr = win.get("rmax", 1.0) - self.rmin
        # x0, x1, y0, y1 as fractions of the page
        self.view = tuple(view) if view else (0.0, 1.0, 0.0, 1.0)

    def point(self, z, r):
        fx = (z - self.zmin) / self.dz if self.dz else 0.0
        fy = (r - self.rmin) / self.dr if self.dr else 0.0
        return self.fp(fx, fy)

    def fp(self, fx, fy):
        x0, x1, y0, y1 = self.view
        x = (fx - x0) / (x1 - x0) * self.width
        # r increases upwards on the plot, y increases downwards on screen
        y = self.height - (fy - y0) / (y1 - y0) * self.height
        return x, y

    def text_point(self, col, row):
        """emtext() places strings on a character grid, not at a point."""
        return self.fp((col - 1) / float(COLS), (row - 1) / float(ROWS))

    def cell(self):
        return self.width / float(COLS), self.height / float(ROWS)


def _ink(pen):
    return PEN_STYLE.get(pen, PEN_STYLE[BLACK])


def _full_name(root):
    """The project name without its folder, used for default file names."""
    name = os.path.basename(root.rstrip("/\\")) or "plot"
    while _known_extension(name):
        name = name.rsplit(".", 1)[0]
    return name


def write_png(scene, path, width=1200, scale=2, view=None):
    """Draw the recorded primitives into a PNG file.

    Pillow is optional: without it this returns None and the caller reports
    that no picture could be written.  The drawing is rendered at ``scale``
    times the final size and reduced at the end, which gives the thin
    curve the same smooth edge a viewer would show.
    """
    try:
        from PIL import Image, ImageDraw, ImageFont
    except ImportError:
        return None

    height = int(round(width * PAPER_RATIO))
    W = int(width * scale)
    H = int(height * scale)

    image = Image.new("RGB", (W, H), "white")
    draw = ImageDraw.Draw(image)

    paper = Paper(scene, W, H, view)
    cw, ch = paper.cell()
    size = max(6, int(round(ch * 0.82)))

    font = None
    for name in ("DejaVuSansMono.ttf", "consola.ttf", "cour.ttf",
                 "Courier New.ttf", "LiberationMono-Regular.ttf"):
        try:
            font = ImageFont.truetype(name, size)
            break
        except (IOError, OSError):
            continue
    if font is None:
        try:
            font = ImageFont.load_default(size)
        except TypeError:               # older Pillow has no size argument
            font = ImageFont.load_default()

    current = None
    pen = BLACK
    for op in scene.get("ops", ()):
        kind = op.get("op")
        if kind == "pen":
            pen = op.get("pen", BLACK)

        elif kind == "move":
            current = paper.point(op["x"], op["y"])

        elif kind == "draw":
            here = paper.point(op["x"], op["y"])
            if current is not None:
                colour, weight = _ink(pen)
                draw.line([current, here], fill=colour,
                          width=max(1, int(round(weight * scale))))
            current = here

        elif kind == "text":
            colour, _weight = _ink(pen)
            x, y = paper.text_point(op["col"], op["row"])
            draw.text((x, y), str(op["text"]).rstrip(), fill=colour,
                      font=font, anchor="ls")

    if scale != 1:
        image = image.resize((width, height), Image.LANCZOS)
    image.save(path)
    return path


def _counting(view, px, py, factor, W, H):
    """Zoom about a point, keeping the paper under the cursor still."""
    x0, x1, y0, y1 = view
    fx = x0 + (px / float(W)) * (x1 - x0)
    fy = y0 + ((H - py) / float(H)) * (y1 - y0)

    span_x = (x1 - x0) / factor
    span_y = (y1 - y0) / factor
    # do not let zooming run away in either direction
    if min(span_x, span_y) < 1.e-3 or max(span_x, span_y) > 8.0:
        return list(view)

    nx0 = fx - (px / float(W)) * span_x
    ny0 = fy - ((H - py) / float(H)) * span_y
    return [nx0, nx0 + span_x, ny0, ny0 + span_y]


def show_plot(scene, root=None, png_path=None):
    """Show the drawing in a window.

    Returns True when a window was opened.  Without tkinter (or without a
    display, as on a headless machine) the drawing is written to a PNG file
    instead, so there is always something to look at.
    """
    try:
        import tkinter
    except ImportError:
        return _show_fallback(scene, root, png_path)

    try:
        win = tkinter.Tk()
    except Exception:
        return _show_fallback(scene, root, png_path)

    meta = scene.get("meta") or {}
    name = (meta.get("title") or "").strip() or root or "SOURCEB"
    win.title("SOURCEB - %s" % name)
    win.geometry("1040x860")
    win.minsize(520, 430)
    try:
        win.configure(background="#1c1f26")
    except Exception:
        pass

    state = {"view": [0.0, 1.0, 0.0, 1.0], "drag": None}

    bar = tkinter.Frame(win, background="#1c1f26")
    bar.pack(side="top", fill="x")
    canvas = tkinter.Canvas(win, background="white",
                            highlightthickness=0, borderwidth=0)
    canvas.pack(side="top", fill="both", expand=True, padx=12, pady=(6, 12))

    status = tkinter.Label(win, anchor="w", background="#1c1f26",
                           foreground="#b6bfcc",
                           font=("Consolas", 9) if sys.platform == "win32"
                           else ("TkFixedFont", 9))
    status.pack(side="bottom", fill="x", padx=12, pady=(0, 8))

    def redraw():
        canvas.delete("all")
        W = max(1, canvas.winfo_width())
        H = max(1, canvas.winfo_height())
        paper = Paper(scene, W, H, state["view"])
        cw, ch = paper.cell()
        size = max(5, int(round(ch * 0.82)))
        tkfont = ("Consolas", -size) if sys.platform == "win32" \
            else ("TkFixedFont", -size)

        current = None
        pen = BLACK
        for op in scene.get("ops", ()):
            kind = op.get("op")
            if kind == "pen":
                pen = op.get("pen", BLACK)
            elif kind == "move":
                current = paper.point(op["x"], op["y"])
            elif kind == "draw":
                here = paper.point(op["x"], op["y"])
                if current is not None:
                    colour, weight = _ink(pen)
                    canvas.create_line(current[0], current[1], here[0],
                                       here[1], fill=colour,
                                       width=max(1, weight / 1.2),
                                       capstyle="round")
                current = here
            elif kind == "text":
                colour, _weight = _ink(pen)
                x, y = paper.text_point(op["col"], op["row"])
                canvas.create_text(x, y, text=str(op["text"]).rstrip(),
                                   fill=colour, font=tkfont, anchor="sw")

        winw = scene.get("window") or {}
        units = meta.get("units", "")
        status.configure(
            text="%s   |   %s   |   x %.4g .. %.4g   y %.4g .. %.4g   "
                 "|   %d primitives   |   wheel: zoom, drag: pan"
                 % (name.strip(), units,
                    winw.get("zmin", 0.0), winw.get("zmax", 0.0),
                    winw.get("rmin", 0.0), winw.get("rmax", 0.0),
                    len(scene.get("ops", ()))))

    def save_png():
        path = png_path
        if path is None:
            from tkinter import filedialog
            path = filedialog.asksaveasfilename(
                title="Save the plot",
                defaultextension=".png",
                initialfile="%s.png" % _full_name(root or "plot"),
                filetypes=[("PNG image", "*.png")])
            if not path:
                return
        written = write_png(scene, path, view=state["view"])
        status.configure(text="saved %s" % written if written
                         else "Pillow is needed to save a PNG file")

    def reset():
        state["view"] = [0.0, 1.0, 0.0, 1.0]
        redraw()

    tkinter.Button(bar, text="PNG로 저장", command=save_png).pack(
        side="left", padx=(12, 4), pady=6)
    tkinter.Button(bar, text="원래 크기", command=reset).pack(
        side="left", padx=4, pady=6)
    tkinter.Button(bar, text="닫기", command=win.destroy).pack(
        side="right", padx=12, pady=6)

    def zoom(event, factor):
        W = max(1, canvas.winfo_width())
        H = max(1, canvas.winfo_height())
        state["view"] = _counting(state["view"], event.x, event.y,
                                  factor, W, H)
        redraw()

    canvas.bind("<MouseWheel>",
                lambda e: zoom(e, 1.2 if e.delta > 0 else 1 / 1.2))
    canvas.bind("<Button-4>", lambda e: zoom(e, 1.2))
    canvas.bind("<Button-5>", lambda e: zoom(e, 1 / 1.2))

    def press(event):
        state["drag"] = (event.x, event.y)

    def motion(event):
        if state["drag"] is None:
            return
        ox, oy = state["drag"]
        W = max(1, canvas.winfo_width())
        H = max(1, canvas.winfo_height())
        x0, x1, y0, y1 = state["view"]
        dx = (event.x - ox) / float(W) * (x1 - x0)
        dy = (event.y - oy) / float(H) * (y1 - y0)
        state["view"] = [x0 - dx, x1 - dx, y0 + dy, y1 + dy]
        state["drag"] = (event.x, event.y)
        redraw()

    def release(_event):
        state["drag"] = None

    canvas.bind("<ButtonPress-1>", press)
    canvas.bind("<B1-Motion>", motion)
    canvas.bind("<ButtonRelease-1>", release)
    canvas.bind("<Configure>", lambda _e: redraw())

    win.bind("<Escape>", lambda _e: win.destroy())

    redraw()
    win.mainloop()
    return True


def _show_fallback(scene, root, png_path):
    """No window is possible, so leave a picture and say where it is."""
    path = png_path
    if path is None:
        path = "%s.png" % _full_name(root or "plot")
    written = write_png(scene, path)
    if written:
        say()
        say("No window is available, so the plot was written to:")
        say("     %s" % os.path.abspath(written))
        say("     (open it with any image viewer)")
    else:
        say()
        say("No window is available and Pillow is not installed, so the")
        say("plot has not been drawn.  Install Pillow to get a PNG file:")
        say("     python -m pip install pillow")
    return False


# ----------------------------------------------------------------------
# the command line
# ----------------------------------------------------------------------

def main(argv):
    options = {}
    root = None

    scene_path = None
    log_path = None

    i = 1
    while i < len(argv):
        arg = argv[i]
        if arg in ('-h', '--help'):
            print_usage(sys.stdout)
            return 0
        elif arg == '--list':
            return list_projects()
        elif arg == '--no-window':
            options['noshown'] = True
            i += 1
        elif arg in ('--scene', '--log', '--png') and i + 1 < len(argv):
            if arg == '--scene':
                scene_path = argv[i + 1]
            elif arg == '--log':
                log_path = argv[i + 1]
            else:
                options['png'] = argv[i + 1]
            i += 2
        elif arg in ('--alref', '--dalpha', '--xmax', '--ymax',
                     '--zcen') and i + 1 < len(argv):
            key = arg[2:]
            try:
                options[key] = float(argv[i + 1])
            except ValueError:
                sys.stderr.write("SOURCEB: %s needs a number, got %r\n\n"
                                 % (arg, argv[i + 1]))
                print_usage(sys.stderr)
                return 2
            i += 2
        elif arg in ('--intz', '--intr') and i + 1 < len(argv):
            key = arg[2:]
            try:
                options[key] = int(argv[i + 1])
            except ValueError:
                sys.stderr.write("SOURCEB: %s needs a whole number, "
                                 "got %r\n\n" % (arg, argv[i + 1]))
                print_usage(sys.stderr)
                return 2
            i += 2
        elif arg == '--screen' and i + 1 < len(argv):
            options['screen'] = argv[i + 1][:1].lower()
            i += 2
        elif arg == '--plotter' and i + 1 < len(argv):
            options['plotter'] = argv[i + 1][:1].lower()
            i += 2
        elif arg in ('--scene', '--log', '--png', '--alref', '--dalpha',
                     '--xmax', '--ymax', '--intz', '--intr',
                     '--screen', '--plotter'):
            sys.stderr.write("SOURCEB: %s needs a value\n\n" % arg)
            print_usage(sys.stderr)
            return 2
        elif arg.startswith('-') and arg != '-':
            sys.stderr.write("SOURCEB: unknown option %s\n\n" % arg)
            print_usage(sys.stderr)
            return 2
        elif root is None:
            root = arg
            i += 1
        else:
            sys.stderr.write("SOURCEB: unexpected argument %s\n" % arg)
            sys.stderr.write(
                "        <root> is the project name without an extension,\n"
                "        so there should be only one.\n\n")
            print_usage(sys.stderr)
            return 2

    if root is None:
        # No name given.  Ask for it, the way the C original prompts for the
        # root filename.  Picking whichever project happens to be found
        # first would compute data the operator never asked for.
        projects = find_projects()

        if _can_type():
            root = ask_for_project(projects=projects,
                                   default=projects[0][0] if projects else None)
            if root is None:
                root = _unpack_demo()
                sys.stdout.write(
                    "\nNothing chosen, so the bundled example is being "
                    "used.\n")
        else:
            # No console and no dialog: use the example carried in this
            # file rather than stopping, since there is nothing to ask.
            root = _unpack_demo()
            sys.stdout.write(
                "No project beside this script, so the bundled example is "
                "being used.\n")
            sys.stdout.write("  (use --list to see projects, or name one)\n")

    # A very common mistake is passing a file name.  Say so plainly
    # instead of reporting that "<root>.dat.dat" cannot be opened.
    if root.endswith(('.dat', '.par', '.opt', '.pot', '.bri')):
        sys.stderr.write(
            "SOURCEB: give the project name without an extension.\n"
            "        %r looks like a file name; drop the extension:\n"
            "            python3 SOURCEB.py %s\n\n"
            % (root, root.rsplit('.', 1)[0]))
        print_usage(sys.stderr)
        return 2

    # A project name typed without a path is looked for beside the script.
    root = resolve_project(root) or root

    interactive = not options.get('noshown') and sys.stdin.isatty()
    _set_interactive(interactive)

    try:
        display_heading()
        open_data_files(root)
        set_keywords()
        check_spelling_of_keywords()
        allocate_memory()
        read_title()
        read_source_parameters()
        compute_and_plot_brightness(options)
    except SourceError:
        return 1
    finally:
        if bri_file is not None:
            try:
                bri_file.fh.flush()
            except Exception:
                pass

    meta = {
        "root": param.root,
        "title": title.title,
        "units": "microns" if param.units == 'u' else "millimetres",
        "symmetry": "rotational" if param.sym else "planar",
        "rays": param.lt0,
        "console": console,
    }
    scene = em.scene(meta)

    if log_path:
        with open(log_path, 'w') as fh:
            fh.write("\n".join(em.log) + "\n")

    if scene_path:
        with open(scene_path, 'w') as fh:
            json.dump(scene, fh, indent=1)

    if not options.get('noshown'):
        show_plot(scene, root, options.get('png'))
    elif options.get('png'):
        # Headless run that still asked for a picture: render the PNG
        # directly instead of opening a window.
        written = write_png(scene, options['png'])
        if written:
            say("\nThe plot has been written to:")
            say("     %s" % os.path.abspath(written))
        else:
            say("\nPillow is not installed, so no PNG could be written.")
            say("     python -m pip install pillow")

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))