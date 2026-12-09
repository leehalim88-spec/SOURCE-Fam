#!/usr/bin/env python3
"""
*******************************************************
*                                                     *
*                       SOURCE                        *
*                                                     *
*                     Version 2.0                     *
*                                                     *
* For Analyzing and Designing Electron or Ion Sources *
*                                                     *
*  Copyright (c) Munro's Electron Beam Software Ltd   *
*                     April  2002                     *
*******************************************************

======================================================================

                             Program SOURCEP

  For Plotting Equipotentials and Trajectories in Electron or Ion
  Sources

======================================================================

Python port of SOURCEP.cpp.

The original links against ``plot.h``, the MEBS X11 / pen-plotter
graphics library, and draws through these primitives:

    eminit, emwind, empen, emmove, emdraw, emtext, emfin

That library cannot run in a headless environment, so it is replaced
here by :class:`Recorder`, which

  * emits exactly the same primitive calls in the same order, and
  * turns every call into a drawing op for the bundled web viewer
    (``viewer.html``).

Because the recorder records rather than rasterises, the Python port is
verified bit-for-bit against a C build of SOURCEP linked to a recording
stub: both write the same ``plot.log``.  ``verify_sourcep.py`` does that
comparison on the bundled examples.

Usage
-----
    python3 SOURCEP.py                             # use the bundled example
    python3 SOURCEP.py examples/example1           # a named project
    python3 SOURCEP.py examples/example1 --scene out.json
    python3 SOURCEP.py --list                      # what can be plotted
    python3 SOURCEP.py --help                      # full help

With no project name, the current directory, its ``examples/``
subdirectory and the same two next to this script are searched for a
project that has both a ``.dat`` and a ``.pot`` file, and the first one
found is used.  When nothing is found, a small example that is packed into
this file is used instead, so running the script on its own - from IDLE,
for instance, where there is no command line to type into - still plots
something rather than stopping with a usage screen.

The drawing is then shown in a window of its own (a Tk canvas replaying
the recorded primitives), with no need for X11 or ``plot.h``.  Where no
window can be opened the plot is written to a PNG file instead.

The remaining arguments replace the interactive prompts of the original
(centre coordinates, plot scale, screen/plotter output); with none of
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
# maximum permitted array dimensions
# ----------------------------------------------------------------------

NEQP = 2000    # maximum permitted number of equipotentials
NELE = 200     # maximum permitted number of electrode blocks
NPOL = 200     # maximum permitted number of polepiece blocks
NCAT = 20      # maximum permitted number of cathode regions


# ----------------------------------------------------------------------
# C / IEEE-754 arithmetic helpers
#
# The C++ original relies on IEEE semantics (1.0/0.0 -> inf, sqrt(-1) ->
# NaN, pow(-2.0, 1.69) -> NaN) and never aborts on them.  Python raises
# instead, which would turn a recoverable numeric corner into a crash.
# ----------------------------------------------------------------------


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
    """C sqrt(): a negative argument gives NaN, not an exception."""
    try:
        return math.sqrt(x)
    except ValueError:
        return float('nan')


def cpow(a, b):
    """C pow(): a negative base with a fractional exponent is NaN."""
    try:
        r = a ** b
    except OverflowError:
        return float('inf')
    except ZeroDivisionError:
        return float('inf') if a == 0.0 and b < 0.0 else float('nan')
    if isinstance(r, complex):
        return float('nan')
    return r


# ----------------------------------------------------------------------
# global structures
# ----------------------------------------------------------------------

class ArrayDimensions:
    def __init__(self):
        self.imax = self.jmax = self.imm = self.jmm = 0
        self.ijm = self.ijmm = self.jmaxb = 0
        self.imaxl = self.jmaxl = self.jmaxl0 = 0
        self.imml = self.jmml = self.ijml = self.ijmml = 0


class TitleData:
    def __init__(self):
        self.titlee = ""
        self.titlem = ""
        self.keywords = [""] * 49
        self.keyword1 = [""] * 4
        self.rootm = ""


class ParametersData:
    def __init__(self):
        self.dt = 0.33
        self.pi = math.pi
        self.m = 0
        self.ieqp = 0
        self.iray = 0
        self.sym = 1
        self.axis = 1
        self.root = ""
        self.lmis = 'n'
        self.units = 'm'
        self.it = [[0, 0, 0] for _ in range(NCAT + 1)]
        self.num = 0


class MeshData:
    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None


class MagLensMeshData:
    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None


class ElectrostaticGunData:
    def __init__(self):
        self.z = None
        self.r = None
        self.v = None
        self.rcc = None
        self.il = self.jl = self.ip = self.jp = 0
        self.jaele = self.jbele = self.iaele = self.ibele = None
        self.jadie = self.jbdie = self.iadie = self.ibdie = None
        self.vmin1 = self.vmax1 = self.dv1 = 0.0
        self.vmin2 = self.vmax2 = self.dv2 = 0.0
        self.veqp = None
        self.ieqp = 0
        self.iele = 0
        self.idie = 0


class MagneticLensData:
    def __init__(self):
        self.nsym = 0
        self.ksv = 0
        self.iaxb = 0
        self.z = self.r = self.v = None
        self.z0 = self.b0 = self.zax = self.b = None
        self.il = self.jl = self.ip = self.jp = 0
        self.jl0 = self.jp0 = self.jmaxb = 0
        self.jamag = self.jbmag = self.iamag = self.ibmag = None
        self.vmin = self.vmax = self.dv = 0.0
        self.veqp = None
        self.ieqp = 0
        self.imag = 0
        self.zml = 0.0
        self.at = 0.0
        self.ani = 0.0


class RayData:
    def __init__(self):
        self.zrx = None
        self.nstep = 0


class PlotParameters:
    def __init__(self):
        self.width = 0.0
        self.height = 0.0
        self.zcen = self.rcen = 0.0
        self.scalez = self.scaler = 0.0
        self.zmin = self.zmax = self.rmin = self.rmax = 0.0
        self.x = None
        self.y = None
        self.igt = 1
        self.ihp = 0
        self.ips = 0


class BoundaryParameters:
    def __init__(self):
        self.ya = 0.0
        self.yb = 0.0


arrd = ArrayDimensions()
title = TitleData()
param = ParametersData()
mesh = MeshData()
meshl = MagLensMeshData()
ele = ElectrostaticGunData()
mag = MagneticLensData()
ray = RayData()
plot = PlotParameters()
boun = BoundaryParameters()

# global file handles
dat_file = None
pot_file = None
eqp_file = None
ray_file = None          # binary handle for the .ray trajectory file
mldat_file = None
mlaxb_file = None
mlpot_file = None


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
# spelled out: the colour, and how heavily it is drawn.  WHITE is grey here
# because the paper is white, and the thick pens are the same colours with
# the heavier stroke the plotter would use.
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

# eminit() page fractions.  The real plot.h derives these from the
# graphical terminal or plotter; the viewer uses a fixed 4:3 page so the
# numbers are reproducible.
PAGE_WIDTH = 0.24
PAGE_HEIGHT = 0.18


class Recorder:
    """Replacement for plot.h.

    Records every drawing primitive in call order.  ``log`` holds the
    text form (identical to the C recording stub) and ``ops`` holds the
    structured form consumed by ``viewer.html``.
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
        self.ops.append({"op": "pen", "color": COLOR_NAMES.get(colour, "black"),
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
# also kept in ``console`` so the viewer can show the session transcript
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
# text file access
#
# The C original keeps a per-file line counter beside each FILE* and moves
# it with rewind().  TextFile bundles the two so the translated routines
# can follow the original control flow literally.
# ----------------------------------------------------------------------

class TextFile:
    def __init__(self, fh, name):
        self.fh = fh
        self.name = name
        self.line_number = 0

    def readline(self):
        if self.fh is None:
            return ''
        line = self.fh.readline()
        if line == '':
            return ''
        self.line_number += 1
        return line

    def rewind(self):
        if self.fh is not None:
            self.fh.seek(0)
        self.line_number = 0


# sscanf("%lg%n") accepts a numeric prefix and leaves the rest of the
# text alone, so parse the same way rather than splitting on whitespace.
_NUMBER_RE = re.compile(
    r'[+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?|inf|nan)',
    re.IGNORECASE)


def parse_numbers(s, start=0):
    """Mimic repeated sscanf("%lg%n") calls starting at s[start]."""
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


def read_line(unit):
    """Read the next line of data.

    Returns (nvalues, value) where value is 1-based: value[0] is unused
    and value[1..nvalues] holds the numbers found.  nvalues == 0 at EOF
    or on a line that holds no numbers.
    """
    line = unit.readline()
    if line == '':
        return 0, [0.0]
    values = parse_numbers(line)
    return len(values), [0.0] + values


def find_line(unit, key_word):
    """Find the next line starting with key_word.

    Returns (ifound, line, it) where it is the index of the first
    character after the keyword, i.e. its length plus the leading blanks.
    """
    length = len(key_word)
    if length > 30:
        error_message("key word too long")

    while True:
        line = unit.readline()
        if line == '':
            return False, '', 0

        ispace = 0
        while ispace < len(line) and line[ispace].isspace():
            ispace += 1

        word = line[ispace:ispace + length].lower()
        if len(word) == length and word == key_word:
            return True, line, length + ispace


def reset_ctest(ctest0):
    """Drop a // comment, remove the leading blanks, switch to lower case."""
    i = ctest0.find('//')
    if i != -1:
        ctest0 = ctest0[:i]
    return ctest0.lstrip().lower()


# ----------------------------------------------------------------------
# keywords
# ----------------------------------------------------------------------

def set_keywords():
    kw = title.keywords
    kw[1] = "title"
    kw[2] = "units"
    kw[3] = "unit"
    kw[4] = "rotational symmetry"
    kw[5] = "planar symmetry"
    kw[6] = "with axis"
    kw[7] = "without axis"
    kw[8] = "electrostatic lens"
    kw[9] = "cathode"
    kw[10] = "ion emission"
    kw[11] = "gas ion emission"
    kw[12] = "liquid metal ion emission"
    kw[13] = "magnetic lens"
    kw[14] = "space charge"
    kw[15] = "relativity"
    kw[16] = "energy spread"
    kw[17] = "iccg accuracy"
    kw[18] = "emission edge definition"
    kw[19] = "save trajectories"
    kw[20] = "exit plane"
    kw[21] = "entrance plane"
    kw[22] = "region"
    kw[23] = "temperature"
    kw[24] = "work function"
    kw[25] = "richardson constant"
    kw[26] = "emission ability"
    kw[27] = "mass"
    kw[28] = "charge"
    kw[29] = "heat of evaporation"
    kw[30] = "ionisation potential"
    kw[31] = "ionization potential"
    kw[32] = "lmis coefficient"
    kw[33] = "tip radius"
    kw[34] = "protrusion length"
    kw[35] = "shape factor"
    kw[36] = "emission current"
    kw[37] = "liquid density"
    kw[38] = "surface tension"
    kw[39] = "axial flux densities"
    kw[40] = "position"
    kw[41] = "excitation"
    kw[42] = "rays"
    kw[43] = "cycles"
    kw[44] = "time step factor"
    kw[45] = "convergence"
    kw[46] = "damping"
    kw[47] = "mesh"


def set_keyword1():
    title.keyword1[1] = "electrostatic equipotentials"
    title.keyword1[2] = "magnetic equipotentials"
    title.keyword1[3] = "magnetic flux values"


def check_keywords(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keywords[i]
        if kw and ctest.startswith(kw):
            return i
    return 0


def check_keyword1(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keyword1[i]
        if kw and ctest.startswith(kw):
            return i
    return 0


def check_spelling_of_keywords():
    icheck = 0
    while True:
        ctest0 = dat_file.readline()
        if ctest0 == '':
            break
        ctest = reset_ctest(ctest0)
        icheck = check_keywords(ctest, 1, 47)

        if len(ctest) == 0:
            continue

        if icheck == 0:
            sys.stdout.write(
                "\nWrong spelling of Keyword at Line %d in .dat file\n"
                % dat_file.line_number)
            raise SourceError("wrong keyword", reported=True)
        elif icheck == 47:
            break

    if icheck != 47:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.rewind()


def check_spelling_of_keyword1():
    while True:
        ctest0 = eqp_file.readline()
        if ctest0 == '':
            break
        ctest = reset_ctest(ctest0)
        icheck = check_keyword1(ctest, 1, 3)

        if len(ctest) == 0:
            continue

        key = ord(ctest[0].upper())
        if key < 65 or key > 90:
            continue

        if icheck == 0:
            sys.stdout.write(
                "\nWrong spelling of Keyword at Line %d in .eqp file\n"
                % eqp_file.line_number)
            raise SourceError("wrong keyword", reported=True)

    eqp_file.rewind()


# ----------------------------------------------------------------------
# opening the data files
# ----------------------------------------------------------------------

def open_one_file(root, extension, mode):
    filename = root + "." + extension
    io = " input" if mode[0] == 'r' else "output"

    try:
        fh = open(filename, mode)
    except IOError:
        say("\n***** Error - can't open %s file:  %s " % (io, filename))
        raise SourceError("cannot open " + filename)

    say("     %s    (%6s) " % (filename, io))
    return TextFile(fh, filename)


def open_one_file_2(root, extension, mode, kk):
    filename = root + "." + extension
    io = " input" if mode[0] == 'r' else "output"

    try:
        fh = open(filename, mode)
    except IOError:
        if kk == 1:
            param.ieqp = ele.ieqp = mag.ieqp = 0
        else:
            param.iray = 0
        return None

    if kk == 1:
        param.ieqp = 1
    else:
        param.iray = 1
    say("     %s    (%6s) " % (filename, io))
    return TextFile(fh, filename)


def set_default_parameters():
    param.m = 0        # flag for a magnetic lens (0 = none)
    param.units = 'm'  # basic unit, 'm' = millimetres, 'u' = microns
    param.sym = 1      # rotational symmetry
    param.axis = 1     # system has a symmetry axis
    param.dt = 0.33    # time step control factor
    mag.zml = 0.0      # displacement of the magnetic lens
    mag.at = 0.0       # excitation of the magnetic lens
    mag.iaxb = 0       # axial flux densities (0 = off)

    param.pi = 4.0 * math.atan(1.0)


def write_heading():
    say()
    say()
    say("     ******************************************************************")
    say("     *                                                                *")
    say("     *                          SOURCE V2.0                           *")
    say("     *                                                                *")
    say("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    say("     *                                                                *")
    say("     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *")
    say("     *                                                                *")
    say("     ******************************************************************")
    say()
    say()
    say("      Program SOURCEP   For Plotting Equipotentials and Trajectories")
    say("      ---------------   --------------------------------------------")
    say("                        in Electron or Ion Sources")
    say("                        --------------------------")
    say()
    say()


# the C code keeps plain malloc'ed vectors; Python lists sized the same way
# are all that is needed.  The 1-based index convention is preserved.

def new_double_vector(nl, nh):
    return [0.0] * (nh - nl + 1)


def new_int_vector(nl, nh):
    return [0] * (nh - nl + 1)


def delete_double_vector(p, nl):
    pass


def delete_int_vector(p, nl):
    pass


def _ch(s, i):
    """C char access: out-of-range reads yield the terminating NUL."""
    return s[i] if 0 <= i < len(s) else '\0'


def open_source_files(root):
    param.root = root

    say("\nOpening files:")

    global dat_file, pot_file, eqp_file, ray_file
    dat_file = open_one_file(param.root, "dat", "r")
    pot_file = open_one_file(param.root, "pot", "r")
    eqp_file = open_one_file_2(param.root, "eqp", "r", 1)
    ray_file = open_one_file_2(param.root, "ray", "rb", 2)

    # set the default title as the root filename
    title.titlee = param.root


# ----------------------------------------------------------------------
# reading the electrostatic source data
# ----------------------------------------------------------------------

def set_source_array_dimensions():
    value = [0.0]

    # find a line starting with "mesh"
    ifound, line, it = find_line(dat_file, "mesh")
    if not ifound:
        error_message("Keyword <<Mesh>> has not been specified")

    # read maximum mesh line number jmax in the z direction
    nvalues, value = read_line(dat_file)
    arrd.jmax = int(value[nvalues])

    # read maximum mesh line number imax in the r direction
    while True:
        nvalues, value = read_line(dat_file)
        if nvalues == 0:
            break
        arrd.imax = int(value[1])

    dat_file.rewind()

    # set some relevant array dimensions
    arrd.imm = 2 * arrd.imax - 1
    arrd.jmm = 2 * arrd.jmax - 1
    arrd.ijm = arrd.imax * arrd.jmax
    arrd.ijmm = arrd.imm * arrd.jmm


def allocate_source_memory():
    say("\nAllocating memory for arrays")

    mesh.z = new_double_vector(0, arrd.ijm + 1)
    mesh.r = new_double_vector(0, arrd.ijm + 1)
    mesh.rcz = new_double_vector(0, arrd.ijm + 1)
    mesh.rcr = new_double_vector(0, arrd.ijm + 1)

    ele.z = new_double_vector(0, arrd.ijmm + 1)
    ele.r = new_double_vector(0, arrd.ijmm + 1)
    ele.v = new_double_vector(0, arrd.ijmm + 1)
    ele.rcc = new_double_vector(0, arrd.imm + 1)

    ele.jaele = new_int_vector(0, NELE + 1)
    ele.jbele = new_int_vector(0, NELE + 1)
    ele.iaele = new_int_vector(0, NELE + 1)
    ele.ibele = new_int_vector(0, NELE + 1)

    ele.jadie = new_int_vector(0, NELE + 1)
    ele.jbdie = new_int_vector(0, NELE + 1)
    ele.iadie = new_int_vector(0, NELE + 1)
    ele.ibdie = new_int_vector(0, NELE + 1)

    ele.veqp = new_double_vector(0, NEQP + 1)


def read_source_title():
    ifound, line, it = find_line(dat_file, "title")

    if ifound:
        length = len(line)

        # find the first non-blank character
        i1 = it + 1
        while i1 < length and line[i1].isspace():
            i1 += 1

        # the C loop copies line[i1..length], where line[length] is the
        # terminating NUL, so the stored title ends at the end of the line
        title.titlee = line[i1:length]


def read_units():
    line_number = 0
    ifound, line, it = find_line(dat_file, "units")
    if not ifound:
        dat_file.rewind()
        ifound1, line, it = find_line(dat_file, "unit")
    else:
        ifound1 = 0

    if ifound or ifound1:
        length = len(line)

        # find the first non-blank character
        i1 = it + 1
        while i1 < length and line[i1].isspace():
            i1 += 1

        term = line[i1:length].lower()

        if term.startswith("mm"):
            param.units = 'm'
        elif term.startswith("micron"):
            param.units = 'u'
        else:
            error_message("UNITS can only be specifies as mm or microns")

    dat_file.rewind()


def read_cathode_data():
    num = 0
    ic1 = [0] * (NCAT + 1)
    ic2 = [0] * (NCAT + 1)
    icx = [0] * (NCAT + 1)
    n0 = [0] * (NCAT + 1)

    ifound, line, it = find_line(dat_file, "cathode")

    if ifound:
        while True:
            # find a line starting with "region"
            ifound0, line, it0 = find_line(dat_file, "region")

            nvalues = 0
            if ifound0:
                num += 1
                if num > NCAT:
                    error_message("Too many cathode regions")

                ln0 = dat_file.line_number

                if num == 1:
                    ic1[1] = 1
                    ic2[1] = arrd.imax

                values = parse_numbers(line, it0)
                nvalues = len(values)
                if nvalues == 2:
                    ic1[num] = int(values[0])
                    ic2[num] = int(values[1])

                # the C code rewinds and re-reads the same number of lines
                # so that the file position and line count stay consistent
                dat_file.rewind()
                for _ in range(ln0):
                    read_line(dat_file)
            if not ifound0:
                break

    # when num > 0, rearrange the regions in mesh number order
    if num > 0:
        param.num = num

        for n in range(1, num + 1):
            icx[n] = ic2[n]

        for n in range(1, num + 1):
            ic0 = 0
            l0 = 1
            for l in range(1, num + 1):
                if ic0 < icx[l]:
                    ic0 = icx[l]
                    l0 = l
            n0[n] = l0
            icx[l0] = 0

        for n in range(1, num + 1):
            param.it[n][1] = ic1[n0[n]]
            param.it[n][2] = ic2[n0[n]]

    dat_file.rewind()


def read_liquid_metal_ion_emission():
    param.lmis = 'n'
    ifound, line, it = find_line(dat_file, "liquid metal ion emission")
    if ifound:
        param.lmis = 'y'
    dat_file.rewind()


def read_rotational_symmetry():
    ifound, line, it = find_line(dat_file, "rotational symmetry")
    if ifound:
        param.sym = 1
    dat_file.rewind()


def read_planar_symmetry():
    ifound, line, it = find_line(dat_file, "planar symmetry")
    if ifound:
        param.sym = 0
    dat_file.rewind()


def read_with_axis():
    ifound, line, it = find_line(dat_file, "with axis")
    if ifound:
        param.axis = 1
    dat_file.rewind()


def read_without_axis():
    ifound, line, it = find_line(dat_file, "without axis")
    if ifound:
        param.axis = 0
    dat_file.rewind()


def check_symmetry_conditions():
    if param.sym == 1 and param.axis == 1:
        return
    if param.sym == 0 and param.axis == 1:
        return
    if param.sym == 0 and param.axis == 0:
        return
    error_message('"Without axis" not permitted with "Rotational symmetry"')


def read_time_step_factor():
    """Read the time step control factor from the .dat file.

    Note that SOURCEA reads this from the .con file; SOURCEP takes it
    straight from the .dat file.
    """
    ifound, line, it = find_line(dat_file, "time step factor")

    if ifound:
        values = parse_numbers(line, it)
        if len(values) < 1:
            error_message(
                "TIME STEP FACTOR should be specified by one parameter")
        param.dt = float(values[0])

    dat_file.rewind()


def read_magnetic_lens():
    ifound, line, it = find_line(dat_file, "magnetic lens")

    if ifound:
        param.m = 1

        length = len(line)
        i1 = 0
        for i in range(1, length + 1):
            if _ch(line, i).isalpha():
                i1 = i + 14
                break

        if length > i1 + 1:
            iend = i1
            for i in range(length, i1, -1):
                iend = i
                c = _ch(line, i)
                if c.isalpha() or c.isdigit():
                    break

            istart = iend
            for i in range(iend, i1, -1):
                istart = i
                if _ch(line, i).isspace():
                    istart += 1
                    break

            title.rootm = line[istart:iend + 1]
        else:
            title.rootm = ""

        # initialise zml and at
        mag.zml = 0.0
        mag.at = 0.0

        ln0 = dat_file.line_number

        # find a line starting with "position"
        ifound1, line, it1 = find_line(dat_file, "position")

        if ifound1:
            values = parse_numbers(line, it1)
            if len(values) != 1:
                error_message("POSITION should be specified by one value")

            mag.zml = (1.e-6 * values[0] if param.units == 'u'
                       else 1.e-3 * values[0])

        # find a line starting with "excitation"
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound2, line, it2 = find_line(dat_file, "excitation")

        if ifound2:
            values = parse_numbers(line, it2)
            if len(values) != 1:
                error_message("EXCITATION should be specified by one value")
            mag.at = float(values[0])

        # find a line starting with "axial flux densities"
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound3, line, it3 = find_line(dat_file, "axial flux densities")
        if ifound3:
            mag.iaxb = 1

    dat_file.rewind()


def read_one_table_data(aux, m, n, unit, imax, jmax):
    """Read one table of mesh data.

    Returns (ncolumn, nrow).  ``aux`` is written at
    aux[(j-1)*imax + nrow], matching the C indexing.
    """
    value = new_double_vector(0, jmax + 1)

    # read the mesh line numbers in the z direction
    nvalues, value = read_line(unit)

    if nvalues < 2:
        error_message("Too few principal mesh lines in z direction")
    if nvalues > jmax:
        error_message("Too many principal mesh lines in z direction")

    ncolumn = nvalues
    for j in range(1, ncolumn + 1):
        m[j] = int(value[j])

    # read n[] = principal mesh line numbers in the r direction and the
    # coordinates at the principal mesh points
    nrow = 0
    while True:
        nvalues, value = read_line(unit)
        if nvalues == 0:
            break
        if nvalues != ncolumn + 1:
            error_message("Wrong number of coordinates in data table")

        nrow += 1
        if nrow > imax:
            error_message("Too many rows of coordinates in data table")

        n[nrow] = int(value[1])

        # coordinates converted to metres
        scale = 1.e-6 if param.units == 'u' else 1.e-3
        for j in range(1, ncolumn + 1):
            aux[(j - 1) * imax + nrow] = scale * value[j + 1]

    delete_double_vector(value, 0)
    return ncolumn, nrow


def check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2):
    if ncolumn2 != ncolumn:
        error_message("different column numbers in two input data tables")
    if nrow2 != nrow:
        error_message("different row numbers in two input data tables")
    for i in range(1, ncolumn + 1):
        if m2[i] != m[i]:
            error_message(
                "different principal mesh numbers in two input data tables")
    for i in range(1, nrow + 1):
        if n2[i] != n[i]:
            error_message(
                "different principal mesh numbers in two input data tables")


def set_curvature_centre(i, rc):
    z2 = mesh.z[i]
    r2 = mesh.r[i]
    z1 = mesh.z[i + 1]
    r1 = mesh.r[i + 1]
    z0 = 0.5 * (z1 + z2)
    z21 = z2 - z1
    r21 = r2 - r1
    h = 0.5 * csqrt(z21 * z21 + r21 * r21)
    b = csqrt(rc * rc - h * h) if abs(rc) >= h else 0.0
    al = abs(math.atan2(z21, r21))
    zx = z0 - b * math.cos(al)
    return zx


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    """Return (px, py) on either a straight line or a circular arc."""
    if rc == 0.0:
        px = x1 + (x2 - x1) * t
        py = y1 + (y2 - y1) * t
        return px, py

    pi = 4.0 * math.atan(1.0)
    signrc = 1.0 if rc > 0.0 else -1.0
    xm = 0.5 * (x1 + x2)
    ym = 0.5 * (y1 + y2)
    dx = x2 - x1
    dy = y2 - y1
    ds = csqrt(dx * dx + dy * dy)
    s0 = rc * rc - 0.25 * ds * ds
    if s0 < 0.0:
        error_message("Radius of curvature too small")
    else:
        s0 = csqrt(s0)

    xc = xm - signrc * slt * cdiv(s0 * dy, ds)
    yc = ym + signrc * slt * cdiv(s0 * dx, ds)
    theta1 = math.atan2(y1 - yc, x1 - xc)
    theta2 = math.atan2(y2 - yc, x2 - xc)

    if abs(theta2 - theta1) > 1.01 * pi:
        if theta1 < 0.0:
            theta1 += 2. * pi
        if theta2 < 0.0:
            theta2 += 2. * pi
    elif abs(theta2 - theta1) >= 0.99 * pi:
        if slt > 0.0:
            if rc > 0.0 and theta1 > 0.0:
                theta1 -= 2.0 * pi
            if rc < 0.0 and theta1 < 0.0:
                theta1 += 2.0 * pi
        if slt < 0.0:
            if rc > 0.0 and theta1 < 0.0:
                theta1 += 2.0 * pi
            if rc < 0.0 and theta1 > 0.0:
                theta1 -= 2.0 * pi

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


def set_mesh_point_coordinates(z, r, za, ra, zb, rb, zc, rc, zd, rd,
                               rcl, rcr, rct, rcb, rc1, rc2, ax,
                               ja, jb, ia, ib, imm):
    """Set the z and r coordinates inside a block using a Coons patch."""
    fjba = float(jb - ja)
    fiba = float(ib - ia)

    p1x0, p1y0 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 0.0, -1.0)
    p1x1, p1y1 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 1.0, -1.0)
    p3x0, p3y0 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 0.0, -1.0)
    p3x1, p3y1 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 1.0, -1.0)

    rc21 = rc2 - rc1
    for j in range(ja, jb + 1):
        if ax == 0.0:
            u = float(j - ja) / fjba
        else:
            n = j - ja
            # C: (j-ja == 2*((j-ja)/2)) with integer division
            if n == 2 * (n // 2):
                rx = rc1 * cpow(ax, float(n))
            else:
                rx = 0.5 * rc1 * (cpow(ax, float(n - 1)) + cpow(ax, float(n + 1)))
            u = cdiv(rx - rc1, rc21)

        p1x, p1y = straight_line_or_circle_arc(za, ra, zc, rc, rcb, u, -1.0)
        p3x, p3y = straight_line_or_circle_arc(zb, rb, zd, rd, rct, u, -1.0)

        for i in range(ia, ib + 1):
            v = 1.0 - float(i - ia) / fiba
            p2x, p2y = straight_line_or_circle_arc(za, ra, zb, rb, rcl, v, 1.0)
            p4x, p4y = straight_line_or_circle_arc(zc, rc, zd, rd, rcr, v, 1.0)
            z[(j - 1) * imm + i] = (
                (1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                - (1.0 - u) * (1.0 - v) * p1x0 - u * (1 - v) * p1x1
                - (1.0 - u) * v * p3x0 - u * v * p3x1)
            r[(j - 1) * imm + i] = (
                (1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                - (1.0 - u) * (1.0 - v) * p1y0 - u * (1 - v) * p1y1
                - (1.0 - u) * v * p3y0 - u * v * p3y1)


def set_source_z_and_r_coordinates(m, n, i, j, nrow):
    ia = 2 * n[i - 1] - 1   # mesh point number i on the upper edge
    ib = 2 * n[i] - 1       # mesh point number i on the lower edge
    ja = 2 * m[j - 1] - 1   # mesh point number j on the left edge
    jb = 2 * m[j] - 1       # mesh point number j on the right edge

    # if the radii of curvature near the axis are both positive and
    # concentric, set the factor ax for exponential interpolation
    iaxis = (j - 2) * arrd.imax + nrow
    rc1 = mesh.rcz[iaxis - 1]
    rc2 = mesh.rcz[arrd.imax + iaxis - 1]
    fjba = 1.0 / float(jb - ja)
    ax = 0.0
    if rc1 > 0.0 and rc2 > 0.0:
        z10 = set_curvature_centre(iaxis - 1, rc1)
        z20 = set_curvature_centre(arrd.imax + iaxis - 1, rc2)
        if abs(z10 - z20) < 0.001 * rc2:
            ax = cpow(cdiv(rc2, rc1), fjba)

    # set the z and r coordinates at the four vertices of the block
    iaa = (j - 2) * arrd.imax + i - 1
    iba = (j - 2) * arrd.imax + i
    iab = (j - 1) * arrd.imax + i - 1
    ibb = (j - 1) * arrd.imax + i

    zaa = mesh.z[iaa]
    zba = mesh.z[iba]
    zab = mesh.z[iab]
    zbb = mesh.z[ibb]

    raa = mesh.r[iaa]
    rba = mesh.r[iba]
    rab = mesh.r[iab]
    rbb = mesh.r[ibb]

    # radii of curvature on the four sides of the block
    rcl = mesh.rcz[iaa]
    rcr = mesh.rcz[iab]
    rct = mesh.rcr[iaa]
    rcb = mesh.rcr[iba]

    set_mesh_point_coordinates(ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
                               zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax,
                               ja, jb, ia, ib, arrd.imm)


def compact_coordinate_values(z, ip, jp, imm):
    k = 0
    for j in range(1, jp + 1):
        l = (j - 1) * imm
        for _ in range(1, ip + 1):
            k += 1
            l += 1
            z[k] = z[l]


def read_source_mesh_data():
    m = new_int_vector(0, arrd.jmax + 1)
    n = new_int_vector(0, arrd.imax + 1)
    m2 = new_int_vector(0, arrd.jmax + 1)
    n2 = new_int_vector(0, arrd.imax + 1)

    ifound, line, it = find_line(dat_file, "mesh")
    if not ifound:
        error_message("cannot find MESH as the beginning of FE mesh tables")

    # mesh.z[] = z-coordinates at the principal mesh points
    ncolumn, nrow = read_one_table_data(mesh.z, m, n, dat_file,
                                        arrd.imax, arrd.jmax)

    # mesh.r[] = r-coordinates at the principal mesh points
    ncolumn2, nrow2 = read_one_table_data(mesh.r, m2, n2, dat_file,
                                          arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    # mesh.rcz[] = radii of curvature in z at the principal mesh points
    ncolumn2, nrow2 = read_one_table_data(mesh.rcz, m2, n2, dat_file,
                                          arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    # mesh.rcr[] = radii of curvature in r at the principal mesh points
    ncolumn2, nrow2 = read_one_table_data(mesh.rcr, m2, n2, dat_file,
                                          arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    # check and reset the values of mesh.z and mesh.r near the axis when
    # rcz near the axis is not zero
    for j in range(1, ncolumn + 1):
        iaxis = (j - 1) * arrd.imax + nrow
        rc = mesh.rcz[iaxis - 1]
        if rc != 0.0:
            if j == 1:
                zc0 = mesh.z[iaxis] - rc
            signrc = 1.0 if rc > 0.0 else -1.0

            zc = mesh.z[iaxis] - rc

            if abs(zc - zc0) < 0.05 * abs(rc):
                if mesh.r[iaxis - 1] > abs(rc):
                    mesh.r[iaxis - 1] = abs(rc)
                mesh.z[iaxis - 1] = (zc0 + csqrt(
                    rc * rc - mesh.r[iaxis - 1] * mesh.r[iaxis - 1]) * signrc)

    # number of finite elements in the z and r directions
    ele.il = n[nrow] - 1
    ele.jl = m[ncolumn] - 1

    if ele.il > arrd.imax:
        error_message("Too many mesh lines in r direction")
    if ele.jl > arrd.jmax:
        error_message("Too many mesh lines in z direction")

    # number of mesh points in the z and r directions
    ele.ip = 2 * ele.il + 1
    ele.jp = 2 * ele.jl + 1

    # set ncur for the row number inside the emission area
    if param.lmis == 'n':
        ncur = nrow
        zcat = -1.e6
        for k in range(1, param.num + 1):
            for i in range(1, nrow + 1):
                if param.it[k][1] <= n[i] <= param.it[k][2]:
                    if mesh.rcz[i] > 0.0 and zcat < mesh.z[i]:
                        zcat = mesh.z[i]
                        ncur = i + 1
    else:
        ncur = nrow

    # set the z and r coordinates for each principal block of the mesh
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_source_z_and_r_coordinates(m, n, i, j, ncur)

    # compact the coordinate values in z[] and r[]
    compact_coordinate_values(ele.z, ele.ip, ele.jp, arrd.imm)
    compact_coordinate_values(ele.r, ele.ip, ele.jp, arrd.imm)

    # set the r coordinates at the axis exactly to zero
    ipjp = ele.ip * ele.jp
    for i in range(ele.ip, ipjp + 1, ele.ip):
        ele.r[i] = 0.0

    # ele.rcc = radii of curvature at each mesh point on the cathode surface
    for i in range(1, nrow):
        i1 = 2 * n[i] - 1
        i2 = 2 * n[i + 1] - 1
        for ii in range(i1, i2):
            ele.rcc[ii] = mesh.rcz[i]
    ele.rcc[ele.ip] = mesh.rcz[nrow - 1]

    delete_int_vector(m, 0)
    delete_int_vector(n, 0)
    delete_int_vector(m2, 0)
    delete_int_vector(n2, 0)


def read_electrode_data():
    # read each line specifying the electrode data
    ele.iele = 0
    while True:
        nvalues, value = read_line(dat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in electrode data")
        ele.iele += 1
        ele.jaele[ele.iele] = int(value[1])
        ele.jbele[ele.iele] = int(value[2])
        ele.iaele[ele.iele] = int(value[3])
        ele.ibele[ele.iele] = int(value[4])

    # read the positions of the dielectrics
    ele.idie = 0
    while True:
        nvalues, value = read_line(dat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in electrode data")
        ele.idie += 1
        ele.jadie[ele.idie] = int(value[1])
        ele.jbdie[ele.idie] = int(value[2])
        ele.iadie[ele.idie] = int(value[3])
        ele.ibdie[ele.idie] = int(value[4])


def read_source_potentials():
    # skip over four lines of the .pot file
    read_line(pot_file)
    read_line(pot_file)
    read_line(pot_file)
    read_line(pot_file)

    # j5 = first multiple of 5 equal to or greater than ele.jp
    j5 = ((ele.jp + 4) // 5) * 5

    # read the values of ele.v in groups of 5
    jc = 5
    while jc <= j5:
        ja = jc - 4
        jb = jc
        if jb > ele.jp:
            jb = ele.jp

        read_line(pot_file)

        for i in range(1, ele.ip + 1):
            nvalues, value = read_line(pot_file)
            k = 1
            for j in range(ja, jb + 1):
                ele.v[(j - 1) * ele.ip + i] = value[k + 1]
                k += 1
        read_line(pot_file)
        jc += 5
    read_line(pot_file)


def read_electrostatic_source_data():
    set_source_array_dimensions()
    allocate_source_memory()

    say("\nReading Data")

    read_source_title()
    read_units()
    read_rotational_symmetry()
    read_planar_symmetry()
    read_with_axis()
    read_without_axis()
    check_symmetry_conditions()
    read_time_step_factor()
    read_cathode_data()
    read_liquid_metal_ion_emission()
    read_magnetic_lens()
    read_source_mesh_data()
    read_electrode_data()
    read_source_potentials()


# ----------------------------------------------------------------------
# reading the magnetic lens data
# ----------------------------------------------------------------------

def open_mag_lens_files():
    global mldat_file, mlaxb_file, mlpot_file

    if len(title.rootm) == 0:
        raise SourceError("magnetic lens root filename not given")

    say("\nOpening files:\n")

    if mag.iaxb:
        mlaxb_file = open_one_file(title.rootm, "axb", "r")
    else:
        mldat_file = open_one_file(title.rootm, "dat", "r")
        mlpot_file = open_one_file(title.rootm, "pot", "r")


def set_mag_lens_array_dimensions():
    value = [0.0]

    # read arrd.jmaxb for the axial magnetic flux density distribution
    if mag.iaxb:
        # skip over 7 lines
        for _ in range(7):
            read_line(mlaxb_file)

        arrd.jmaxb = 0
        while True:
            nvalues, value = read_line(mlaxb_file)
            if nvalues == 2:
                arrd.jmaxb += 1
            else:
                break
        mlaxb_file.rewind()

    else:
        # read the magnetic scalar or vector potential from mlpot_file
        read_line(mlpot_file)
        read_line(mlpot_file)
        line = mlpot_file.readline()
        # C reads line[9..18] to decide which program produced the file
        term = line[9:19].lower()

        mag.ksv = 0
        if term == "potentials":
            mag.ksv = 1
        if term == "magnetic f":
            mag.ksv = 2

        if mag.ksv == 0:
            error_message(
                "Wrong version of magnetic lens program has been used")

        mlpot_file.rewind()

        # skip over three lines on mldat_file
        read_line(mldat_file)                     # skip one line
        nvalues, value = read_line(mldat_file)     # read mag.nsym
        mag.nsym = int(value[2]) if nvalues >= 2 else 0
        read_line(mldat_file)                     # skip one line

        # read maximum mesh line number jmaxl in the z direction
        nvalues, value = read_line(mldat_file)
        arrd.jmaxl0 = int(value[nvalues])
        arrd.jmaxl = arrd.jmaxl0 if mag.nsym == 0 else 2 * arrd.jmaxl0 - 1

        # read maximum mesh line number imaxl in the r direction
        while True:
            nvalues, value = read_line(mldat_file)
            if nvalues == 0:
                break
            arrd.imaxl = int(value[1])

        mldat_file.rewind()

        arrd.imml = 2 * arrd.imaxl - 1
        arrd.jmml = 2 * arrd.jmaxl - 1
        arrd.ijml = arrd.imaxl * arrd.jmaxl
        arrd.ijmml = arrd.imml * arrd.jmml


def allocate_mag_lens_memory():
    if mag.iaxb:
        mag.z0 = new_double_vector(0, arrd.jmaxb + 1)
        mag.b0 = new_double_vector(0, arrd.jmaxb + 1)

        mag.zax = new_double_vector(0, arrd.jmm + 1)
        mag.b = new_double_vector(0, arrd.jmm + 1)
    else:
        meshl.z = new_double_vector(0, arrd.ijml + 1)
        meshl.r = new_double_vector(0, arrd.ijml + 1)
        meshl.rcz = new_double_vector(0, arrd.ijml + 1)
        meshl.rcr = new_double_vector(0, arrd.ijml + 1)

        mag.z = new_double_vector(0, arrd.ijmml + 1)
        mag.r = new_double_vector(0, arrd.ijmml + 1)
        mag.v = new_double_vector(0, arrd.ijmml + 1)

        mag.jamag = new_int_vector(0, NPOL + 1)
        mag.jbmag = new_int_vector(0, NPOL + 1)
        mag.iamag = new_int_vector(0, NPOL + 1)
        mag.ibmag = new_int_vector(0, NPOL + 1)

        mag.veqp = new_double_vector(0, NEQP + 1)


def read_magnetic_lens_title():
    # a blank title to start with
    title.titlem = " "

    if mag.iaxb:
        title.titlem = mlaxb_file.readline()
        for _ in range(6):
            read_line(mlaxb_file)
    else:
        title.titlem = mldat_file.readline()
        read_line(mldat_file)
        read_line(mldat_file)


def calculate_cubic_spline_coefficients(x, y, n, s, a, d):
    """Cubic spline coefficients with zero end curvature."""
    for i in range(1, n):
        d[i] = x[i + 1] - x[i]

    for i in range(2, n):
        s[i] = 6.0 * (cdiv(y[i + 1] - y[i], d[i])
                      - cdiv(y[i] - y[i - 1], d[i - 1]))
        a[i] = 2.0 * (d[i - 1] + d[i])

    # step 1 - gaussian elimination
    for i in range(3, n):
        p = cdiv(d[i - 1], a[i - 1])
        s[i] -= p * s[i - 1]
        a[i] -= p * d[i - 1]

    # step 2 - backward substitution
    if n - 1 >= 1:
        s[n - 1] = cdiv(s[n - 1], a[n - 1])
    for j in range(2, n - 1):
        i = n - j
        s[i] = cdiv(s[i] - d[i] * s[i + 1], a[i])

    # zero end curvature
    s[1] = 0.0
    s[n] = 0.0


def interpolate_flux_densities(z0, b0, n0, z, b, n):
    """Interpolate the flux density distribution along the axis."""
    s = new_double_vector(0, n0 + 1)
    t = new_double_vector(0, n0 + 1)
    u = new_double_vector(0, n0 + 1)

    calculate_cubic_spline_coefficients(z0, b0, n0, s, t, u)

    i = 1
    j = 0

    # The C original is a label machine (label1..label4 plus `goto label2`
    # back-edges).  `advance_j` records the `goto label1` exit from the
    # inner loop; any other exit goes to label4.
    jp = 0
    while True:
        # label1
        j += 1
        jp = j + 1
        if jp > n0:
            break

        h = z0[jp] - z0[j]
        as_ = cdiv(s[j], 6.0 * h)
        bs = cdiv(s[jp], 6.0 * h)
        cs = cdiv(b0[j], h) - s[j] * h / 6.0
        ds = cdiv(b0[jp], h) - s[jp] * h / 6.0

        # label2
        advance_j = False
        while True:
            if z[i] <= z0[1]:
                b[i] = b0[1]
            elif z[i] >= z0[n0]:
                b[i] = b0[n0]
            elif z[i] > z0[jp]:
                advance_j = True
                break
            else:
                d1 = z0[jp] - z[i]
                d2 = z[i] - z0[j]
                b[i] = (as_ * d1 * d1 * d1 + bs * d2 * d2 * d2
                        + cs * d1 + ds * d2)

            # label3
            i += 1
            if not (i <= n and jp <= n0):
                break

        if advance_j:
            continue
        break

    # label4
    if jp > n0 and i < n:
        for k in range(1, n + 1):
            b[k] = b0[n0]

    delete_double_vector(s, 0)
    delete_double_vector(t, 0)
    delete_double_vector(u, 0)


def read_axial_magnetic_fields():
    mag.jmaxb = arrd.jmaxb

    # minimum and maximum z over the gun region
    zmin = zmax = ele.z[1]
    ipjp = ele.ip * ele.jp
    for i in range(1, ipjp + 1):
        if zmin > ele.z[i]:
            zmin = ele.z[i]
        if zmax < ele.z[i]:
            zmax = ele.z[i]

    # positions of the axial mesh points
    dz = cdiv(zmax - zmin, float(ele.jp))
    mag.zax[1] = zmin
    for j in range(2, ele.jp):
        mag.zax[j] = mag.zax[j - 1] + dz
    mag.zax[ele.jp] = zmax

    # read mag.b0 from mlaxb_file
    for i in range(1, mag.jmaxb + 1):
        nvalues, value = read_line(mlaxb_file)
        mag.z0[i] = (1.e-6 * value[1] + mag.zml if param.units == 'u'
                     else 1.e-3 * value[1] + mag.zml)
        mag.b0[i] = value[2]
    mlaxb_file.rewind()

    interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb,
                               mag.zax, mag.b, arrd.jmm)


def set_mag_lens_z_and_r_coordinates(m, n, i, j):
    ia = 2 * n[i - 1] - 1
    ib = 2 * n[i] - 1
    ja = 2 * m[j - 1] - 1
    jb = 2 * m[j] - 1

    iaa = (j - 2) * arrd.imaxl + i - 1
    iba = (j - 2) * arrd.imaxl + i
    iab = (j - 1) * arrd.imaxl + i - 1
    ibb = (j - 1) * arrd.imaxl + i

    zaa = meshl.z[iaa]
    zba = meshl.z[iba]
    zab = meshl.z[iab]
    zbb = meshl.z[ibb]

    raa = meshl.r[iaa]
    rba = meshl.r[iba]
    rab = meshl.r[iab]
    rbb = meshl.r[ibb]

    rcl = meshl.rcz[iaa]
    rcr = meshl.rcz[iab]
    rct = meshl.rcr[iaa]
    rcb = meshl.rcr[iba]

    set_mesh_point_coordinates(mag.z, mag.r, zba, rba, zaa, raa, zbb, rbb,
                               zab, rab, rcl, rcr, rct, rcb,
                               0.0, 0.0, 0.0, ja, jb, ia, ib, arrd.imml)


def read_magnetic_lens_mesh_data():
    m = new_int_vector(0, arrd.jmaxl0 + 1)
    n = new_int_vector(0, arrd.imaxl + 1)
    m2 = new_int_vector(0, arrd.jmaxl0 + 1)
    n2 = new_int_vector(0, arrd.imaxl + 1)

    ncolumn, nrow = read_one_table_data(meshl.z, m, n, mldat_file,
                                        arrd.imaxl, arrd.jmaxl0)
    ncolumn2, nrow2 = read_one_table_data(meshl.r, m2, n2, mldat_file,
                                          arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(meshl.rcz, m2, n2, mldat_file,
                                          arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(meshl.rcr, m2, n2, mldat_file,
                                          arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow,
                                 ncolumn2, nrow2)

    # number of finite elements in the z and r directions
    mag.il = n[nrow] - 1
    mag.jl0 = m[ncolumn] - 1
    mag.jl = mag.jl0 if mag.nsym == 0 else 2 * mag.jl0

    if mag.il > arrd.imaxl:
        error_message("Too many mesh lines in r direction")
    if mag.jl > arrd.jmaxl:
        error_message("Too many mesh lines in z direction")

    # number of mesh points in the z and r directions
    mag.ip = 2 * mag.il + 1
    mag.jp0 = 2 * mag.jl0 + 1
    mag.jp = 2 * mag.jl + 1

    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_mag_lens_z_and_r_coordinates(m, n, i, j)

    compact_coordinate_values(mag.z, mag.ip, mag.jp0, arrd.imml)
    compact_coordinate_values(mag.r, mag.ip, mag.jp0, arrd.imml)

    # if mag.nsym == 1, mirror to the positive half of the z axis
    if mag.nsym == 1:
        ipjp0 = mag.ip * mag.jp0
        zsym2 = 2 * mag.z[ipjp0]
        for j in range(mag.jp0 + 1, mag.jp + 1):
            for i in range(1, mag.ip + 1):
                k = (j - 1) * mag.ip + i
                l = (2 * mag.jp0 - j - 1) * mag.ip + i
                mag.z[k] = zsym2 - mag.z[l]
                mag.r[k] = mag.r[l]

    # set the r coordinates on the axis exactly to zero
    ipjp = mag.ip * mag.jp
    for i in range(mag.ip, ipjp + 1, mag.ip):
        mag.r[i] = 0.0

    # add the lens displacement to the z coordinates
    for i in range(1, ipjp + 1):
        mag.z[i] += mag.zml

    delete_int_vector(m, 0)
    delete_int_vector(n, 0)
    delete_int_vector(m2, 0)
    delete_int_vector(n2, 0)


def read_polepiece_data():
    mag.imag = 0
    while True:
        nvalues, value = read_line(mldat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in polepiece data")
        mag.imag += 1
        mag.jamag[mag.imag] = int(value[1])
        mag.jbmag[mag.imag] = int(value[2])
        mag.iamag[mag.imag] = int(value[3])
        mag.ibmag[mag.imag] = int(value[4])

        if mag.nsym == 1:
            mag.imag += 1
            mag.jamag[mag.imag] = 2 * (mag.jl0 + 1) - int(value[2])
            mag.jbmag[mag.imag] = 2 * (mag.jl0 + 1) - int(value[1])
            mag.iamag[mag.imag] = int(value[3])
            mag.ibmag[mag.imag] = int(value[4])

    # for vector potentials, also specify the coil windings
    if mag.ksv == 2:
        while True:
            nvalues, value = read_line(mldat_file)
            if nvalues > 4:
                mag.imag += 1
                mag.jamag[mag.imag] = int(value[1])
                mag.jbmag[mag.imag] = int(value[2])
                mag.iamag[mag.imag] = int(value[3])
                mag.ibmag[mag.imag] = int(value[4])

                if mag.nsym == 1:
                    mag.imag += 1
                    mag.jamag[mag.imag] = 2 * (mag.jl0 + 1) - int(value[2])
                    mag.jbmag[mag.imag] = 2 * (mag.jl0 + 1) - int(value[1])
                    mag.iamag[mag.imag] = int(value[3])
                    mag.ibmag[mag.imag] = int(value[4])
            elif nvalues == 0:
                break
            else:
                error_message("Wrong data specifying coil windings")

    # read the excitation from mlpot_file
    read_line(mlpot_file)
    read_line(mlpot_file)
    read_line(mlpot_file)
    nvalues, value = read_line(mlpot_file)
    if nvalues > 0:
        mag.ani = value[1]
    else:
        error_message("Wrong version of magnetic lens program has been used")

    mlpot_file.rewind()


def read_magnetic_potentials():
    # skip over four lines on mlpot_file
    for _ in range(4):
        read_line(mlpot_file)

    # j5 = first multiple of 5 equal to or greater than mag.jp0
    j5 = ((mag.jp0 + 4) // 5) * 5

    jc = 5
    while jc <= j5:
        ja = jc - 4
        jb = jc
        if jb > mag.jp0:
            jb = mag.jp0

        read_line(mlpot_file)

        for i in range(1, mag.ip + 1):
            nvalues, value = read_line(mlpot_file)
            k = 1
            for j in range(ja, jb + 1):
                mag.v[(j - 1) * mag.ip + i] = value[k + 1]
                k += 1
        read_line(mlpot_file)
        jc += 5
    read_line(mlpot_file)

    # if mag.nsym == 1, set the potentials on the positive half plane
    ipjp = mag.ip * mag.jp

    if mag.nsym == 1:
        if mag.ksv == 1:
            ipjp0 = mag.ip * mag.jp0
            vc = mag.v[ipjp0]
            for j in range(mag.jp0 + 1, mag.jp + 1):
                for i in range(1, mag.ip + 1):
                    k = (j - 1) * mag.ip + i
                    l = (2 * mag.jp0 - j - 1) * mag.ip + i
                    mag.v[k] = 2.0 * vc - mag.v[l]
        else:
            for j in range(mag.jp0 + 1, mag.jp + 1):
                for i in range(1, mag.ip + 1):
                    k = (j - 1) * mag.ip + i
                    l = (2 * mag.jp0 - j - 1) * mag.ip + i
                    mag.v[k] = mag.v[l]

    # scale the potentials by the excitation factor
    factor = cdiv(mag.at, mag.ani)
    for i in range(1, ipjp + 1):
        mag.v[i] *= factor


def read_magnetic_lens_data():
    if param.m == 1:
        open_mag_lens_files()
        set_mag_lens_array_dimensions()
        allocate_mag_lens_memory()
        read_magnetic_lens_title()

        if mag.iaxb:
            read_axial_magnetic_fields()
        else:
            read_magnetic_lens_mesh_data()
            read_polepiece_data()
            read_magnetic_potentials()


# ----------------------------------------------------------------------
# plotting
# ----------------------------------------------------------------------

def set_plotting_arrays():
    global ray, plot

    jmax = ele.jl if ele.jl > ele.il else ele.il
    if param.m:
        if jmax < mag.il:
            jmax = mag.il
        if jmax < mag.jl:
            jmax = mag.jl

    ray.nstep = int(4. / param.dt) * jmax

    ray.zrx = new_double_vector(0, 2 * ray.nstep + 1)
    plot.x = new_double_vector(0, ray.nstep + 1)
    plot.y = new_double_vector(0, ray.nstep + 1)


def read_electrostatic_equipotentials():
    ifound, line, it = find_line(eqp_file, "electrostatic equipotentials")

    if ifound:
        ele.ieqp = 0

        while True:
            ctest0 = eqp_file.readline()
            if ctest0 == '':
                break
            ctest = reset_ctest(ctest0)
            if len(ctest) == 0:
                continue
            if check_keyword1(ctest, 1, 3):
                break

            ele.ieqp += 1
            if ele.ieqp > NEQP:
                error_message(
                    "Number of equipotentials exceeds the permissible value")

            values = parse_numbers(ctest)
            if len(values) < 1:
                error_message("Wrong equipotential value")
            ele.veqp[ele.ieqp] = values[0]

    eqp_file.rewind()


def read_magnetic_equipotentials():
    if mag.ksv == 1:
        ifound, line, it = find_line(eqp_file, "magnetic equipotentials")
    else:
        ifound, line, it = find_line(eqp_file, "magnetic flux values")

    if ifound:
        mag.ieqp = 0
        while True:
            ctest0 = eqp_file.readline()
            if ctest0 == '':
                break
            ctest = reset_ctest(ctest0)
            if len(ctest) == 0:
                continue
            if check_keyword1(ctest, 1, 3):
                return

            mag.ieqp += 1
            if mag.ieqp > NEQP:
                error_message(
                    "Number of equipotentials exceeds the permissible value")

            values = parse_numbers(ctest)
            if len(values) < 1:
                error_message("Wrong equipotential value")
            mag.veqp[mag.ieqp] = values[0]

    eqp_file.rewind()


def plot_box(xmin, xmax, ymin, ymax):
    em.emmove(xmin, ymin)
    em.emdraw(xmax, ymin)
    em.emdraw(xmax, ymax)
    em.emdraw(xmin, ymax)
    em.emdraw(xmin, ymin)


def plot_line(x, y, n1, n2):
    """Draw one polyline, clipped against the boun.ya / boun.yb bounds."""
    em.emmove(x[n1], y[n1])

    for n in range(n1 + 1, n2 + 1):
        if y[n] < boun.ya:
            if y[n - 1] >= boun.ya:
                yp = boun.ya
                xp = x[n - 1] + cdiv(
                    (x[n] - x[n - 1]) * (yp - y[n - 1]), (y[n] - y[n - 1]))
                em.emdraw(xp, yp)
        elif y[n] > boun.yb:
            if y[n - 1] <= boun.yb:
                yp = boun.yb
                xp = x[n - 1] + cdiv(
                    (x[n] - x[n - 1]) * (yp - y[n - 1]), (y[n] - y[n - 1]))
                em.emdraw(xp, yp)
        else:
            if y[n - 1] < boun.ya:
                yp = boun.ya
                xp = x[n - 1] + cdiv(
                    (x[n] - x[n - 1]) * (yp - y[n - 1]), (y[n] - y[n - 1]))
                em.emmove(xp, yp)
            elif y[n - 1] > boun.yb:
                yp = boun.yb
                xp = x[n - 1] + cdiv(
                    (x[n] - x[n - 1]) * (yp - y[n - 1]), (y[n] - y[n - 1]))
                em.emmove(xp, yp)
            else:
                em.emdraw(x[n], y[n])


def plot_quadrilateral(ia, ib, ja, jb, n):
    ip = ele.ip if n == 0 else mag.ip
    ma = (ja - 1) * ip + ia
    mb = (ja - 1) * ip + ib
    mc = (jb - 1) * ip + ib
    md = (jb - 1) * ip + ia

    z = ele.z if n == 0 else mag.z
    r = ele.r if n == 0 else mag.r

    # the C code fills plot.x / plot.y from index 1 upwards; the outline
    # consists of two edges along r and two along z, so size the arrays for
    # the worst case of both
    px = [0.0] * (2 * (ip + ele.jp + mag.jp) + 16)
    py = [0.0] * (2 * (ip + ele.jp + mag.jp) + 16)

    k = 0
    for m in range(ma, mb + 1):
        k += 1
        px[k] = z[m]
        py[k] = r[m]

    for m in range(mb, mc + 1, ip):
        k += 1
        px[k] = z[m]
        py[k] = r[m]

    for m in range(md, mc + 1):
        k += 1
        px[k] = z[mc + md - m]
        py[k] = r[mc + md - m]

    for m in range(ma, md + 1, ip):
        k += 1
        px[k] = z[ma + md - m]
        py[k] = r[ma + md - m]

    plot_line(px, py, 1, k)

    if param.axis:
        for m in range(1, k + 1):
            py[m] = -py[m]
    plot_line(px, py, 1, k)


def plot_source_configuration():
    # boundaries
    em.empen(BLACK)
    plot_quadrilateral(1, ele.ip, 1, ele.jp, 0)

    # electrodes
    em.empen(THICK_BLACK)
    for i in range(1, ele.iele + 1):
        ia = 2 * ele.iaele[i] - 1
        ib = 2 * ele.ibele[i] - 1
        ja = 2 * ele.jaele[i] - 1
        jb = 2 * ele.jbele[i] - 1
        plot_quadrilateral(ia, ib, ja, jb, 0)

    # dielectrics
    em.empen(THICK_BLUE)
    for i in range(1, ele.idie + 1):
        ia = 2 * ele.iadie[i] - 1
        ib = 2 * ele.ibdie[i] - 1
        ja = 2 * ele.jadie[i] - 1
        jb = 2 * ele.jbdie[i] - 1
        plot_quadrilateral(ia, ib, ja, jb, 0)


def plot_ml_configuration():
    # boundaries
    em.empen(MAGENTA)
    plot_quadrilateral(1, mag.ip, 1, mag.jp, 1)

    # polepieces
    em.empen(THICK_MAGENTA)
    for i in range(1, mag.imag + 1):
        ia = 2 * mag.iamag[i] - 1
        ib = 2 * mag.ibmag[i] - 1
        ja = 2 * mag.jamag[i] - 1
        jb = 2 * mag.jbmag[i] - 1
        plot_quadrilateral(ia, ib, ja, jb, 1)


def _trace_equipotentials(v, veqp, ieqp, z, r, ip, jp, mirror_always):
    """Marching-squares contour tracer shared by the electric and the
    magnetic equipotential plots.

    This is a direct transcription of the five-origin state machine of the
    C original.  Each stage is a small function so the `goto` targets map
    onto calls; the state that the gotos carry (i, j, m, lflag, istart,
    jstart) lives in the dict ``st``.
    """
    d = [0.0] * (ip * jp + 2)
    ldz = [0] * (ip * jp + 2)
    ldr = [0] * (ip * jp + 2)

    em.empen(GREEN if mirror_always is None else CYAN)

    for n in range(1, ieqp + 1):
        # d[] = v[] - veqp[]
        for j in range(1, jp + 1):
            for i in range(1, ip + 1):
                k = (j - 1) * ip + i
                d[k] = v[k] - veqp[n]
                if abs(d[k]) < 1.e-20:
                    d[k] = 1.e-20

        # crossing flags
        for j in range(1, jp):
            for i in range(1, ip + 1):
                k = (j - 1) * ip + i
                ldz[k] = 1 if d[k] * d[k + ip] < 0.0 else 0

        for j in range(1, jp + 1):
            for i in range(1, ip):
                k = (j - 1) * ip + i
                ldr[k] = 1 if d[k] * d[k + 1] < 0.0 else 0

        m = 0
        px = plot.x
        py = plot.y

        # ---- the tracer itself -------------------------------------
        # `stage` names the label to resume at; `m` counts points.
        i = j = 0
        lflag = 1
        istart = 0
        jstart = 0
        stage = "left"

        while True:
            if stage == "left":
                # search the left-hand z boundary
                found = False
                while True:
                    istart += 1
                    i = istart
                    j = 0
                    if ldr[j * ip + i]:
                        stage = "eright"
                        found = True
                        break
                    if not (istart < ip - 1):
                        break
                if found:
                    continue
                lflag = 2
                jstart = 0
                stage = "upper"
                continue

            if stage == "upper":
                # search the upper r boundary
                found = False
                while True:
                    jstart += 1
                    i = 0
                    j = jstart
                    if ldz[(j - 1) * ip + i + 1]:
                        stage = "elower"
                        found = True
                        break
                    if not (jstart < jp - 1):
                        break
                if found:
                    continue
                lflag = 3
                istart = 0
                stage = "right"
                continue

            if stage == "right":
                # search the right-hand z boundary
                found = False
                while True:
                    istart += 1
                    i = istart
                    j = jp
                    if ldr[(j - 1) * ip + i]:
                        stage = "eleft"
                        found = True
                        break
                    if not (istart < ip - 1):
                        break
                if found:
                    continue
                lflag = 4
                jstart = 0
                stage = "lower"
                continue

            if stage == "lower":
                # search the lower r boundary
                found = False
                while True:
                    jstart += 1
                    i = ip
                    j = jstart
                    if ldz[(j - 1) * ip + i]:
                        stage = "eupper"
                        found = True
                        break
                    if not (jstart < jp - 1):
                        break
                if found:
                    continue
                lflag = 5
                jstart = 1
                stage = "interior"
                continue

            if stage == "interior":
                # search the interior radial mesh lines
                found = False
                while True:
                    jstart += 1
                    istart = 0
                    while True:
                        istart += 1
                        i = istart
                        j = jstart
                        if ldr[(j - 1) * ip + i]:
                            stage = "eleft"
                            found = True
                            break
                        if not (istart < ip - 1):
                            break
                    if found or not (jstart < jp - 1):
                        break
                if found:
                    continue
                # nothing left: next equipotential
                break

            if stage == "eright":
                j += 1
                k = (j - 1) * ip + i
                alpha = cdiv(d[k], d[k] - d[k + 1])
                m += 1
                px[m] = z[k] - alpha * (z[k] - z[k + 1])
                py[m] = r[k] - alpha * (r[k] - r[k + 1])
                ldr[k] = 0
                stage = "plote" if j == jp else "ecurrent"
                continue

            if stage == "elower":
                i += 1
                k = (j - 1) * ip + i
                alpha = cdiv(d[k], d[k] - d[k + ip])
                m += 1
                px[m] = z[k] - alpha * (z[k] - z[k + ip])
                py[m] = r[k] - alpha * (r[k] - r[k + ip])
                ldz[k] = 0
                stage = "plote" if i == ip else "ecurrent"
                continue

            if stage == "eleft":
                k = (j - 1) * ip + i
                alpha = cdiv(d[k], d[k] - d[k + 1])
                m += 1
                px[m] = z[k] - alpha * (z[k] - z[k + 1])
                py[m] = r[k] - alpha * (r[k] - r[k + 1])
                ldr[k] = 0
                if j == 1:
                    stage = "plote"
                else:
                    j -= 1
                    stage = "ecurrent"
                continue

            if stage == "eupper":
                k = (j - 1) * ip + i
                alpha = cdiv(d[k], d[k] - d[k + ip])
                m += 1
                px[m] = z[k] - alpha * (z[k] - z[k + ip])
                py[m] = r[k] - alpha * (r[k] - r[k + ip])
                ldz[k] = 0
                if i == 1:
                    stage = "plote"
                else:
                    i -= 1
                    stage = "ecurrent"
                continue

            if stage == "ecurrent":
                k = (j - 1) * ip + i
                if ldr[k + ip]:
                    stage = "eright"
                elif ldz[k + 1]:
                    stage = "elower"
                elif ldr[k]:
                    stage = "eleft"
                elif ldz[k]:
                    stage = "eupper"
                else:
                    # a closed interior loop: close the polygon
                    m += 1
                    px[m] = px[1]
                    py[m] = py[1]
                    stage = "plote"
                continue

            if stage == "plote":
                plot_line(px, py, 1, m)

                if mirror_always or (mirror_always is None and param.axis):
                    for k in range(1, m + 1):
                        py[k] = -py[k]
                    plot_line(px, py, 1, m)

                m = 0
                stage = {1: "left", 2: "upper", 3: "right",
                         4: "lower", 5: "interior"}[lflag]
                continue

            break


def plot_electrostatic_equipotentials():
    _trace_equipotentials(ele.v, ele.veqp, ele.ieqp,
                          ele.z, ele.r, ele.ip, ele.jp, None)


def plot_magnetic_equipotentials():
    _trace_equipotentials(mag.v, mag.veqp, mag.ieqp,
                          mag.z, mag.r, mag.ip, mag.jp, True)


def plot_axial_flux_density_curve():
    x = new_double_vector(0, ele.jp + 1)
    y = new_double_vector(0, ele.jp + 1)

    dy = 0.8 * (plot.rmax - plot.rmin)
    ymin = plot.rcen - 0.5 * dy
    ymax = plot.rcen + 0.5 * dy

    bmin = 1.e6
    bmax = -1.e6
    for i in range(1, ele.jp + 1):
        if bmin > mag.b[i]:
            bmin = mag.b[i]
        if bmax < mag.b[i]:
            bmax = mag.b[i]
    db = bmax - bmin

    for i in range(1, ele.jp + 1):
        x[i] = mag.zax[i]
        y[i] = ymin if db == 0.0 else ymin + (mag.b[i] - bmin) * dy / db

    # the axial flux density distribution
    em.empen(THICK_BLUE)
    plot_line(x, y, 1, ele.jp)

    # upper and lower boundaries
    x[1] = mag.zax[1]
    x[2] = mag.zax[ele.jp]
    y[1] = ymin
    y[2] = ymin
    em.empen(THICK_BLACK)
    plot_line(x, y, 1, 2)
    y[1] = ymax
    y[2] = ymax
    plot_line(x, y, 1, 2)

    # the extreme flux densities
    em.empen(BLACK)
    em.emtext(1, 4, "Bmin %8.5f Teslas" % bmin)
    em.emtext(1, 36, "Bmax %8.5f Teslas" % bmax)


def direct_access_read(fh, offset, a, is_, ie):
    """Read doubles a[is_..ie] starting at byte offset."""
    fh.seek(offset)
    count = ie - is_ + 1
    raw = fh.read(count * 8)
    if len(raw) < count * 8:
        raw = raw + b'\0' * (count * 8 - len(raw))
    for idx in range(count):
        a[is_ + idx] = struct.unpack('<d', raw[idx * 8:idx * 8 + 8])[0]


def read_and_plot_ray(fh, recl, is_, ie):
    """Read and plot one trajectory, returning the new record offset."""
    its = is_

    while True:
        ite = its + 2 * ray.nstep - 1
        if ite > ie:
            ite = ie

        it = ite - its + 1

        direct_access_read(fh, recl, ray.zrx, 1, it)
        recl += it * 8

        it2 = it // 2

        for j in range(1, it2 + 1):
            plot.x[j] = ray.zrx[j + j - 1]
            plot.y[j] = ray.zrx[j + j]
        plot_line(plot.x, plot.y, 1, it2)

        if param.axis:
            for j in range(1, it2 + 1):
                plot.y[j] = -plot.y[j]
        plot_line(plot.x, plot.y, 1, it2)

        if ite < ie:
            its += it
        else:
            break

    return recl


def plot_trajectories():
    em.empen(RED)

    recl = 0
    while True:
        head = [0.0, 0.0, 0.0]
        direct_access_read(ray_file.fh, recl, head, 1, 2)
        recl += 2 * 8
        if head[1] < -9.e7 and head[2] < -9.e7:
            break
        iend = int(head[1]) - 2

        recl = read_and_plot_ray(ray_file.fh, recl, 1, iend)


def real_close_to_a_factor_of_integer(x):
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


def write_scale_value():
    wscale = plot.width / plot.scalez
    hscale = plot.height / plot.scaler

    # horizontal scale bar
    swidth = 0.2
    svalue0 = 1000. * swidth * plot.width / plot.scalez
    svalue = real_close_to_a_factor_of_integer(svalue0)
    swidth = svalue * plot.scalez / (1000. * plot.width)

    x1 = plot.zcen + 0.5 * swidth * wscale
    x2 = plot.zcen - 0.5 * swidth * wscale
    y1 = plot.rmin + 0.01 * hscale
    y2 = plot.rmin + 0.03 * hscale

    em.empen(BLACK)
    em.emmove(x1, y2)
    em.emdraw(x1, y1)
    em.emdraw(x2, y1)
    em.emdraw(x2, y2)

    if param.units == 'u':
        svalue = 1.e6 * swidth * plot.width / plot.scalez
        c = "%8.3f um" % svalue
    else:
        svalue = 1000. * swidth * plot.width / plot.scalez
        c = "%8.3f mm" % svalue

    em.emtext(41 - len(c) // 2, 2, c)

    # vertical scale bar
    swidth = 0.265
    svalue0 = 1000. * swidth * plot.height / plot.scaler
    svalue = real_close_to_a_factor_of_integer(svalue0)
    swidth = svalue * plot.scaler / (1000. * plot.height)

    x1 = plot.zmax - 0.03 * wscale
    x2 = plot.zmax - 0.01 * wscale
    y1 = plot.rmin + 0.05 * hscale
    y2 = y1 + swidth * hscale

    em.empen(BLACK)
    em.emmove(x1, y1)
    em.emdraw(x2, y1)
    em.emdraw(x2, y2)
    em.emdraw(x1, y2)

    if param.units == 'u':
        svalue = 1.e6 * swidth * plot.height / plot.scaler
        c = "%8.3f um" % svalue
    else:
        svalue = 1000. * swidth * plot.height / plot.scaler
        c = "%8.3f mm" % svalue

    em.emtext(80 - len(c), 1, c)


def write_title():
    em.empen(BLACK)

    em.emtext(41 - len(title.titlee) // 2, 39, title.titlee)

    if param.m == 1:
        em.emtext(41 - len(title.titlem) // 2, 38, title.titlem)


def round_scale(scale):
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
    return scale * factor


def set_recommended_value():
    zmin = zmax = ele.z[1]
    rmin = rmax = ele.r[1]

    ipjp = ele.ip * ele.jp
    for i in range(1, ipjp + 1):
        if zmin > ele.z[i]:
            zmin = ele.z[i]
        if zmax < ele.z[i]:
            zmax = ele.z[i]
        if rmin > ele.r[i]:
            rmin = ele.r[i]
        if rmax < ele.r[i]:
            rmax = ele.r[i]

    if param.m == 1:
        ipjp = mag.ip * mag.jp
        for i in range(1, ipjp + 1):
            if zmin > mag.z[i]:
                zmin = mag.z[i]
            if zmax < mag.z[i]:
                zmax = mag.z[i]
            if rmax < mag.r[i]:
                rmax = mag.r[i]

    if param.axis:
        rmin = -rmax

    zc = 0.5 * (zmin + zmax)
    rc = 0.5 * (rmin + rmax)

    width = 0.24
    height = 0.18

    zscale = cdiv(0.8 * width, zmax - zmin)
    rscale = cdiv(0.8 * height, rmax - rmin)

    scale = zscale if zscale < rscale else rscale
    scale = round_scale(scale)

    return zc, rc, scale


def initialise_graphics():
    width, height = em.eminit(plot.igt, plot.ihp, plot.ips)
    plot.width = width
    plot.height = height

    wscale = cdiv(plot.width, plot.scalez)
    hscale = cdiv(plot.height, plot.scaler)
    plot.zmin = plot.zcen - 0.5 * wscale
    plot.zmax = plot.zcen + 0.5 * wscale
    plot.rmin = plot.rcen - 0.5 * hscale
    plot.rmax = plot.rcen + 0.5 * hscale

    boun.ya = plot.rmin + 0.075 * hscale
    boun.yb = plot.rmax - 0.075 * hscale

    em.emwind(plot.zmin, plot.zmax, plot.rmin, plot.rmax)

    em.empen(BLACK)
    plot_box(plot.zmin, plot.zmax, plot.rmin, plot.rmax)


def plot_config_equip_and_trajectories(options):
    read_plot_data(options)

    initialise_graphics()

    if ele.ieqp > 0:
        plot_electrostatic_equipotentials()
    if param.m == 1 and mag.iaxb == 0 and mag.ieqp > 0:
        plot_magnetic_equipotentials()

    if param.iray:
        plot_trajectories()

    if param.m == 1:
        if mag.iaxb == 0:
            plot_ml_configuration()
        else:
            plot_axial_flux_density_curve()

    plot_source_configuration()
    write_scale_value()
    write_title()

    em.emfin()


def read_plot_data(options):
    """Accept the recommended plot window unless the caller overrides it.

    The C original prompts for the centre, the scale and the output device;
    pressing ENTER at every prompt takes the recommended values, which is
    what happens here when no override is supplied.
    """
    zc, rc, scale0 = set_recommended_value()

    # The C original converts the recommendation to the working unit and
    # back again (1.e-3 * get_double(1.e3*zc)), so reproduce that round
    # trip: the two conversions do not cancel exactly in binary, and the
    # difference reaches the last bit of the plotted coordinates.
    zcen = options.get('zcen')
    rcen = options.get('rcen')
    if param.units == 'u':
        plot.zcen = 1.e-6 * (zc * 1.e6 if zcen is None else zcen)
        plot.rcen = 1.e-6 * (rc * 1.e6 if rcen is None else rcen)
    else:
        plot.zcen = 1.e-3 * (zc * 1.e3 if zcen is None else zcen)
        plot.rcen = 1.e-3 * (rc * 1.e3 if rcen is None else rcen)

    scale = options.get('scale')
    if scale is None:
        plot.scalez = scale0
        plot.scaler = scale0
    else:
        plot.scalez = scale
        plot.scaler = scale

    plot.igt = 1
    plot.ihp = 0
    plot.ips = 0


def plot_equipotentials_and_trajectories(options):
    if param.ieqp:
        read_electrostatic_equipotentials()

    if param.m and mag.iaxb == 0 and param.ieqp:
        read_magnetic_equipotentials()

    plot_config_equip_and_trajectories(options)


def read_data(root, options):
    write_heading()
    open_source_files(root)
    set_default_parameters()
    set_keywords()
    set_keyword1()
    check_spelling_of_keywords()

    if param.ieqp:
        check_spelling_of_keyword1()

    read_electrostatic_source_data()
    read_magnetic_lens_data()
    set_plotting_arrays()


# ----------------------------------------------------------------------
# A demonstration project, packed into this file.
#
# SOURCEP needs data to plot, and the usual first run is a lone copy of
# this script with nothing beside it.  Rather than stopping with an error,
# a small example is carried here so the program always has something to
# show.  Each entry is a zlib-compressed .dat / .pot / .ray file.
# ----------------------------------------------------------------------

_DEMO = {
    "dat": (
        "eNrlVEtugzAQ3fsUvkCRHUp7gKy7IVRdW86EWMU2giESt69/MWQRknZbFk/WPM/7gESjsAO6"
        "eg5K926yrxvaToZ8GoXjmtea7AWe7REIpTW0ypo1TTkLWDm2Ad3DIHAasgPnjDnmyw7f9DQZ"
        "iXmdF36lVvIshuPoptKaEYVB+sbIoRcSqKfaYCvmm0xXw/0sO7hlSm/XKA10ROjpSUi0g5uz"
        "oiz9hjUXcKJG5oisYGxHaugEqovCeSVmDaktCh9adHSctQYcZvIB45mkGAGr5UXsIpYxjAvJ"
        "o0eYBnwtQvyA70WIXJAo8fBa9Hh87Tm1X3VIy/cxduDBdQNTh7C1gTcd7iP5y3fYkKPPua6/"
        "w9a1/9ShWn4GucJLyRwXesQaueOOMU+RVGpxCg3yzF+NIl4vy6Vtp5lOZXU9ud104nn2A/S9"
        "4AU="
    ),
    "pot": (
        "eNrFnVuOLrlxrd97FPVuqMBrkHz2DM45ExCOG7YASxbg9vy9PuaFwdx/lXfB2KWWBKETf2Uk"
        "yWBwrbjx//7lr3//99/f/vn//L+3f/2vv/329tvbP//HX//+X3/8/i9vf/+PP37/2x9/+fO/"
        "/+fbn/94+/3P///f3v76+3/+m57/5W9//Pbb2wf/xBfP0otn+cWz8uJZ/e16a3gP65/f/ymE"
        "t7c/5fdW/TP97k/tvYbns/geU3XP0ny2/y79dn3rB5LK0D8lWyy3pPmoj9qGl8TTbrn3W9L8"
        "3eg11X5Lyp9L6ilb6rskayWM9JBUW5lf5CXVPOoaU/lcUk2p5LhLirHlPnZJvZcWxi6ptxpL"
        "vCXVTyV1663Utklq+nz9/y7Jeg79MSarLZU1JvtUkul/wdImKdc02nNMsZbWwy5Jos3aLal9"
        "KinkHurYJPWkf1ra16lZa8lsk9RKb3F+0SGpfyapFb1zrcmUVFOpIba+Scqttz5neUnKicmr"
        "t6TxmaQ0Yk6aQiep2whR/7dpeU+952rVS+qx6A31lhTDJ5J6iZZzaF7LW2CUWmsvyaSNTV/l"
        "JdVey7V2U9InNqJYydKynM1JyiWY3jGylxSZvRY3jQhmMWimb0mf2YgUcq45ZDd72vaWQqzW"
        "nCQNO1b2mZMkK9K6lbWf4ic2IqfQW4q9ujGZ9VRLlVI7ScFqNG1drxE1addVzckt6RMbEUNI"
        "QRt3uDGlOf05FbdOUeMMI/fsxtT17yUkrd4t6WMbYfy57JmGdkvKuaTYpFfdaXnIYWhEFtx+"
        "anVYlC2y28LGj21ErbnrY5vFekuKOccxks6JNSZ+IS3NyY+paOw59phuGxE/thHaSRp9kUZc"
        "q2/vLRRLo+gD1n7SNs6ycVLHdWpIF1MY+q2t2fvIRqT3rm3fS66hXG+t75p7i0m79La6/X3k"
        "oMnssqdL83UCmB7FntbsjQ8laaGb5NixT3hDede/y+61oQ19jxN17LHmOq5ZHu/SWjMZzHGs"
        "J5LSRzYisiYN5U31snvpPVUz7d1cy3VmaZZNWyFU6Xq5v6hoNqY5mut0SIofSko5RUnL+r/j"
        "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"
        "vuAbVO5UDJP96FcL+EmY5+Nv/e23/wYl1eFb"
    ),
    "ray": (
        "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"
        "/Tf3//Ez5nVex/9//D+cu4Ya"
    ),
}


def _unpack_demo():
    """Write the bundled example to a temporary folder and return its root.

    The folder is deleted when the program ends, and nothing is written
    beside the script, so a folder the operator cannot write to still works.
    """
    folder = tempfile.mkdtemp(prefix="sourcep_demo_")
    atexit.register(shutil.rmtree, folder, True)

    root = os.path.join(folder, "example1")
    for extension, payload in _DEMO.items():
        with open(root + "." + extension, "wb") as fh:
            fh.write(zlib.decompress(base64.b64decode(payload)))
    return root


USAGE = """\
SOURCEP - plot the equipotentials and trajectories of a source

usage:
  python3 SOURCEP.py [<root>] [options]

With no <root>, SOURCEP asks which project to plot, exactly as the C
original prompts for the root filename.  From IDLE, where there is no
command line, a .dat file dialog is offered instead.  Pressing ENTER with
nothing typed uses the first project it found; if none was found, the
bundled example stands in so the program never dead-ends.

<root> is the project name without a file extension, not a file name.
SOURCEP reads <root>.dat and <root>.pot, and picks up <root>.eqp and
<root>.ray when they exist:

  dat   input data           (required)
  pot   computed potentials  (required)
  eqp   equipotential values (optional)
  ray   trajectories         (optional)

examples:

  python3 SOURCEP.py                         use the bundled example
  python3 SOURCEP.py examples/example1       a named project
  python3 SOURCEP.py examples/example1 --scene out.json

options:
  --scene FILE    also write a drawing for viewer.html
  --log FILE      write the drawing-primitive log
  --png FILE      save the plot as a PNG image
  --no-window     do not open the plot window (for scripts)
  --zcen Z        centre of the plot in z, in the data units
                  (default: the recommended value, i.e. what pressing
                  ENTER at the prompt would accept)
  --rcen R        centre of the plot in r, in the data units
  --scale S       plot scale, overriding both the z and r scale
  --list          list the projects that can be found, then stop
  -h, --help      show this message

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


# where to look for a project when no name is given: the current
# directory, an examples/ subdirectory, and the same two relative to the
# script itself, so it works from any working directory.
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
_POT_REQUIRED = ("dat", "pot")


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

            stem = name[:-4]
            pot = os.path.join(d, stem + ".pot")
            if not os.path.isfile(pot):
                continue

            # the same project can be found from more than one starting
            # point; keep the first sighting only
            key = os.path.realpath(full)
            if key in used:
                continue
            used.add(key)

            out.append((_project_label(os.path.join(d, stem), cwd), full))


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


def find_projects():
    """Return [(root, dat_path)] for every usable project.

    Order matters: the current directory is searched first, then the
    folder holding this script, then the working directory after that.
    A shallow recursive walk is used because the data usually sits in an
    examples/ subfolder rather than beside the script, and the first entry
    is therefore the best default.
    """
    here = _script_dir()
    cwd = os.getcwd()

    starts = []
    for d in (cwd, here):
        d = os.path.normpath(d)
        if d not in starts:
            starts.append(d)

    out = []
    used = set()
    for d in starts:
        if os.path.isdir(d):
            _scan_dir(d, cwd, 3, out, used)

    return out


def _collect_extension(top, extension, max_depth):
    """Return every file with `extension` under `top`, at most max_depth deep.

    ``_scan_dir`` only reports *usable* projects; this reports what is
    actually there, which is what a "nothing found" explanation needs.
    """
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


def _searched_folders():
    here = _script_dir()
    cwd = os.getcwd()
    out = []
    for d in (cwd, here):
        d = os.path.normpath(d)
        if d not in out:
            out.append(d)
    return out


def explain_missing_project(stream=sys.stdout):
    """Say what is missing, instead of only that something is.

    "No project found" is not much help when the operator has been
    collecting data files: the usual cause is a folder full of .dat files
    with no matching .pot beside them, because the .pot is calculated by
    SOURCEV rather than supplied.  Name those files so the reason is
    obvious at a glance.
    """
    stream.write("SOURCEP: no usable project was found.\n\n")

    stream.write("A project is two files with the same name in one folder:\n")
    stream.write("    <root>.dat   the input data       (you write this)\n")
    stream.write("    <root>.pot   the potentials       (SOURCEV makes it)\n\n")

    folders = _searched_folders()
    stream.write("Searched:\n")
    for d in folders:
        stream.write("    %s\n" % d)
    stream.write("\n")

    dat_files = []
    for d in folders:
        dat_files.extend(_collect_extension(d, ".dat", 3))

    # the same file can be reached from more than one folder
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
        stream.write("    python SOURCEP.py <root>\n")
        return

    stream.write("Found these .dat files:\n")
    for path in unique:
        stem = path[:-4]
        has_pot = os.path.isfile(stem + ".pot")
        stream.write("    %s  %s\n"
                     % (path, "" if has_pot else "  <- no matching .pot"))
    stream.write("\n")

    lonely = [p for p in unique if not os.path.isfile(p[:-4] + ".pot")]
    if lonely:
        stream.write("The .pot file is missing, and that is the whole "
                     "problem:\n")
        stream.write("SOURCEP plots the potentials, which SOURCEV calculates "
                     "from\n")
        stream.write("the .dat and writes out as <root>.pot.\n\n")
        stream.write("So run SOURCEV (or the Python port) on the same "
                     "project first:\n")
        stream.write("    python SOURCEV.py %s\n"
                     % (lonely[0][:-4],))
        stream.write("\nThen plot it:\n")
        stream.write("    python SOURCEP.py %s\n" % (lonely[0][:-4],))
    else:
        stream.write("A .pot file exists, so name the project explicitly:\n")
        stream.write("    python SOURCEP.py <root>\n")


def list_projects():
    projects = find_projects()
    if not projects:
        explain_missing_project()
        return 1

    sys.stdout.write("Projects that can be used:\n")
    for root, _ in projects:
        sys.stdout.write("  %s\n" % root)
    sys.stdout.write("\nPick one with:  python3 SOURCEP.py <root>\n")
    return 0


def _known_extension(s):
    low = s.lower()
    for ext in (".dat", ".pot", ".eqp", ".ray", ".con", ".par"):
        if low.endswith(ext):
            return True
    return False


def resolve_project(name):
    """Turn whatever the operator supplied into a project root.

    Accepts a project stem, the folder holding it, or the path of one of
    its files, so "examples/example1", "examples/example1.dat" and
    "C:/work/gun" all work.  Returns the root to open, or None when a
    folder was given that holds no project at all.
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

    if os.path.isfile(s + ".dat") and os.path.isfile(s + ".pot"):
        return s

    # a bare name that is not beside the current directory, but is beside
    # the script, is the usual case when started from an editor
    here = _script_dir()
    candidate = os.path.join(here, s)
    if (os.path.isfile(candidate + ".dat")
            and os.path.isfile(candidate + ".pot")):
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


def _missing_parts(root):
    """Which of the files a project needs are still absent."""
    return [e for e in _POT_REQUIRED if not os.path.isfile(root + "." + e)]


def _list_projects_on(stream, projects):
    """Name the projects that are ready to use, one per line."""
    if not projects:
        return
    stream.write("Projects ready to use:\n")
    for name, _ in projects:
        stream.write("    %s\n" % name)
    stream.write("\n")


def ask_for_project(initial=None, projects=None, default=None):
    """Ask which project to plot, the way the C original does.

    The original prompts for the root filename at this point.  This port
    has to ask as well: taking whichever project happens to be found first
    is a guess, and a guess plots data the operator never asked for.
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

    sys.stdout.write("Enter the root filename of the project to plot.\n")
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
            # Nothing to read: ask again rather than plot something else,
            # which is what the operator would not expect.
            sys.stdout.write("\n  No %s.dat was found.  Try again.\n\n"
                             % (chosen or typed))
            sys.stdout.flush()
            continue

        missing = _missing_parts(chosen)
        if not missing:
            return chosen

        # The name was understood but its partner is absent.  Say which,
        # and how to make it, instead of quietly using another project.
        sys.stdout.write("\n%s.dat is there, but this project also needs:"
                         "\n" % chosen)
        for extension in missing:
            sys.stdout.write("    %s.%s\n" % (chosen, extension))
        sys.stdout.write(
            "\nSOURCEP reads the potentials that SOURCEV computed, so run\n"
            "that first:\n")
        sys.stdout.write("    python3 SOURCEV.py %s\n\n" % chosen)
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
    contour lines the same smooth edge a viewer would show.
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
    name = (meta.get("title") or "").strip() or root or "SOURCEP"
    win.title("SOURCEP - %s" % name)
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
                    canvas.create_line(current[0], current[1], here[0], here[1],
                                       fill=colour, width=max(1, weight / 1.2),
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
            text="%s   |   %s   |   z %.4g .. %.4g   r %.4g .. %.4g   "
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
        say("\nNo window is available, so the plot was written to:")
        say("     %s" % os.path.abspath(written))
        say("     (open it with any image viewer)")
    else:
        say("\nNo window is available and Pillow is not installed, so the")
        say("plot has not been drawn.  Install Pillow to get a PNG file:")
        say("     python -m pip install pillow")
    return False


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

    win = None
    made_win = False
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
        elif arg == '--scene' and i + 1 < len(argv):
            scene_path = argv[i + 1]
            i += 2
        elif arg == '--log' and i + 1 < len(argv):
            log_path = argv[i + 1]
            i += 2
        elif arg == '--png' and i + 1 < len(argv):
            options['png'] = argv[i + 1]
            i += 2
        elif arg == '--no-window':
            options['noshown'] = True
            i += 1
        elif arg in ('--zcen', '--rcen', '--scale') and i + 1 < len(argv):
            key = arg[2:]
            try:
                options[key] = float(argv[i + 1])
            except ValueError:
                sys.stderr.write(
                    "SOURCEP: %s needs a number, got %r\n\n"
                    % (arg, argv[i + 1]))
                print_usage(sys.stderr)
                return 2
            i += 2
        elif arg in ('--zcen', '--rcen', '--scale', '--scene', '--log',
                     '--png'):
            sys.stderr.write("SOURCEP: %s needs a value\n\n" % arg)
            print_usage(sys.stderr)
            return 2
        elif arg.startswith('-') and arg != '-':
            sys.stderr.write("SOURCEP: unknown option %s\n\n" % arg)
            print_usage(sys.stderr)
            return 2
        elif root is None:
            root = arg
            i += 1
        else:
            sys.stderr.write("SOURCEP: unexpected argument %s\n" % arg)
            sys.stderr.write(
                "        <root> is the project name without an extension,\n"
                "        so there should be only one.\n\n")
            print_usage(sys.stderr)
            return 2

    if root is None:
        # No name given.  Ask for it, the way the C original prompts for the
        # root filename.  Picking whichever project happens to be found
        # first would plot data the operator never asked for.
        projects = find_projects()

        if _can_type():
            root = ask_for_project(projects=projects,
                                   default=projects[0][0] if projects else None)
            if root is None:
                root = _unpack_demo()
                sys.stdout.write(
                    "\nNothing chosen, so the bundled example is being "
                    "plotted.\n")
        else:
            # No console and no dialog: plot the example carried in this
            # file rather than stopping, since there is nothing to ask.
            root = _unpack_demo()
            sys.stdout.write(
                "No project beside this script, so the bundled example is "
                "being plotted.\n")
            sys.stdout.write("  (use --list to see projects, or name one)\n")

    # A very common mistake is passing a file name.  Say so plainly
    # instead of reporting that "<root>.dat.dat" cannot be opened.
    if root.endswith(('.dat', '.pot', '.eqp', '.ray', '.con')):
        sys.stderr.write(
            "SOURCEP: give the project name without an extension.\n"
            "        %r looks like a file name; drop the extension:\n"
            "            python3 SOURCEP.py %s\n\n"
            % (root, root.rsplit('.', 1)[0]))
        print_usage(sys.stderr)
        return 2

    try:
        read_data(root, options)
        plot_equipotentials_and_trajectories(options)
    except SourceError:
        return 1

    meta = {
        "root": param.root,
        "title": title.titlee,
        "titlem": title.titlem if param.m == 1 else "",
        "units": "microns" if param.units == 'u' else "millimetres",
        "ieqp": ele.ieqp,
        "ieqp_mag": mag.ieqp,
        "iray": param.iray,
        "magnetic_lens": param.m == 1,
        "axial_flux": bool(mag.iaxb),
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

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
