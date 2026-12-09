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
found is used.

The remaining arguments replace the interactive prompts of the original
(centre coordinates, plot scale, screen/plotter output); with none of
them the recommended values are accepted, which is what pressing ENTER at
every prompt does.
"""

import json
import math
import os
import re
import struct
import sys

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


USAGE = """\
SOURCEP - plot the equipotentials and trajectories of a source

usage:
  python3 SOURCEP.py [<root>] [options]

With no <root>, SOURCEP looks for a usable project automatically and uses
it, so plain `python3 SOURCEP.py` is enough to see the bundled example.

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
  --scene FILE   also write a drawing for viewer.html
  --log FILE     write the drawing-primitive log
  --zcen Z       centre of the plot in z, in the data units
                 (default: the recommended value, i.e. what pressing
                 ENTER at the prompt would accept)
  --rcen R       centre of the plot in r, in the data units
  --scale S      plot scale, overriding both the z and r scale
  --list         list the projects that can be found, then stop
  -h, --help     show this message
"""


def print_usage(stream):
    stream.write(USAGE)


# where to look for a project when no name is given: the current
# directory, an examples/ subdirectory, and the same two relative to the
# script itself, so it works from any working directory.
def find_projects():
    """Return [(root, dat_path)] for every usable project.

    Order matters: the current directory is searched first, then its
    examples/ subdirectory, then the same two next to this script.  The
    first entry is therefore the best default, and a project that sits in
    the current directory always wins over the bundled copy of it.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    cwd = os.getcwd()

    dirs = []
    for base in (cwd, here):
        for sub in ("", "examples"):
            d = os.path.normpath(os.path.join(base, sub) if sub else base)
            if d not in dirs and os.path.isdir(d):
                dirs.append(d)

    out = []
    used = set()
    for d in dirs:
        try:
            names = sorted(os.listdir(d))
        except OSError:
            continue
        for name in names:
            if not name.endswith(".dat"):
                continue
            stem = name[:-4]
            dat = os.path.join(d, name)
            pot = os.path.join(d, stem + ".pot")
            if not (os.path.isfile(dat) and os.path.isfile(pot)):
                continue

            # the same project can be reached through more than one of the
            # searched directories; keep only the first sighting
            key = os.path.realpath(dat)
            if key in used:
                continue
            used.add(key)

            # keep the printed command short: a project in the current
            # directory is just its stem, anything else is relative to it
            if d == cwd:
                root = stem
            else:
                root = os.path.relpath(os.path.join(d, stem), cwd)
                if root.startswith(os.pardir + os.sep) or root == os.pardir:
                    root = os.path.join(d, stem)

            out.append((root, dat))

    return out


def list_projects():
    projects = find_projects()
    if not projects:
        sys.stdout.write("No project found.\n")
        sys.stdout.write(
            "A project needs <root>.dat and <root>.pot in the same folder.\n")
        return 1

    sys.stdout.write("Projects that can be used:\n")
    for root, _ in projects:
        sys.stdout.write("  %s\n" % root)
    sys.stdout.write("\nPick one with:  python3 SOURCEP.py <root>\n")
    return 0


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
        elif arg in ('--zcen', '--rcen', '--scale', '--scene', '--log'):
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
        # No name given: use the project that is present rather than
        # refusing to run.  This is the case that used to stop with a
        # usage screen.
        projects = find_projects()
        if not projects:
            sys.stderr.write(
                "SOURCEP: no project found.\n"
                "        A project needs <root>.dat and <root>.pot in the\n"
                "        same folder.  Put them in this folder, or name one:\n"
                "            python3 SOURCEP.py <root>\n\n")
            print_usage(sys.stderr)
            return 2

        if len(projects) == 1:
            root = projects[0][0]
            sys.stdout.write("Using project %s\n" % root)
        else:
            # several candidates: use the first but say which, so the run
            # is never a mystery
            root = projects[0][0]
            sys.stdout.write("Using project %s\n" % root)
            sys.stdout.write("  (others available:")
            for name, _ in projects[1:]:
                sys.stdout.write(" %s" % name)
            sys.stdout.write(")\n")
            sys.stdout.write("  pick one with:  python3 SOURCEP.py <root>\n")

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

    if log_path:
        with open(log_path, 'w') as fh:
            fh.write("\n".join(em.log) + "\n")

    if scene_path:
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
        with open(scene_path, 'w') as fh:
            json.dump(em.scene(meta), fh, indent=1)

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
