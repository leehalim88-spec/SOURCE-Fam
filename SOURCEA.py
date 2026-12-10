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
*                                                     *
*                     April  2002                     *
*                                                     *
*******************************************************

======================================================================

                             Program SOURCEA

    For computing the optical properties of electron or ion source
             (computes trajectories, aberrations, crossover)

 (Magnetic focusing fields are computed with the second-order FEM programs)

======================================================================

Python port of SOURCEA.cpp, following the original C++ line-by-line so
that numerical results agree with the reference implementation.

Note on conventions
-------------------
The Fortran/C original uses 1-based "pointer offset" arrays, e.g.
    p = malloc(nh-nl+1);  return p - nl;      /* p[nl..nh] */
In Python every such array is a plain list of length (nh+1) and is
indexed 1..nh exactly like the C code, so all index expressions can be
kept unchanged.
"""

import sys
import math
import struct

# ----------------------------------------------------------------------
# C / IEEE-754 arithmetic helpers
#
# The original C++ code relies on IEEE-754 semantics: 1.0/0.0 is +inf,
# sqrt(-1) is NaN, exp(800) is inf, pow(-2.0, 1.69) is NaN.  None of
# these abort the program.  Python's float operators and the math module
# raise ZeroDivisionError / ValueError / OverflowError instead, which
# turns a recoverable numeric situation into a hard crash.
#
# Every helper below returns exactly the same value as the C call for
# valid, well-defined inputs, so results stay bit-for-bit identical to
# the reference implementation on well-formed data.
# ----------------------------------------------------------------------


def cdiv(a, b):
    """C/IEEE division: a/b -> +/-inf or NaN instead of raising."""
    try:
        return a / b
    except ZeroDivisionError:
        if a != a or a == 0.0:                      # NaN/x or 0.0/0.0
            return float('nan')
        neg = math.copysign(1.0, a) * math.copysign(1.0, b) < 0.0
        return float('-inf') if neg else float('inf')


def csqrt(x):
    """C sqrt(): square root of a negative number is NaN, not an error."""
    try:
        return math.sqrt(x)
    except ValueError:
        return float('nan')


def cexp(x):
    """C exp(): overflow gives +inf, underflow gives 0."""
    try:
        return math.exp(x)
    except OverflowError:
        return float('inf') if x > 0.0 else 0.0


def cpow(a, b):
    """C pow(): a negative base with a fractional exponent is NaN.

    Python's ``**`` silently promotes that case to a complex number,
    which would poison every later comparison, so it is mapped to NaN
    exactly like the C library does.
    """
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
# global array dimensions
# ----------------------------------------------------------------------

NPTS = 9    # number of points in one second order finite element
NPDS = 16   # number of partial derivatives for one element
NCAT = 20   # maximum permitted number of cathode regions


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
        self.lmax = 500
        # magnetic lens dimensions
        self.imaxl = 0
        self.jmaxl = 0
        self.jmaxl0 = 0
        self.imml = 0
        self.jmml = 0
        self.ijml = 0
        self.ijmml = 0
        self.jmaxb = 0


class TitleData:
    def __init__(self):
        self.titlee = ""
        self.titlem = ""
        self.rootm = ""
        self.keywords = [""] * 49       # index 1..48 used
        self.keyword1 = [""] * 3        # index 1..2 used


class CathodeData:
    def __init__(self):
        self.tc = [300.0] * (NCAT + 1)
        self.w = [4.5] * (NCAT + 1)
        self.a = [120.0e4] * (NCAT + 1)
        self.cjab = [0.0] * (NCAT + 1)
        self.cj = None
        self.ci = None
        self.si = None
        self.sis = None
        self.arc = None
        self.hc = None
        self.ec = None
        self.vc = None
        self.rcc = None
        self.type = None
        self.cur = 0.0
        self.it = [[0, 0, 0] for _ in range(NCAT + 1)]
        self.num = 1
        self.kt = 40
        self.ic0 = 0
        self.field_warning = False


class ParametersData:
    def __init__(self):
        self.eta = 0.0
        self.eps0 = 0.0
        self.sktm = 0.0
        self.dv = 0.0
        self.mion = 56.0
        self.eion = 1.0
        self.vion = 0.0
        self.aion = 0.0
        self.dt = 0.33
        self.pedge = 0.99
        self.ltm = 30
        self.m = 0
        self.sym = 1
        self.st = 1
        self.root = ""
        self.eg = 'n'
        self.electron = 'n'
        self.gion = 'n'
        self.lmis = 'n'
        self.units = 'm'


class LiquidMetalIonEmission:
    def __init__(self):
        self.rtip = 0.0
        self.lprot = 0.0
        self.shape = 0.0
        self.denl = 0.0
        self.surt = 0.0
        self.fc = 0.0
        self.cur = 0.0
        self.vi = 6.0
        self.t = 303.0
        self.w = 4.1
        self.h = 2.72
        self.coef = 1.0e12
        self.icoef = 0
        self.icur = 0


class ConstantsData:
    def __init__(self):
        self.e = 0.0
        self.m = 0.0
        self.pi = 0.0
        self.mu0 = 0.0
        self.e0 = 0.0
        self.k = 0.0
        self.h = 0.0


class MeshData:
    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None


class GunData:      # electrostatic_gun_data
    def __init__(self):
        self.z = None
        self.r = None
        self.v = None
        self.vrel = None
        self.sl = 0.0
        self.uq = 0.0
        self.vq = 0.0
        self.amap = None
        self.bmap = None
        self.duv = None
        self.ez = 0.0
        self.er = 0.0
        self.ezz = 0.0
        self.err = 0.0
        self.ezr = 0.0
        self.vi = 0.0
        self.vcat = 0.0
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.jelax = 0
        self.iq = 0
        self.jq = 0
        self.iflag = None
        self.iele = 0
        self.fflag = None
        self.rshift = 0.0


class MagLensData:
    def __init__(self):
        self.z = None
        self.r = None
        self.v = None
        self.z0 = None
        self.b0 = None
        self.zax = None
        self.b = None
        self.b1 = None
        self.b2 = None
        self.b3 = None
        self.sl = 0.0
        self.uq = 0.0
        self.vq = 0.0
        self.amap = None
        self.bmap = None
        self.duv = None
        self.ez = 0.0
        self.er = 0.0
        self.ezz = 0.0
        self.err = 0.0
        self.ezr = 0.0
        self.vi = 0.0
        self.zml = 0.0
        self.at = 0.0
        self.ani = 0.0
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.jl0 = 0
        self.jp0 = 0
        self.jmaxb = 0
        self.iq = 0
        self.jq = 0
        self.nsym = 0
        self.ksv = 0
        self.iaxb = 0
        self.iflag = None
        self.imag = 0
        self.fflag = None


class MappingData:
    def __init__(self):
        self.a0 = self.a1 = self.a2 = self.a3 = self.a4 = 0.0
        self.a5 = self.a6 = self.a7 = self.a8 = 0.0
        self.b0 = self.b1 = self.b2 = self.b3 = self.b4 = 0.0
        self.b5 = self.b6 = self.b7 = self.b8 = 0.0


class RayData:
    def __init__(self):
        self.zint = None
        self.rint = None
        self.sint = None
        self.zct = None
        self.rct = None
        self.zexit = 0.0
        self.rexit = None
        self.sexit = None
        self.cj = None
        self.ci = None
        self.zrint = [0.0] * 3
        self.sem = None
        self.dsem1 = 0.0
        self.dsem2 = 0.0
        self.cs3 = 0.0
        self.cs5 = 0.0
        self.zq = 0.0
        self.rq = 0.0
        self.xq = 0.0
        self.yq = 0.0
        self.thq = 0.0
        self.zdotq = 0.0
        self.xdotq = 0.0
        self.ydotq = 0.0
        self.rp = 0.0
        self.z2 = self.x2 = self.y2 = 0.0
        self.z3 = self.x3 = self.y3 = 0.0
        self.t0 = 0.0
        self.lti = 0
        self.lti1 = 0
        self.lti2 = 0
        self.ic0 = 0
        self.iab = 0
        self.lexit = 0
        self.itstep = 0
        self.recl = 0
        self.nstep = 0
        self.icutoff = 0
        self.ihit = 0
        self.iexit = 0
        self.jexit = 0
        self.kexit = 0
        self.iouter = 0
        self.temi = None


class ParaxialRayData:
    def __init__(self):
        self.zele = None
        self.vele = None
        self.vrre = None
        self.vze = None
        self.vzze = None
        self.vrrze = None
        self.zmag = None
        self.vmag = None
        self.vrrm = None
        self.b = None
        self.bz = None
        self.bzz = None
        self.svz = None
        self.svzz = None
        self.svrr = None
        self.svrrz = None
        self.sb = None
        self.sbz = None
        self.sbzz = None
        self.t0 = 0.0
        self.zend = 0.0
        self.zcross = 0.0
        self.dcross = 0.0
        self.zchx = [0.0] * 6
        self.sdvv = [0.0] * 6
        self.cc0 = 0.0
        self.cc1 = 0.0
        self.raexit = 0.0
        self.radexit = 0.0
        self.slope = 0.0


# ======================================================================
# global instances
# ======================================================================

arrd = ArrayDimensions()
title = TitleData()
cathode = CathodeData()
param = ParametersData()
lmis = LiquidMetalIonEmission()
constant = ConstantsData()
mesh = MeshData()
ele = GunData()
mag = MagLensData()
meshl = MeshData()
map_ = MappingData()
ray = RayData()
parax = ParaxialRayData()

# global file handles
dat_file = None
par_file = None
pot_file = None
con_file = None
opt_file = None
ray_file = None
mldat_file = None
mlaxb_file = None
mlpot_file = None


# ======================================================================
# file helpers
# ======================================================================

class InFile:
    """Read-only text file emulating C's FILE* with rewind()/fgets()."""

    def __init__(self, path):
        with open(path, 'r', errors='replace') as f:
            self.lines = f.readlines()
        self.pos = 0      # index of next line; equals C "line number" read so far

    def readline(self):
        if self.pos >= len(self.lines):
            return ''
        s = self.lines[self.pos]
        self.pos += 1
        return s

    def rewind(self):
        self.pos = 0

    def close(self):
        pass


def error_message(s):
    print("\nError - " + s)
    sys.exit(1)


def open_one_file(root, extension, mode):
    filename = root + "." + extension
    io_str = " input" if mode[0] == 'r' else "output"

    try:
        if mode[0] == 'r':
            fp = InFile(filename)
        else:
            fp = open(filename, mode)
    except IOError:
        print("\n***** Error - can't open %s file:  %s " % (io_str, filename))
        sys.exit(1)

    print("     %s    (%6s) " % (filename, io_str))
    return fp


def open_named_file(filename, mode):
    try:
        fp = open(filename, mode)
    except IOError:
        print("\n***** Error - can't open %s file:  %s " % (mode, filename))
        sys.exit(1)
    print("     %s    (%6s) " % (filename, " input" if mode[0] == 'r' else "output"))
    return fp


# ======================================================================
# read_line / find_line  (C equivalents)
# ======================================================================

def read_line(unit):
    """Read the next line of data and return (nvalues, value[1..nvalues]).

    value is 1-based, value[0] is unused.  nvalues == 0 at EOF or on a
    line with no numbers.
    """
    line = unit.readline()
    if line == '':
        return 0, [0.0]

    value = [0.0]
    for tok in line.split():
        try:
            v = float(tok)
        except ValueError:
            try:
                v = float(tok.replace('D', 'E').replace('d', 'e'))
            except ValueError:
                break
        value.append(v)
    return len(value) - 1, value


def find_line(unit, key_word):
    """Find a line starting with key_word.

    Returns (ifound, line, it, line_number) where `it` is the index of the
    first character after the keyword (i.e. length + leading spaces) and
    `line` is the raw line including its trailing newline.
    """
    length = len(key_word)
    if length > 30:
        error_message("key word too long")

    while True:
        line = unit.readline()
        if line == '':
            return False, '', 0, unit.pos

        ispace = 0
        for ch in line:
            if not ch.isspace():
                break
            ispace += 1

        word = line[ispace:ispace + length].lower()
        if len(word) == length and word == key_word:
            return True, line, length + ispace, unit.pos


def reset_ctest(ctest0):
    """Remove a // comment, strip leading blanks, switch to lower case."""
    i = ctest0.find('//')
    if i != -1:
        ctest0 = ctest0[:i]
    return ctest0.lstrip().lower()


def check_keywords(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keywords[i]
        if ctest.startswith(kw):
            return i
    return 0


def check_keyword1(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keyword1[i]
        if ctest.startswith(kw):
            return i
    return 0


def find_value_after(unit, key_word):
    """find_line + parse up to `n` floats after the keyword.

    Returns (ifound, values[0..]) where values[0] is unused.
    """
    ifound, line, it, line_number = find_line(unit, key_word)
    if not ifound:
        return False, []
    vals = [0.0]
    for tok in line[it:].split():
        try:
            vals.append(float(tok))
        except ValueError:
            break
    return True, vals


def skip_lines(unit, n):
    for _ in range(n):
        read_line(unit)


# ======================================================================
# small vector allocators (all 1-based, index 0 unused)
# ======================================================================

def new_double_vector(nl, nh):
    if nl != 0:
        raise ValueError("new_double_vector: only nl=0 supported")
    return [0.0] * (nh + 1)


def new_int_vector(nl, nh):
    if nl != 0:
        raise ValueError("new_int_vector: only nl=0 supported")
    return [0] * (nh + 1)


def new_char_vector(nl, nh, fill=' '):
    if nl != 0:
        raise ValueError("new_char_vector: only nl=0 supported")
    return [fill] * (nh + 1)


# ======================================================================
# main function
# ======================================================================

def main(argv=None):
    if argv is None:
        argv = sys.argv

    read_data(argv)

    compute_trajectories_in_source()

    compute_optical_properties()

    write_out_results()

    return 0


# ======================================================================
#  Step 1 - Read the Data
# ======================================================================

def read_data(argv):

    write_heading()

    open_source_files(argv)

    print("\nStep 1 - Reading Data\n")

    set_physical_constants()

    set_default_parameters()

    set_keywords()

    set_keyword1()

    check_spelling_of_keywords()

    check_spelling_of_keyword1()

    set_source_array_dimensions()

    allocate_source_memory()

    read_electrostatic_source_data()

    read_magnetic_lens_data()

    initialise_variables()

    set_source_and_ml_mapping_coefficients()

    # if save trajectories on, set maximum permissible step number ray.nstep

    if param.st:
        jmax = ele.jl + mag.jl if (param.m and mag.iaxb == 0) else ele.jl
        ray.nstep = int(10.0 / param.dt) * jmax


def write_heading():
    print("\n\n")
    print("     ******************************************************************")
    print("     *                                                                *")
    print("     *                          SOURCE V2.0                           *")
    print("     *                                                                *")
    print("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    print("     *                                                                *")
    print("     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *")
    print("     *                                                                *")
    print("     ******************************************************************")

    print("\n\n")

    print("     Program SOURCEA   For Computing Optical Properties (Aberrations)")
    print("     ---------------   ----------------------------------------------")
    print("                       of Electron or Ion Sources")
    print("                       --------------------------")

    print("\n\n")


def open_source_files(argv):
    global dat_file, par_file, pot_file, con_file, opt_file

    if len(argv) > 1:
        param.root = argv[1]
    else:
        param.root = input("\nEnter Electron Source (or Lens) Root Filename:   ")

    print("\nOpening files:")

    dat_file = open_one_file(param.root, "dat", "r")
    par_file = open_one_file(param.root, "par", "r")
    pot_file = open_one_file(param.root, "pot", "r")
    con_file = open_one_file(param.root, "con", "r")
    opt_file = open_one_file(param.root, "opt", "w")

    # set the default name of title as root filename
    title.titlee = param.root


def set_physical_constants():
    constant.e = 1.6021892e-19          # electron charge
    constant.m = 9.109534e-31           # electron mass
    constant.pi = 4.0 * math.atan(1.0)  # 3.1415926
    constant.mu0 = 4.0e-7 * constant.pi  # permeability in free space
    constant.e0 = 8.85418782e-12        # permittivity in vacuum
    constant.k = 1.380662e-23           # Boltzmann constant
    constant.h = 6.626176e-34           # Planck constant


def set_default_parameters():
    c = 2.99792458e8                     # speed of light (m/sec)

    param.eta = constant.e / constant.m   # charge / mass of electron
    param.eps0 = param.eta / (2.0 * c * c)  # relativistic correction constant

    param.eion = 1.0     # charge of liquid metal ion = 1
    param.mion = 56.0    # mass of liquid metal ion = 56

    cathode.num = 1
    cathode.it[1][1] = 1        # mesh element number specifying emission area
    cathode.it[1][2] = 1000     # ... to 1000
    cathode.tc[0] = 300.0
    cathode.tc[1] = 300.0
    cathode.w[0] = 4.5
    cathode.w[1] = 4.5
    cathode.a[0] = 120.0e4
    cathode.a[1] = 120.0e4
    cathode.kt = 40

    param.sym = 1     # rotational symmetry
    param.st = 1      # saving trajectories (1 = on)

    param.m = 0
    mag.zml = 0.0
    mag.at = 0.0
    mag.iaxb = 0

    param.eg = 'n'
    param.electron = 'n'
    param.gion = 'n'
    param.lmis = 'n'

    param.units = 'm'    # 'm' = mm, 'u' = um

    arrd.lmax = 500
    param.ltm = 30
    param.dt = 0.33
    param.pedge = 0.99

    param.sktm = csqrt(constant.k * cathode.tc[1] / constant.m)
    param.dv = param.sktm * param.sktm / param.eta

    lmis.h = 2.72     # heat of evaporation = 2.72 eV
    lmis.vi = 6.0
    lmis.t = 303.0
    lmis.w = 4.1
    lmis.coef = 1.0e12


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
    kw[47] = "cathode current density"
    kw[48] = "mesh"


def set_keyword1():
    title.keyword1[1] = "rays"
    title.keyword1[2] = "time step factor"


def check_spelling_of_keywords():
    dat_file.rewind()
    icheck = 0
    line_number = 0
    while True:
        ctest0 = dat_file.readline()
        if ctest0 == '':
            break
        line_number += 1
        ctest = reset_ctest(ctest0)
        icheck = check_keywords(ctest, 1, 48)

        if len(ctest) == 0:
            continue
        if icheck == 0:
            print("\nWrong spelling of Keyword at Line %d in .dat file" % line_number)
            sys.exit(1)
        elif icheck == 48:
            break

    if icheck != 48:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.rewind()


def check_spelling_of_keyword1():
    con_file.rewind()
    icheck = 0
    line_number = 0
    while True:
        ctest0 = con_file.readline()
        if ctest0 == '':
            break
        line_number += 1
        ctest = reset_ctest(ctest0)
        icheck = check_keyword1(ctest, 1, 2)

        if len(ctest) == 0:
            continue
        if icheck == 0:
            print("\nWrong spelling of Keyword at Line %d in .con file" % line_number)
            sys.exit(1)

    con_file.rewind()


def set_source_array_dimensions():
    # find a line starting with "mesh"
    ifound, line, it, line_number = find_line(dat_file, "mesh")
    if not ifound:
        error_message("Keyword <<Mesh>> has not been specified")

    # read maximum mesh line number jmax in z direction
    nvalues, value = read_line(dat_file)
    arrd.jmax = int(value[nvalues])

    # read maximum mesh line number imax in r direction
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
    print("Allocating memory for arrays")

    # arrays related to the cathode
    cathode.cj = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.ci = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.si = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.sis = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.arc = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.hc = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.ec = new_double_vector(0, cathode.kt * arrd.imm + 1)
    cathode.vc = new_double_vector(0, cathode.kt * arrd.imm + 1)

    cathode.rcc = new_double_vector(0, arrd.imm + 1)
    cathode.type = new_char_vector(0, cathode.kt * arrd.imm + 1, ' ')

    ray.sem = new_double_vector(0, arrd.imm + 1)

    # arrays related to the electrostatic source
    mesh.z = new_double_vector(0, arrd.ijm + 1)
    mesh.r = new_double_vector(0, arrd.ijm + 1)
    mesh.rcz = new_double_vector(0, arrd.ijm + 1)
    mesh.rcr = new_double_vector(0, arrd.ijm + 1)

    ele.z = new_double_vector(0, arrd.ijmm + 1)
    ele.r = new_double_vector(0, arrd.ijmm + 1)
    ele.v = new_double_vector(0, arrd.ijmm + 1)
    ele.vrel = new_double_vector(0, arrd.ijmm + 1)

    ele.amap = new_double_vector(0, arrd.ijm * NPTS + 1)
    ele.bmap = new_double_vector(0, arrd.ijm * NPTS + 1)
    ele.duv = new_double_vector(0, arrd.ijm * NPDS + 1)

    ele.fflag = new_char_vector(0, arrd.ijm + 1, '0')
    ele.iflag = new_int_vector(0, arrd.ijm + 1)

    # electrostatic arrays used in computing the paraxial motion equation
    parax.zele = new_double_vector(0, arrd.jmm + 1)
    parax.vele = new_double_vector(0, arrd.jmm + 1)
    parax.vrre = new_double_vector(0, arrd.jmm + 1)
    parax.vze = new_double_vector(0, arrd.jmm + 1)
    parax.vzze = new_double_vector(0, arrd.jmm + 1)
    parax.vrrze = new_double_vector(0, arrd.jmm + 1)

    parax.svz = new_double_vector(0, arrd.jmm + 1)
    parax.svzz = new_double_vector(0, arrd.jmm + 1)
    parax.svrr = new_double_vector(0, arrd.jmm + 1)
    parax.svrrz = new_double_vector(0, arrd.jmm + 1)


def parse_floats(text):
    """Emulate repeated sscanf(text, "%lg%n", &v) -> list of floats."""
    out = []
    for tok in text.split():
        try:
            out.append(float(tok))
        except ValueError:
            break
    return out


def read_electrostatic_source_data():
    read_source_title()
    read_units()
    read_rotational_symmetry()
    read_planar_symmetry()
    read_electrostatic_lens()
    read_cathode_parameters()
    read_gas_ion_emission()
    read_liquid_metal_ion_emission()
    read_magnetic_lens()
    read_relativity()
    read_energy_spread()
    read_emission_edge_definition()
    read_save_trajectories()
    read_time_step_factor()
    read_number_of_rays()
    read_source_mesh_data()
    read_electrode_data()
    read_source_potentials()


def read_source_title():
    dat_file.rewind()
    ifound, line, it, line_number = find_line(dat_file, "title")
    if ifound:
        # C copies from the first non-blank char after the keyword; the
        # resulting string ends up holding exactly one trailing newline.
        title.titlee = line[it:].strip() + "\n"
    dat_file.rewind()


def read_units():
    dat_file.rewind()
    ifound, line, it, line_number = find_line(dat_file, "units")
    ifound1 = False
    if not ifound:
        dat_file.rewind()
        ifound1, line, it, line_number = find_line(dat_file, "unit")

    if ifound or ifound1:
        term = line[it:].strip().lower()
        if term.startswith("mm"):
            param.units = 'm'
        elif term.startswith("micron"):
            param.units = 'u'
        else:
            error_message("UNIT can only be specifies as mm or microns")

    dat_file.rewind()


def _c_term_after(line, it):
    """Emulate C:  i1 = first non-blank at/after `it`; term = line[i1..] lowered.

    `length` in the C code is strlen(line) *including* the trailing newline, so
    the C length test (length-i1 in 3..4) effectively counts the newline too.
    Return (term_without_newline, c_length) where c_length = len(line) - i1.
    """
    n = len(line)
    i1 = it
    while i1 < n and line[i1].isspace() and line[i1] != '\n':
        i1 += 1
    c_length = n - i1
    term = line[i1:].strip().lower()
    return term, c_length


def read_on_off_keyword(unit, keyword, err_msg):
    """C-faithful reading of an on/off keyword. Returns True if 'off'."""
    unit.rewind()
    ifound, line, it, line_number = find_line(unit, keyword)
    result = False
    if ifound:
        term, c_length = _c_term_after(line, it)
        if c_length < 3 or c_length > 4:
            error_message(err_msg)
        result = term.startswith("off")
    unit.rewind()
    return result


def read_relativity():
    if read_on_off_keyword(dat_file, "relativity",
                           "RELATIVITY can only be specifies as ON or OFF"):
        param.eps0 = 0.0


def read_rotational_symmetry():
    dat_file.rewind()
    ifound, line, it, line_number = find_line(dat_file, "rotational symmetry")
    if ifound:
        param.sym = 1
    dat_file.rewind()


def read_planar_symmetry():
    dat_file.rewind()
    ifound, line, it, line_number = find_line(dat_file, "planar symmetry")
    if ifound:
        param.sym = 0
    dat_file.rewind()


def read_electrostatic_lens():
    dat_file.rewind()
    ifound, line, it, line_number = find_line(dat_file, "electrostatic lens")
    if ifound:
        error_message("This Program can only deal with a source not a lens")
    dat_file.rewind()


def read_cathode_parameters():
    dat_file.rewind()

    ifound, line, it, line_number = find_line(dat_file, "cathode")

    if not ifound:
        dat_file.rewind()
        return

    param.eg = 'y'
    param.electron = 'y'

    num = 0
    ic1 = [0] * (NCAT + 1)
    ic2 = [0] * (NCAT + 1)
    icx = [0] * (NCAT + 1)
    n0 = [0] * (NCAT + 1)
    tc = [0.0] * (NCAT + 1)
    w = [0.0] * (NCAT + 1)
    a = [0.0] * (NCAT + 1)
    cjab = [0.0] * (NCAT + 1)

    # initial defaults follow set_default_parameters()
    tc[0] = cathode.tc[1]
    w[0] = cathode.w[1]
    a[0] = cathode.a[1]

    while True:
        # find a line starting with "region"
        ifound0, line, it0, ln0 = find_line(dat_file, "region")
        if not ifound0:
            break

        num += 1
        if num > NCAT:
            error_message("Too many cathode regions")

        if num == 1:
            ic1[1] = 1
            ic2[1] = arrd.imax

        vals = parse_floats(line[it0:])[:2]
        nvalues = len(vals)

        if (num == 1 and nvalues != 0 and nvalues != 2) or (num > 1 and nvalues != 2):
            error_message("REGION should be specified by two integers")

        if nvalues == 2:
            ic1[num] = int(vals[0])
            ic2[num] = int(vals[1])

        tc[num] = tc[num - 1]
        w[num] = w[num - 1]
        a[num] = a[num - 1]
        cjab[num] = 0.0

        # temperature (default 300 K)
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound1, line, it1, _ = find_line(dat_file, "temperature")
        if ifound1:
            vals = parse_floats(line[it1:])[:1]
            if len(vals) != 1:
                error_message("TEMPERATURE should be specified by one parameter")
            tc[num] = vals[0]

        # work function (default 4.5 eV)
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound2, line, it2, _ = find_line(dat_file, "work function")
        if ifound2:
            vals = parse_floats(line[it2:])[:1]
            if len(vals) != 1:
                error_message("WORK FUNCTION should be specified by one parameter")
            w[num] = vals[0]

        # Richardson constant (default 120 A/cm2)
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound3, line, it3, _ = find_line(dat_file, "richardson constant")
        if ifound3:
            vals = parse_floats(line[it3:])[:1]
            if len(vals) != 1:
                error_message("RICHARDSON CONSTANT should be specified by one parameter")
            a[num] = 1.0e4 * vals[0]

        # emission ability
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

        ifound4, line, it4, _ = find_line(dat_file, "emission ability")
        if ifound4:
            vals = parse_floats(line[it4:])[:1]
            if len(vals) != 1:
                error_message("EMISSION ABILITY should be specified by one parameter")
            cjab[num] = 1.0e4 * vals[0]

        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)

    # when num > 0, rearrange the regions according to the mesh number order
    if num > 0:
        cathode.num = num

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
            m = n0[n]
            cathode.tc[n] = tc[m]
            cathode.w[n] = w[m]
            cathode.a[n] = a[m]
            cathode.cjab[n] = cjab[m]
            cathode.it[n][1] = 2 * ic1[m] - 1
            cathode.it[n][2] = 2 * ic2[m] - 1

        param.sktm = csqrt(constant.k * cathode.tc[1] / constant.m)
        param.dv = param.sktm * param.sktm / param.eta

    # if num > 1, check if emission regions are connected
    if num > 1:
        for n in range(1, num):
            if cathode.it[n][1] != cathode.it[n + 1][2]:
                error_message("Program SOURCEA cannot handle separated emission regions")

    dat_file.rewind()


def read_gas_ion_emission():
    dat_file.rewind()

    ifound0, line, it, line_number = find_line(dat_file, "gas ion emission")
    ifound1 = False
    if not ifound0:
        dat_file.rewind()
        ifound1, line, it, line_number = find_line(dat_file, "ion emission")

    if ifound0 or ifound1:
        if param.eg == 'n':
            error_message("Gas Ion Emission needs specification of CAHTODE parameters")

        vals = parse_floats(line[it:])[:4]
        if len(vals) < 4:
            error_message("GAS ION EMISSION should be specified by 4 parameters")

        param.gion = 'y'
        param.electron = 'n'
        param.eion = vals[0]
        param.mion = vals[1]

        constant.e *= param.eion
        constant.m *= 1836.0 * param.mion
        param.aion = vals[2]
        param.vion = vals[3]
        param.eta = constant.e / constant.m
        c = 2.99792458e8
        param.eps0 = param.eta / (2.0 * c * c)
        param.sktm = csqrt(constant.k * cathode.tc[1] / constant.m)
        param.dv = param.sktm * param.sktm / param.eta

    dat_file.rewind()


def read_liquid_metal_ion_emission():
    dat_file.rewind()

    ifound, line, it, line_number = find_line(dat_file, "liquid metal ion emission")

    if ifound:
        param.lmis = 'y'
        lm = line_number

        if param.eg == 'y':
            error_message("Liquid Metal Ion Emission conflict with Electron or Gas Ion Emission")
        if param.gion == 'y':
            error_message("Liquid Metal Ion Emission conflict with Gas Ion Emission")
        if param.sym == 0:
            error_message("Liquid metal ion emission source cannot be a planar symmetrical system")

        # mass
        ifound0, line, it0, _ = find_line(dat_file, "mass")
        if ifound0:
            vals = parse_floats(line[it0:])[:1]
            if len(vals) != 1:
                error_message("MASS should be specified by one value")
            if vals[0] < 1.0:
                error_message("MASS should be greater than 1")
            param.mion = vals[0]

        # charge
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        ifound1, line, it1, _ = find_line(dat_file, "charge")
        if ifound1:
            vals = parse_floats(line[it1:])[:1]
            if len(vals) != 1:
                error_message("CHARGE should be specified by one value")
            if vals[0] < 1.0:
                error_message("CHARGE should be greater than 1")
            param.eion = vals[0]

        # ionisation potential
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        ifound2, line, it2, _ = find_line(dat_file, "ionisation potential")
        if ifound2:
            vals = parse_floats(line[it2:])[:1]
            if len(vals) != 1:
                error_message("IONISATION POTENTIAL should be specified by one value")
            lmis.vi = vals[0]
        else:
            dat_file.rewind()
            for _ in range(lm):
                read_line(dat_file)
            ifound3, line, it3, _ = find_line(dat_file, "ionization potential")
            if ifound3:
                vals = parse_floats(line[it3:])[:1]
                if len(vals) != 1:
                    error_message("IONIZATION POTENTIAL should be specified by one value")
                lmis.vi = vals[0]

        # temperature
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        ifound4, line, it4, _ = find_line(dat_file, "temperature")
        if ifound4:
            vals = parse_floats(line[it4:])[:1]
            if len(vals) != 1:
                error_message("TEMPERATURE should be specified by one value")
            lmis.t = vals[0]

        # work function
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        ifound5, line, it5, _ = find_line(dat_file, "work function")
        if ifound5:
            vals = parse_floats(line[it5:])[:1]
            if len(vals) != 1:
                error_message("WORK FUNCTION should be specified by one value")
            lmis.w = vals[0]

        # heat of evaporation
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        ifound6, line, it6, _ = find_line(dat_file, "heat of evaporation")
        if ifound6:
            vals = parse_floats(line[it6:])[:1]
            if len(vals) != 1:
                error_message("HEAT OF VAPORATION should be specified by one value")
            lmis.h = vals[0]

        # lmis coefficient
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        lmis.icoef = 0
        ifound7, line, it7, _ = find_line(dat_file, "lmis coefficient")
        if ifound7:
            vals = parse_floats(line[it7:])[:1]
            if len(vals) != 1:
                error_message("LMIS COEFFICIENT should be specified by one value")
            lmis.coef = 1.0e4 * vals[0]
            lmis.icoef = 1

        # emission current
        dat_file.rewind()
        for _ in range(lm):
            read_line(dat_file)
        lmis.icur = 0
        ifound8, line, it8, _ = find_line(dat_file, "emission current")
        if ifound8:
            if lmis.icoef:
                error_message("LMIS Coefficient and Emission Current cannot be both specified")
            vals = parse_floats(line[it8:])[:1]
            if len(vals) != 1:
                error_message("EMISSION CURRENT should be specified by one value")
            lmis.cur = 1.0e-6 * vals[0]
            lmis.icur = 1

        if lmis.icoef == 0 and lmis.icur == 0:
            error_message("Either LMIS Coefficient or Emission Current not specified")

        # when the emission current is fixed, read the LMIS coefficient from .par
        if lmis.icur:
            found9 = False
            while True:
                par_file.rewind()
                ifound9, line, it9, _ = find_line(par_file, "lmis coefficient")
                if ifound9:
                    vals = parse_floats(line[max(0, len(line) - 11):])[:1]
                    if vals:
                        lmis.coef = 1.0e4 * vals[0]
                    found9 = True
                    break
                else:
                    break
            if not found9:
                error_message("LMIS Coefficient not found in file .par")

        # reset some parameters
        constant.e *= param.eion
        constant.m *= 1836.0 * param.mion
        c = 2.99792458e8
        param.eta = constant.e / constant.m
        param.eps0 = param.eta / (2.0 * c * c)

        param.sktm = 0.0

    dat_file.rewind()


def read_magnetic_lens():
    dat_file.rewind()

    ifound, line, it, line_number = find_line(dat_file, "magnetic lens")

    if ifound:
        # for planar symmetry case, magnetic lens field is not allowed
        if param.sym == 0:
            error_message("Program cannot handle planar source with magnetic lens")

        param.m = 1

        # the magnetic lens root filename follows on the same line
        length = len(line.rstrip('\r\n'))
        i1 = None
        for i in range(it):
            if line[i].isalpha():
                i1 = i + 14
                break

        rootm = ""
        if i1 is not None and length > i1 + 1:
            iend = None
            for i in range(length - 1, i1, -1):
                if line[i].isalnum():
                    iend = i
                    break
            if iend is not None:
                istart = i1 + 1
                for i in range(iend, i1, -1):
                    if line[i].isspace():
                        istart = i + 1
                        break
                rootm = line[istart:iend + 1]
        title.rootm = rootm

        mag.zml = 0.0
        mag.at = 0.0
        ln0 = line_number

        # position (default zml = 0)
        ifound1, line, it1, _ = find_line(dat_file, "position")
        if ifound1:
            vals = parse_floats(line[it1:])[:1]
            if len(vals) != 1:
                error_message("POSITION should be specified by one value")
            mag.zml = 1.0e-6 * vals[0] if param.units == 'u' else 1.0e-3 * vals[0]

        # excitation (default at = 0)
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)
        ifound2, line, it2, _ = find_line(dat_file, "excitation")
        if ifound2:
            vals = parse_floats(line[it2:])[:1]
            if len(vals) != 1:
                error_message("EXCITATION should be specified by one value")
            mag.at = vals[0]

        # axial flux densities (default iaxb = 0)
        dat_file.rewind()
        for _ in range(ln0):
            read_line(dat_file)
        ifound3, line, it3, _ = find_line(dat_file, "axial flux densities")
        if ifound3:
            mag.iaxb = 1

    dat_file.rewind()

    if param.sym == 0:
        error_message("Program cannot handle planar source with magnetic lens")


def read_energy_spread():
    dat_file.rewind()

    ifound, line, it, line_number = find_line(dat_file, "energy spread")

    if ifound:
        vals = parse_floats(line[it:])[:1]
        if len(vals) < 1:
            error_message("ENERGY SPREAD should be specified by one parameter")
        param.dv = vals[0]
    elif param.lmis == 'y':
        error_message("ENERGY SPREAD should be specified for Liquid Metal Ion Emission")

    dat_file.rewind()


def read_time_step_factor():
    con_file.rewind()

    ifound, line, it, line_number = find_line(con_file, "time step factor")

    if ifound:
        vals = parse_floats(line[it:])[:1]
        if len(vals) < 1:
            error_message("TIME STEP FACTOR should be specified by one parameter")
        param.dt = vals[0]

    con_file.rewind()


def read_number_of_rays():
    con_file.rewind()

    ifound, line, it, line_number = find_line(con_file, "rays")

    if ifound:
        vals = parse_floats(line[it:])[:1]
        if len(vals) < 1:
            error_message("TRAJECTORY NUMBER should be specified by one parameter")
        param.ltm = int(vals[0])
        if param.ltm > arrd.lmax:
            error_message("TRAJECTORY NUMBER exceeds the maximum permissible value")

    con_file.rewind()


def read_emission_edge_definition():
    dat_file.rewind()

    ifound, line, it, line_number = find_line(dat_file, "emission edge definition")

    if ifound:
        vals = parse_floats(line[it:])[:1]
        if len(vals) < 1:
            error_message("EMISSION EDGE DEFINITION should be specified by one parameter")
        param.pedge = vals[0]

    dat_file.rewind()


def read_save_trajectories():
    param.st = 0 if read_on_off_keyword(
        dat_file, "save trajectories",
        "SAVE TRAJECTORIES can only be specifies as ON or OFF") else 1


# ----------------------------------------------------------------------
# source mesh data
# ----------------------------------------------------------------------

def read_one_table_data(aux, m, n, unit, imax, jmax):
    """Read one table of principal mesh data.

    Returns (ncolumn, nrow).
    """
    value = new_double_vector(0, jmax + 1)

    # read mesh line numbers in z direction (number of columns)
    nvalues, value = read_line(unit)
    if len(value) - 1 > jmax:
        value = (value + [0.0] * (jmax + 2))[:jmax + 2]

    if nvalues < 2:
        error_message("Too few principal mesh lines in z direction")
    if nvalues > jmax:
        error_message("Too many principal mesh lines in z direction")

    ncolumn = nvalues
    for j in range(1, ncolumn + 1):
        m[j] = int(value[j])

    # read n[] = principal mesh line numbers in r direction, and coordinates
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
        for j in range(1, ncolumn + 1):
            if param.units == 'u':
                aux[(j - 1) * imax + nrow] = 1.0e-6 * value[j + 1]
            else:
                aux[(j - 1) * imax + nrow] = 1.0e-3 * value[j + 1]

    return ncolumn, nrow


def check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2):
    if ncolumn2 != ncolumn:
        error_message("different column numbers in two input data tables")
    if nrow2 != nrow:
        error_message("different row numbers in two input data tables")

    for i in range(1, ncolumn + 1):
        if m2[i] != m[i]:
            error_message("different principal mesh numbers in two input data tables")
    for i in range(1, nrow + 1):
        if n2[i] != n[i]:
            error_message("different principal mesh numbers in two input data tables")


def read_source_mesh_data():
    dat_file.rewind()

    m = new_int_vector(0, arrd.jmax)
    n = new_int_vector(0, arrd.imax)
    m2 = new_int_vector(0, arrd.jmax)
    n2 = new_int_vector(0, arrd.imax)

    ifound, line, it, line_number = find_line(dat_file, "mesh")
    if not ifound:
        error_message("cannot find MESH as the beginning of FE mesh tables")

    ncolumn, nrow = read_one_table_data(mesh.z, m, n, dat_file, arrd.imax, arrd.jmax)
    ncolumn2, nrow2 = read_one_table_data(mesh.r, m2, n2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(mesh.rcz, m2, n2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(mesh.rcr, m2, n2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    # check and reset values of mesh.z and mesh.r near the axis when rcz != 0
    zc0 = 0.0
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
                mesh.z[iaxis - 1] = (zc0 + csqrt(rc * rc - mesh.r[iaxis - 1] * mesh.r[iaxis - 1])
                                     * signrc)

    # set number of finite elements in z and r directions
    ele.il = n[nrow] - 1
    ele.jl = m[ncolumn] - 1

    if ele.il > arrd.imax:
        error_message("Too many mesh lines in r direction")
    if ele.jl > arrd.jmax:
        error_message("Too many mesh lines in z direction")

    # set number of mesh points in z and r directions
    ele.ip = 2 * ele.il + 1
    ele.jp = 2 * ele.jl + 1

    # set ncur for the row number inside emission area
    ncur = nrow
    zcat = -1.0e6
    for k in range(1, cathode.num + 1):
        for i in range(1, nrow + 1):
            if ((cathode.it[k][1] + 1) // 2) <= n[i] <= ((cathode.it[k][2] + 1) // 2):
                if mesh.rcz[i] > 0.0 and zcat < mesh.z[i]:
                    zcat = mesh.z[i]
                    ncur = i + 1

    # set z and r coordinates for each principal block of the mesh
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_source_z_and_r_coordinates(m, n, i, j, ncur)

    # compact coordinate values in z[] and r[]
    ele.z = compact_coordinate_values(ele.z, ele.ip, ele.jp, arrd.imm)
    ele.r = compact_coordinate_values(ele.r, ele.ip, ele.jp, arrd.imm)

    # shift r-coordinates so that they are all positive
    shift_r_coordinates()

    # set r coordinates at the axis exactly to zero
    ipjp = ele.ip * ele.jp
    i = ele.ip
    while i <= ipjp:
        ele.r[i] = 0.0
        i += ele.ip

    # set cathode.rcc = radii of curvature at each mesh point on cathode
    for i in range(1, nrow):
        i1 = 2 * n[i] - 1
        i2 = 2 * n[i + 1] - 1
        for ii in range(i1, i2):
            cathode.rcc[ii] = mesh.rcz[i]
    cathode.rcc[ele.ip] = mesh.rcz[nrow - 1]

    # for liquid metal ion emission set emission region of cathode
    if param.lmis == 'y':
        cathode.num = 1
        for i in range(1, ele.ip):
            if ele.r[i] > ele.r[i + 1]:
                cathode.it[1][1] = i
                cathode.it[1][2] = ele.ip
                break

    if cathode.it[1][2] > ele.ip:
        cathode.it[1][2] = ele.ip

    if cathode.it[1][2] < ele.ip:
        error_message("Program SOURCEA cannot handle hollow beam source!")

    # set cathode mesh number ray.iab specifying the range of emission area
    ray.iab = set_cathode_mesh_number_iab_for_ab_computation(n, nrow)


def compact_coordinate_values(z, ip, jp, imm):
    """Compact z[imm*jmm] -> z[ip*jp] and return the compacted list."""
    out = new_double_vector(0, ip * jp + 1)
    k = 0
    for j in range(1, jp + 1):
        l = (j - 1) * imm
        for _ in range(1, ip + 1):
            l += 1
            k += 1
            out[k] = z[l]
    return out


def shift_r_coordinates():
    n = ele.ip * ele.jp
    rmin = ele.r[1]
    for i in range(1, n + 1):
        if ele.r[i] < rmin:
            rmin = ele.r[i]

    ele.rshift = -rmin if rmin < 0.0 else 0.0

    for i in range(1, n + 1):
        ele.r[i] += ele.rshift


def set_source_z_and_r_coordinates(m, n, i, j, nrow):
    ia = 2 * n[i - 1] - 1
    ib = 2 * n[i] - 1
    ja = 2 * m[j - 1] - 1
    jb = 2 * m[j] - 1

    # if radii of curvature near the axis are both positive and concentric,
    # set factor ax for exponential interpolation
    iaxis = (j - 2) * arrd.imax + nrow
    rc1 = mesh.rcz[iaxis - 1]
    rc2 = mesh.rcz[arrd.imax + iaxis - 1]
    fjba = 1.0 / float(jb - ja)
    ax = 0.0
    if rc1 > 0.0 and rc2 > 0.0:
        z10 = mesh.z[iaxis] - rc1
        z20 = mesh.z[arrd.imax + iaxis] - rc2
        if abs(z10 - z20) < 0.001 * rc2:
            ax = cpow(cdiv(rc2, rc1), fjba)

    # set z and r coordinates at four vertices of the block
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

    # radii of curvature at four sides of the block
    rcl = mesh.rcz[iaa]
    rcr = mesh.rcz[iab]
    rct = mesh.rcr[iaa]
    rcb = mesh.rcr[iba]

    set_mesh_point_coordinates(ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
                               zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax,
                               ja, jb, ia, ib, arrd.imm)


def set_mesh_point_coordinates(z, r, za, ra, zb, rb, zc, rc,
                               zd, rd, rcl, rcr, rct, rcb, rc1, rc2, ax,
                               ja, jb, ia, ib, imm):
    """Set z/r coordinates inside the block using a Coons patch.

    a, b, c, d are lower-left, upper-left, lower-right, upper-right vertices.
    """
    fjba = float(jb - ja)
    fiba = float(ib - ia)

    p1x0, p1y0 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 0.0, -1.0)
    p1x1, p1y1 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 1.0, -1.0)
    p3x0, p3y0 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 0.0, -1.0)
    p3x1, p3y1 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 1.0, -1.0)

    rc21 = rc2 - rc1

    for j in range(ja, jb + 1):
        jja = j - ja
        if ax == 0.0:
            u = float(jja) / fjba
        else:
            if jja == 2 * (jja // 2):
                rx = rc1 * cpow(ax, float(jja))
            else:
                rx = 0.5 * rc1 * (cpow(ax, float(jja - 1)) + cpow(ax, float(jja + 1)))
            u = (rx - rc1) / rc21

        p1x, p1y = straight_line_or_circle_arc(za, ra, zc, rc, rcb, u, -1.0)
        p3x, p3y = straight_line_or_circle_arc(zb, rb, zd, rd, rct, u, -1.0)

        base = (j - 1) * imm
        for i in range(ia, ib + 1):
            v = 1.0 - float(i - ia) / fiba
            p2x, p2y = straight_line_or_circle_arc(za, ra, zb, rb, rcl, v, 1.0)
            p4x, p4y = straight_line_or_circle_arc(zc, rc, zd, rd, rcr, v, 1.0)

            z[base + i] = ((1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                           - (1.0 - u) * (1.0 - v) * p1x0 - u * (1 - v) * p1x1
                           - (1.0 - u) * v * p3x0 - u * v * p3x1)
            r[base + i] = ((1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                           - (1.0 - u) * (1.0 - v) * p1y0 - u * (1 - v) * p1y1
                           - (1.0 - u) * v * p3y0 - u * v * p3y1)


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    """Return (x, y) on a straight line (rc == 0) or a circular arc."""
    if rc == 0.0:
        return x1 + (x2 - x1) * t, y1 + (y2 - y1) * t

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

    xc = xm - signrc * slt * s0 * dy / ds
    yc = ym + signrc * slt * s0 * dx / ds
    theta1 = arctan2(y1 - yc, x1 - xc)
    theta2 = arctan2(y2 - yc, x2 - xc)

    if abs(theta2 - theta1) > 1.01 * pi:
        if theta1 < 0.0:
            theta1 += 2.0 * pi
        if theta2 < 0.0:
            theta2 += 2.0 * pi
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
    return xc + abs(rc) * math.cos(theta), yc + abs(rc) * math.sin(theta)


def arctan2(y, x):
    if y == 0.0 and x == 0.0:
        return 0.0
    elif y == 0.0:
        return 0.0 if x > 0.0 else constant.pi
    return math.atan2(y, x)


def set_cathode_mesh_number_iab_for_ab_computation(n, nrow):
    n1 = nrow - 1
    rcc = mesh.rcz[n1]
    if rcc == 0.0:
        dz = mesh.z[nrow] - mesh.z[n1]
        dr = mesh.r[nrow] - mesh.r[n1]
        dl = csqrt(dz * dz + dr * dr)
        ctc = dr / dl
    else:
        dr = mesh.r[nrow] - mesh.r[n1]
        dz = rcc * rcc - dr * dr
        if dz < 0.0:
            error_message("Cathode radius of curvature too small")
        else:
            dz = csqrt(dz)
        ctc = -abs(dz / rcc) if rcc > 0.0 else abs(dz / rcc)

    iab = n[n1]
    ct0 = ctc
    for i in range(n1, 0, -1):
        if mesh.rcz[i] == 0:
            dz = mesh.z[i + 1] - mesh.z[i]
            dr = mesh.r[i + 1] - mesh.r[i]
            dl = csqrt(dz * dz + dr * dr)
            ct = dr / dl
            if abs(ct - ct0) > 0.05:
                break
            else:
                iab = n[i]
            ct0 = ct
        elif mesh.rcz[i] != rcc:
            break
        else:
            iab = n[i]

    if iab < (cathode.it[cathode.num][1] + 1) // 2:
        iab = (cathode.it[cathode.num][1] + 1) // 2

    return iab


def read_electrode_data():
    ipjp = ele.ip * ele.jp
    for i in range(1, ipjp + 1):
        ele.v[i] = 0.0

    iljl = ele.il * ele.jl
    for i in range(1, iljl + 1):
        ele.iflag[i] = 0

    ele.jelax = 0

    # iflag = 1 for elements adjacent to the left-hand boundary
    for i in range(1, ele.il + 1):
        ele.iflag[i] = 1

    # iflag = 2 for elements adjacent to the right-hand boundary
    for i in range(iljl - ele.il + 1, iljl + 1):
        ele.iflag[i] = 2

    # iflag = 3 for elements adjacent to the outer boundary
    i = 1
    for _ in range(1, ele.jl + 1):
        ele.iflag[i] += 3
        i += ele.il

    # read each line specifying the electrode data
    while True:
        nvalues, value = read_line(dat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in electrode data")

        ja = int(value[1])
        jb = int(value[2])
        ia = int(value[3])
        ib = int(value[4])
        ve = value[5]

        if ib == ele.il + 1 and ja > ele.jelax:
            ele.jelax = ja

        ja2 = 1 if ja == 1 else ja + ja - 2
        jb2 = ele.jp - 2 if jb == ele.jl + 1 else jb + jb - 2
        ia2 = 1 if ia == 1 else ia + ia - 2
        ib2 = ib + ib - 2

        for j in range(ja2, jb2 + 1):
            k = (j - 1) * (ele.ip - 1)
            for i in range(ia2, ib2 + 1):
                ele.v[k + i] = ve

        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib,
                                                 ele.il, ele.jl, ele.iflag, 0)

    # read each line specifying the dielectrics data
    while True:
        nvalues, value = read_line(dat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in dielectrics data")

        ja = int(value[1])
        jb = int(value[2])
        ia = int(value[3])
        ib = int(value[4])

        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib,
                                                 ele.il, ele.jl, ele.iflag, 1)


def set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, il, jl, iflag, id):
    # if ja == jb == 1 (i.e. cathode), return
    if ja == 1 and jb == 1:
        return

    # set iflag to 10 inside the material
    kc = (ja - 1) * il + ib - 1
    kd = (jb - 2) * il + ib - 1
    ka = kc - (ib - ia) + 1
    kb = kd - (ib - ia) + 1

    if kc < kd:
        k2 = kc
        while k2 <= kd:
            k1 = k2 - (ib - ia) + 1
            if k1 < k2:
                for k in range(k1, k2 + 1):
                    iflag[k] = 10 if id == 0 else 11
            k2 += il

    # elements on the left of the material
    if ja > 2:
        for k in range(ka - il, kc - il + 1):
            if iflag[k] < 10:
                iflag[k] += 2

    # elements on the right of the material
    if jb < jl:
        for k in range(kb + il, kd + il + 1):
            if iflag[k] < 10:
                iflag[k] += 1

    # elements above the material
    if ia > 2:
        for k in range(ka - 1, kb, il):
            if iflag[k] < 10:
                iflag[k] += 6

    # elements below the material
    if ib < il:
        for k in range(kc + 1, kd + 2, il):
            iflag[k] += 3


def read_source_potentials():
    # skip over four lines on pot_file
    for _ in range(4):
        read_line(pot_file)

    # set j5 = first integer >= jp which is an exact multiple of 5
    j5 = ((ele.jp + 4) // 5) * 5

    for jc in range(5, j5 + 1, 5):
        ja = jc - 4
        jb = min(jc, ele.jp)

        read_line(pot_file)

        for i in range(1, ele.ip + 1):
            nvalues, value = read_line(pot_file)
            k = 1
            for j in range(ja, jb + 1):
                k += 1
                ele.v[(j - 1) * ele.ip + i] = value[k] if k <= nvalues else 0.0
        read_line(pot_file)
    read_line(pot_file)

    # convert ele.v[] to ele.vrel[] with the relativistic correction
    ele.vcat = ele.v[cathode.it[1][1]]
    ipjp = ele.ip * ele.jp
    for i in range(1, ipjp + 1):
        dv_ = ele.v[i] - ele.vcat
        ele.vrel[i] = dv_ * (1.0 + param.eps0 * dv_)


# ----------------------------------------------------------------------
# magnetic lens data
# ----------------------------------------------------------------------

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
    else:
        mag.imag = 0


def open_mag_lens_files():
    global mldat_file, mlaxb_file, mlpot_file

    if title.rootm == "":
        title.rootm = input("\nEnter Magnetic Lens Root Filename:     ")

    print("\nOpening files:")

    if mag.iaxb:
        mlaxb_file = open_one_file(title.rootm, "axb", "r")
    else:
        mldat_file = open_one_file(title.rootm, "dat", "r")
        mlpot_file = open_one_file(title.rootm, "pot", "r")


def set_mag_lens_array_dimensions():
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

        arrd.jmml = arrd.jmm
    else:
        # read magnetic scalar or vector potential from mlpot_file and set ksv
        read_line(mlpot_file)
        read_line(mlpot_file)
        line = mlpot_file.readline()
        term = ""
        if len(line) >= 19:
            term = line[9:19].lower()
        else:
            term = line[9:].lower()

        mag.ksv = 0
        if term == "potentials":
            mag.ksv = 1
        if term == "magnetic f":
            mag.ksv = 2

        if mag.ksv == 0:
            error_message("Wrong version of magnetic lens program has been used")

        mlpot_file.rewind()

        # skip over three lines on mldat_file
        read_line(mldat_file)
        nvalues, value = read_line(mldat_file)
        mag.nsym = int(value[2]) if nvalues >= 2 else 0
        read_line(mldat_file)

        # read maximum mesh line number jmaxl in z direction
        nvalues, value = read_line(mldat_file)
        arrd.jmaxl0 = int(value[nvalues])
        arrd.jmaxl = arrd.jmaxl0 if mag.nsym == 0 else 2 * arrd.jmaxl0 - 1

        # read maximum mesh line number imaxl in r direction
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
        mag.b1 = new_double_vector(0, arrd.jmm + 1)
        mag.b2 = new_double_vector(0, arrd.jmm + 1)
        mag.b3 = new_double_vector(0, arrd.jmm + 1)
    else:
        mag.z = new_double_vector(0, arrd.ijmml + 1)
        mag.r = new_double_vector(0, arrd.ijmml + 1)
        mag.v = new_double_vector(0, arrd.ijmml + 1)

        mag.amap = new_double_vector(0, arrd.ijml * NPTS + 1)
        mag.bmap = new_double_vector(0, arrd.ijml * NPTS + 1)
        mag.duv = new_double_vector(0, arrd.ijml * NPDS + 1)

        mag.iflag = new_int_vector(0, arrd.ijml + 1)
        mag.fflag = new_char_vector(0, arrd.ijml + 1, '0')

        meshl.z = new_double_vector(0, arrd.ijml + 1)
        meshl.r = new_double_vector(0, arrd.ijml + 1)
        meshl.rcz = new_double_vector(0, arrd.ijml + 1)
        meshl.rcr = new_double_vector(0, arrd.ijml + 1)

    # magnetic arrays used in computing the paraxial motion equation
    parax.zmag = new_double_vector(0, arrd.jmml + 1)
    parax.vmag = new_double_vector(0, arrd.jmml + 1)
    parax.vrrm = new_double_vector(0, arrd.jmml + 1)
    parax.b = new_double_vector(0, arrd.jmml + 1)
    parax.bz = new_double_vector(0, arrd.jmml + 1)
    parax.bzz = new_double_vector(0, arrd.jmml + 1)

    parax.sb = new_double_vector(0, arrd.jmml + 1)
    parax.sbz = new_double_vector(0, arrd.jmml + 1)
    parax.sbzz = new_double_vector(0, arrd.jmml + 1)


def read_magnetic_lens_title():
    title.titlem = "\n"

    if mag.iaxb:
        title.titlem = mlaxb_file.readline()
        for _ in range(6):
            read_line(mlaxb_file)
    else:
        title.titlem = mldat_file.readline()
        read_line(mldat_file)
        read_line(mldat_file)


def read_axial_magnetic_fields():
    mag.jmaxb = arrd.jmaxb

    b01 = new_double_vector(0, mag.jmaxb + 1)
    b02 = new_double_vector(0, mag.jmaxb + 1)
    b03 = new_double_vector(0, mag.jmaxb + 1)

    # set zmin and zmax for the minimum and maximum of gun region
    zmin = zmax = ele.z[1]
    ipjp = ele.ip * ele.jp
    for i in range(1, ipjp + 1):
        if zmin > ele.z[i]:
            zmin = ele.z[i]
        if zmax < ele.z[i]:
            zmax = ele.z[i]

    # set mag.zax as the axial positions of mesh points
    dz = (zmax - zmin) / float(ele.jp)
    mag.zax[1] = zmin
    for j in range(2, ele.jp):
        mag.zax[j] = mag.zax[j - 1] + dz
    mag.zax[ele.jp] = zmax

    # read mag.b0 from mlaxb_file
    for i in range(1, mag.jmaxb + 1):
        nvalues, value = read_line(mlaxb_file)
        if param.units == 'u':
            mag.z0[i] = 1.0e-6 * value[1] + mag.zml
        else:
            mag.z0[i] = 1.0e-3 * value[1] + mag.zml
        mag.b0[i] = value[2]
    mlaxb_file.rewind()

    # interpolate and differentiate flux density distribution (cubic spline)
    calculate_derivatives(mag.z0, mag.b0, mag.jmaxb, b01)
    calculate_derivatives(mag.z0, b01, mag.jmaxb, b02)
    calculate_derivatives(mag.z0, b02, mag.jmaxb, b03)

    interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, mag.zax, mag.b, arrd.jmm)
    interpolate_flux_densities(mag.z0, b01, mag.jmaxb, mag.zax, mag.b1, arrd.jmm)
    interpolate_flux_densities(mag.z0, b02, mag.jmaxb, mag.zax, mag.b2, arrd.jmm)
    interpolate_flux_densities(mag.z0, b03, mag.jmaxb, mag.zax, mag.b3, arrd.jmm)


def calculate_derivatives(z, b, n, b1):
    s = new_double_vector(0, n + 1)
    a = new_double_vector(0, n + 1)
    d = new_double_vector(0, n + 1)

    calculate_cubic_spline_coefficients(z, b, n, s, a, d)

    for i in range(1, n):
        b1[i] = (b[i + 1] - b[i]) / d[i] - (s[i] + s[i] + s[i + 1]) * d[i] / 6.0
    b1[n] = (b[n] - b[n - 1]) / d[n - 1] + s[n - 1] * d[n - 1] / 6.0


def calculate_cubic_spline_coefficients(x, y, n, s, a, d):
    # set coefficients d = intervals in x
    for i in range(1, n):
        d[i] = x[i + 1] - x[i]

    # set coefficients a and b (b stored in s)
    for i in range(2, n):
        s[i] = 6.0 * ((y[i + 1] - y[i]) / d[i] - (y[i] - y[i - 1]) / d[i - 1])
        a[i] = 2.0 * (d[i - 1] + d[i])

    # solve symmetric matrix equation a * s = b
    for i in range(3, n):
        p = d[i - 1] / a[i - 1]
        s[i] -= p * s[i - 1]
        a[i] -= p * d[i - 1]

    if n - 1 >= 2:
        s[n - 1] = s[n - 1] / a[n - 1]
    for j in range(2, n - 1):
        i = n - j
        s[i] = (s[i] - d[i] * s[i + 1]) / a[i]

    # insert zero end curvature conditions
    s[1] = 0.0
    s[n] = 0.0


def interpolate_flux_densities(z0, b0, n0, z, b, n):
    s = new_double_vector(0, n0 + 1)
    t = new_double_vector(0, n0 + 1)
    u = new_double_vector(0, n0 + 1)

    calculate_cubic_spline_coefficients(z0, b0, n0, s, t, u)

    i = 1
    j = 0
    jp = 0

    while True:
        # label1: advance j and compute interpolation coefficients
        j += 1
        jp = j + 1
        if jp > n0:
            break

        h = z0[jp] - z0[j]
        as_ = s[j] / (6.0 * h)
        bs = s[jp] / (6.0 * h)
        cs = b0[j] / h - s[j] * h / 6.0
        ds = b0[jp] / h - s[jp] * h / 6.0

        retry = False
        while True:
            # label2
            if z[i] <= z0[1]:
                b[i] = b0[1]
            elif z[i] >= z0[n0]:
                b[i] = b0[n0]
            elif z[i] > z0[jp]:
                retry = True
                break
            else:
                d1 = z0[jp] - z[i]
                d2 = z[i] - z0[j]
                b[i] = as_ * d1 * d1 * d1 + bs * d2 * d2 * d2 + cs * d1 + ds * d2

            # label3
            i += 1
            if not (i <= n and jp <= n0):
                retry = False
                break

        if retry:
            continue
        break

    # label4
    if jp > n0 and i < n:
        for k in range(1, n + 1):
            b[k] = b0[n0]


def read_magnetic_lens_mesh_data():
    m = new_int_vector(0, arrd.jmaxl0 + 1)
    n = new_int_vector(0, arrd.imaxl + 1)
    m2 = new_int_vector(0, arrd.jmaxl0 + 1)
    n2 = new_int_vector(0, arrd.imaxl + 1)

    ncolumn, nrow = read_one_table_data(meshl.z, m, n, mldat_file, arrd.imaxl, arrd.jmaxl0)
    ncolumn2, nrow2 = read_one_table_data(meshl.r, m2, n2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(meshl.rcz, m2, n2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    ncolumn2, nrow2 = read_one_table_data(meshl.rcr, m2, n2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2)

    # set number of finite elements in z and r directions
    mag.il = n[nrow] - 1
    mag.jl0 = m[ncolumn] - 1
    mag.jl = mag.jl0 if mag.nsym == 0 else 2 * mag.jl0

    if mag.il > arrd.imaxl:
        error_message("Too many mesh lines in r direction")
    if mag.jl > arrd.jmaxl:
        error_message("Too many mesh lines in z direction")

    # set number of mesh points in z and r directions
    mag.ip = 2 * mag.il + 1
    mag.jp0 = 2 * mag.jl0 + 1
    mag.jp = 2 * mag.jl + 1

    # set z and r coordinates for each principal block of the mesh
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_mag_lens_z_and_r_coordinates(m, n, i, j)

    # compact coordinate values in z[] and r[]
    mag.z = compact_coordinate_values(mag.z, mag.ip, mag.jp0, arrd.imml)
    mag.r = compact_coordinate_values(mag.r, mag.ip, mag.jp0, arrd.imml)

    # if mag.nsym = 1, set the positive half of z and r coordinates
    if mag.nsym == 1:
        ipjp0 = mag.ip * mag.jp0
        zsym = mag.z[ipjp0]
        for j in range(mag.jp0 + 1, mag.jp + 1):
            for i in range(1, mag.ip + 1):
                k = (j - 1) * mag.ip + i
                l = (2 * mag.jp0 - j - 1) * mag.ip + i
                mag.z[k] = 2.0 * zsym - mag.z[l]
                mag.r[k] = mag.r[l]

    # set r coordinates at the axis exactly to zero
    ipjp = mag.ip * mag.jp
    i = mag.ip
    while i <= ipjp:
        mag.r[i] = 0.0
        i += mag.ip

    # add the shift of magnetic lens mag.zml into z coordinates
    for i in range(1, ipjp + 1):
        mag.z[i] += mag.zml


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
                               zab, rab, rcl, rcr, rct, rcb, 0.0, 0.0, 0.0,
                               ja, jb, ia, ib, arrd.imml)


def read_polepiece_data():
    iljl = mag.il * mag.jl
    for i in range(1, iljl + 1):
        mag.iflag[i] = 0

    for i in range(1, mag.il + 1):
        mag.iflag[i] = 1

    for i in range(iljl - mag.il + 1, iljl + 1):
        mag.iflag[i] = 2

    i = 1
    for _ in range(1, mag.jl + 1):
        mag.iflag[i] += 3
        i += mag.il

    # read each line specifying the polepiece data
    while True:
        nvalues, value = read_line(mldat_file)
        if nvalues == 0:
            break
        if nvalues != 5:
            error_message("Wrong in polepiece data")

        ja = int(value[1])
        jb = int(value[2])
        ia = int(value[3])
        ib = int(value[4])

        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib,
                                                 mag.il, mag.jl, mag.iflag, 0)

        if mag.nsym == 1:
            jax = 2 * (mag.jl0 + 1) - jb
            jbx = 2 * (mag.jl0 + 1) - ja
            set_flags_inside_or_adjacent_to_material(jax, jbx, ia, ib,
                                                     mag.il, mag.jl, mag.iflag, 0)

    # for vector potentials, specify coil windings
    if mag.ksv == 2:
        while True:
            nvalues, value = read_line(mldat_file)
            if nvalues > 4:
                ja = int(value[1])
                jb = int(value[2])
                ia = int(value[3])
                ib = int(value[4])
                set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib,
                                                         mag.il, mag.jl, mag.iflag, 0)
                if mag.nsym == 1:
                    jax = 2 * (mag.jl0 + 1) - jb
                    jbx = 2 * (mag.jl0 + 1) - ja
                    set_flags_inside_or_adjacent_to_material(jax, jbx, ia, ib,
                                                             mag.il, mag.jl, mag.iflag, 0)
            elif nvalues == 0:
                break
            else:
                error_message("Wrong data specifying coil windings")

    # read excitation from mlpot_file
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

    # set j5 = first integer >= mag.jp0 which is an exact multiple of 5
    j5 = ((mag.jp0 + 4) // 5) * 5

    for jc in range(5, j5 + 1, 5):
        ja = jc - 4
        jb = min(jc, mag.jp0)

        read_line(mlpot_file)

        for i in range(1, mag.ip + 1):
            nvalues, value = read_line(mlpot_file)
            k = 1
            for j in range(ja, jb + 1):
                k += 1
                mag.v[(j - 1) * mag.ip + i] = value[k] if k <= nvalues else 0.0
        read_line(mlpot_file)
    read_line(mlpot_file)

    ipjp = mag.ip * mag.jp

    # if mag.nsym = 1, set magnetic potentials at positive half plane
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

    # for vector potential (ksv == 2), set v = r*a
    if mag.ksv == 2:
        pi2 = 8.0 * math.atan(1.0)
        for i in range(1, ipjp + 1):
            mag.v[i] /= pi2

    # find factor for potentials
    factor = mag.at / mag.ani

    # multiply the potentials by the excitation factor
    for i in range(1, ipjp + 1):
        mag.v[i] *= factor


# ----------------------------------------------------------------------
# initialisation and mapping coefficients
# ----------------------------------------------------------------------

def initialise_variables():
    # initialise magnetic flags to '0'
    if param.m == 1 and mag.iaxb == 0:
        iljl = mag.il * mag.jl
        for i in range(1, iljl + 1):
            mag.fflag[i] = '0'

    # set ray.zexit = position of the exit plane
    if ele.jelax > 0:
        ray.zexit = ele.z[(2 * ele.jelax - 1) * ele.ip]
    else:
        zsmax = ele.z[ele.ip * ele.jp]
        zmmax = mag.z[mag.ip * mag.jp] if (param.m == 1 and mag.iaxb == 0) else -1.0e7
        ray.zexit = zsmax if zsmax > zmmax else zmmax

    ray.t0 = 0.0
    ray.recl = 2 * 8     # 2 * sizeof(double)
    ray.itstep = 0


def set_source_and_ml_mapping_coefficients():
    set_mapping_coefficients_array(ele.z, ele.r, ele.amap, ele.bmap, ele.il, ele.jl)

    if param.m == 1 and mag.iaxb == 0:
        set_mapping_coefficients_array(mag.z, mag.r, mag.amap, mag.bmap, mag.il, mag.jl)


def set_mapping_coefficients_array(z, r, amap, bmap, il, jl):
    # The arrays are about to be rewritten, so any cached element mapping
    # is stale; force the next set_mapping_coefficients_for_one_element()
    # call to reload the coefficients.
    global _map_key
    _map_key = None

    il1 = il + 1
    ip = il + il + 1
    l = 0
    r2 = r3 = 0.0
    r5 = r8 = 0.0

    for j in range(1, jl + 1):
        j2 = j + j - 2

        for i in range(1, il1 + 1):
            if i < il1:
                i2 = i + i - 1
                k = j2 * ip + i2
                kp = k + ip
                kq = kp + ip

                z1 = z[k]
                z2 = z[k + 1]
                z3 = z[k + 2]
                z4 = z[kp]
                z5 = z[kp + 1]
                z6 = z[kp + 2]
                z7 = z[kq]
                z8 = z[kq + 1]
                z9 = z[kq + 2]

                r1 = r[k]
                r2 = r[k + 1]
                r3 = r[k + 2]
                r4 = r[kp]
                r5 = r[kp + 1]
                r6 = r[kp + 2]
                r7 = r[kq]
                r8 = r[kq + 1]
                r9 = r[kq + 2]
            else:
                z1 = z3
                z3 = z[k]
                z4 = z6
                z6 = z[kp]
                z7 = z9
                z9 = z[kq]

                r1 = 0.0
                r2 = -r2
                r3 = -r[k]
                r4 = 0.0
                r5 = -r5
                r6 = -r[kp]
                r7 = 0.0
                r8 = -r8
                r9 = -r[kq]

            # set mapping coefficients amap and bmap
            amap[l + 1] = z5
            amap[l + 2] = 0.5 * (-z2 + z8)
            amap[l + 3] = 0.5 * (z4 - z6)
            amap[l + 4] = 0.25 * (-z1 + z3 + z7 - z9)
            amap[l + 5] = 0.5 * (z8 - z5 - z5 + z2)
            amap[l + 6] = 0.5 * (z4 - z5 - z5 + z6)
            amap[l + 7] = 0.25 * (z1 - z3 - z4 - z4 + z6 + z6 + z7 - z9)
            amap[l + 8] = 0.25 * (-z1 + z2 + z2 - z3 + z7 - z8 - z8 + z9)
            amap[l + 9] = 0.25 * (z1 - z2 - z2 + z3 - z4 - z4 + 4.0 * z5 - z6
                                  - z6 + z7 - z8 - z8 + z9)

            bmap[l + 1] = r5
            bmap[l + 2] = 0.5 * (-r2 + r8)
            bmap[l + 3] = 0.5 * (r4 - r6)
            bmap[l + 4] = 0.25 * (-r1 + r3 + r7 - r9)
            bmap[l + 5] = 0.5 * (r8 - r5 - r5 + r2)
            bmap[l + 6] = 0.5 * (r4 - r5 - r5 + r6)
            bmap[l + 7] = 0.25 * (r1 - r3 - r4 - r4 + r6 + r6 + r7 - r9)
            bmap[l + 8] = 0.25 * (-r1 + r2 + r2 - r3 + r7 - r8 - r8 + r9)
            bmap[l + 9] = 0.25 * (r1 - r2 - r2 + r3 - r4 - r4 + 4.0 * r5 - r6
                                  - r6 + r7 - r8 - r8 + r9)
            l += NPTS


_map_key = None            # (i, j, il, amap, bmap) of the cached mapping

_mesh_boundary_cache = {}


def set_mapping_coefficients_for_one_element(amap, bmap, i, j, il):
    # The same element is looked up twice in a row very often (once by
    # compute_field_components and again by compute_potential_and_field),
    # so skip the work when nothing has changed.  The 18 map_ globals are
    # a pure function of these five values.
    global _map_key
    if (_map_key is not None and _map_key[0] == i and _map_key[1] == j
            and _map_key[2] == il and _map_key[3] is amap
            and _map_key[4] is bmap):
        return
    _map_key = (i, j, il, amap, bmap)

    k = 9 * ((j - 1) * (il + 1) + i - 1) + 1

    map_.a0 = amap[k]
    map_.a1 = amap[k + 1]
    map_.a2 = amap[k + 2]
    map_.a3 = amap[k + 3]
    map_.a4 = amap[k + 4]
    map_.a5 = amap[k + 5]
    map_.a6 = amap[k + 6]
    map_.a7 = amap[k + 7]
    map_.a8 = amap[k + 8]

    map_.b0 = bmap[k]
    map_.b1 = bmap[k + 1]
    map_.b2 = bmap[k + 2]
    map_.b3 = bmap[k + 3]
    map_.b4 = bmap[k + 4]
    map_.b5 = bmap[k + 5]
    map_.b6 = bmap[k + 6]
    map_.b7 = bmap[k + 7]
    map_.b8 = bmap[k + 8]


# ======================================================================
#  Step 2 - Compute the Trajectories in Source
# ======================================================================

def compute_trajectories_in_source():
    print("\nStep 2 - Computing Trajectories\n")

    evaluate_range_of_emission_area()

    if ray.icutoff != 1:
        set_number_of_trajectories_needed()
        compute_cathode_current_densities()
        compute_trajectories_by_rk_method()


def evaluate_range_of_emission_area():
    set_cumulative_lengths_on_cathode()
    set_cathode_fields(ele.v, cathode.ec, cathode.vc)
    compute_current_densities_on_cathode(cathode.ec, cathode.vc)


def set_cumulative_lengths_on_cathode():
    ip1 = ele.ip - 1
    ic0 = ip1 * cathode.kt
    ic = ic0

    warc = 0.0
    cathode.arc[ic0 + 1] = 0.0
    cathode.sis[ic0 + 1] = 0.0

    for i in range(ip1, 0, -1):
        rc0 = cathode.rcc[i]
        za0 = ele.z[i + 1]
        zb0 = ele.z[i]
        ra0 = ele.r[i + 1]
        rb0 = ele.r[i]
        wid = calculate_line_length(za0, ra0, zb0, rb0) / float(cathode.kt)

        for k in range(1, cathode.kt + 1):
            factor = (float(k) - 0.5) / float(cathode.kt)

            if rc0 == 0.0:
                rk = ra0 + factor * (rb0 - ra0)
            else:
                zm = 0.5 * (za0 + zb0)
                rm = 0.5 * (ra0 + rb0)
                dz = zb0 - zm
                dr = rb0 - rm
                dl = csqrt(dz * dz + dr * dr)
                d0 = rc0 * rc0 - dl * dl
                if d0 < 0.0:
                    error_message("Cathode radius of curvature too small")
                else:
                    d0 = csqrt(d0)
                signrc = 1.0 if rc0 > 0.0 else -1.0
                z0 = zm - d0 * dr * signrc / dl
                r0 = rm + d0 * dz * signrc / dl

                alphaa = math.atan2(abs(ra0 - r0), abs(za0 - z0))
                alphab = math.atan2(abs(rb0 - r0), abs(zb0 - z0))

                if abs(alphab - alphaa) > constant.pi:
                    if alphaa < alphab:
                        alphaa += 2.0 * constant.pi
                    else:
                        alphab += 2.0 * constant.pi

                alpha = alphaa + factor * (alphab - alphaa)
                rk = r0 + rc0 * signrc * math.sin(alpha)

            # area of each element
            cathode.si[ic] = 2.0 * constant.pi * rk * wid if param.sym else wid
            cathode.sis[ic] = cathode.sis[ic + 1] + cathode.si[ic]

            # cumulative arc length
            warc += wid
            cathode.arc[ic] = warc

            ic -= 1

    # set ray.sem[] = cumulative lengths for each mesh line along cathode
    ray.sem[ele.ip] = 0.0
    for i in range(ip1, 0, -1):
        k = i * cathode.kt
        darc = cathode.kt * (cathode.arc[k - 1] - cathode.arc[k])
        ray.sem[i] = ray.sem[i + 1] + darc


def calculate_line_length(x1, y1, x2, y2):
    dx = x2 - x1
    dy = y2 - y1
    return csqrt(dx * dx + dy * dy)


def set_cathode_fields(v, ec, vc):
    ip1 = ele.ip - 1
    ic0 = ip1 * cathode.kt
    ic = ic0
    idiode = ele.ip + ele.ip if param.sym else ele.ip

    rci = 0.0
    z0 = r0 = 0.0

    # The C original declares h1x/h2x/v1x/v2x at function scope, so when
    # set_intersection_between_mesh_and_normal_line() finds no crossing it
    # leaves h2x/v2x untouched and they keep the previous iteration's value.
    h2x = 0.0
    v2x = 0.0

    for i in range(ip1, cathode.it[cathode.num][1] - 1, -1):
        rc0 = cathode.rcc[i]

        za0 = ele.z[i + 1]
        zb0 = ele.z[i]
        ra0 = ele.r[i + 1]
        rb0 = ele.r[i]

        i1 = i + idiode
        za1 = ele.z[i1 + 1]
        zb1 = ele.z[i1]
        ra1 = ele.r[i1 + 1]
        rb1 = ele.r[i1]

        va1 = ele.v[i1 + 1] - ele.vcat
        vb1 = ele.v[i1] - ele.vcat

        # if rc0 > 0, set rci = radius of curvature for the mesh line
        # in front of the cathode
        if rc0 != 0.0:
            zm = 0.5 * (za0 + zb0)
            rm = 0.5 * (ra0 + rb0)
            dz = zb0 - zm
            dr = rb0 - rm
            dl = csqrt(dz * dz + dr * dr)
            d0 = rc0 * rc0 - dl * dl
            if d0 < 0.0:
                error_message("Cathode radius of culvature too small")
            else:
                d0 = csqrt(d0)
            signrc = 1.0 if rc0 > 0.0 else -1.0

            z0 = zm - d0 * dr * signrc / dl
            r0 = rm + d0 * dz * signrc / dl

            rci = 0.5 * signrc * (calculate_line_length(z0, r0, za1, ra1)
                                  + calculate_line_length(z0, r0, zb1, rb1))

        for k in range(1, cathode.kt + 1):
            factor = (float(k) - 0.5) / float(cathode.kt)

            # ---- first method: planar diode as a part of semi-element
            if rc0 == 0.0:
                z01 = za0 + factor * (zb0 - za0)
                r01 = ra0 + factor * (rb0 - ra0)

                z0n = za1 + factor * (zb1 - za1)
                r0n = ra1 + factor * (rb1 - ra1)
            else:
                alphaa = arctan2(ra0 - r0, za0 - z0)
                alphab = arctan2(rb0 - r0, zb0 - z0)

                if abs(alphab - alphaa) >= constant.pi:
                    if alphaa < alphab:
                        alphaa += 2.0 * constant.pi
                    else:
                        alphab += 2.0 * constant.pi

                alpha = alphaa + factor * (alphab - alphaa)
                z01 = z0 + rc0 * signrc * math.cos(alpha)
                r01 = r0 + rc0 * signrc * math.sin(alpha)

                alphaa = arctan2(ra1 - r0, za1 - z0)
                alphab = arctan2(rb1 - r0, zb1 - z0)

                if abs(alphab - alphaa) > constant.pi:
                    if alphaa < alphab:
                        alphaa += 2.0 * constant.pi
                    else:
                        alphab += 2.0 * constant.pi

                alpha = alphaa + factor * (alphab - alphaa)
                z0n = z0 + rci * signrc * math.cos(alpha)
                r0n = r0 + rci * signrc * math.sin(alpha)

            h1x = calculate_line_length(z01, r01, z0n, r0n)
            v1x = va1 + factor * (vb1 - va1)

            # ---- second method: line normal to the cathode
            if rc0 == 0.0:
                z01 = za0 + factor * (zb0 - za0)
                r01 = ra0 + factor * (rb0 - ra0)

                dz = zb0 - za0
                dr = rb0 - ra0
                dl = csqrt(dz * dz + dr * dr)
                h0 = calculate_line_length(za0, ra0, zb0, zb1)
                z0n = z01 + h0 * dr / dl
                r0n = r01 - h0 * dz / dl
            else:
                alphaa = arctan2(ra0 - r0, za0 - z0)
                alphab = arctan2(rb0 - r0, zb0 - z0)

                if abs(alphab - alphaa) > constant.pi:
                    if alphaa < alphab:
                        alphaa += 2.0 * constant.pi
                    else:
                        alphab += 2.0 * constant.pi

                alpha = alphaa + factor * (alphab - alphaa)
                z01 = z0 + rc0 * signrc * math.cos(alpha)
                r01 = r0 + rc0 * signrc * math.sin(alpha)

                z0n = z0 + rci * signrc * math.cos(alpha)
                r0n = r0 + rci * signrc * math.sin(alpha)

            found, h_try, v_try = set_intersection_between_mesh_and_normal_line(
                z01, r01, z0n, r0n, v, idiode)
            if found:
                h2x = h_try
                v2x = v_try
            if rc0 > 0.0:
                h2x = calculate_line_length(z01, r01, z0n, r0n)

            # choose the value for the smaller h
            if h2x < h1x:
                h = h2x
                vax = v2x
            else:
                h = h1x
                vax = v1x

            vc[ic] = vax
            if param.sym and rc0 > 0.0:
                ec[ic] = cdiv(vax * (rc0 + h), rc0 * h)
            else:
                ec[ic] = cdiv(vax, h)
            if h == 0.0 and not cathode.field_warning:
                cathode.field_warning = True
                print("\n***** Warning - zero gap between the cathode and the first")
                print("      mesh line at cathode point %d." % i)
                print("      The electric field there is infinite.  Check that the")
                print("      first two mesh lines in front of the cathode are not")
                print("      coincident, and that the cathode radius of curvature")
                print("      is consistent with the mesh spacing.")
            cathode.hc[ic] = h

            ic -= 1


def set_intersection_between_mesh_and_normal_line(x1, y1, x2, y2, v, imesh):
    """Return (found, hx, vx).

    The C original writes through the pointers *hx/*vx only when a
    crossing is found, and leaves them untouched otherwise.  Callers
    therefore see the previous iteration's value on a miss, which is
    reproduced by returning the ``found`` flag instead of a bare 0.
    """
    for i in range(1, ele.ip):
        i1 = i + imesh
        x3 = ele.z[i1]
        y3 = ele.r[i1]
        x4 = ele.z[i1 + 1]
        y4 = ele.r[i1 + 1]
        xc, yc = set_intersection_coordinates_between_two_lines(
            x1, y1, x2, y2, x3, y3, x4, y4)

        if (x3 - xc) * (x4 - xc) <= 0.0 and (y3 - yc) * (y4 - yc) <= 0.0:
            hx = csqrt((x1 - xc) * (x1 - xc) + (y1 - yc) * (y1 - yc))
            h3c = csqrt((x3 - xc) * (x3 - xc) + (y3 - yc) * (y3 - yc))
            h4c = csqrt((x4 - xc) * (x4 - xc) + (y4 - yc) * (y4 - yc))
            vx = (v[i1] + (v[i1 + 1] - v[i1]) * cdiv(h3c, h3c + h4c)
                  - ele.vcat)
            return True, hx, vx

    return False, 0.0, 0.0


def set_intersection_coordinates_between_two_lines(x1, y1, x2, y2, x3, y3, x4, y4):
    xc = yc = 1.0e6

    if x1 == x2:
        xc = x1
        if x3 != x4:
            yc = y3 + (y4 - y3) * (xc - x3) / (x4 - x3)
        else:
            yc = y3 if x1 == x3 else 1.0e6
    elif y1 == y2:
        yc = y1
        if y3 != y4:
            xc = x3 + (x4 - x3) * (yc - y3) / (y4 - y3)
        else:
            xc = x3 if y1 == y3 else 1.0e6
    elif x3 == x4:
        xc = x3
        yc = y1 + (y2 - y1) * (xc - x1) / (x2 - x1)
    elif y3 == y4:
        yc = y3
        xc = x1 + (x2 - x1) * (yc - y1) / (y2 - y1)
    else:
        a = (x2 - x1) / (y2 - y1)
        b = (x4 - x3) / (y4 - y3)
        if abs(a - b) > 1.0e-10:
            yc = (x3 - x1 + a * y1 - b * y3) / (a - b)
            xc = x1 + a * (yc - y1)
        else:
            xc = yc = 1.0e6

    return xc, yc


def compute_current_densities_on_cathode(ec, vc):
    ip1 = ele.ip - 1
    ic0 = ip1 * cathode.kt
    ic = ic0
    cur = 0.0

    for i in range(1, ic0 + 1):
        cathode.cj[i] = 0.0
        cathode.ci[i] = 0.0

    for i in range(ip1, cathode.it[cathode.num][1] - 1, -1):
        for _ in range(1, cathode.kt + 1):
            cathode.cj[ic] = calculate_cathode_current_density(ec[ic], vc[ic], i, ic)
            cur += cathode.cj[ic] * cathode.si[ic]
            cathode.ci[ic] = cur
            ic -= 1

    set_emission_edge(param.pedge)


def calculate_cathode_current_density(ec, vc, i, l):
    cjc = 0.0

    if vc <= 0.0:
        return 0.0

    # set icat signifying which sector of cathode the computing point is at
    icat = -1
    for n in range(1, cathode.num + 1):
        if cathode.it[n][1] <= i < cathode.it[n][2]:
            icat = n

    if icat < 0:
        cathode.type[l] = 'N'
        return 0.0

    if param.electron == 'y':
        if cathode.cjab[icat] > 0.0:
            cjm = cathode.cjab[icat]
            cathode.type[l] = 'R'
        else:
            # cj1 - Richardson-Dushman formula
            cj1 = (cathode.a[icat] * cathode.tc[icat] * cathode.tc[icat]
                   * cexp(-11608.7 * cathode.w[icat] / cathode.tc[icat])
                   * cexp(0.4403 * csqrt(ec) / cathode.tc[icat]))

            # cj2 - Fowler-Nordheim formula
            if ec < 1.0e8:
                cj2 = 0.0
            else:
                hem = constant.h / csqrt(2.0 * constant.e * constant.m)
                lam = hem / csqrt(cathode.w[icat])
                d0 = 0.25 * constant.e * ec / constant.pi
                d = d0 * lam
                ad2 = cathode.a[icat] * d * d / (constant.k * constant.k)
                y = csqrt(d0 / constant.e0) / cathode.w[icat]
                v = 1.0 - cpow(y, 1.69)
                t = 1.0 + 0.1107 * cpow(y, 1.33)
                b = 2.0 * v / (3.0 * t)
                cj2 = ad2 * cexp(-b * constant.e * cathode.w[icat] / d)

                # temperature correction coefficient sp
                p = constant.k * cathode.tc[icat] / d
                if p < 1.0e-3:
                    sp = 1.0
                elif p <= 0.7:
                    sp = constant.pi * p / math.sin(constant.pi * p)
                else:
                    sp = 0.7 * constant.pi / math.sin(0.7 * constant.pi)
                cj2 *= sp

            # cj3 - Extended Schottky formula
            if ec <= 0.0:
                cj3 = 0.0
            else:
                dphi = csqrt(0.25 * constant.e * ec / (constant.pi * constant.e0))
                c = (constant.h * ec * csqrt(constant.e)
                     / (2.0 * constant.pi * constant.pi * csqrt(constant.m * dphi)))
                q = c / (constant.k * cathode.tc[icat])

                if q < 1.0e-3:
                    sq = 1.0
                elif q <= 0.7:
                    sq = constant.pi * q / math.sin(constant.pi * q)
                else:
                    sq = 0.7 * constant.pi / math.sin(0.7 * constant.pi)

                cj3 = cj1 * sq

            if cj1 > cj2 and cj1 > cj3:
                cjm = cj1
                cathode.type[l] = 'R'
            elif cj2 > cj3:
                cjm = cj2
                cathode.type[l] = 'F'
            else:
                cjm = cj3
                cathode.type[l] = 'R' if sq < 1.05 else 'E'

    elif param.gion == 'y':
        b = 4.6e7
        c = 7.6e-4
        ec0 = 0.01 * ec
        vce = param.vion - c * csqrt(ec0)
        if vce < 0.0:
            error_message("Wrong gas ion emission coefficients")
        else:
            vce = csqrt(vce)
        vwe = (param.vion - cathode.w[icat]) / ec0
        cjm = 1.0e4 * param.aion * cexp(-b * csqrt(vce) * vwe)
        cathode.type[l] = 'I'

    if param.lmis == 'y':
        if ec >= 0.0:
            cf = csqrt(constant.e / (4.0 * constant.pi * constant.e0))
            q = lmis.h + param.eion * lmis.vi - lmis.w - cf * csqrt(ec)
            if q < 0.0:
                q = 0.0
            cjm = lmis.coef * cexp(-constant.e * q / (constant.k * lmis.t))
        else:
            cjm = 0.0
        cathode.type[l] = 'L'

    # space charge limited cathode current density (Child's law)
    cj0 = cdiv(4.0 * constant.e0 * csqrt(2.0 * param.eta) * vc * csqrt(vc),
                   9.0 * cathode.hc[l] * cathode.hc[l])

    cjc = cj0 if cj0 < cjm else cjm
    if cj0 < cjm:
        cathode.type[l] = 'S'

    return cjc


def set_emission_edge(pedge):
    ip1 = ele.ip - 1
    ic0 = ip1 * cathode.kt
    ic1 = (cathode.it[cathode.num][1] - 1) * cathode.kt + 1
    cur = cathode.ci[ic1]

    ray.icutoff = 0

    if cur == 0.0:
        cathode.ic0 = ic0
        cathode.cur = 0.0
        ray.icutoff = 1
    else:
        l = ic0
        kc = 0
        for i in range(ip1, cathode.it[cathode.num][1] - 1, -1):
            for _ in range(1, cathode.kt + 1):
                if cathode.ci[l] >= pedge * cur:
                    ray.ic0 = i
                    cathode.ic0 = l
                    cathode.cur = cathode.ci[l]
                    kc = 1
                    break
                l -= 1
            if kc:
                break


def set_interval_between_two_rays(lti):
    iabp = ray.iab + ray.iab - 1

    if ray.ic0 < iabp:
        sem1 = ray.sem[iabp]
        sem2 = cathode.arc[cathode.ic0] - sem1
        if sem2 > sem1:
            ray.lti1 = lti // 2 + 1
        else:
            ray.lti1 = int(float(lti) * sem1 / cathode.arc[cathode.ic0])
        ray.lti2 = lti - ray.lti1
        ray.dsem1 = sem1 / float(ray.lti1)
        ray.dsem2 = sem2 / float(ray.lti2)
    else:
        ray.lti1 = lti
        ray.lti2 = 0
        ray.dsem1 = cathode.arc[cathode.ic0] / float(lti)
        ray.dsem2 = ray.dsem1


def set_number_of_trajectories_needed():
    arrd.lmax = param.ltm

    while True:
        allocate_trajectory_memory_1()

        ray.lti = arrd.lmax
        set_interval_between_two_rays(ray.lti)
        set_initial_conditions_for_trajectories(ray.lti, 0)
        initialise_raytrace_values()

        ray.iexit = 0
        ray.jexit = 0
        ray.kexit = 0
        ray.lexit = 0
        for itraj in range(1, ray.lti + 1):
            compute_trajectory_by_ps_method(itraj)
            if ray.kexit or ray.jexit:
                break

        ica = (ele.ip - ray.ic0) // 2
        lca = (ele.ip - 1 - ica) * cathode.kt
        if ray.lexit <= 2 or ray.kexit:
            if ica >= 1:
                ray.ic0 += ica
                cathode.ic0 = lca
            else:
                arrd.lmax += param.ltm
        else:
            ray.lti = ray.lti * (param.ltm // ray.lexit)
            arrd.lmax = ray.lti
            allocate_trajectory_memory_2(param.ltm)
            set_interval_between_two_rays(ray.lti)
            break
        free_trajectory_memory_1()


def allocate_trajectory_memory_1():
    ray.zint = new_double_vector(0, arrd.lmax + 1)
    ray.rint = new_double_vector(0, arrd.lmax + 1)
    ray.sint = new_double_vector(0, arrd.lmax + 1)


def allocate_trajectory_memory_2(lmax):
    ray.zint = new_double_vector(0, lmax + 1)
    ray.rint = new_double_vector(0, lmax + 1)
    ray.sint = new_double_vector(0, lmax + 1)

    ray.zct = new_double_vector(0, lmax + 1)
    ray.rct = new_double_vector(0, lmax + 1)
    ray.rexit = new_double_vector(0, lmax + 1)
    ray.sexit = new_double_vector(0, lmax + 1)

    ray.ci = new_double_vector(0, lmax + 1)
    ray.cj = new_double_vector(0, lmax + 1)
    ray.temi = new_char_vector(0, lmax + 1, ' ')


def free_trajectory_memory_1():
    # Python manages memory automatically
    pass


def set_initial_conditions_for_trajectories(lti, kk):
    ip1 = ele.ip - 1
    ip2 = ele.ip + ele.ip
    h0 = ele.z[ip2] - ele.z[ele.ip]

    # set distance stc between initial positions of trajectories and cathode
    uint = 0.1
    stc = uint * h0

    l = 0
    seml = ray.dsem1
    eps = 1.0e-4 * seml

    for i in range(ip1, ray.ic0 - 1, -1):
        rc0 = cathode.rcc[i]

        za0 = ele.z[i + 1]
        ra0 = ele.r[i + 1]
        zb0 = ele.z[i]
        rb0 = ele.r[i]

        while True:
            if seml > ray.sem[i] + eps:
                break

            l += 1
            if l > lti:
                break

            factor = (seml - ray.sem[i + 1]) / (ray.sem[i] - ray.sem[i + 1])
            if rc0 == 0.0:
                zba0 = za0 + factor * (zb0 - za0)
                rba0 = ra0 + factor * (rb0 - ra0)
                dz = zb0 - za0
                dr = rb0 - ra0
                dl = csqrt(dz * dz + dr * dr)
                if kk:
                    ray.zct[l] = zba0
                    ray.rct[l] = rba0
                ray.zint[l] = zba0 + stc * dr / dl
                ray.rint[l] = rba0 - stc * dz / dl
                ray.sint[l] = -dz / dl
            else:
                zm = 0.5 * (za0 + zb0)
                rm = 0.5 * (ra0 + rb0)
                dz = zb0 - zm
                dr = rb0 - rm
                dl = csqrt(dz * dz + dr * dr)
                d0 = rc0 * rc0 - dl * dl
                if d0 < 0.0:
                    error_message("Cathode radius of curvature too small")
                else:
                    d0 = csqrt(d0)
                signrc = -1.0 if rc0 < 0.0 else 1.0
                z0 = zm - signrc * d0 * dr / dl
                r0 = rm + signrc * d0 * dz / dl
                alphaa = arctan2(ra0 - r0, za0 - z0)
                alphab = arctan2(rb0 - r0, zb0 - z0)

                if abs(alphab - alphaa) >= constant.pi:
                    if alphaa < alphab:
                        alphaa += 2.0 * constant.pi
                    else:
                        alphab += 2.0 * constant.pi

                if abs(alphab - alphaa) >= constant.pi:
                    error_message("in computing alphaa or alphab")

                alpha = alphaa + factor * (alphab - alphaa)

                if kk:
                    ray.zct[l] = z0 + signrc * rc0 * math.cos(alpha)
                    ray.rct[l] = r0 + signrc * rc0 * math.sin(alpha)
                ray.zint[l] = z0 + signrc * (rc0 + stc) * math.cos(alpha)
                ray.rint[l] = r0 + signrc * (rc0 + stc) * math.sin(alpha)
                ray.sint[l] = signrc * math.sin(alpha)

            dsem0 = ray.dsem1 if l < ray.lti1 else ray.dsem2
            if l < lti:
                seml += dsem0
            else:
                break


def initialise_raytrace_values():
    iljl = ele.il * ele.jl
    for i in range(1, iljl + 1):
        ele.fflag[i] = '0'


# ----------------------------------------------------------------------
# ray tracing by the power series method (used to locate emission region)
# ----------------------------------------------------------------------

def compute_trajectory_by_ps_method(itraj):
    set_initial_velocity_of_trajectory(itraj)   # set initial velocity

    # if potential is negative, abandon this trajectory
    if ele.vi < 0.0:
        return

    compute_one_trajectory_by_ps_method(0.0)

    if ray.iexit == 0 and itraj == 1:
        ray.kexit = 1
    if ray.iexit == 1:
        ray.lexit = itraj
    if ray.iexit == 0 and itraj > 1:
        ray.jexit = 1


def set_initial_velocity_of_trajectory(itraj):
    ray.zq = ray.zint[itraj]
    ray.rq = ray.rint[itraj]
    ray.xq = ray.rq
    ray.yq = 0.0
    ray.thq = 0.0

    # set initial velocity components
    imeshe = 0
    for j in range(1, 3):
        for i in range(ele.il, 0, -1):
            imeshe, sl, uq, vq = compute_field_components(
                ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                i, j, ele.il, 1.0)
            if imeshe:
                ele.iq = i
                ele.jq = j
                ele.sl = sl
                ele.uq = uq
                ele.vq = vq
                break
        if imeshe:
            break

    if imeshe != 1:
        error_message("Wrong initial trajectory conditions")

    if ele.vi < 0.0:
        return

    vdot = 0.0 if ele.vi < 0.0 else csqrt(2.0 * param.eta * ele.vi)
    ray.zdotq = vdot * csqrt(1.0 - ray.sint[itraj] * ray.sint[itraj])
    ray.xdotq = vdot * ray.sint[itraj]
    ray.ydotq = 0.0

    ray.iexit = 0
    ray.iouter = 0
    if param.m:
        mag.iq = mag.il
        mag.jq = 1


def compute_one_trajectory_by_ps_method(veli):
    while True:
        compute_electrostatic_and_magnetic_fields(veli)

        if ray.ihit == 1:
            break
        if ele.iele == 0 and mag.imag == 0:
            if param.m == 0:
                if ele.jq >= ele.jl:
                    ray.iexit = 1
                if ele.iq <= 1:
                    ray.iouter = 1
            else:
                if ele.jq >= ele.jl and mag.jq >= mag.jl:
                    ray.iexit = 1
                if ele.iq <= 1 and mag.iq <= 1:
                    ray.iouter = 1
            break

        compute_next_step_of_trajectory_by_ps_method()

        if ray.iexit == 1 or ray.iouter == 1:
            break


def compute_next_step_of_trajectory_by_ps_method():
    veq2 = ray.xdotq * ray.xdotq + ray.ydotq * ray.ydotq + ray.zdotq * ray.zdotq
    t = ray.t0

    if ele.iele == 1:
        aeq = csqrt(ele.ez * ele.ez + ele.er * ele.er)
        ds = ele.sl * param.dt
        if aeq * ds > 1.0e-5 * veq2:
            t = (-csqrt(veq2) + csqrt(veq2 + 2.0 * aeq * ds)) / aeq
        elif veq2 > 0.0:
            t = ds / csqrt(veq2)
        ray.t0 = t

    if mag.imag == 1:
        ds = mag.sl * param.dt
        tm = t
        if veq2 > 0.0:
            tm = ds / csqrt(veq2)
        if ele.iele != 1 or (ele.iele and tm < t):
            t = tm

    set_acceleration_components()

    ray.xq += (ray.xdotq + (0.5 * ray.x2 + ray.x3 * t / 6.0) * t) * t
    ray.yq += (ray.ydotq + (0.5 * ray.y2 + ray.y3 * t / 6.0) * t) * t
    ray.zq += (ray.zdotq + (0.5 * ray.z2 + ray.z3 * t / 6.0) * t) * t

    ray.rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
    ray.thq = arctan2(ray.yq, ray.xq)

    ray.xdotq += (ray.x2 + 0.5 * ray.x3 * t) * t
    ray.ydotq += (ray.y2 + 0.5 * ray.y3 * t) * t
    ray.zdotq += (ray.z2 + 0.5 * ray.z3 * t) * t

    if ray.zq >= ray.zexit:
        ray.iexit = 1


def set_acceleration_components():
    cthq = math.cos(ray.thq)
    sthq = math.sin(ray.thq)
    cthq2 = cthq * cthq
    sthq2 = sthq * sthq

    # accelerating terms for magnetic fields
    if mag.imag == 1 or mag.iaxb:
        ex = mag.er * cthq
        ey = mag.er * sthq

        exx = mag.err * cthq2
        eyy = mag.err * sthq2

        exy = mag.err * sthq * cthq
        exz = mag.ezr * cthq
        eyz = mag.ezr * sthq

        ray.x2 = ey * ray.zdotq - mag.ez * ray.ydotq
        ray.y2 = mag.ez * ray.xdotq - ex * ray.zdotq
        ray.z2 = ex * ray.ydotq - ey * ray.xdotq

        ext = exx * ray.xdotq + exy * ray.ydotq + exz * ray.zdotq
        eyt = exy * ray.xdotq + eyy * ray.ydotq + eyz * ray.zdotq
        ezt = exz * ray.xdotq + eyz * ray.ydotq + mag.ezz * ray.zdotq

        ray.x3 = ey * ray.z2 + eyt * ray.zdotq - mag.ez * ray.y2 - ezt * ray.ydotq
        ray.y3 = mag.ez * ray.x2 + ezt * ray.xdotq - ex * ray.z2 - ext * ray.zdotq
        ray.z3 = ex * ray.y2 + ext * ray.ydotq - ey * ray.x2 - eyt * ray.xdotq
    else:
        ray.x2 = 0.0
        ray.y2 = 0.0
        ray.z2 = 0.0

        ray.x3 = 0.0
        ray.y3 = 0.0
        ray.z3 = 0.0

    # accelerating terms for electrostatic fields
    if ele.iele == 1:
        ex = ele.er * cthq
        ey = ele.er * sthq

        exx = ele.err * cthq2
        eyy = ele.err * sthq2

        exy = ele.err * sthq * cthq
        exz = ele.ezr * cthq
        eyz = ele.ezr * sthq

        ray.x2 += ex
        ray.y2 += ey
        ray.z2 += ele.ez

        ray.x3 += exx * ray.xdotq + exy * ray.ydotq + exz * ray.zdotq
        ray.y3 += exy * ray.xdotq + eyy * ray.ydotq + eyz * ray.zdotq
        ray.z3 += exz * ray.xdotq + eyz * ray.ydotq + ele.ezz * ray.zdotq


# ----------------------------------------------------------------------
# field evaluation
# ----------------------------------------------------------------------

def compute_cathode_current_densities():
    """Set ray.temi[], ray.ci[] and ray.cj[] for each ray tube."""
    ci = new_double_vector(0, param.ltm + 1)
    si = new_double_vector(0, param.ltm + 1)

    l = 0
    seml = ray.dsem1
    arc0 = cathode.arc[cathode.ic0]
    eps = 0.001 * seml
    ci[0] = 0.0
    si[0] = 0.0

    ip1 = ele.ip - 1
    for i in range(ip1, ray.ic0 - 1, -1):
        while True:
            if seml > ray.sem[i] + eps:
                break

            l += 1
            if l > param.ltm:
                break

            k0 = (i - 1) * cathode.kt

            for k in range(cathode.kt, 0, -1):
                if (seml <= cathode.arc[k0 + k] + eps
                        and seml >= cathode.arc[k0 + k + 1] - eps):
                    factori = ((seml - cathode.arc[k0 + k + 1])
                               / (cathode.arc[k0 + k] - cathode.arc[k0 + k + 1]))
                    if param.sym:
                        ci[l] = (cathode.ci[k0 + k + 1]
                                 + factori * factori * (cathode.ci[k0 + k]
                                                        - cathode.ci[k0 + k + 1]))
                        si[l] = (cathode.sis[k0 + k + 1]
                                 + factori * factori * (cathode.sis[k0 + k]
                                                        - cathode.sis[k0 + k + 1]))
                    else:
                        ci[l] = (cathode.ci[k0 + k + 1]
                                 + factori * (cathode.ci[k0 + k]
                                              - cathode.ci[k0 + k + 1]))
                        si[l] = (cathode.sis[k0 + k + 1]
                                 + factori * (cathode.sis[k0 + k]
                                              - cathode.sis[k0 + k + 1]))

                    ray.temi[l] = cathode.type[k0 + k]
                    ray.ci[l] = ci[l] - ci[l - 1]
                    ray.cj[l] = ray.ci[l] / (si[l] - si[l - 1])
                    break

            if seml >= arc0:
                ray.lti = l

            if l < param.ltm:
                seml = seml + ray.dsem1 if l < ray.lti1 else seml + ray.dsem2
                if seml > arc0:
                    seml = arc0
            else:
                break

        if l >= param.ltm:
            break


def compute_electrostatic_and_magnetic_fields(veli):
    ihite = 0
    ihitm = 0

    ihite = compute_electrostatic_field_components(veli)

    if param.m == 1:
        ihitm = compute_magnetic_field_components()

    ray.ihit = 1 if (ihite or ihitm) else 0


def compute_electrostatic_field_components(veli):
    # check if point (zq, rq) is inside electrostatic source mesh
    ichecke = check_point_inside_mesh(ele.z, ele.r, ele.ip, ele.jp)

    if ichecke != 1:
        ele.ez = 0.0
        ele.er = 0.0
        ele.ezz = 0.0
        ele.err = 0.0
        ele.ezr = 0.0
        ele.iele = 0
        return 0

    nm = 0
    while True:
        ele.iele = 1
        imeshe, sl, uq, vq = compute_field_components(
            ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
            ele.iq, ele.jq, ele.il, 1.0)
        ele.sl = sl
        ele.uq = uq
        ele.vq = vq

        if imeshe:
            # check if trajectory hits the electrode
            if ele.iflag[(ele.jq - 1) * ele.il + ele.iq] >= 10:
                return 1

            # check if potential is positive
            if ele.vi <= 0.0:
                return 1

            # if ele.jq = 1, adjust velocity components according to potential
            if veli == 0.0 and ele.jq == 1:
                veng1 = 2.0 * param.eta * ele.vi
                veng2 = (ray.zdotq * ray.zdotq + ray.xdotq * ray.xdotq
                         + ray.ydotq * ray.ydotq)
                if veng2 > 0.0:
                    f = csqrt(veng1 / veng2)
                    ray.zdotq *= f
                    ray.xdotq *= f
                    ray.ydotq *= f
            return 0

        # point is not inside mesh element (iq, jq): search surrounding elements
        if ele.uq > 1.0001:
            ele.jq += 1
            if ele.jq > ele.jl:
                ele.iele = 0
                ele.jq = ele.jl
                return 0
        elif ele.uq < -1.0001:
            ele.jq -= 1
            if ele.jq < 1:
                ele.jq = 1
                return 1
        elif ele.vq > 1.0001:
            ele.iq -= 1
            if ele.iq < 1:
                ele.iele = 0
                ele.iq = 1
                return 0
        elif ele.vq < -1.0001 and ele.iq < ele.il:
            ele.iq += 1

        # if the element cannot be found, search the surrounding elements
        nm += 1
        if nm > ele.il + ele.jl:
            i1 = ele.iq - 2 if ele.iq > 2 else 1
            i2 = ele.iq + 2 if ele.iq < ele.il - 1 else ele.il
            j1 = ele.jq - 2 if ele.jq > 2 else 1
            j2 = ele.jq + 2 if ele.jq < ele.jl - 1 else ele.jl
            found = False
            for i in range(i1, i2 + 1):
                for j in range(j1, j2 + 1):
                    k, _, _, _ = compute_field_components(
                        ele.vrel, ele.duv, ele.amap, ele.bmap,
                        ele.iflag, ele.fflag, i, j, ele.il, 1.0)
                    if k:
                        ele.iq = i
                        ele.jq = j
                        found = True
                        break
                if found:
                    break
            if found:
                continue

            # again if the element cannot be found, search the whole area
            for i in range(1, ele.il + 1):
                for j in range(1, ele.jl + 1):
                    k, _, _, _ = compute_field_components(
                        ele.vrel, ele.duv, ele.amap, ele.bmap,
                        ele.iflag, ele.fflag, i, j, ele.il, 1.0)
                    if k:
                        ele.iq = i
                        ele.jq = j
                        found = True
                        break
                if found:
                    break
            if found:
                continue

            error_message("The Source-element where the ray lies not found")


def _mesh_boundaries(z, r, ip, jp):
    """Pre-slice the three mesh boundary polygons for check_point_inside_mesh().

    The boundaries depend only on the mesh, which does not move during a run,
    so the per-element tuples are built once and reused.  Keeping the z/r lists
    alive inside the entry also guarantees that their ids cannot be recycled.
    """
    key = (id(z), id(r), ip, jp)
    ent = _mesh_boundary_cache.get(key)
    if ent is not None:
        return ent

    ipjp = ip * jp
    ijp1 = ipjp - ip + 1

    left = list(zip(z[1:ip], r[1:ip], z[2:ip + 1], r[2:ip + 1]))
    right = list(zip(z[ijp1:ipjp], r[ijp1:ipjp],
                     z[ijp1 + 1:ipjp + 1], r[ijp1 + 1:ipjp + 1]))
    outer = [(z[k], r[k], z[k + ip], r[k + ip])
             for k in range(1, ijp1, ip)]

    ent = (left, right, outer, ijp1, z, r)
    _mesh_boundary_cache[key] = ent
    return ent


def check_point_inside_mesh(z, r, ip, jp):
    # The boundary scans below are the hottest loop in SOURCEA, so the
    # element tuples are pre-sliced once per mesh (see _mesh_boundaries).
    # The arithmetic is unchanged, hence the result is bit-for-bit identical
    # to the original indexed loops.
    left, right, outer, ijp1, _z, _r = _mesh_boundaries(z, r, ip, jp)

    rq = ray.rq
    zq = ray.zq

    # check if point is inside the left-hand boundary
    inl = 0
    for z1, r1, z2, r2 in left:
        if (r2 - rq) * (z1 - zq) - (r1 - rq) * (z2 - zq) >= 0.0:
            inl = 1
            break

    if not inl:
        return 0

    # check if point is inside the right-hand boundary
    inr = 0
    for z1, r1, z2, r2 in right:
        if (r2 - rq) * (z1 - zq) - (r1 - rq) * (z2 - zq) < 1.0e-8 * abs(r1 - r2):
            inr = 1
            break

    if not inr:
        return 0

    # check if point is inside the outer boundary
    for z1, r1, z2, r2 in outer:
        if (r2 - rq) * (z1 - zq) - (r1 - rq) * (z2 - zq) <= 0.0:
            return 1

    return 0


def compute_field_components(v, duv, amap, bmap, iflag, fflag, iq, jq, il, coef):
    """Returns (imesh, sl, uq, vq); potential/field stored in ele or mag."""
    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)

    # set sl = minimum mesh length
    dl1 = 2.0 * csqrt(map_.a1 * map_.a1 + map_.b1 * map_.b1)
    dl2 = 2.0 * csqrt(map_.a2 * map_.a2 + map_.b2 * map_.b2)
    sl = dl1 if dl1 < dl2 else dl2

    # transfer coordinates (z, r) in physical space to (u, v) on mapping plane
    u0, v0 = transfer_z_and_r_to_u_and_v()
    uq = u0
    vq = v0

    if abs(u0) > 1.0001 or abs(v0) > 1.0001:
        return 0, sl, uq, vq

    if fflag[(jq - 1) * il + iq] == '0':
        set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq, il)

    vi, ez, er, ezz, err, ezr = compute_potential_and_field(
        v, amap, bmap, duv, u0, v0, coef, iq, jq, il)

    if coef == 1.0:
        ele.vi = vi
        ele.ez = ez
        ele.er = er
        ele.ezz = ezz
        ele.err = err
        ele.ezr = ezr
    else:
        mag.vi = vi
        if mag.ksv == 1:
            mag.ez = ez
            mag.er = er
            mag.ezz = ezz
            mag.err = err
            mag.ezr = ezr
        else:
            rqabs = abs(ray.rq)

            if iq == mag.il:
                rq0 = ray.rq
                h = mag.r[(jq + jq - 2) * mag.ip + iq + iq - 1]
                r1 = 0.01 * h

                if rqabs < r1:
                    ray.rq = r1
                    u1, v1 = transfer_z_and_r_to_u_and_v()
                    jq0 = jq
                    if u1 > 1.0001:
                        jq0 = jq + 1
                        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                        u1, v1 = transfer_z_and_r_to_u_and_v()
                        if fflag[(jq0 - 1) * il + iq] == '0':
                            set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                    if u1 < -1.0001:
                        jq0 = jq - 1
                        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                        u1, v1 = transfer_z_and_r_to_u_and_v()
                        if fflag[(jq0 - 1) * il + iq] == '0':
                            set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                    vi, ez1, er1, ezz1, err1, ezr1 = compute_potential_and_field(
                        v, amap, bmap, duv, u1, v1, coef, iq, jq0, il)

                    r2 = 2.0 * r1
                    ray.rq = r2
                    u2, v2 = transfer_z_and_r_to_u_and_v()
                    jq0 = jq
                    if u2 > 1.0001:
                        jq0 = jq + 1
                        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                        u2, v2 = transfer_z_and_r_to_u_and_v()
                        if fflag[(jq0 - 1) * il + iq] == '0':
                            set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                    if u2 < -1.0001:
                        jq0 = jq - 1
                        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                        u2, v2 = transfer_z_and_r_to_u_and_v()
                        if fflag[(jq0 - 1) * il + iq] == '0':
                            set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                    vi, ez2, er2, ezz2, err2, ezr2 = compute_potential_and_field(
                        v, amap, bmap, duv, u2, v2, coef, iq, jq0, il)

                    mez1 = er1 / (coef * r1)
                    mer1 = -ez1 / (coef * r1)
                    mez2 = er2 / (coef * r2)
                    mer2 = -ez2 / (coef * r2)
                    mezz1 = ezr1 / (coef * r1)
                    mezz2 = ezr2 / (coef * r2)
                    merr1 = -(ezr1 - ez1 / r1) / (coef * r1)
                    merr2 = -(ezr2 - ez2 / r2) / (coef * r2)
                    mezr1 = -ezz1 / (coef * r1)
                    mezr2 = -ezz2 / (coef * r2)

                    r1s = r1 * r1
                    r2s = r2 * r2
                    r1t = r1 * r1s
                    r2t = r2 * r2s
                    r12 = r1 * r2
                    r2s1s = r2s - r1s

                    ray.rq = rq0
                    mag.ez = (mez1 * r2s - mez2 * r1s) / r2s1s - (mez1 - mez2) * rq0 * rq0 / r2s1s
                    mag.er = ((-(mer2 * r1t - mer1 * r2t)
                               + (mer2 * r1 - mer1 * r2) * rq0 * rq0)
                              * rqabs / (r12 * r2s1s))
                    mag.ezz = (mezz1 * r2s - mezz2 * r1s) / r2s1s - (mezz1 - mezz2) * rq0 * rq0 / r2s1s
                    mag.err = (merr1 * r2s - merr2 * r1s) / r2s1s - (merr1 - merr2) * rq0 * rq0 / r2s1s
                    mag.ezr = ((-(mezr2 * r1t - mezr1 * r2t)
                                + (mezr2 * r1 - mezr1 * r2) * rq0 * rq0)
                               * rqabs / (r12 * r2s1s))
                else:
                    mag.ez = er / (coef * rqabs)
                    mag.er = -ez / (coef * rqabs)
                    mag.ezz = ezr / (coef * rqabs)
                    mag.err = -(ezr - ez / rqabs) / (coef * rqabs)
                    mag.ezr = -ezz / (coef * rqabs)
            else:
                mag.ez = er / (coef * rqabs)
                mag.er = -ez / (coef * rqabs)
                mag.ezz = ezr / (coef * rqabs)
                mag.err = -(ezr - ez / rqabs) / (coef * rqabs)
                mag.ezr = -ezz / (coef * rqabs)

    return 1, sl, uq, vq


def transfer_z_and_r_to_u_and_v():
    # The Newton iteration below touches every mapping coefficient many
    # times, so bind them to locals instead of going through the module
    # global on each use.
    a0 = map_.a0; a1 = map_.a1; a2 = map_.a2; a3 = map_.a3
    a4 = map_.a4; a5 = map_.a5; a6 = map_.a6; a7 = map_.a7; a8 = map_.a8
    b0 = map_.b0; b1 = map_.b1; b2 = map_.b2; b3 = map_.b3
    b4 = map_.b4; b5 = map_.b5; b6 = map_.b6; b7 = map_.b7; b8 = map_.b8
    za0 = ray.zq - a0
    rb0 = ray.rq - b0
    c0 = a1 * b2 - a2 * b1
    u0 = (b2 * za0 - a2 * rb0) / c0
    v0 = (a1 * rb0 - b1 * za0) / c0

    u = u0
    v = v0
    n = 0

    while True:
        z = (a0 + (a1 + a3 * v0 + (a4 + a6 * v0) * u0) * u0
             + (a2 + (a5 + (a7 + a8 * u0) * u0) * v0) * v0)
        r = (b0 + (b1 + b3 * v0 + (b4 + b6 * v0) * u0) * u0
             + (b2 + (b5 + (b7 + b8 * u0) * u0) * v0) * v0)

        dz = z - ray.zq
        dr = r - ray.rq

        fz = (b2 + (b3 + b6 * u0) * u0
              + 2.0 * (b5 + (b7 + b8 * u0) * u0) * v0)
        fr = (a2 + (a3 + a6 * u0) * u0
              + 2.0 * (a5 + (a7 + a8 * u0) * u0) * v0)
        gz = (b1 + (b3 + b7 * v0) * v0
              + 2.0 * (b4 + (b6 + b8 * v0) * v0) * u0)
        gr = (a1 + (a3 + a7 * v0) * v0
              + 2.0 * (a4 + (a6 + a8 * v0) * v0) * u0)

        cj = fz * gr - fr * gz
        if cj == 0.0:
            break
        fz = fz / cj
        fr = -fr / cj
        gz = -gz / cj
        gr = gr / cj

        u = u0 - (fz * dz + fr * dr)
        v = v0 - (gz * dz + gr * dr)

        if abs(u - u0) < 1.0e-5 and abs(v - v0) < 1.0e-5:
            break
        n += 1
        if n > 500:
            break

        u0 = u
        v0 = v

    return u, v


# ----------------------------------------------------------------------
# potential derivatives (second-order FEM interpolation on each element)
# ----------------------------------------------------------------------

def set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq, il):
    ip = il + il + 1
    k = (jq - 1) * il + iq
    kk = 2 * (jq - 1) * ip + iq + iq - 1
    l = 16 * (k - 1)
    fflag[k] = '1'

    if iflag[k] < 10:
        lo0 = 1 if iq == il else 0
        lo1 = 1 if iflag[k] in (1, 4, 7) else 0
        lo2 = 1 if iflag[k] in (2, 5, 8) else 0
        lo3 = 1 if iflag[k] in (3, 4, 5) else 0
        lo4 = 1 if iflag[k] in (6, 7, 8) else 0

        uvc = [0.0] * 9
        uvv = [0.0] * 9
        uvm = [0.0] * 5

        compute_cross_term_derivatives(uvc, v, kk, il)
        compute_derivatives_at_vertices(uvv, uvc, v, amap, bmap, kk, iq, jq,
                                        il, lo0, lo1, lo2, lo3, lo4)
        compute_derivatives_at_middle_nodes(uvm, uvv, uvc, v, amap, bmap, kk,
                                            iq, jq, il, lo0, lo1, lo2, lo3, lo4)

        for m in range(1, 9):
            duv[l + m] = uvv[m]
        for m in range(1, 5):
            duv[l + m + 8] = uvm[m]
        for m in range(1, 5):
            duv[l + m + 12] = uvc[m]


def compute_cross_term_derivatives(uvc, v, k, il):
    ip = il + il + 1
    m = k + ip
    n = m + ip

    v1 = v[k]
    v2 = v[k + 1]
    v3 = v[k + 2]
    v4 = v[m]
    v5 = v[m + 1]
    v6 = v[m + 2]
    v7 = v[n]
    v8 = v[n + 1]
    v9 = v[n + 2]

    uvc[1] = (-2.25 * v1 + 3.0 * v2 - 0.75 * v3 + 3.0 * v4 - 4.0 * v5 + v6
              - 0.75 * v7 + v8 - 0.25 * v9)
    uvc[2] = (0.75 * v1 - 3.0 * v2 + 2.25 * v3 - v4 + 4.0 * v5 - 3.0 * v6
              + 0.25 * v7 - v8 + 0.75 * v9)
    uvc[3] = (0.75 * v1 - v2 + 0.25 * v3 - 3.0 * v4 + 4.0 * v5 - v6
              + 2.25 * v7 - 3.0 * v8 + 0.75 * v9)
    uvc[4] = (-0.25 * v1 + v2 - 0.75 * v3 + v4 - 4.0 * v5 + 3.0 * v6
              - 0.75 * v7 + 3.0 * v8 - 2.25 * v9)
    uvc[5] = 0.75 * (v3 - v1) - v6 + v4 + 0.25 * (v9 - v7)
    uvc[6] = -0.25 * (v3 - v9) + v2 - v8 - 0.75 * (v1 - v7)
    uvc[7] = -0.25 * (v3 - v1) + v6 - v4 - 0.75 * (v9 - v7)
    uvc[8] = 0.75 * (v3 - v9) - v2 + v8 + 0.25 * (v1 - v7)


def compute_derivatives_at_vertices(uvv, uvc, v, amap, bmap, k, iq, jq, il,
                                    lo0, lo1, lo2, lo3, lo4):
    s = [0.0] * 65
    a = [0.0] * 26
    ai1 = [0.0] * 26
    ai2 = [0.0] * 26
    ai3 = [0.0] * 26
    ai4 = [0.0] * 26
    p = [0.0] * 26

    t1b = t2b = t1d = t2d = 0.0

    ip = il + il + 1
    m = k + ip
    n = m + ip

    v1 = v[k]
    v2 = v[k + 1]
    v3 = v[k + 2]
    v4 = v[m]
    v6 = v[m + 2]
    v7 = v[n]
    v8 = v[n + 1]
    v9 = v[n + 2]

    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)

    set_derivatives_of_z_r_to_u_v(a, -1.0, 1.0)
    set_elements_of_inverse_array(ai1, a)

    set_derivatives_of_z_r_to_u_v(a, -1.0, -1.0)
    set_elements_of_inverse_array(ai2, a)

    set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
    set_elements_of_inverse_array(ai3, a)

    set_derivatives_of_z_r_to_u_v(a, 1.0, -1.0)
    set_elements_of_inverse_array(ai4, a)

    # coefficients on the first and third lines of the matrix
    if lo1:
        if lo2:
            s[1] = 1.0
            uvv[1] = 0.5 * (v7 - v1)
            s[19] = 1.0
            uvv[3] = 0.5 * (v9 - v3)
        else:
            s[1] = 1.0
            s[5] = -1.0
            uvv[1] = -2.0 * (v1 - v4 - v4 + v7)
            s[19] = 1.0
            s[23] = -1.0
            uvv[3] = -2.0 * (v3 - v6 - v6 + v9)
    else:
        m = k - ip
        n = m - ip
        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq - 1, il)

        set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
        multiply_matrices_a_and_ai(a, ai1, p)

        t1 = -5.5 * v1 + 8.0 * v4 - 2.5 * v7
        t2 = -2.5 * v3 + 8.0 * v2 - 5.5 * v1
        t3 = -0.5 * v[n] + 4.0 * v[m] - 3.5 * v[k]

        s[1] = 3.0 * p[1] - p[3] + 4.0 * p[13]
        s[2] = 3.0 * p[6] - p[8] - 4.0 * p[18]
        s[4] = p[18]
        s[5] = -p[13]
        uvv[1] = p[23] * uvc[1] + p[13] * t1 + p[18] * t2 - t3

        set_derivatives_of_z_r_to_u_v(a, 1.0, -1.0)
        multiply_matrices_a_and_ai(a, ai2, p)

        t1 = -5.5 * v3 + 8.0 * v6 - 2.5 * v9
        t2 = -5.5 * v3 + 8.0 * v2 - 2.5 * v1
        t3 = -0.5 * v[n + 2] + 4.0 * v[m + 2] - 3.5 * v[k + 2]

        if lo0:
            pai0 = p[23] / ai2[25]
            s[18] = -p[18] + pai0 * ai2[20]
            s[19] = 3.0 * p[1] - p[3] + 4.0 * p[13] + pai0 * (ai2[5] - 4.0 * ai2[15])
            s[20] = 3.0 * p[6] - p[8] + 4.0 * p[18] + pai0 * (ai2[10] - 4.0 * ai2[20])
            s[23] = -p[13] + pai0 * ai2[15]
            uvv[3] = (p[13] - pai0 * ai2[15]) * t1 + (p[18] - pai0 * ai2[20]) - t3
            t1b = t1
            t2b = t2
        else:
            s[18] = -p[18]
            s[19] = 3.0 * p[1] - p[3] + 4.0 * p[13]
            s[20] = 3.0 * p[6] - p[8] + 4.0 * p[18]
            s[23] = -p[13]
            uvv[3] = p[23] * uvc[2] + p[13] * t1 + p[18] * t2 - t3

    # coefficients on the fifth and seventh lines of the matrix
    if lo2:
        if lo1:
            s[37] = 1.0
            uvv[5] = 0.5 * (v7 - v1)
            s[55] = 1.0
            uvv[7] = 0.5 * (v9 - v3)
        else:
            s[33] = -1.0
            s[37] = 1.0
            uvv[5] = 2.0 * (v1 - v4 - v4 + v7)
            s[51] = -1.0
            s[55] = 1.0
            uvv[7] = 2.0 * (v3 - v6 - v6 + v9)
    else:
        l = k + ip + ip
        m = l + ip
        n = m + ip
        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq + 1, il)

        set_derivatives_of_z_r_to_u_v(a, -1.0, 1.0)
        multiply_matrices_a_and_ai(a, ai3, p)

        t1 = -2.5 * v1 + 8.0 * v4 - 5.5 * v7
        t2 = -2.5 * v9 + 8.0 * v8 - 5.5 * v7
        t3 = -3.5 * v[l] + 4.0 * v[m] - 0.5 * v[n]

        s[33] = p[13]
        s[37] = -(3.0 * p[1] + p[3] + 4.0 * p[13])
        s[38] = -(3.0 * p[6] + p[8] + 4.0 * p[18])
        s[40] = p[18]
        uvv[5] = p[23] * uvc[3] + p[13] * t1 + p[18] * t2 - t3

        set_derivatives_of_z_r_to_u_v(a, -1.0, -1.0)
        multiply_matrices_a_and_ai(a, ai4, p)

        t1 = -2.5 * v3 + 8.0 * v6 - 5.5 * v9
        t2 = -5.5 * v9 + 8.0 * v8 - 2.5 * v7
        t3 = -3.5 * v[l + 2] + 4.0 * v[m + 2] - 0.5 * v[n + 2]

        if lo0:
            pai0 = p[23] / ai4[25]
            s[51] = p[13] - pai0 * ai4[15]
            s[54] = -p[18] + pai0 * ai4[20]
            s[55] = -3.0 * p[1] - p[3] - 4.0 * p[13] + pai0 * (ai4[5] + 4.0 * ai4[15])
            s[56] = -3.0 * p[6] - p[8] + 4.0 * p[18] + pai0 * (ai4[10] - 4.0 * ai4[20])
            uvv[7] = ((p[13] + pai0 * ai4[15]) * t1
                      + (p[18] - pai0 * ai4[20]) * t2 - t3)
            t1d = t1
            t2d = t2
        else:
            s[51] = p[13]
            s[54] = -p[18]
            s[55] = -(3.0 * p[1] + p[3] + 4.0 * p[13])
            s[56] = -(3.0 * p[6] + p[8] - 4.0 * p[18])
            uvv[7] = p[23] * uvc[4] + p[13] * t1 + p[18] * t2 - t3

    # coefficients on the second and sixth lines of the matrix
    if lo3:
        if lo4:
            s[10] = 1.0
            uvv[2] = 0.5 * (v1 - v3)
            s[46] = 1.0
            uvv[6] = 0.5 * (v7 - v9)
        else:
            s[10] = 1.0
            s[12] = -1.0
            uvv[2] = 2.0 * (v1 - v2 - v2 + v3)
            s[46] = 1.0
            s[48] = -1.0
            uvv[6] = 2.0 * (v7 - v8 - v8 + v9)
    else:
        n = k + ip + ip
        set_mapping_coefficients_for_one_element(amap, bmap, iq - 1, jq, il)

        set_derivatives_of_z_r_to_u_v(a, -1.0, -1.0)
        multiply_matrices_a_and_ai(a, ai1, p)

        t1 = -5.5 * v1 + 8.0 * v4 - 2.5 * v7
        t2 = -2.5 * v3 + 8.0 * v2 - 5.5 * v1
        t3 = -3.5 * v[k] + 4.0 * v[k - 1] - 0.5 * v[k - 2]

        s[9] = -(3.0 * p[2] + p[4] - 4.0 * p[14])
        s[10] = -(3.0 * p[7] + p[9] + 4.0 * p[19])
        s[12] = p[19]
        s[13] = -p[14]
        uvv[2] = p[24] * uvc[1] + p[14] * t1 + p[19] * t2 - t3

        set_derivatives_of_z_r_to_u_v(a, 1.0, -1.0)
        multiply_matrices_a_and_ai(a, ai3, p)

        t1 = -2.5 * v1 + 8.0 * v4 - 5.5 * v7
        t2 = -2.5 * v9 + 8.0 * v8 - 5.5 * v7
        t3 = -3.5 * v[n] + 4.0 * v[n - 1] - 0.5 * v[n - 2]

        s[41] = p[14]
        s[45] = -(3.0 * p[2] + p[4] + 4.0 * p[14])
        s[46] = -(3.0 * p[7] + p[9] + 4.0 * p[19])
        s[48] = p[19]
        uvv[6] = p[24] * uvc[3] + p[14] * t1 + p[19] * t2 - t3

    # coefficients on the fourth and eighth lines of the matrix
    if lo4:
        if lo3:
            s[28] = 1.0
            uvv[4] = 0.5 * (v1 - v3)
            s[64] = 1.0
            uvv[8] = 0.5 * (v7 - v9)
        else:
            s[26] = -1.0
            s[28] = 1.0
            uvv[4] = -2.0 * (v1 - v2 - v2 + v3)
            s[62] = -1.0
            s[64] = 1.0
            uvv[8] = -2.0 * (v7 - v8 - v8 + v9)
    else:
        if lo0:
            s[26] = 0.0
            s[27] = ai2[2]
            s[28] = ai2[7]
            s[31] = 0.0
            uvv[4] = 0.0
            s[59] = 0.0
            s[62] = 0.0
            s[63] = ai4[2]
            s[64] = ai4[7]
            uvv[8] = 0.0
        else:
            n = k + ip + ip
            set_mapping_coefficients_for_one_element(amap, bmap, iq + 1, jq, il)

            set_derivatives_of_z_r_to_u_v(a, -1.0, 1.0)
            multiply_matrices_a_and_ai(a, ai2, p)

            t1 = -5.5 * v3 + 8.0 * v6 - 2.5 * v9
            t2 = -5.5 * v3 + 8.0 * v2 - 2.5 * v1
            t3 = -0.5 * v[k + 4] + 4.0 * v[k + 3] - 3.5 * v[k + 2]

            s[26] = -p[19]
            s[27] = 3.0 * p[2] - p[4] + 4.0 * p[14]
            s[28] = 3.0 * p[7] - p[9] + 4.0 * p[19]
            s[31] = -p[14]
            uvv[4] = p[24] * uvc[2] + p[14] * t1 + p[19] * t2 - t3

            set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
            multiply_matrices_a_and_ai(a, ai4, p)

            t1 = -2.5 * v3 + 8.0 * v6 - 5.5 * v9
            t2 = -5.5 * v9 + 8.0 * v8 - 2.5 * v7
            t3 = -0.5 * v[n + 4] + 4.0 * v[n + 3] - 3.5 * v[n + 2]

            s[59] = p[14]
            s[62] = -p[19]
            s[63] = 3.0 * p[2] - p[4] - 4.0 * p[14]
            s[64] = 3.0 * p[7] - p[9] + 4.0 * p[19]
            uvv[8] = p[24] * uvc[4] + p[14] * t1 + p[19] * t2 - t3

    # solve the full matrix equation s * x = uvv by gaussian elimination
    solve_full_matrix_equation(s, uvv, 8)

    # if this element is adjacent to axis, reset the cross term derivatives
    if lo0:
        uvc[2] = (-(ai2[5] * uvv[3] + ai2[10] * uvv[4]
                    + ai2[15] * (t1b - 4.0 * uvv[3] + uvv[7])
                    + ai2[20] * (t2b - 4.0 * uvv[4] + uvv[2])) / ai2[25])
        uvc[4] = (-(ai4[5] * uvv[7] + ai4[10] * uvv[8]
                    + ai4[15] * (t1d - uvv[3] + 4.0 * uvv[7])
                    + ai4[20] * (t2d - 4.0 * uvv[8] + uvv[6])) / ai4[25])


def set_derivatives_of_z_r_to_u_v(a, u, v):
    zu = (map_.a1 + map_.a3 * v + 2.0 * map_.a4 * u + map_.a7 * v * v
          + 2.0 * (map_.a6 + map_.a8 * v) * u * v)
    zv = (map_.a2 + map_.a3 * u + 2.0 * map_.a5 * v + map_.a6 * u * u
          + 2.0 * (map_.a7 + map_.a8 * u) * u * v)

    ru = (map_.b1 + map_.b3 * v + 2.0 * map_.b4 * u + map_.b7 * v * v
          + 2.0 * (map_.b6 + map_.b8 * v) * u * v)
    rv = (map_.b2 + map_.b3 * u + 2.0 * map_.b5 * v + map_.b6 * u * u
          + 2.0 * (map_.b7 + map_.b8 * u) * u * v)

    zuu = 2.0 * (map_.a4 + (map_.a6 + map_.a8 * v) * v)
    zvv = 2.0 * (map_.a5 + (map_.a7 + map_.a8 * u) * u)
    zuv = map_.a3 + 2.0 * (map_.a6 * u + map_.a7 * v + 2.0 * map_.a8 * u * v)

    ruu = 2.0 * (map_.b4 + (map_.b6 + map_.b8 * v) * v)
    rvv = 2.0 * (map_.b5 + (map_.b7 + map_.b8 * u) * u)
    ruv = map_.b3 + 2.0 * (map_.b6 * u + map_.b7 * v + 2.0 * map_.b8 * u * v)

    a[1] = zu
    a[2] = zv
    a[3] = zuu
    a[4] = zvv
    a[5] = zuv

    a[6] = ru
    a[7] = rv
    a[8] = ruu
    a[9] = rvv
    a[10] = ruv

    a[11] = 0.0
    a[12] = 0.0
    a[13] = zu * zu
    a[14] = zv * zv
    a[15] = zu * zv

    a[16] = 0.0
    a[17] = 0.0
    a[18] = ru * ru
    a[19] = rv * rv
    a[20] = ru * rv

    a[21] = 0.0
    a[22] = 0.0
    a[23] = 2.0 * zu * ru
    a[24] = 2.0 * zv * rv
    a[25] = zu * rv + zv * ru


def set_elements_of_inverse_array(ai, a):
    c0 = a[1] * a[7] - a[2] * a[6]
    c1 = a[3] * a[7] + a[1] * a[10] - a[5] * a[6] - a[2] * a[8]
    c2 = a[5] * a[7] + a[1] * a[9] - a[4] * a[6] - a[2] * a[10]
    c02 = c0 * c0

    uz = a[7] / c0
    vz = -a[6] / c0
    ur = -a[2] / c0
    vr = a[1] / c0

    uzz = (a[10] * c0 - a[7] * c1) / c02 * uz + (a[9] * c0 - a[7] * c2) / c02 * vz
    vzz = -(a[8] * c0 - a[6] * c1) / c02 * uz - (a[10] * c0 - a[6] * c2) / c02 * vz
    urr = -(a[5] * c0 - a[2] * c1) / c02 * ur - (a[4] * c0 - a[2] * c2) / c02 * vr
    vrr = (a[3] * c0 - a[1] * c1) / c02 * ur + (a[5] * c0 - a[1] * c2) / c02 * vr
    uzr = (a[10] * c0 - a[7] * c1) / c02 * ur + (a[9] * c0 - a[7] * c2) / c02 * vr
    vzr = -(a[8] * c0 - a[6] * c1) / c02 * ur - (a[10] * c0 - a[6] * c2) / c02 * vr

    ai[1] = uz
    ai[2] = ur
    ai[3] = uzz
    ai[4] = urr
    ai[5] = uzr

    ai[6] = vz
    ai[7] = vr
    ai[8] = vzz
    ai[9] = vrr
    ai[10] = vzr

    ai[11] = 0.0
    ai[12] = 0.0
    ai[13] = uz * uz
    ai[14] = ur * ur
    ai[15] = uz * ur

    ai[16] = 0.0
    ai[17] = 0.0
    ai[18] = vz * vz
    ai[19] = vr * vr
    ai[20] = vz * vr

    ai[21] = 0.0
    ai[22] = 0.0
    ai[23] = 2.0 * uz * vz
    ai[24] = 2.0 * ur * vr
    ai[25] = uz * vr + ur * vz


def multiply_matrices_a_and_ai(a, ai, p):
    for i in range(1, 6):
        for j in range(1, 6):
            ssum = 0.0
            for k in range(1, 6):
                l = (k - 1) * 5 + i
                m = (j - 1) * 5 + k
                ssum += a[l] * ai[m]
            n = (j - 1) * 5 + i
            p[n] = ssum


def solve_full_matrix_equation(a, b, ll):
    l0 = ll - 1
    l2 = ll * ll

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
        b[la] = x


def compute_derivatives_at_middle_nodes(uvm, uvv, uvc, v, amap, bmap, k,
                                        iq, jq, il, lo0, lo1, lo2, lo3, lo4):
    a = [0.0] * 26
    ai1 = [0.0] * 26
    ai2 = [0.0] * 26
    ai3 = [0.0] * 26
    ai4 = [0.0] * 26
    p = [0.0] * 26

    ip = il + il + 1
    m = k + ip
    n = m + ip

    v1 = v[k]
    v2 = v[k + 1]
    v3 = v[k + 2]
    v4 = v[m]
    v5 = v[m + 1]
    v6 = v[m + 2]
    v7 = v[n]
    v8 = v[n + 1]
    v9 = v[n + 2]

    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)

    set_derivatives_of_z_r_to_u_v(a, -1.0, 0.0)
    set_elements_of_inverse_array(ai1, a)

    set_derivatives_of_z_r_to_u_v(a, 0.0, 1.0)
    set_elements_of_inverse_array(ai2, a)

    set_derivatives_of_z_r_to_u_v(a, 1.0, 0.0)
    set_elements_of_inverse_array(ai3, a)

    set_derivatives_of_z_r_to_u_v(a, 0.0, -1.0)
    set_elements_of_inverse_array(ai4, a)

    # derivatives at 2 mid-nodes along the left and right edges
    if lo1:
        a1 = 1.0
        b1 = -1.0
        c1 = -2.0 * (v2 - v5 - v5 + v8)
    else:
        m = k - ip
        n = m - ip
        vvl = 0.75 * (v1 - v3) - 0.25 * (uvv[2] + uvv[4])

        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq - 1, il)

        set_derivatives_of_z_r_to_u_v(a, 1.0, 0.0)
        multiply_matrices_a_and_ai(a, ai1, p)

        a1 = 3.0 * p[1] - p[3] + 4.0 * p[13]
        b1 = -p[13]
        c1 = ((p[8] - 3.0 * p[6]) * vvl - p[13] * (5.5 * v2 - 8.0 * v5 + 2.5 * v8)
              + 2.0 * p[18] * (v3 - v2 - v2 + v1 + 0.25 * (uvv[4] - uvv[2]))
              + p[23] * uvc[5] + 0.5 * v[n + 1] - 4.0 * v[m + 1] + 3.5 * v[k + 1])

    if lo2:
        a2 = -1.0
        b2 = 1.0
        c2 = 2.0 * (v2 - v5 - v5 + v8)
    else:
        l = k + ip + ip
        m = l + ip
        n = m + ip
        vvr = 0.75 * (v7 - v9) - 0.25 * (uvv[6] + uvv[8])

        set_mapping_coefficients_for_one_element(amap, bmap, iq, jq + 1, il)

        set_derivatives_of_z_r_to_u_v(a, -1.0, 0.0)
        multiply_matrices_a_and_ai(a, ai3, p)

        a2 = p[13]
        b2 = -(3.0 * p[1] + p[3] + 4.0 * p[13])
        c2 = ((p[8] + 3.0 * p[6]) * vvr - p[13] * (2.5 * v2 - 8.0 * v5 + 5.5 * v8)
              + 2.0 * p[18] * (v9 - v8 - v8 + v7 + 0.25 * (uvv[8] - uvv[6]))
              + p[23] * uvc[7] + 3.5 * v[l + 1] - 4.0 * v[m + 1] + 0.5 * v[n + 1])

    if lo1 and lo2:
        uvm[1] = 0.5 * (v8 - v2)
        uvm[3] = uvm[1]
    else:
        t = a2 * b1 - a1 * b2
        uvm[1] = (c2 * b1 - c1 * b2) / t
        uvm[3] = -(c2 * a1 - c1 * a2) / t

    # derivatives at 2 mid-nodes along the upper and lower edges
    if lo3:
        a1 = 1.0
        b1 = -1.0
        c1 = 2.0 * (v4 - v5 - v5 + v6)
    else:
        m = k + ip
        vuu = 0.75 * (v7 - v1) - 0.25 * (uvv[1] + uvv[5])

        set_mapping_coefficients_for_one_element(amap, bmap, iq - 1, jq, il)
        set_derivatives_of_z_r_to_u_v(a, 0.0, -1.0)
        multiply_matrices_a_and_ai(a, ai2, p)

        a1 = -(3.0 * p[7] + p[9] + 4.0 * p[19])
        b1 = p[19]
        c1 = ((p[4] + 3.0 * p[2]) * vuu
              + 2.0 * p[14] * (v1 - v4 - v4 + v7 + 0.25 * (uvv[1] - uvv[5]))
              - p[19] * (2.5 * v6 - 8.0 * v5 + 5.5 * v4)
              + p[24] * uvc[6] + 3.5 * v[m] - 4.0 * v[m - 1] + 0.5 * v[m - 2])

    if lo4:
        a2 = -1.0
        b2 = 1.0
        c2 = -2.0 * (v4 - v5 - v5 + v6)
    else:
        m = k + ip
        if lo0:
            a2 = 0.0
            b2 = ai4[7]
            c2 = -ai4[2] * (-0.75 * v3 + 0.75 * v9 - 0.25 * uvv[3] - 0.25 * uvv[7])
        else:
            vud = 0.75 * (v9 - v3) - 0.25 * (uvv[3] + uvv[7])

            set_mapping_coefficients_for_one_element(amap, bmap, iq + 1, jq, il)

            set_derivatives_of_z_r_to_u_v(a, 0.0, 1.0)
            multiply_matrices_a_and_ai(a, ai4, p)

            a2 = -p[19]
            b2 = 3.0 * p[7] - p[9] + 4.0 * p[19]
            c2 = ((p[4] - 3.0 * p[2]) * vud
                  + 2.0 * p[14] * (v3 - v6 - v6 + v9 + 0.25 * (uvv[3] - uvv[7]))
                  - p[19] * (5.5 * v6 - 8.0 * v5 + 2.5 * v4)
                  + p[24] * uvc[8] + 3.5 * v[m + 2] - 4.0 * v[m + 3] + 0.5 * v[m + 4])

    if lo3 and lo4:
        uvm[2] = 0.5 * (v4 - v6)
        uvm[4] = uvm[2]
    else:
        t = a2 * b1 - a1 * b2
        uvm[2] = (c2 * b1 - c1 * b2) / t
        uvm[4] = -(c2 * a1 - c1 * a2) / t


def compute_potential_and_field(v, amap, bmap, duv, uq, vq, coef, iq, jq, il):
    """Return (vi, ez, er, ezz, err, ezr)."""
    ceta = coef * param.eta

    ii = iq + iq - 1
    jj = jq + jq - 2
    ip = il + il + 1
    k = jj * ip + ii
    k1 = k + ip
    k2 = k1 + ip
    l = 16 * ((jq - 1) * il + iq - 1)

    vx = [0.0] * 26

    vx[1] = v[k + 2]
    vx[2] = v[k + 1]
    vx[3] = v[k]
    vx[4] = duv[l + 4]
    vx[5] = duv[l + 2]

    vx[6] = v[k1 + 2]
    vx[7] = v[k1 + 1]
    vx[8] = v[k1]
    vx[9] = duv[l + 12]
    vx[10] = duv[l + 10]

    vx[11] = v[k2 + 2]
    vx[12] = v[k2 + 1]
    vx[13] = v[k2]
    vx[14] = duv[l + 8]
    vx[15] = duv[l + 6]

    vx[16] = duv[l + 3]
    vx[17] = duv[l + 9]
    vx[18] = duv[l + 1]
    vx[19] = duv[l + 14]
    vx[20] = duv[l + 13]

    vx[21] = duv[l + 7]
    vx[22] = duv[l + 11]
    vx[23] = duv[l + 5]
    vx[24] = duv[l + 16]
    vx[25] = duv[l + 15]

    # for electrostatic field if jq == 1, set vx[4] = vx[5] = 0
    if coef == 1.0 and jq == 1:
        vx[4] = 0.0
        vx[5] = 0.0

    # Shape functions and their first/second derivatives, evaluated
    # inline (the former set_shape_function_and_derivatives calls) so the
    # hot path avoids two extra function calls per point.
    x = uq
    x2 = x * x
    x3 = x2 * x
    x4 = x2 * x2
    anu = [0.0,
        -0.75 * x + x2 + 0.25 * x3 - 0.5 * x4,
        1.0 - 2.0 * x2 + x4,
        0.75 * x + x2 - 0.25 * x3 - 0.5 * x4,
        -0.25 * (x - x2 - x3 + x4),
        -0.25 * (x + x2 - x3 - x4)]
    anu1 = [0.0,
        -0.75 + 2.0 * x + 0.75 * x2 - 2.0 * x3,
        -4.0 * (x - x3),
        0.75 + 2.0 * x - 0.75 * x2 - 2.0 * x3,
        -0.25 * (1.0 - 2.0 * x - 3.0 * x2 + 4.0 * x3),
        -0.25 * (1.0 + 2.0 * x - 3.0 * x2 - 4.0 * x3)]
    anu2 = [0.0,
        2.0 + 1.5 * x - 6.0 * x2,
        -4.0 * (1.0 - 3.0 * x2),
        2.0 - 1.5 * x - 6.0 * x2,
        -0.5 * (-1.0 - 3.0 * x + 6.0 * x2),
        -0.5 * (1.0 - 3.0 * x - 6.0 * x2)]

    x = vq
    x2 = x * x
    x3 = x2 * x
    x4 = x2 * x2
    anv = [0.0,
        -0.75 * x + x2 + 0.25 * x3 - 0.5 * x4,
        1.0 - 2.0 * x2 + x4,
        0.75 * x + x2 - 0.25 * x3 - 0.5 * x4,
        -0.25 * (x - x2 - x3 + x4),
        -0.25 * (x + x2 - x3 - x4)]
    anv1 = [0.0,
        -0.75 + 2.0 * x + 0.75 * x2 - 2.0 * x3,
        -4.0 * (x - x3),
        0.75 + 2.0 * x - 0.75 * x2 - 2.0 * x3,
        -0.25 * (1.0 - 2.0 * x - 3.0 * x2 + 4.0 * x3),
        -0.25 * (1.0 + 2.0 * x - 3.0 * x2 - 4.0 * x3)]
    anv2 = [0.0,
        2.0 + 1.5 * x - 6.0 * x2,
        -4.0 * (1.0 - 3.0 * x2),
        2.0 - 1.5 * x - 6.0 * x2,
        -0.5 * (-1.0 - 3.0 * x + 6.0 * x2),
        -0.5 * (1.0 - 3.0 * x - 6.0 * x2)]

    vi, vux, vvx, vuux, vvvx, vuvx = compute_potential_derivatives_6(
        vx, anu, anu1, anu2, anv, anv1, anv2)

    a = [0.0] * 26
    ai = [0.0] * 26

    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)
    set_derivatives_of_z_r_to_u_v(a, uq, vq)
    set_elements_of_inverse_array(ai, a)

    ez = ceta * (vux * ai[1] + vvx * ai[6])
    er = ceta * (vux * ai[2] + vvx * ai[7])
    ezz = ceta * (vux * ai[3] + vvx * ai[8] + vuux * ai[13] + vvvx * ai[18] + vuvx * ai[23])
    err = ceta * (vux * ai[4] + vvx * ai[9] + vuux * ai[14] + vvvx * ai[19] + vuvx * ai[24])
    ezr = ceta * (vux * ai[5] + vvx * ai[10] + vuux * ai[15] + vvvx * ai[20] + vuvx * ai[25])

    return vi, ez, er, ezz, err, ezr


def set_shape_function_and_derivatives(an, an1, an2, x):
    x2 = x * x
    x3 = x2 * x
    x4 = x2 * x2

    an[1] = -0.75 * x + x2 + 0.25 * x3 - 0.5 * x4
    an[2] = 1.0 - 2.0 * x2 + x4
    an[3] = 0.75 * x + x2 - 0.25 * x3 - 0.5 * x4
    an[4] = -0.25 * (x - x2 - x3 + x4)
    an[5] = -0.25 * (x + x2 - x3 - x4)

    an1[1] = -0.75 + 2.0 * x + 0.75 * x2 - 2.0 * x3
    an1[2] = -4.0 * (x - x3)
    an1[3] = 0.75 + 2.0 * x - 0.75 * x2 - 2.0 * x3
    an1[4] = -0.25 * (1.0 - 2.0 * x - 3.0 * x2 + 4.0 * x3)
    an1[5] = -0.25 * (1.0 + 2.0 * x - 3.0 * x2 - 4.0 * x3)

    an2[1] = 2.0 + 1.5 * x - 6.0 * x2
    an2[2] = -4.0 * (1.0 - 3.0 * x2)
    an2[3] = 2.0 - 1.5 * x - 6.0 * x2
    an2[4] = -0.5 * (-1.0 - 3.0 * x + 6.0 * x2)
    an2[5] = -0.5 * (1.0 - 3.0 * x - 6.0 * x2)


def compute_potential_derivatives_6(vx, anu, anu1, anu2, anv, anv1, anv2):
    """All six tensor-product sums of compute_potential_and_field().

    The six sums are accumulated in a single unrolled pass instead of six
    separate calls.  Every accumulator still receives its terms in the
    original order (i outer, j inner) with the operands grouped exactly as
    before, so each value is bit-for-bit identical to the un-fused code.
    """
    u0 = anu[1]; u1 = anu[2]; u2 = anu[3]; u3 = anu[4]; u4 = anu[5]
    p0 = anu1[1]; p1 = anu1[2]; p2 = anu1[3]; p3 = anu1[4]; p4 = anu1[5]
    q0 = anu2[1]; q1 = anu2[2]; q2 = anu2[3]; q3 = anu2[4]; q4 = anu2[5]
    v0_ = anv[1]; v1_ = anv[2]; v2_ = anv[3]; v3_ = anv[4]; v4_ = anv[5]
    w0 = anv1[1]; w1 = anv1[2]; w2 = anv1[3]; w3 = anv1[4]; w4 = anv1[5]
    y0 = anv2[1]; y1 = anv2[2]; y2 = anv2[3]; y3 = anv2[4]; y4 = anv2[5]
    vi = 0.0; vux = 0.0; vvx = 0.0; vuux = 0.0; vvvx = 0.0; vuvx = 0.0
    t = vx[1]
    vi += u0 * v0_ * t
    vux += p0 * v0_ * t
    vvx += u0 * w0 * t
    vuux += q0 * v0_ * t
    vvvx += u0 * y0 * t
    vuvx += p0 * w0 * t
    t = vx[2]
    vi += u0 * v1_ * t
    vux += p0 * v1_ * t
    vvx += u0 * w1 * t
    vuux += q0 * v1_ * t
    vvvx += u0 * y1 * t
    vuvx += p0 * w1 * t
    t = vx[3]
    vi += u0 * v2_ * t
    vux += p0 * v2_ * t
    vvx += u0 * w2 * t
    vuux += q0 * v2_ * t
    vvvx += u0 * y2 * t
    vuvx += p0 * w2 * t
    t = vx[4]
    vi += u0 * v3_ * t
    vux += p0 * v3_ * t
    vvx += u0 * w3 * t
    vuux += q0 * v3_ * t
    vvvx += u0 * y3 * t
    vuvx += p0 * w3 * t
    t = vx[5]
    vi += u0 * v4_ * t
    vux += p0 * v4_ * t
    vvx += u0 * w4 * t
    vuux += q0 * v4_ * t
    vvvx += u0 * y4 * t
    vuvx += p0 * w4 * t
    t = vx[6]
    vi += u1 * v0_ * t
    vux += p1 * v0_ * t
    vvx += u1 * w0 * t
    vuux += q1 * v0_ * t
    vvvx += u1 * y0 * t
    vuvx += p1 * w0 * t
    t = vx[7]
    vi += u1 * v1_ * t
    vux += p1 * v1_ * t
    vvx += u1 * w1 * t
    vuux += q1 * v1_ * t
    vvvx += u1 * y1 * t
    vuvx += p1 * w1 * t
    t = vx[8]
    vi += u1 * v2_ * t
    vux += p1 * v2_ * t
    vvx += u1 * w2 * t
    vuux += q1 * v2_ * t
    vvvx += u1 * y2 * t
    vuvx += p1 * w2 * t
    t = vx[9]
    vi += u1 * v3_ * t
    vux += p1 * v3_ * t
    vvx += u1 * w3 * t
    vuux += q1 * v3_ * t
    vvvx += u1 * y3 * t
    vuvx += p1 * w3 * t
    t = vx[10]
    vi += u1 * v4_ * t
    vux += p1 * v4_ * t
    vvx += u1 * w4 * t
    vuux += q1 * v4_ * t
    vvvx += u1 * y4 * t
    vuvx += p1 * w4 * t
    t = vx[11]
    vi += u2 * v0_ * t
    vux += p2 * v0_ * t
    vvx += u2 * w0 * t
    vuux += q2 * v0_ * t
    vvvx += u2 * y0 * t
    vuvx += p2 * w0 * t
    t = vx[12]
    vi += u2 * v1_ * t
    vux += p2 * v1_ * t
    vvx += u2 * w1 * t
    vuux += q2 * v1_ * t
    vvvx += u2 * y1 * t
    vuvx += p2 * w1 * t
    t = vx[13]
    vi += u2 * v2_ * t
    vux += p2 * v2_ * t
    vvx += u2 * w2 * t
    vuux += q2 * v2_ * t
    vvvx += u2 * y2 * t
    vuvx += p2 * w2 * t
    t = vx[14]
    vi += u2 * v3_ * t
    vux += p2 * v3_ * t
    vvx += u2 * w3 * t
    vuux += q2 * v3_ * t
    vvvx += u2 * y3 * t
    vuvx += p2 * w3 * t
    t = vx[15]
    vi += u2 * v4_ * t
    vux += p2 * v4_ * t
    vvx += u2 * w4 * t
    vuux += q2 * v4_ * t
    vvvx += u2 * y4 * t
    vuvx += p2 * w4 * t
    t = vx[16]
    vi += u3 * v0_ * t
    vux += p3 * v0_ * t
    vvx += u3 * w0 * t
    vuux += q3 * v0_ * t
    vvvx += u3 * y0 * t
    vuvx += p3 * w0 * t
    t = vx[17]
    vi += u3 * v1_ * t
    vux += p3 * v1_ * t
    vvx += u3 * w1 * t
    vuux += q3 * v1_ * t
    vvvx += u3 * y1 * t
    vuvx += p3 * w1 * t
    t = vx[18]
    vi += u3 * v2_ * t
    vux += p3 * v2_ * t
    vvx += u3 * w2 * t
    vuux += q3 * v2_ * t
    vvvx += u3 * y2 * t
    vuvx += p3 * w2 * t
    t = vx[19]
    vi += u3 * v3_ * t
    vux += p3 * v3_ * t
    vvx += u3 * w3 * t
    vuux += q3 * v3_ * t
    vvvx += u3 * y3 * t
    vuvx += p3 * w3 * t
    t = vx[20]
    vi += u3 * v4_ * t
    vux += p3 * v4_ * t
    vvx += u3 * w4 * t
    vuux += q3 * v4_ * t
    vvvx += u3 * y4 * t
    vuvx += p3 * w4 * t
    t = vx[21]
    vi += u4 * v0_ * t
    vux += p4 * v0_ * t
    vvx += u4 * w0 * t
    vuux += q4 * v0_ * t
    vvvx += u4 * y0 * t
    vuvx += p4 * w0 * t
    t = vx[22]
    vi += u4 * v1_ * t
    vux += p4 * v1_ * t
    vvx += u4 * w1 * t
    vuux += q4 * v1_ * t
    vvvx += u4 * y1 * t
    vuvx += p4 * w1 * t
    t = vx[23]
    vi += u4 * v2_ * t
    vux += p4 * v2_ * t
    vvx += u4 * w2 * t
    vuux += q4 * v2_ * t
    vvvx += u4 * y2 * t
    vuvx += p4 * w2 * t
    t = vx[24]
    vi += u4 * v3_ * t
    vux += p4 * v3_ * t
    vvx += u4 * w3 * t
    vuux += q4 * v3_ * t
    vvvx += u4 * y3 * t
    vuvx += p4 * w3 * t
    t = vx[25]
    vi += u4 * v4_ * t
    vux += p4 * v4_ * t
    vvx += u4 * w4 * t
    vuux += q4 * v4_ * t
    vvvx += u4 * y4 * t
    vuvx += p4 * w4 * t
    return vi, vux, vvx, vuux, vvvx, vuvx


def compute_potential_derivatives(au, av, vx):
    # Unrolled tensor-product sum.  The terms are added in exactly the
    # same order as the original (i outer, j inner) loops, so the result
    # is bit-for-bit identical while avoiding 25 loop iterations.
    a1 = au[1]
    a2 = au[2]
    a3 = au[3]
    a4 = au[4]
    a5 = au[5]
    b1 = av[1]
    b2 = av[2]
    b3 = av[3]
    b4 = av[4]
    b5 = av[5]
    ssum = 0.0
    ssum += a1 * b1 * vx[1]
    ssum += a1 * b2 * vx[2]
    ssum += a1 * b3 * vx[3]
    ssum += a1 * b4 * vx[4]
    ssum += a1 * b5 * vx[5]
    ssum += a2 * b1 * vx[6]
    ssum += a2 * b2 * vx[7]
    ssum += a2 * b3 * vx[8]
    ssum += a2 * b4 * vx[9]
    ssum += a2 * b5 * vx[10]
    ssum += a3 * b1 * vx[11]
    ssum += a3 * b2 * vx[12]
    ssum += a3 * b3 * vx[13]
    ssum += a3 * b4 * vx[14]
    ssum += a3 * b5 * vx[15]
    ssum += a4 * b1 * vx[16]
    ssum += a4 * b2 * vx[17]
    ssum += a4 * b3 * vx[18]
    ssum += a4 * b4 * vx[19]
    ssum += a4 * b5 * vx[20]
    ssum += a5 * b1 * vx[21]
    ssum += a5 * b2 * vx[22]
    ssum += a5 * b3 * vx[23]
    ssum += a5 * b4 * vx[24]
    ssum += a5 * b5 * vx[25]
    return ssum


# ----------------------------------------------------------------------
# magnetic field
# ----------------------------------------------------------------------

def compute_magnetic_field_components():
    """Returns ihitm (1 if the ray hits the polepiece)."""
    ihitm = 0

    if mag.iaxb:
        # search mesh point j, which makes zq between mag.zax[j] and mag.zax[j+1]
        j = 1
        for jj in range(1, ele.jp):
            j = jj
            if mag.zax[jj] <= ray.zq <= mag.zax[jj + 1]:
                break

        dz = (ray.zq - mag.zax[j]) / (mag.zax[j + 1] - mag.zax[j])
        bax = mag.b[j] + (mag.b[j + 1] - mag.b[j]) * dz
        bax1 = mag.b1[j] + (mag.b1[j + 1] - mag.b1[j]) * dz
        bax2 = mag.b2[j] + (mag.b2[j + 1] - mag.b2[j]) * dz
        bax3 = mag.b3[j] + (mag.b3[j + 1] - mag.b3[j]) * dz

        r2_ = ray.rq * ray.rq
        mag.ez = param.eta * (bax - 0.25 * bax2 * r2_)
        mag.er = param.eta * (-0.5 * bax1 + 0.0625 * bax3 * r2_) * ray.rq
        mag.ezz = param.eta * (bax1 - 0.25 * bax3 * r2_ * ray.rq)
        mag.err = param.eta * (-0.5 * bax1 + 3.0 * bax3 * r2_ / 16.0)
        mag.ezr = -param.eta * 0.5 * bax2 * ray.rq
        return ihitm

    # compute magnetic flux density from the magnetic potentials in space
    icheckm = check_point_inside_mesh(mag.z, mag.r, mag.ip, mag.jp)

    if icheckm != 1:
        mag.ez = 0.0
        mag.er = 0.0
        mag.ezz = 0.0
        mag.err = 0.0
        mag.ezr = 0.0
        mag.imag = -1 if (ray.zq < mag.z[1] and abs(ray.rq) < mag.r[1]) else 0
        return ihitm

    nm = 0
    while True:
        mag.imag = 1
        imeshm, sl, uq, vq = compute_field_components(
            mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
            mag.iq, mag.jq, mag.il, constant.mu0)
        mag.sl = sl
        mag.uq = uq
        mag.vq = vq

        if imeshm:
            if mag.iflag[(mag.jq - 1) * mag.il + mag.iq] >= 10:
                ihitm = 1
            return ihitm

        if mag.uq > 1.0001:
            mag.jq += 1
            if mag.jq > mag.jl:
                mag.imag = 0
                return ihitm
        elif mag.uq < -1.0001:
            mag.jq -= 1
            if mag.jq < 1:
                mag.imag = -1
                return ihitm
        elif mag.vq > 1.0001:
            mag.iq -= 1
            if mag.iq < 1:
                mag.imag = 0
                return ihitm
        elif mag.vq < -1.0001 and mag.iq < mag.il:
            mag.iq += 1

        nm += 1
        if nm > mag.il + mag.jl:
            i1 = mag.iq - 2 if mag.iq > 2 else 1
            i2 = mag.iq + 2 if mag.iq < mag.il - 1 else mag.il
            j1 = mag.jq - 2 if mag.jq > 2 else 1
            j2 = mag.jq + 2 if mag.jq < mag.jl - 1 else mag.jl
            found = False
            for i in range(i1, i2 + 1):
                for j in range(j1, j2 + 1):
                    k, _, _, _ = compute_field_components(
                        mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag,
                        mag.fflag, i, j, mag.il, constant.mu0)
                    if k:
                        mag.iq = i
                        mag.jq = j
                        found = True
                        break
                if found:
                    break
            if found:
                continue

            for i in range(1, mag.il + 1):
                for j in range(1, mag.jl + 1):
                    k, _, _, _ = compute_field_components(
                        mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag,
                        mag.fflag, i, j, mag.il, constant.mu0)
                    if k:
                        mag.iq = i
                        mag.jq = j
                        found = True
                        break
                if found:
                    break
            if found:
                continue

            error_message("The mag-element where the ray lies not found")


# ----------------------------------------------------------------------
# ray tracing by the Runge-Kutta method
# ----------------------------------------------------------------------

def compute_trajectories_by_rk_method():
    global ray_file

    if param.st:
        print("\nSave Trajectories on the following binary file\n")
        ray_file = open_one_file(param.root, "ray", "wb+")

    set_initial_conditions_for_trajectories(param.ltm, 1)
    initialise_raytrace_values()

    ray.lexit = 0

    print("")
    for itraj in range(1, param.ltm + 1):
        print("Computing trajectory by Runge-Kutta method (Ray No. %3d)\r" % itraj, end='')
        sys.stdout.flush()

        set_initial_velocity_of_trajectory(itraj)

        ray.zrint[1] = ray.zct[itraj]
        ray.zrint[2] = ray.rct[itraj]

        compute_one_trajectory_by_rk_method()

        record_trajectory_conditions_at_exit_plane(itraj)
    print("")

    # write the end sign on ray_file
    if param.st:
        zrx = [0.0, -1.0e8, -1.0e8]
        ray.itstep += 1
        direct_access_write(ray_file, ray.itstep, ray.recl, zrx, 1, 2)


def compute_one_trajectory_by_rk_method():
    """Trace one ray with the 4th-order Runge-Kutta method.

    Mirrors the C original including its `goto start` retry when a stage
    oversteps the exit plane, and the double-buffered ray recording.
    """
    if param.st:
        zrx = [0.0] * (2 * 1 * ray.nstep + 3)
        zrx2 = None
    else:
        zrx = None
        zrx2 = None

    iflag = 1
    istep = 4
    abort = False

    while True:                     # do { ... } while (iend == 0)
        # coordinates and velocity components for the starting point
        zp = ray.zq
        xp = ray.xq
        yp = ray.yq
        ray.rp = ray.rq
        zdotp = ray.zdotq
        xdotp = ray.xdotq
        ydotp = ray.ydotq

        compute_electrostatic_and_magnetic_fields(0.0)

        if ray.ihit:
            break
        if ele.iele == 0 and mag.imag == 0:
            break

        iend = 0

        veq2 = ray.xdotq * ray.xdotq + ray.ydotq * ray.ydotq + ray.zdotq * ray.zdotq
        t = ray.t0

        if ele.iele == 1:
            aeq = csqrt(ele.ez * ele.ez + ele.er * ele.er)
            ds = ele.sl * param.dt
            if aeq * ds > 1.0e-5 * veq2:
                t = (-csqrt(veq2) + csqrt(veq2 + 2.0 * aeq * ds)) / aeq
            elif veq2 > 0.0:
                t = ds / csqrt(veq2)
            ray.t0 = t

        if mag.imag == 1:
            ds = mag.sl * param.dt
            tm = t
            if veq2 > 0.0:
                tm = ds / csqrt(veq2)
            if ele.iele != 1 or (ele.iele and tm < t):
                t = tm

        # ---- label start: retry loop -------------------------------------
        while True:
            if iend != 0:
                ray.zq = zp
                ray.rq = ray.rp
                ray.xq = xp
                ray.yq = yp
                ray.zdotq = zdotp
                ray.xdotq = xdotp
                ray.ydotq = ydotp

                compute_electrostatic_and_magnetic_fields(0.0)
                if ele.iele == 0 and mag.imag == 0:
                    abort = True
                    break

            # Runge-Kutta coefficients - 1
            set_acceleration_components()
            cdz1 = ray.z2 * t
            cdx1 = ray.x2 * t
            cdy1 = ray.y2 * t
            cz1 = zdotp * t
            cx1 = xdotp * t
            cy1 = ydotp * t

            # field components - 2
            zp1 = zp + 0.5 * cz1
            if zp1 > ray.zexit:
                iend = 1
                t *= (ray.zexit - zp) / (zp1 - zp)
                continue
            ray.zq = zp1
            ray.xq = xp + 0.5 * cx1
            ray.yq = yp + 0.5 * cy1
            ray.rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
            ray.zdotq = zdotp + 0.5 * cdz1
            ray.xdotq = xdotp + 0.5 * cdx1
            ray.ydotq = ydotp + 0.5 * cdy1
            compute_electrostatic_and_magnetic_fields(0.0)
            if ele.iele == 0 and mag.imag == 0:
                abort = True
                break

            # Runge-Kutta coefficients - 2
            set_acceleration_components()
            cdz2 = ray.z2 * t
            cdx2 = ray.x2 * t
            cdy2 = ray.y2 * t
            cz2 = (zdotp + 0.5 * cdz1) * t
            cx2 = (xdotp + 0.5 * cdx1) * t
            cy2 = (ydotp + 0.5 * cdy1) * t

            # field components - 3
            zp1 = zp + 0.5 * cz2
            if zp1 > ray.zexit:
                iend = 1
                t *= (ray.zexit - zp) / (zp1 - zp)
                continue
            ray.zq = zp1
            ray.xq = xp + 0.5 * cx2
            ray.yq = yp + 0.5 * cy2
            ray.rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
            ray.zdotq = zdotp + 0.5 * cdz2
            ray.xdotq = xdotp + 0.5 * cdx2
            ray.ydotq = ydotp + 0.5 * cdy2
            compute_electrostatic_and_magnetic_fields(0.0)
            if ele.iele == 0 and mag.imag == 0:
                abort = True
                break

            # Runge-Kutta coefficients - 3
            set_acceleration_components()
            cdz3 = ray.z2 * t
            cdx3 = ray.x2 * t
            cdy3 = ray.y2 * t
            cz3 = (zdotp + 0.5 * cdz2) * t
            cx3 = (xdotp + 0.5 * cdx2) * t
            cy3 = (ydotp + 0.5 * cdy2) * t

            # field components - 4
            zp1 = zp + cz3
            if zp1 > ray.zexit:
                iend = 1
                t *= (ray.zexit - zp) / (zp1 - zp)
                continue
            ray.zq = zp1
            ray.xq = xp + cx3
            ray.yq = yp + cy3
            ray.rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
            ray.zdotq = zdotp + cdz3
            ray.xdotq = xdotp + cdx3
            ray.ydotq = ydotp + cdy3
            compute_electrostatic_and_magnetic_fields(0.0)
            if ele.iele == 0 and mag.imag == 0:
                abort = True
                break

            # Runge-Kutta coefficients - 4
            set_acceleration_components()
            cdz4 = ray.z2 * t
            cdx4 = ray.x2 * t
            cdy4 = ray.y2 * t
            cz4 = (zdotp + cdz3) * t
            cx4 = (xdotp + cdx3) * t
            cy4 = (ydotp + cdy3) * t

            # new values of coordinates and velocity components
            zp1 = zp + (cz1 + cz2 + cz2 + cz3 + cz3 + cz4) / 6.0
            if zp1 < ray.zexit:
                tf = 1.0
            else:
                tf = (ray.zexit - zp) / (zp1 - zp)
                iend = 1

            ray.zq = zp + tf * (cz1 + cz2 + cz2 + cz3 + cz3 + cz4) / 6.0
            ray.xq = xp + tf * (cx1 + cx2 + cx2 + cx3 + cx3 + cx4) / 6.0
            ray.yq = yp + tf * (cy1 + cy2 + cy2 + cy3 + cy3 + cy4) / 6.0
            ray.zdotq = zdotp + tf * (cdz1 + cdz2 + cdz2 + cdz3 + cdz3 + cdz4) / 6.0
            ray.xdotq = xdotp + tf * (cdx1 + cdx2 + cdx2 + cdx3 + cdx3 + cdx4) / 6.0
            ray.ydotq = ydotp + tf * (cdy1 + cdy2 + cdy2 + cdy3 + cdy3 + cdy4) / 6.0

            ray.rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
            ray.thq = arctan2(ray.yq, ray.xq)
            break
        # ---- end of label start loop -------------------------------------

        if abort:
            break

        # record the z and r coordinates in array zrx
        if param.st:
            istep += 1
            if istep > 2 * iflag * ray.nstep:
                iflag += 1
                if iflag == 2 * (iflag // 2):
                    zrx2 = [0.0] * (2 * iflag * ray.nstep + 3)
                    for i in range(1, 2 * (iflag - 1) * ray.nstep + 1):
                        zrx2[i] = zrx[i]
                else:
                    zrx = [0.0] * (2 * iflag * ray.nstep + 3)
                    for i in range(1, 2 * (iflag - 1) * ray.nstep + 1):
                        zrx[i] = zrx2[i]

            if iflag != 2 * (iflag // 2):
                zrx[istep] = ray.zq
                istep += 1
                zrx[istep] = ray.rq
            else:
                zrx2[istep] = ray.zq
                istep += 1
                zrx2[istep] = ray.rq

        if iend == 1:
            break

    # set the initial coordinates in array zrx
    if param.st:
        if iflag != 2 * (iflag // 2):
            zrx[1] = float(istep)
            zrx[2] = 0.0
            zrx[3] = ray.zrint[1]
            zrx[4] = ray.zrint[2]
            buf = zrx
        else:
            zrx2[1] = float(istep)
            zrx2[2] = 0.0
            zrx2[3] = ray.zrint[1]
            zrx2[4] = ray.zrint[2]
            buf = zrx2

        # write z and r coordinates for each trajectory (direct access file)
        ray.itstep += 1
        direct_access_write(ray_file, ray.itstep, ray.recl, buf, 1, istep)
        ray.itstep += istep // 2 - 1


def record_trajectory_conditions_at_exit_plane(itraj):
    if ray.ihit == 0 and (ele.iele == 1 or mag.imag == 1):
        if param.m == 1:
            ray.rexit[itraj] = ray.rq
            rdotq = csqrt(ray.xdotq * ray.xdotq + ray.ydotq * ray.ydotq)
            if ray.rq >= ray.rp:
                ray.sexit[itraj] = rdotq / ray.zdotq
            else:
                ray.sexit[itraj] = -rdotq / ray.zdotq
        else:
            ray.rexit[itraj] = ray.xq
            ray.sexit[itraj] = ray.xdotq / ray.zdotq
        ray.lexit = itraj


def direct_access_write(fp, recno, recl, a, is_, ie):
    """Write unformatted doubles to a random access file (record `recno`)."""
    if is_ > ie:
        return
    offset = (recno - 1) * recl
    fp.seek(offset)
    buf = b''.join(struct.pack('<d', a[k]) for k in range(is_, ie + 1))
    fp.write(buf)
    fp.flush()


# ======================================================================
#  Step 3 - Compute the Optical Properties of the Source
# ======================================================================

def compute_optical_properties():
    if ray.icutoff != 1:
        print("\nStep 3 - Computing Optical Properties of Source\n")
        compute_paraxial_properties()
        compute_spherical_aberration()
        compute_chromatic_aberration()


def compute_paraxial_properties():
    if ray.icutoff != 1:
        set_potentials_and_derivatives_on_axis()
        compute_paraxial_rays()


def set_potentials_and_derivatives_on_axis():
    # electrostatic potentials and second-order derivatives to r on the axis
    i = ele.il
    k = 0
    l = 0
    vq = -1.0
    for j in range(1, ele.jl + 1):
        l += 1
        k += ele.ip
        parax.zele[l] = ele.z[k]
        parax.vele[l] = param.eta * ele.vrel[k]
        if ele.fflag[j * ele.il] == '0':
            set_potential_derivatives_to_u_v(ele.duv, ele.vrel, ele.amap, ele.bmap,
                                             ele.iflag, ele.fflag, i, j, ele.il)

        uq = -1.0
        _, _, _, _, err, _ = compute_potential_and_field(
            ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il)
        parax.vrre[l] = err

        l += 1
        k += ele.ip
        parax.zele[l] = ele.z[k]
        parax.vele[l] = param.eta * ele.vrel[k]

        uq = 0.0
        _, _, _, _, err, _ = compute_potential_and_field(
            ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il)
        parax.vrre[l] = err

        if j == ele.jl:
            l += 1
            k += ele.ip
            parax.zele[l] = ele.z[k]
            parax.vele[l] = param.eta * ele.vrel[k]

            uq = 1.0
            _, _, _, _, err, _ = compute_potential_and_field(
                ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il)
            parax.vrre[l] = err

    # magnetic scalar potentials and second-order derivatives to r on the axis
    if param.m == 1:
        if mag.iaxb == 0:
            i = mag.il
            k = 0
            l = 0
            vq = -1.0
            for j in range(1, mag.jl + 1):
                l += 1
                k += mag.ip
                parax.zmag[l] = mag.z[k]
                parax.vmag[l] = constant.mu0 * param.eta * mag.v[k]
                if mag.fflag[j * mag.il] == '0':
                    set_potential_derivatives_to_u_v(mag.duv, mag.v, mag.amap,
                                                     mag.bmap, mag.iflag, mag.fflag,
                                                     i, j, mag.il)

                uq = -1.0
                _, _, _, _, err, _ = compute_potential_and_field(
                    mag.v, mag.amap, mag.bmap, mag.duv, uq, vq, constant.mu0, i, j, mag.il)
                parax.vrrm[l] = err

                l += 1
                k += mag.ip
                parax.zmag[l] = mag.z[k]
                parax.vmag[l] = constant.mu0 * param.eta * mag.v[k]

                uq = 0.0
                _, _, _, _, err, _ = compute_potential_and_field(
                    mag.v, mag.amap, mag.bmap, mag.duv, uq, vq, constant.mu0, i, j, mag.il)
                parax.vrrm[l] = err

                if j == mag.jl:
                    l += 1
                    k += mag.ip
                    parax.zmag[l] = mag.z[k]
                    parax.vmag[l] = constant.mu0 * param.eta * mag.v[k]

                    uq = 1.0
                    _, _, _, _, err, _ = compute_potential_and_field(
                        mag.v, mag.amap, mag.bmap, mag.duv, uq, vq,
                        constant.mu0, i, j, mag.il)
                    parax.vrrm[l] = err
        else:
            for j in range(1, ele.jp + 1):
                parax.zmag[j] = parax.zele[j]


def compute_paraxial_rays():
    if param.m != 1:
        jmm = arrd.jmm
    else:
        jmm = max(arrd.jmm, arrd.jmml)

    s = new_double_vector(0, jmm + 1)
    t = new_double_vector(0, jmm + 1)
    u = new_double_vector(0, jmm + 1)

    rq0 = ele.r[ele.ip - 1]
    rc0 = cathode.rcc[ele.ip - 1]

    alpha = 0.0 if rc0 == 0.0 else math.asin(min(1.0, max(-1.0, rq0 / rc0)))

    vc0 = csqrt(2.0 * param.eta * param.dv)
    if param.m != 1:
        parax.zend = parax.zele[ele.jp]
    else:
        parax.zend = max(parax.zele[ele.jp], parax.zmag[mag.jp])
    dv0 = 0.03
    dvv0 = dv0 * param.eta / parax.vele[ele.jp]

    # axial derivatives of electrostatic potentials
    set_axial_derivatives_of_potentials(parax.zele, parax.vele, parax.vze, s, t, u, ele.jp)
    set_axial_derivatives_of_potentials(parax.zele, parax.vze, parax.vzze, s, t, u, ele.jp)
    set_axial_derivatives_of_potentials(parax.zele, parax.vrre, parax.vrrze, s, t, u, ele.jp)

    # cubic spline coefficients for electrostatic potentials
    set_spline_coefficient(parax.zele, parax.vze, parax.svz, ele.jp, t, u)
    set_spline_coefficient(parax.zele, parax.vzze, parax.svzz, ele.jp, t, u)
    set_spline_coefficient(parax.zele, parax.vrre, parax.svrr, ele.jp, t, u)
    set_spline_coefficient(parax.zele, parax.vrrze, parax.svrrz, ele.jp, t, u)

    # magnetic potentials and derivatives
    if param.m == 1:
        if mag.iaxb == 0:
            if mag.ksv == 1:
                set_axial_derivatives_of_potentials(parax.zmag, parax.vmag, parax.b, s, t, u, mag.jp)
            else:
                set_axial_b_from_vector_potential()
        else:
            mag.jp = arrd.jmm
            interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, parax.zmag, parax.b, mag.jp)

        set_axial_derivatives_of_potentials(parax.zmag, parax.b, parax.bz, s, t, u, mag.jp)
        set_axial_derivatives_of_potentials(parax.zmag, parax.bz, parax.bzz, s, t, u, mag.jp)

        set_spline_coefficient(parax.zmag, parax.b, parax.sb, mag.jp, t, u)
        set_spline_coefficient(parax.zmag, parax.bz, parax.sbz, mag.jp, t, u)
        set_spline_coefficient(parax.zmag, parax.bzz, parax.sbzz, mag.jp, t, u)

    parax.t0 = param.dt
    kt = 1

    while True:
        # paraxial ray ra (starts on the axis with transverse velocity vc0)
        ray.zq = parax.zele[1]
        ray.xq = 0.0
        ray.yq = 0.0
        ray.zdotq = 0.0
        ray.xdotq = vc0
        ray.ydotq = 0.0
        ra, za, sa, radot = compute_one_paraxial_ray()
        parax.raexit = ra
        parax.radexit = sa

        # paraxial ray rb (starts at rq0 with zero velocity)
        if rc0 >= 0.0:
            ray.zq = parax.zele[1]
        else:
            ray.zq = parax.zele[1] - rc0 * (1.0 - math.cos(alpha))
        ray.xq = rq0
        ray.yq = 0.0
        ray.zdotq = 0.0
        ray.xdotq = 0.0
        ray.ydotq = 0.0
        rb, zb, sb, rbdot = compute_one_paraxial_ray()
        parax.slope = rbdot / (ray.zdotq * rq0)

        ajac0 = rq0 * vc0
        ajac = abs(radot * rb - ra * rbdot)
        if ajac != 0.0 and 0.995 < ajac0 / ajac < 1.005:
            break
        print("Computing paraxial ray - Cycle No. %2d\r" % kt, end='')
        sys.stdout.flush()
        parax.t0 *= 0.5
        kt += 1
        if kt >= 5:
            break
    if kt > 1:
        print("")

    parax.zcross = zb
    parax.dcross = 2.0 * abs((za - zb) * sa)

    # five paraxial rays with different initial energies
    for l in range(1, 6):
        dvv = float(l) * csqrt(2.0 * param.eta * dv0)

        if rc0 >= 0.0:
            ray.zq = parax.zele[1]
        else:
            ray.zq = parax.zele[1] - rc0 * (1.0 - math.cos(alpha))
        ray.xq = rq0
        ray.yq = 0.0
        ray.zdotq = dvv * math.cos(alpha)
        ray.xdotq = dvv * math.sin(alpha)
        ray.ydotq = 0.0
        rc_, zc, sc, rcdot = compute_one_paraxial_ray()
        parax.zchx[l] = zc
        parax.sdvv[l] = float(l) * csqrt(dvv0)


def set_axial_derivatives_of_potentials(z, v, v1, s, t, u, n):
    set_spline_coefficient(z, v, s, n, t, u)

    for i in range(1, n):
        v1[i] = (v[i + 1] - v[i]) / u[i] - (s[i] + s[i] + s[i + 1]) * u[i] / 6.0
    v1[n] = (v[n] - v[n - 1]) / u[n - 1] + s[n - 1] * u[n - 1] / 6.0


def set_axial_b_from_vector_potential():
    ipjp = mag.ip * mag.jp
    j = 0
    i = mag.ip
    while i <= ipjp:
        j += 1
        r1 = mag.r[i - 1]
        r2 = mag.r[i - 2]
        v1 = mag.v[i - 1]
        v2 = mag.v[i - 2]
        parax.b[j] = (param.eta * (v1 * r2 * r2 * r2 / r1 - v2 * r1 * r1 * r1 / r2)
                      / (0.5 * r1 * r2 * (r2 * r2 - r1 * r1)))
        i += mag.ip


def set_spline_coefficient(z, v, s, n, t, u):
    n1 = n - 1
    for i in range(1, n1 + 1):
        u[i] = z[i + 1] - z[i]

    for i in range(2, n1 + 1):
        s[i] = 6.0 * ((v[i + 1] - v[i]) / u[i] - (v[i] - v[i - 1]) / u[i - 1])
        t[i] = 2.0 * (u[i - 1] + u[i])

    for i in range(3, n1 + 1):
        i0 = i - 1
        p = u[i0] / t[i0]
        s[i] -= p * s[i0]
        t[i] -= p * u[i0]

    if n1 >= 2:
        s[n1] = s[n1] / t[n1]
    for j in range(2, n1):
        i = n - j
        s[i] = (s[i] - u[i] * s[i + 1]) / t[i]

    s[1] = 0.0
    s[n] = 0.0


def compute_one_paraxial_ray():
    """Return (rp, zp, sp, rpdot)."""
    ray.z2 = parax.vze[1]
    ray.x2 = parax.vrre[1] * ray.xq
    ray.y2 = 0.0
    ray.z3 = parax.vzze[1] * ray.zdotq
    ray.x3 = parax.vrre[1] * ray.xdotq + parax.vrrze[1] * ray.xq * ray.zdotq
    ray.y3 = 0.0

    # add the terms due to the magnetic lens
    if param.m == 1:
        ja = 1
        if parax.zmag[1] <= ray.zq <= parax.zmag[mag.jp]:
            b0, ja = interpolate_fields(parax.zmag, parax.b, parax.sb, ja)
            bz0, ja = interpolate_fields(parax.zmag, parax.bz, parax.sbz, ja)
            bzz0, ja = interpolate_fields(parax.zmag, parax.bzz, parax.sbzz, ja)
            ray.y2 += b0 * ray.xdotq + 0.5 * bz0 * ray.xq * ray.zdotq
            ray.y3 += ((0.5 * bzz0 * ray.xq * ray.zdotq + 1.5 * bz0 * ray.xdotq) * ray.zdotq
                       + 0.5 * bz0 * ray.xq * ray.z2 + b0 * ray.x2)

    signdot = solve_paraxial_motion_equation()
    rp = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
    rpdot = signdot * csqrt(ray.xdotq * ray.xdotq + ray.ydotq * ray.ydotq)
    sp = rpdot / ray.zdotq
    zp = parax.zend - rp / sp if sp != 0.0 else parax.zend

    return rp, zp, sp, rpdot


def interpolate_fields(z, v, s, ja):
    """Cubic spline interpolation; returns (value, new ja)."""
    j = ja
    vi = 0.0
    while True:
        j1 = j + 1
        if z[j] <= ray.zq <= z[j1]:
            h = z[j1] - z[j]
            a = s[j] / (6.0 * h)
            b = s[j1] / (6.0 * h)
            c = v[j] / h - s[j] * h / 6.0
            d = v[j1] / h - s[j1] * h / 6.0
            e1 = z[j1] - ray.zq
            e2 = ray.zq - z[j]
            vi = (a * e1 * e1 + c) * e1 + (b * e2 * e2 + d) * e2
            break
        j += 1
        if j1 >= len(z) - 1:
            break
    return vi, j


def solve_paraxial_motion_equation():
    jele = 1
    jmag = 1
    h = parax.zele[2] - parax.zele[1]

    while True:
        iend, signs = compute_next_step_of_paraxial_ray(h)
        signdot = signs
        if iend == 1:
            break
        h, jele, jmag = acceleration_components_for_paraxial_ray(jele, jmag)
    return signdot


def compute_next_step_of_paraxial_ray(h):
    """Return (iend, signs)."""
    iend = 0

    if ray.z2 == 0.0:
        t = parax.t0 * h / ray.zdotq
    else:
        t = parax.t0 * (csqrt(ray.zdotq * ray.zdotq + 2.0 * ray.z2 * h)
                        - ray.zdotq) / ray.z2
    if t <= 0.0:
        t = parax.t0 * h / ray.zdotq

    zp = ray.zq + (ray.zdotq + (0.5 * ray.z2 + ray.z3 * t / 6.0) * t) * t
    if zp > parax.zend:
        t1 = t
        t = (parax.zend - ray.zq) / ray.zdotq
        while True:
            f = (ray.zq + (ray.zdotq + (0.5 * ray.z2 + ray.z3 * t / 6.0) * t) * t
                 - parax.zend)
            fdot = ray.zdotq + (ray.z2 + 0.5 * ray.z3 * t) * t
            dt = -f / fdot
            t += dt
            if abs(dt) <= 1.0e-6 * t1:
                break
        iend = 1

    ray.zq += (ray.zdotq + (0.5 * ray.z2 + ray.z3 * t / 6.0) * t) * t
    xp = ray.xq + (ray.xdotq + (0.5 * ray.x2 + ray.x3 * t / 6.0) * t) * t
    yp = ray.yq + (ray.ydotq + (0.5 * ray.y2 + ray.y3 * t / 6.0) * t) * t
    ray.zdotq += (ray.z2 + 0.5 * ray.z3 * t) * t
    ray.xdotq += (ray.x2 + 0.5 * ray.x3 * t) * t
    ray.ydotq += (ray.y2 + 0.5 * ray.y3 * t) * t
    rp = csqrt(xp * xp + yp * yp)
    rq = csqrt(ray.xq * ray.xq + ray.yq * ray.yq)
    signs = -1.0 if rp < rq else 1.0
    ray.xq = xp
    ray.yq = yp

    return iend, signs


def acceleration_components_for_paraxial_ray(jele, jmag):
    """Set ray accelerations and return (h, jele, jmag)."""
    ja = jele
    jb = jmag

    if ray.zq < parax.zele[1] or ray.zq > parax.zele[ele.jp]:
        ray.z2 = 0.0
        ray.x2 = 0.0
        ray.y2 = 0.0
        ray.z3 = 0.0
        ray.x3 = 0.0
        ray.y3 = 0.0
        hele = 1.0e5
    else:
        vzq, ja = interpolate_fields(parax.zele, parax.vze, parax.svz, ja)
        vzzq, ja = interpolate_fields(parax.zele, parax.vzze, parax.svzz, ja)
        vrrq, ja = interpolate_fields(parax.zele, parax.vrre, parax.svrr, ja)
        vrrzq, ja = interpolate_fields(parax.zele, parax.vrrze, parax.svrrz, ja)
        jele = ja
        hele = parax.zele[ja + 1] - parax.zele[ja]

        ray.z2 = vzq
        ray.x2 = vrrq * ray.xq
        ray.y2 = vrrq * ray.yq
        ray.z3 = vzzq * ray.zdotq
        ray.x3 = vrrq * ray.xdotq + vrrzq * ray.xq * ray.zdotq
        ray.y3 = vrrq * ray.ydotq + vrrzq * ray.yq * ray.zdotq

    if param.m == 1:
        if parax.zmag[1] <= ray.zq <= parax.zmag[mag.jp]:
            bq, jb = interpolate_fields(parax.zmag, parax.b, parax.sb, jb)
            bzq, jb = interpolate_fields(parax.zmag, parax.bz, parax.sbz, jb)
            bzzq, jb = interpolate_fields(parax.zmag, parax.bzz, parax.sbzz, jb)
            jmag = jb
            hmag = parax.zmag[jb + 1] - parax.zmag[jb]

            ray.x2 -= 0.5 * bzq * ray.yq * ray.zdotq + bq * ray.ydotq
            ray.y2 += 0.5 * bzq * ray.xq * ray.zdotq + bq * ray.xdotq
            ray.x3 -= ((0.5 * bzzq * ray.yq * ray.zdotq + 2.0 * bzq * ray.ydotq) * ray.zdotq
                       + 0.5 * bzq * ray.yq * ray.z2 + bq * ray.y2)
            ray.y3 += ((0.5 * bzzq * ray.xq * ray.zdotq + 2.0 * bzq * ray.xdotq) * ray.zdotq
                       + 0.5 * bzq * ray.xq * ray.z2 + bq * ray.x2)
        else:
            hmag = 1.0e5
    else:
        hmag = 1.0e5

    h = hele if hele < hmag else hmag
    return h, jele, jmag


# ======================================================================
# spherical and chromatic aberration
# ======================================================================

def compute_spherical_aberration():
    slg = new_double_vector(0, arrd.lmax + 1)
    zx = new_double_vector(0, arrd.lmax + 1)

    if ray.lti1 < ray.lexit:
        ray.lexit = ray.lti1

    if ray.lexit >= 5:
        dslsign = ray.sexit[1] + ray.sexit[2] + ray.sexit[3]
        if dslsign >= 0.0:
            dsl = abs(parax.slope * ray.rct[1])
        else:
            dsl = -abs(parax.slope * ray.rct[1])

        for l in range(1, ray.lexit + 1):
            slg[l] = float(l) * dsl

        for l in range(1, ray.lexit + 1):
            if ray.sexit[l] != 0.0:
                zx[l] = ray.zexit - ray.rexit[l] / ray.sexit[l]

        evaluate_third_and_fifth_spherical_ab(zx, slg)
    else:
        print("Too few trajectories at exit plane to compute spherical ab")


def evaluate_third_and_fifth_spherical_ab(zx, slg):
    slg2 = new_double_vector(0, arrd.lmax + 1)

    for l in range(1, ray.lexit + 1):
        slg2[l] = slg[l] * slg[l]

    as_ = [0.0] * 4
    least_fit_polynomial(zx, slg2, as_, ray.lexit, 3)
    ray.cs3 = -as_[2]
    ray.cs5 = -as_[3]


def least_fit_polynomial(z, s, a, l, n):
    xn = [0.0] * (n * n + 1)
    yn = [0.0] * (n + 1)

    k = 0
    for i in range(1, n + 1):
        ysum = 0.0
        for j in range(1, l + 1):
            ysum += z[j] * cpow(s[j], float(i - 1))
        yn[i] = ysum
        for m in range(1, n + 1):
            k += 1
            xsum = 0.0
            for j in range(1, l + 1):
                xsum += cpow(s[j], float(i + m - 2))
            xn[k] = xsum

    solve_full_matrix_equation(xn, yn, n)

    for i in range(1, n + 1):
        a[i] = yn[i]


def compute_chromatic_aberration():
    a = [0.0] * 4
    least_fit_polynomial(parax.zchx, parax.sdvv, a, 5, 3)
    parax.cc0 = a[2]
    parax.cc1 = a[3]


# ======================================================================
#  Step 4 - Write Out the Computed Results
# ======================================================================

def write_out_results():
    print("\nStep 4 - Writing Out Results\n")
    write_out_optical_properties()


def write_out_optical_properties():
    opt_file.write(title.titlee)

    if param.m == 1:
        opt_file.write(title.titlem)
        if param.units == 'u':
            opt_file.write("Magnetic lens displacement = %10.3f um" % (1.0e6 * mag.zml))
        else:
            opt_file.write("Magnetic lens displacement = %10.3f mm" % (1.0e3 * mag.zml))
        opt_file.write("  Excitation = %10.2f AT\n" % mag.at)
    else:
        opt_file.write("\n\n")

    if ray.icutoff == 1:
        print("\nEmission current = 0\n")
        opt_file.write("\nEmission current = 0\n")
        opt_file.close()
        sys.exit(1)

    opt_file.write("\nOptical Properties of Source :\n\n\n")

    opt_file.write("Diameter of virtual crossover (um) =%16.6f\n\n"
                   % (1.0e6 * parax.dcross))
    if param.units == 'u':
        opt_file.write("Position of virtual crossover (um) =%16.6f\n\n"
                       % (1.0e6 * parax.zcross))
    else:
        opt_file.write("Position of virtual crossover (mm) =%16.6f\n\n"
                       % (1.0e3 * parax.zcross))

    opt_file.write("Spherical ab coefficient (3rd)(mm) =%16.7e\n" % (1.0e3 * ray.cs3))
    opt_file.write("                         (5th)(mm) =%16.7e\n\n" % ray.cs5)

    opt_file.write("Chromatic ab coefficient (1/2)(mm) =%16.7e\n" % (1.0e3 * parax.cc0))
    opt_file.write("                         ( 1 )(mm) =%16.7e\n\n" % (1.0e3 * parax.cc1))

    opt_file.write("Slope of Thermal ray               =%16.7e\n\n" % parax.radexit)
    if parax.radexit == 0.0:
        zcross = -1.0e6
    else:
        zcross = ray.zexit - parax.raexit / parax.radexit
    opt_file.write("Zcross of Thermal ray         (mm) =%16.7e\n\n" % (1.0e3 * zcross))

    if ray.lexit > 0:
        opt_file.write("\nCathode Current Densities, Trajectory Crossovers")
        opt_file.write(" and Exit Slopes :\n\n")
        if param.units == 'u':
            opt_file.write("  Zcathode(um)  Rcathode(um)  Jc(A/cm**2)")
            opt_file.write("      Zcross(um)          Slope E-type\n\n")
        else:
            opt_file.write("  Zcathode(mm)  Rcathode(mm)  Jc(A/cm**2)")
            opt_file.write("      Zcross(mm)          Slope E-type\n\n")

        for l in range(1, ray.lexit + 1):
            if ray.sexit[l] == 0.0:
                zcross = -1.0e6
            else:
                zcross = ray.zexit - ray.rexit[l] / ray.sexit[l]

            if param.units == 'u':
                opt_file.write("%14.8f%14.8f%13.5e%16.7e%15.7e    %c\n"
                               % (1.0e6 * ray.zct[l], 1.0e6 * ray.rct[l],
                                  1.0e-4 * ray.cj[l], 1.0e6 * zcross,
                                  ray.sexit[l], ray.temi[l]))
            else:
                opt_file.write("%14.8f%14.8f%13.5e%16.7e%15.7e    %c\n"
                               % (1.0e3 * ray.zct[l], 1.0e3 * ray.rct[l],
                                  1.0e-4 * ray.cj[l], 1.0e3 * zcross,
                                  ray.sexit[l], ray.temi[l]))
        opt_file.write("\n")

    opt_file.close()


# ======================================================================

if __name__ == "__main__":
    sys.exit(main(sys.argv))