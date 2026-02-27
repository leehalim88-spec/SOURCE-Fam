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
*                                                     *
*                    February 1999                    *
*                                                     *
*******************************************************

======================================================================

                          Program SOURCEM

  For plotting the finite element mesh layout of electron or ion source

======================================================================
"""

import sys
import math

# ===========================================================================
# Global constants
# ===========================================================================

MMAX = 100  # maximum permitted number of electrode blocks

# ===========================================================================
# Global data structures (as simple objects / dicts)
# ===========================================================================

class ArrayDimensions:
    def __init__(self):
        self.imax  = 0
        self.jmax  = 0
        self.imm   = 0
        self.jmm   = 0
        self.ijm   = 0
        self.ijmm  = 0

class TitleData:
    def __init__(self):
        self.title    = ""
        self.root     = ""
        self.keywords = [""] * 48  # index 1..47 used

class ParametersData:
    def __init__(self):
        self.units = 'm'
        self.pi    = 0.0

class MeshData:
    def __init__(self):
        self.z   = None  # list
        self.r   = None
        self.rcz = None
        self.rcr = None

class SourceCoordinateData:
    def __init__(self):
        self.z       = None  # list
        self.r       = None
        self.il      = 0
        self.jl      = 0
        self.ip      = 0
        self.jp      = 0
        self.jcolumn = 0
        self.irow    = 0
        self.mp      = None  # list
        self.np      = None

class PlotParameters:
    def __init__(self):
        self.width  = 0.0
        self.height = 0.0
        self.zcen   = 0.0
        self.rcen   = 0.0
        self.scale  = 0.0
        self.zmin   = 0.0
        self.zmax   = 0.0
        self.rmin   = 0.0
        self.rmax   = 0.0
        self.igt    = 0
        self.ihp    = 0
        self.ips    = 0
        self.imesh  = 0
        self.jae    = [0] * (MMAX + 1)
        self.jbe    = [0] * (MMAX + 1)
        self.iae    = [0] * (MMAX + 1)
        self.ibe    = [0] * (MMAX + 1)
        self.jad    = [0] * (MMAX + 1)
        self.jbd    = [0] * (MMAX + 1)
        self.iad    = [0] * (MMAX + 1)
        self.ibd    = [0] * (MMAX + 1)

class PlotBoundaryParameters:
    def __init__(self):
        self.ya = 0.0
        self.yb = 0.0

# ===========================================================================
# Global instances
# ===========================================================================

arrd  = ArrayDimensions()
title = TitleData()
param = ParametersData()
mesh  = MeshData()
coor  = SourceCoordinateData()
plot  = PlotParameters()
boun  = PlotBoundaryParameters()

dat_file = None  # global file handle

# ===========================================================================
# Helper: new_vector / delete_vector
# (In Python we use plain lists; index offset handled by a wrapper.)
# ===========================================================================

def new_double_vector(nl, nh):
    """Return a list of floats indexed nl..nh (size nh-nl+1)."""
    size = nh - nl + 1
    if size <= 0:
        error_message("new_double_vector: invalid size")
    return [0.0] * size, nl  # (data, offset)

def new_int_vector(nl, nh):
    """Return a list of ints indexed nl..nh."""
    size = nh - nl + 1
    if size <= 0:
        error_message("new_int_vector: invalid size")
    return [0] * size, nl  # (data, offset)

class Vector:
    """
    Simple 1-D array wrapper that supports arbitrary base index,
    mimicking C-style  p-nl  pointer arithmetic.
    """
    def __init__(self, nl, nh, dtype=float):
        self._nl   = nl
        self._data = [dtype(0)] * (nh - nl + 1)

    def __getitem__(self, idx):
        return self._data[idx - self._nl]

    def __setitem__(self, idx, val):
        self._data[idx - self._nl] = val

    def __len__(self):
        return len(self._data)

# ===========================================================================
# Utility functions
# ===========================================================================

def error_message(s):
    print(f"\nError - {s}\n")
    sys.exit(1)


def display_heading():
    print("\n")
    print("     ******************************************************************")
    print("     *                                                                *")
    print("     *                          SOURCE V1.5                           *")
    print("     *                                                                *")
    print("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    print("     *                                                                *")
    print("     * Copyright (C) Munro's Electron Beam Software Ltd February 1999 *")
    print("     *                                                                *")
    print("     ******************************************************************")
    print("\n")
    print("         Program SOURCEM   For Plotting Finite Element Mesh Layout")
    print("         ---------------   ---------------------------------------")
    print("                           of Electron or Ion Sources")
    print("                           --------------------------")
    print("\n")


def open_data_files(argv):
    global dat_file

    if len(argv) > 1:
        title.root = argv[1]
    else:
        title.root = input("\nEnter Root Filename:   ").strip()

    print("\nOpening files:")
    dat_file = open_one_file(title.root, "dat", "r")

    # set the default title as root filename
    title.title = title.root


def open_one_file(root, extension, mode):
    filename = f"{root}.{extension}"
    io_str   = " input" if mode == 'r' else "output"

    try:
        fp = open(filename, mode)
        print(f"     {filename}    ({io_str:>6})")
        return fp
    except IOError:
        print(f"\n***** Error - can't open {io_str} file:  {filename}")
        sys.exit(1)


# ===========================================================================
# Keywords
# ===========================================================================

def set_keywords():
    kw = title.keywords
    kw[1]  = "title"
    kw[2]  = "units"
    kw[3]  = "unit"
    kw[4]  = "rotational symmetry"
    kw[5]  = "planar symmetry"
    kw[6]  = "with axis"
    kw[7]  = "without axis"
    kw[8]  = "electrostatic lens"
    kw[9]  = "cathode"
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


def reset_ctest(ctest0):
    """Return cleaned / lower-cased line (comments removed, leading spaces stripped)."""
    # remove everything after '//'
    idx = ctest0.find('//')
    if idx != -1:
        ctest0 = ctest0[:idx]

    # strip leading whitespace and convert to lower case
    return ctest0.lstrip().lower()


def check_keywords(ctest, it1, it2):
    for i in range(it1, it2 + 1):
        kw = title.keywords[i]
        if ctest.startswith(kw):
            return i
    return 0


def check_spelling_of_keywords():
    dat_file.seek(0)
    icheck = 0
    for line_number, raw_line in enumerate(dat_file, start=1):
        ctest = reset_ctest(raw_line.rstrip('\r\n'))
        icheck = check_keywords(ctest, 1, 47)

        if len(ctest) == 0:
            continue

        if icheck == 0:
            print(f"\nWrong spelling of Keyword at Line {line_number} in .dat file")
            sys.exit(1)
        elif icheck == 47:
            break

    if icheck != 47:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.seek(0)


# ===========================================================================
# Array dimensions
# ===========================================================================

def set_array_dimensions():
    ifound = find_line(dat_file, "mesh")
    if ifound == 0:
        error_message("Keyword <<Mesh>> has not been specified")

    # read jmax (last value on first data line after "mesh")
    values = read_line(dat_file)
    if not values:
        error_message("No data after MESH keyword")
    arrd.jmax = int(values[-1])

    # read imax (first value of subsequent data lines; keep last non-empty)
    while True:
        values = read_line(dat_file)
        if not values:
            break
        arrd.imax = int(values[0])

    dat_file.seek(0)

    arrd.imm  = 2 * arrd.imax - 1
    arrd.jmm  = 2 * arrd.jmax - 1
    arrd.ijm  = arrd.imax * arrd.jmax
    arrd.ijmm = arrd.imm  * arrd.jmm


# ===========================================================================
# File helpers
# ===========================================================================

def find_line(fp, key_word):
    """
    Rewind fp and search for a line whose leading text (lower-cased) starts
    with key_word.  Returns the 1-based line number if found, else 0.
    The file position is left JUST AFTER the matching line so the caller
    can immediately read the next lines.
    """
    if len(key_word) > 30:
        error_message("key word too long")

    fp.seek(0)
    for line_number, raw_line in enumerate(fp, start=1):
        stripped = raw_line.lstrip().lower()
        if stripped.startswith(key_word):
            return line_number
    return 0


def read_line(fp):
    """
    Read the next text line from fp and return a list of floats.
    Returns an empty list for a blank / non-numeric line.
    """
    raw = fp.readline()
    if raw == '':
        return []          # EOF

    # remove comment
    idx = raw.find('//')
    if idx != -1:
        raw = raw[:idx]

    try:
        values = [float(tok) for tok in raw.split()]
    except ValueError:
        values = []

    return values


# ===========================================================================
# Memory allocation  (Python: just create Vector objects)
# ===========================================================================

def allocate_memory():
    print("\nAllocating memory for arrays")

    mesh.z   = Vector(0, arrd.ijm + 1)
    mesh.r   = Vector(0, arrd.ijm + 1)
    mesh.rcz = Vector(0, arrd.ijm + 1)
    mesh.rcr = Vector(0, arrd.ijm + 1)

    coor.z  = Vector(0, arrd.ijmm + 1)
    coor.r  = Vector(0, arrd.ijmm + 1)
    coor.mp = Vector(0, arrd.jmax + 1, dtype=int)
    coor.np = Vector(0, arrd.imax + 1, dtype=int)


# ===========================================================================
# Title / Units
# ===========================================================================

def read_title():
    dat_file.seek(0)
    ifound = find_line(dat_file, "title")
    if ifound:
        # the matching line was already consumed by find_line – we need to
        # re-read it.  Back up and re-scan.
        dat_file.seek(0)
        for raw_line in dat_file:
            stripped = raw_line.lstrip().lower()
            if stripped.startswith("title"):
                # extract text after "title"
                pos = raw_line.lower().find("title") + len("title")
                rest = raw_line[pos:].strip().rstrip('\r\n')
                title.title = rest if rest else title.root
                break


def read_units():
    param.units = 'm'

    dat_file.seek(0)
    ifound = find_line(dat_file, "units")
    if not ifound:
        dat_file.seek(0)
        ifound = find_line(dat_file, "unit")

    if ifound:
        dat_file.seek(0)
        for raw_line in dat_file:
            sl = raw_line.lstrip().lower()
            if sl.startswith("units") or sl.startswith("unit"):
                # get text after the keyword
                kw = "units" if sl.startswith("units") else "unit"
                pos = raw_line.lower().find(kw) + len(kw)
                term = raw_line[pos:].strip().lower()
                if term.startswith("mm"):
                    param.units = 'm'
                elif term.startswith("micron"):
                    param.units = 'u'
                else:
                    error_message("UNITS can only be specified as mm or microns")
                break


# ===========================================================================
# Mesh data
# ===========================================================================

def read_mesh_data():
    m = Vector(0, arrd.jmax + 1, dtype=int)
    n = Vector(0, arrd.imax + 1, dtype=int)

    ifound = find_line(dat_file, "mesh")
    if not ifound:
        error_message("cannot find MESH as the beginning of FE mesh tables")

    # read z coordinates
    mcolumn, mrow = read_one_table_data(mesh.z, coor.mp, coor.np)

    # read r coordinates
    ncolumn, nrow = read_one_table_data(mesh.r, m, n)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow)

    # read rcz
    ncolumn, nrow = read_one_table_data(mesh.rcz, m, n)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow)

    # read rcr
    ncolumn, nrow = read_one_table_data(mesh.rcr, m, n)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow)

    coor.jcolumn = ncolumn
    coor.irow    = nrow

    # check and reset z/r near the axis when rcz != 0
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
                mesh.z[iaxis - 1] = (zc0 + math.sqrt(rc * rc - mesh.r[iaxis - 1] ** 2)
                                     * signrc)

    # number of finite elements
    coor.il = n[nrow]    - 1
    coor.jl = m[ncolumn] - 1

    if coor.il > arrd.imax:
        error_message("Too many mesh lines in r direction")
    if coor.jl > arrd.jmax:
        error_message("Too many mesh lines in z direction")

    # number of mesh points
    coor.ip = 2 * coor.il + 1
    coor.jp = 2 * coor.jl + 1

    # set z and r coordinates for each principal block
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_z_and_r_coordinates(coor.mp, coor.np, i, j, nrow)

    # compact coordinate values
    compact_coordinate_values(coor.z, coor.ip, coor.jp)
    compact_coordinate_values(coor.r, coor.ip, coor.jp)

    # set r at the axis exactly to zero
    ipjp = coor.ip * coor.jp
    i = coor.ip
    while i <= ipjp:
        coor.r[i] = 0.0
        i += coor.ip


def read_one_table_data(aux, m, n):
    """
    Read one table of mesh data from dat_file.
    Returns (ncolumn, nrow).
    """
    values = read_line(dat_file)

    if len(values) < 2:
        error_message("Too few principal mesh lines in z direction")
    if len(values) > arrd.jmax:
        error_message("Too many principal mesh lines in z direction")

    ncolumn = len(values)
    for j in range(1, ncolumn + 1):
        m[j] = int(values[j - 1])

    nrow = 0
    while True:
        values = read_line(dat_file)
        if not values:
            break

        if len(values) != ncolumn + 1:
            error_message("Wrong number of coordinates in data table")

        nrow += 1
        if nrow > arrd.imax:
            error_message("Too many rows of coordinates in data table")

        n[nrow] = int(values[0])

        scale = 1.e-6 if param.units == 'u' else 1.e-3
        for j in range(1, ncolumn + 1):
            aux[(j - 1) * arrd.imax + nrow] = scale * values[j]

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


# ===========================================================================
# Coordinate calculation
# ===========================================================================

def set_z_and_r_coordinates(m, n, i, j, nrow):
    ia  = 2 * n[i - 1] - 1
    ib  = 2 * n[i]     - 1
    ja  = 2 * m[j - 1] - 1
    jb  = 2 * m[j]     - 1

    iaxis = (j - 2) * arrd.imax + nrow
    rc1   = mesh.rcz[iaxis - 1]
    rc2   = mesh.rcz[arrd.imax + iaxis - 1]
    fjba  = 1.0 / float(jb - ja)
    ax    = 0.0
    if rc1 > 0.0 and rc2 > 0.0:
        z10 = mesh.z[iaxis]              - rc1
        z20 = mesh.z[arrd.imax + iaxis]  - rc2
        if abs(z10 - z20) < 0.001 * rc2:
            ax = (rc2 / rc1) ** fjba

    iaa = (j - 2) * arrd.imax + i - 1
    iba = (j - 2) * arrd.imax + i
    iab = (j - 1) * arrd.imax + i - 1
    ibb = (j - 1) * arrd.imax + i

    zaa = mesh.z[iaa];  zba = mesh.z[iba]
    zab = mesh.z[iab];  zbb = mesh.z[ibb]
    raa = mesh.r[iaa];  rba = mesh.r[iba]
    rab = mesh.r[iab];  rbb = mesh.r[ibb]

    rcl = mesh.rcz[iaa]
    rcr = mesh.rcz[iab]
    rct = mesh.rcr[iaa]
    rcb = mesh.rcr[iba]

    set_mesh_point_coordinates(
        coor.z, coor.r,
        zba, rba, zaa, raa, zbb, rbb, zab, rab,
        rcl, rcr, rct, rcb, rc1, rc2, ax,
        ja, jb, ia, ib
    )


def set_mesh_point_coordinates(z, r,
                                za, ra, zb, rb, zc, rc, zd, rd,
                                rcl, rcr, rct, rcb, rc1, rc2, ax,
                                ja, jb, ia, ib):
    fjba = float(jb - ja)
    fiba = float(ib - ia)
    rc21 = rc2 - rc1

    p1x0, p1y0 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 0.0, -1.0)
    p1x1, p1y1 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 1.0, -1.0)
    p3x0, p3y0 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 0.0, -1.0)
    p3x1, p3y1 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 1.0, -1.0)

    for j in range(ja, jb + 1):
        if ax == 0.0:
            u = float(j - ja) / fjba
        else:
            jja = j - ja
            if jja % 2 == 0:
                rx = rc1 * (ax ** jja)
            else:
                rx = 0.5 * rc1 * (ax ** (jja - 1) + ax ** (jja + 1))
            u = (rx - rc1) / rc21

        p1x, p1y = straight_line_or_circle_arc(za, ra, zc, rc, rcb, u, -1.0)
        p3x, p3y = straight_line_or_circle_arc(zb, rb, zd, rd, rct, u, -1.0)

        for i in range(ia, ib + 1):
            v = 1.0 - float(i - ia) / fiba
            p2x, p2y = straight_line_or_circle_arc(za, ra, zb, rb, rcl, v,  1.0)
            p4x, p4y = straight_line_or_circle_arc(zc, rc, zd, rd, rcr, v,  1.0)

            idx = (j - 1) * arrd.imm + i
            z[idx] = ((1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                      - (1.0 - u) * (1.0 - v) * p1x0
                      - u * (1.0 - v) * p1x1
                      - (1.0 - u) * v * p3x0
                      - u * v * p3x1)
            r[idx] = ((1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                      - (1.0 - u) * (1.0 - v) * p1y0
                      - u * (1.0 - v) * p1y1
                      - (1.0 - u) * v * p3y0
                      - u * v * p3y1)


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    param.pi = 4.0 * math.atan(1.0)

    if rc == 0.0:
        px = x1 + (x2 - x1) * t
        py = y1 + (y2 - y1) * t
    else:
        signrc = 1.0 if rc > 0.0 else -1.0
        xm = 0.5 * (x1 + x2)
        ym = 0.5 * (y1 + y2)
        dx = x2 - x1
        dy = y2 - y1
        ds = math.sqrt(dx * dx + dy * dy)
        s0 = rc * rc - 0.25 * ds * ds
        if s0 < 0.0:
            error_message("Radius of curvature too small")
        s0 = math.sqrt(s0)
        xc = xm - signrc * slt * s0 * dy / ds
        yc = ym + signrc * slt * s0 * dx / ds

        theta1 = arctan2(y1 - yc, x1 - xc)
        theta2 = arctan2(y2 - yc, x2 - xc)

        if abs(theta2 - theta1) > 1.01 * param.pi:
            if theta1 < 0.0:
                theta1 += 2.0 * param.pi
            if theta2 < 0.0:
                theta2 += 2.0 * param.pi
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
        return 0.0
    if y == 0.0:
        return 0.0 if x > 0.0 else param.pi
    return math.atan2(y, x)


def compact_coordinate_values(z, ip, jp):
    """Compact values from z[imm*jmm] into z[ip*jp]."""
    k = 0
    for j in range(1, jp + 1):
        l = (j - 1) * arrd.imm
        for i in range(1, ip + 1):
            k += 1
            l += 1
            z[k] = z[l]


# ===========================================================================
# Plot layout  (graphics stubs – replace with matplotlib or similar)
# ===========================================================================

def plot_mesh_layout():
    read_plot_data()
    initialise_graphics()
    plot_finite_element_mesh()
    plot_electrodes_and_dielectrics()
    write_scale_value()
    write_title_plot()
    # emfin() equivalent – finalise graphics
    finalise_graphics()


def read_plot_data():
    zc, rc, scale0 = set_recommended_value()

    if param.units == 'u':
        print("\nEnter z-coordinate of centre of plot (in microns):")
        plot.zcen = 1.e-6 * get_double(1.e6 * zc)
        print("\nEnter r-coordinate of centre of plot (in microns):")
        plot.rcen = 1.e-6 * get_double(1.e6 * rc)
    else:
        print("\nEnter z-coordinate of centre of plot (in mm):")
        plot.zcen = 1.e-3 * get_double(1.e3 * zc)
        print("\nEnter r-coordinate of centre of plot (in mm):")
        plot.rcen = 1.e-3 * get_double(1.e3 * rc)

    print("\nEnter plot scale:")
    plot.scale = get_double(scale0)

    print("\nEnter F for plotting fine mesh, C for plotting coarse mesh:")
    while True:
        key = read_key('f')
        if key == 'f':
            plot.imesh = 1
            break
        if key == 'c':
            plot.imesh = 2
            break

    print("\nDo you require screen output ? (y/n)")
    while True:
        key = read_key('y')
        if key == 'y':
            plot.igt = 1
            break
        if key == 'n':
            plot.igt = 0
            break

    print("\nDo you require plotter output ? (h = HPGL, p = PostScript or n = None)")
    while True:
        plot.ihp = 0
        plot.ips = 0
        key = read_key('n')
        if key in ('y', 'h'):
            plot.ihp = 1
            break
        if key == 'p':
            plot.ips = 1
            break
        if key == 'n':
            break


def set_recommended_value():
    zmin = coor.z[1]
    zmax = coor.z[1]
    rmin = coor.r[1]
    rmax = coor.r[1]

    for i in range(1, coor.ip * coor.jp + 1):
        zmin = min(zmin, coor.z[i])
        zmax = max(zmax, coor.z[i])
        rmin = min(rmin, coor.r[i])
        rmax = max(rmax, coor.r[i])

    zc = 0.5 * (zmin + zmax)
    rc = 0.5 * (rmin + rmax)

    width  = 0.24
    height = 0.18
    zscale = 0.8 * width  / (zmax - zmin) if (zmax - zmin) != 0 else 1.0
    rscale = 0.8 * height / (rmax - rmin) if (rmax - rmin) != 0 else 1.0
    scale  = min(zscale, rscale)
    round_scale_val = round_scale(scale)

    return zc, rc, round_scale_val


def round_scale(scale):
    test = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0,
            5.0, 6.0, 7.0, 8.0, 9.0, 10.0]

    scale = abs(scale)
    c = scale

    while c > 10.0:
        c /= 10.0
    while c < 1.0:
        c *= 10.0

    i = 0
    while i < len(test) - 1 and c > test[i + 1]:
        i += 1

    factor = test[i] / c
    return scale * factor


# ---------------------------------------------------------------------------
# Graphics stubs  (implement with matplotlib / cairo as needed)
# ---------------------------------------------------------------------------

def initialise_graphics():
    """Initialise the graphics window (stub)."""
    plot.width  = 0.24   # metres
    plot.height = 0.18

    wscale    = plot.width  / plot.scale
    hscale    = plot.height / plot.scale
    plot.zmin = plot.zcen - 0.5 * wscale
    plot.zmax = plot.zcen + 0.5 * wscale
    plot.rmin = plot.rcen - 0.5 * hscale
    plot.rmax = plot.rcen + 0.5 * hscale

    boun.ya = plot.rmin + 0.075 * hscale
    boun.yb = plot.rmax - 0.075 * hscale

    print(f"\n[Graphics] Window: z=[{plot.zmin:.4f}, {plot.zmax:.4f}]  "
          f"r=[{plot.rmin:.4f}, {plot.rmax:.4f}]")


def finalise_graphics():
    print("\n[Graphics] Plot complete.")


def plot_box(xmin, xmax, ymin, ymax):
    print(f"[Graphics] Box: ({xmin:.4f},{ymin:.4f}) -> ({xmax:.4f},{ymax:.4f})")


def plot_finite_element_mesh():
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
    kmax = max(arrd.imm, arrd.jmm)
    x = Vector(0, kmax + 1)
    y = Vector(0, kmax + 1)

    for j in range(ja, jb + 1):
        m = (j - 1) * coor.ip
        for i in range(ia, ib + 1):
            x[i] = coor.z[m + i]
            y[i] = coor.r[m + i]
        plot_line(x, y, ia, ib)

    for i in range(ia, ib + 1):
        for j in range(ja, jb + 1):
            m = (j - 1) * coor.ip + i
            x[j] = coor.z[m]
            y[j] = coor.r[m]
        plot_line(x, y, ja, jb)


def plot_line(x, y, n1, n2):
    # In a real implementation, use matplotlib or a graphics library here.
    # For now, just a stub.
    pass


def plot_electrodes_and_dielectrics():
    ne = 0
    nd = 0

    while True:
        values = read_line(dat_file)
        if not values:
            break
        ne += 1
        ja, jb, ia, ib = int(values[0]), int(values[1]), int(values[2]), int(values[3])
        if ne <= MMAX:
            plot.jae[ne] = ja + ja - 1
            plot.jbe[ne] = jb + jb - 1
            plot.iae[ne] = ia + ia - 1
            plot.ibe[ne] = ib + ib - 1
        else:
            error_message("Too many electrode blocks")

    while True:
        values = read_line(dat_file)
        if not values:
            break
        nd += 1
        ja, jb, ia, ib = int(values[0]), int(values[1]), int(values[2]), int(values[3])
        if nd <= MMAX:
            plot.jad[nd] = ja + ja - 1
            plot.jbd[nd] = jb + jb - 1
            plot.iad[nd] = ia + ia - 1
            plot.ibd[nd] = ib + ib - 1
        else:
            error_message("Too many dielectric blocks")

    # plot dielectrics
    for n in range(1, nd + 1):
        plot_mesh_lines(plot.jad[n], plot.jad[n], plot.iad[n], plot.ibd[n])
        plot_mesh_lines(plot.jad[n], plot.jbd[n], plot.ibd[n], plot.ibd[n])
        plot_mesh_lines(plot.jbd[n], plot.jbd[n], plot.iad[n], plot.ibd[n])
        plot_mesh_lines(plot.jad[n], plot.jbd[n], plot.iad[n], plot.iad[n])

    # plot electrodes
    for n in range(1, ne + 1):
        plot_mesh_lines(plot.jae[n], plot.jae[n], plot.iae[n], plot.ibe[n])
        plot_mesh_lines(plot.jae[n], plot.jbe[n], plot.ibe[n], plot.ibe[n])
        plot_mesh_lines(plot.jbe[n], plot.jbe[n], plot.iae[n], plot.ibe[n])
        plot_mesh_lines(plot.jae[n], plot.jbe[n], plot.iae[n], plot.iae[n])


def write_scale_value():
    swidth  = 0.2
    svalue0 = 1000.0 * swidth * plot.width / plot.scale
    svalue  = real_close_to_a_factor_of_integer(svalue0)
    swidth  = svalue * plot.scale / (1000.0 * plot.width)

    wscale = plot.width  / plot.scale
    hscale = plot.height / plot.scale
    x1 = plot.zcen + 0.5 * swidth * wscale
    x2 = plot.zcen - 0.5 * swidth * wscale
    y1 = plot.rmin + 0.01 * hscale
    y2 = plot.rmin + 0.03 * hscale

    if param.units == 'u':
        svalue_disp = 1.e6 * swidth * plot.width / plot.scale
        c = f"{svalue_disp:8.3f} um"
    else:
        svalue_disp = 1.e3 * swidth * plot.width / plot.scale
        c = f"{svalue_disp:8.3f} mm"

    print(f"\n[Scale] {c}")


def real_close_to_a_factor_of_integer(x):
    x0 = x
    s  = 1.0

    while True:
        if 1.0 <= x0 <= 10.0:
            break
        if x0 < 1.0:
            x0 *= 10.0
            s  *= 0.1
        elif x0 > 10.0:
            x0 *= 0.1
            s  *= 10.0

    lx = int(x0)
    xl = float(lx)

    if x0 <= xl + 0.25:
        value = xl * s
    elif x0 < xl + 0.75:
        value = (xl + 0.5) * s
    else:
        value = (xl + 1.0) * s

    return value


def write_title_plot():
    print(f"\n[Title] {title.title}")


# ===========================================================================
# Interactive input helpers
# ===========================================================================

def read_key(old_value):
    try:
        line = input(f"Enter a letter or press ENTER to accept {old_value}:  ").strip()
    except EOFError:
        return old_value

    if line:
        return line[0].lower()
    return old_value


def get_double(old_value):
    attempts = 0
    while True:
        try:
            line = input(
                f"Enter a number or press ENTER to accept {old_value}:  "
            ).strip()
        except EOFError:
            return old_value

        if not line:
            return old_value

        try:
            return float(line)
        except ValueError:
            attempts += 1
            if attempts > 4:
                print("\n\nERROR: expecting a double number as input, try again\n")
                attempts = 0


# ===========================================================================
# Main
# ===========================================================================

def main():
    display_heading()
    open_data_files(sys.argv)
    set_keywords()
    check_spelling_of_keywords()
    set_array_dimensions()
    allocate_memory()
    read_title()
    read_units()
    read_mesh_data()
    plot_mesh_layout()


if __name__ == "__main__":
    main()
