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
*                                                     *
*                    February 1999                    *
*                                                     *
*******************************************************

======================================================================

                          Program SOURCEM

 For plotting the finite element mesh layout of electron or ion source

======================================================================

Python conversion of the original C code.
"""

import sys
import math
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

# =============================================================================
# Global Constants
# =============================================================================

MMAX = 100  # maximum permitted number of electrode blocks

# Color constants (for plotting)
BLACK = 'black'
CYAN = 'cyan'
THICK_RED = 'thick_red'
THICK_BLACK = 'thick_black'

# =============================================================================
# Global Data Classes (replacing C structs)
# =============================================================================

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
        self.title = ""
        self.root = ""
        self.keywords = [""] * 48

class ParametersData:
    def __init__(self):
        self.units = 'm'
        self.pi = math.pi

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

# =============================================================================
# Global Instances
# =============================================================================

arrd = ArrayDimensions()
title = TitleData()
param = ParametersData()
mesh = MeshData()
coor = SourceCoordinateData()
plot_params = PlotParameters()
boun = PlotBoundaryParameters()

dat_file = None

# Matplotlib figure and axis (replacing the custom graphics library)
fig = None
ax = None
current_pen_color = BLACK
current_pen_width = 1.0
current_pos = [0.0, 0.0]
line_batches = {}  # (색상, 선굵기)별로 선분들을 모아둘 바구니

# =============================================================================
# Graphics Replacement Functions (replacing em* functions from plot.h)
# =============================================================================

def eminit(igt, ihp, ips):
    """Initialize graphics. Returns (width, height)."""
    global fig, ax, line_batches
    line_batches.clear()  # 새 그림 시작 전 바구니 비우기
    width = 0.24
    height = 0.18
    fig, ax = plt.subplots(1, 1, figsize=(12, 9))
    ax.set_aspect('equal')
    return width, height

def emfin():
    """모아둔 모든 선분을 색상/굵기별로 한 번씩만 고속 렌더링하고 창을 띄웁니다."""
    global fig, ax, line_batches
    if ax is not None:
        for (color, lw), segments in line_batches.items():
            # 수만 개의 선분(segments)을 단 1개의 LineCollection 객체로 묶어서 추가
            lc = LineCollection(segments, colors=color, linewidths=lw)
            ax.add_collection(lc)
        line_batches.clear()

    if fig is not None:
        plt.tight_layout()
        plt.show()


def emwind(zmin, zmax, rmin, rmax):
    """Set the plotting window."""
    global ax
    if ax is not None:
        ax.set_xlim(zmin, zmax)
        ax.set_ylim(rmin, rmax)

def empen(color, linewidth=1.0):
    """Set the current pen color and width."""
    global current_pen_color, current_pen_width
    if color == THICK_RED:
        current_pen_color = 'red'
        current_pen_width = 2.0
    elif color == THICK_BLACK:
        current_pen_color = 'black'
        current_pen_width = 2.0
    else:
        current_pen_color = color
        current_pen_width = linewidth

def emmove(x, y):
    """Move current position without drawing."""
    global current_pos
    current_pos = [x, y]

def emdraw(x, y):
    """선분을 바로 그리지 않고 색상/굵기별 바구니(line_batches)에 좌표만 저장합니다."""
    global current_pos, line_batches
    key = (current_pen_color, current_pen_width)  # 예: ('cyan', 1.0)
    if key not in line_batches:
        line_batches[key] = []

    # [시작점(z1, r1), 끝점(z2, r2)] 형태로 리스트에 추가
    line_batches[key].append([(current_pos[0], current_pos[1]), (x, y)])

    # 펜의 현재 위치를 끝점으로 이동
    current_pos = [x, y]


def emtext(icol, irow, text):
    """Write text on the plot."""
    global ax, plot_params
    if ax is not None:
        # Map icol and irow to approximate plot coordinates
        wscale = plot_params.width / plot_params.scale if plot_params.scale != 0 else 1
        hscale = plot_params.height / plot_params.scale if plot_params.scale != 0 else 1
        x = plot_params.zcen + (icol - 41) * wscale / 80.0
        y = plot_params.rmin + irow * hscale / 40.0
        ax.text(x, y, text.strip(), fontsize=10, ha='center', va='bottom',
                color=current_pen_color)

# =============================================================================
# Utility Functions
# =============================================================================

def error_message(s):
    """Print an error message and terminate the program."""
    print(f"\nError - {s}")
    sys.exit(1)


def read_line_from_file(fp):
    """
    Read the next line of data from file.
    Returns a list of float values (1-indexed compatible: index 0 is unused).
    Returns (nvalues, values) where values[1..nvalues] hold the data.
    """
    line = fp.readline()
    if not line:
        return 0, [0.0]

    # Remove comments (// style)
    idx = line.find('//')
    if idx != -1:
        line = line[:idx]

    parts = line.split()
    values = [0.0]  # index 0 placeholder for 1-based indexing
    for part in parts:
        try:
            values.append(float(part))
        except ValueError:
            break

    nvalues = len(values) - 1
    return nvalues, values


def find_line_in_file(fp, key_word):
    """
    Find a line starting with key_word in the file.
    Returns (line_number, line_text, it) or (0, '', 0) if not found.
    """
    fp.seek(0)
    line_number = 0
    length = len(key_word)

    for raw_line in fp:
        line_number += 1
        stripped = raw_line.lstrip()
        if stripped[:length].lower() == key_word:
            ispace = len(raw_line) - len(stripped)
            it = length + ispace
            return line_number, raw_line, it

    return 0, '', 0


def arctan2(y, x):
    """Safe atan2."""
    if y == 0.0 and x == 0.0:
        return 0.0
    elif y == 0.0:
        return 0.0 if x > 0.0 else math.pi
    else:
        return math.atan2(y, x)


def round_scale(scale):
    """Round scale to a nice value."""
    scale = abs(scale)
    test = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0,
            6.0, 7.0, 8.0, 9.0, 10.0]

    c = scale
    while c > 10.0:
        c /= 10.0
    while c < 1.0:
        c *= 10.0

    i = 0
    while i + 1 < len(test) and c > test[i + 1]:
        i += 1

    factor = test[i] / c
    return scale * factor


# [수정 후] 0 이하 입력 방어 코드 추가
def real_close_to_a_factor_of_integer(x):
    """Set a real value which is close to a factor of an integer."""
    if x <= 0.0:
        return 1.0
    x0 = abs(x)
    s = 1.0

    while True:
        if 1.0 <= x0 <= 10.0:
            break
        if x0 < 1.0:
            x0 *= 10.0
            s *= 0.1
        if x0 > 10.0:
            x0 *= 0.1
            s *= 10.0

    lx = int(x0)
    xl = float(lx)

    if x0 <= xl + 0.25:
        value = xl * s
    elif x0 < xl + 0.75:
        value = (xl + 0.5) * s
    else:
        value = (xl + 1.0) * s

    return value


def read_key(old_value):
    """Read a key from the keyboard, return lowercase character."""
    prompt = f"Enter a letter or press ENTER to accept {chr(old_value)}:  "
    line = input(prompt).strip()
    if line:
        return ord(line[0].lower())
    return old_value


def get_double(old_value):
    """Get a double number from the keyboard."""
    i = 0
    while True:
        line = input(f"Enter a number or press ENTER to accept {old_value}:  ").strip()
        if not line:
            return old_value
        try:
            return float(line)
        except ValueError:
            i += 1
            if i > 4:
                print("\n\nERROR: expecting a double number as input, try again\n")
                i = 0


# =============================================================================
# Display Heading
# =============================================================================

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


# =============================================================================
# File Operations
# =============================================================================

def open_one_file(root, extension, mode):
    """Open one file and return the file pointer."""
    filename = f"{root}.{extension}"
    io_str = " input" if mode == 'r' else "output"

    try:
        fp = open(filename, mode)
        print(f"     {filename}    ({io_str})")
        return fp
    except IOError:
        print(f"\n***** Error - can't open {io_str} file:  {filename}")
        sys.exit(1)


def open_data_files(argv):
    global dat_file

    if len(argv) > 1:
        title.root = argv[1]
    else:
        title.root = input("\nEnter Root Filename:   ").strip()

    print("\nOpening files:")
    dat_file = open_one_file(title.root, "dat", "r")

    # set default title as root filename
    title.title = title.root


# =============================================================================
# Keywords
# =============================================================================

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
    """Remove comments (//) and leading spaces, convert to lowercase."""
    # Remove // comments
    idx = ctest0.find('//')
    if idx != -1:
        ctest0 = ctest0[:idx]

    return ctest0.lstrip().lower()


def check_keywords(ctest, it1, it2):
    """Check if ctest starts with any keyword from it1 to it2. Return index or 0."""
    for i in range(it1, it2 + 1):
        kw = title.keywords[i]
        if ctest.startswith(kw):
            return i
    return 0


def check_spelling_of_keywords():
    global dat_file

    dat_file.seek(0)
    line_num = 0
    icheck = 0

    for raw_line in dat_file:
        line_num += 1
        ctest = reset_ctest(raw_line)

        if len(ctest.strip()) == 0:
            continue

        icheck = check_keywords(ctest, 1, 47)

        if icheck == 0:
            print(f"\nWrong spelling of Keyword at Line {line_num} in .dat file")
            sys.exit(1)
        elif icheck == 47:
            break

    if icheck != 47:
        error_message("Keyword MESH has not been specified in .dat file")

    dat_file.seek(0)


# =============================================================================
# Array Dimensions
# =============================================================================

def set_array_dimensions():
    global dat_file

    ifound, line, it = find_line_in_file(dat_file, "mesh")
    if ifound == 0:
        error_message("Keyword <<Mesh>> has not been specified")

    # read maximum mesh line number jmax in z direction
    nvalues, values = read_line_from_file(dat_file)
    arrd.jmax = int(values[nvalues])

    # read maximum mesh line number imax in r direction
    while True:
        nvalues, values = read_line_from_file(dat_file)
        if nvalues == 0:
            break
        arrd.imax = int(values[1])

    dat_file.seek(0)

    # set relevant array dimensions
    arrd.imm = 2 * arrd.imax - 1
    arrd.jmm = 2 * arrd.jmax - 1
    arrd.ijm = arrd.imax * arrd.jmax
    arrd.ijmm = arrd.imm * arrd.jmm


# =============================================================================
# Memory Allocation (using dictionaries with 1-based indexing)
# =============================================================================

class IndexedArray:
    """
    A simple array class that supports arbitrary integer indexing,
    mimicking the C behavior of offset pointers.
    """
    def __init__(self, nl, nh):
        self.nl = nl
        self.nh = nh
        self.size = nh - nl + 1
        self.data = [0.0] * self.size

    def __getitem__(self, index):
        return self.data[index - self.nl]

    def __setitem__(self, index, value):
        self.data[index - self.nl] = value

    def __len__(self):
        return self.size


class IndexedIntArray:
    """Integer version of IndexedArray."""
    def __init__(self, nl, nh):
        self.nl = nl
        self.nh = nh
        self.size = nh - nl + 1
        self.data = [0] * self.size

    def __getitem__(self, index):
        return self.data[index - self.nl]

    def __setitem__(self, index, value):
        self.data[index - self.nl] = int(value)

    def __len__(self):
        return self.size


def allocate_memory():
    print("\nAllocating memory for arrays")

    mesh.z   = IndexedArray(0, arrd.ijm + 1)
    mesh.r   = IndexedArray(0, arrd.ijm + 1)
    mesh.rcz = IndexedArray(0, arrd.ijm + 1)
    mesh.rcr = IndexedArray(0, arrd.ijm + 1)

    coor.z  = IndexedArray(0, arrd.ijmm + 1)
    coor.r  = IndexedArray(0, arrd.ijmm + 1)
    coor.mp = IndexedIntArray(0, arrd.jmax + 1)
    coor.np = IndexedIntArray(0, arrd.imax + 1)


# =============================================================================
# Read Title
# =============================================================================

# [수정 후] 같은 줄 뒤쪽의 // 주석 자동 제거
def read_title():
    global dat_file

    ifound, line, it = find_line_in_file(dat_file, "title")

    if ifound:
        rest = line[it:]
        idx = rest.find('//')
        if idx != -1:
            rest = rest[:idx]
        title.title = rest.strip()


# =============================================================================
# Read Units
# =============================================================================

def read_units():
    global dat_file

    param.units = 'm'

    ifound, line, it = find_line_in_file(dat_file, "units")
    if ifound == 0:
        ifound, line, it = find_line_in_file(dat_file, "unit")

    if ifound:
        rest = line[it:].strip().lower()
        if rest.startswith("mm"):
            param.units = 'm'
        elif rest.startswith("micron"):
            param.units = 'u'
        else:
            error_message("UNITS can only be specified as mm or microns")


# =============================================================================
# Read Mesh Data
# =============================================================================

def read_one_table_data(aux, m_arr, n_arr, fp):
    """
    Read one table of mesh data.
    Returns (ncolumn, nrow).
    """
    # Read mesh line numbers in z direction
    nvalues, values = read_line_from_file(fp)

    if nvalues < 2:
        error_message("Too few principal mesh lines in z direction")
    if nvalues > arrd.jmax:
        error_message("Too many principal mesh lines in z direction")

    ncolumn = nvalues

    for j in range(1, ncolumn + 1):
        m_arr[j] = int(values[j])

    # Read rows
    nrow = 0

    while True:
        nvalues, values = read_line_from_file(fp)
        if nvalues == 0:
            break

        if nvalues != ncolumn + 1:
            error_message("Wrong number of coordinates in data table")

        nrow += 1
        if nrow > arrd.imax:
            error_message("Too many rows of coordinates in data table")

        n_arr[nrow] = int(values[1])

        for j in range(1, ncolumn + 1):
            if param.units == 'u':
                aux[(j - 1) * arrd.imax + nrow] = 1.0e-6 * values[j + 1]
            else:
                aux[(j - 1) * arrd.imax + nrow] = 1.0e-3 * values[j + 1]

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


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    """
    Set x and y values for either a straight line or a circle arc.
    Returns (px, py).
    """
    PI = math.pi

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

        if abs(theta2 - theta1) > 1.01 * PI:
            if theta1 < 0.0:
                theta1 += 2.0 * PI
            if theta2 < 0.0:
                theta2 += 2.0 * PI
        elif abs(theta2 - theta1) >= 0.99 * PI:
            if slt > 0.0:
                if rc > 0.0 and theta1 > 0.0:
                    theta1 -= 2.0 * PI
                if rc < 0.0 and theta1 < 0.0:
                    theta1 += 2.0 * PI
            if slt < 0.0:
                if rc > 0.0 and theta1 < 0.0:
                    theta1 += 2.0 * PI
                if rc < 0.0 and theta1 > 0.0:
                    theta1 -= 2.0 * PI

        theta = theta1 + (theta2 - theta1) * t
        px = xc + abs(rc) * math.cos(theta)
        py = yc + abs(rc) * math.sin(theta)

    return px, py


def set_mesh_point_coordinates(z, r, za, ra, zb, rb, zc, rc, zd, rd,
                                rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib):
    """
    Set z and r coordinates inside the block using Coons patch.
    a = lower-left, b = upper-left, c = lower-right, d = upper-right
    """
    fjba = float(jb - ja)
    fiba = float(ib - ia)

    # Coons patch function values at four vertices
    p1x0, p1y0 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 0.0, -1.0)
    p1x1, p1y1 = straight_line_or_circle_arc(za, ra, zc, rc, rcb, 1.0, -1.0)
    p3x0, p3y0 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 0.0, -1.0)
    p3x1, p3y1 = straight_line_or_circle_arc(zb, rb, zd, rd, rct, 1.0, -1.0)

    rc21 = rc2 - rc1

    for j in range(ja, jb + 1):
        if ax == 0.0:
            u = float(j - ja) / fjba
        else:
            jja = j - ja
            if jja == 2 * (jja // 2):
                rx = rc1 * (ax ** float(jja))
            else:
                rx = 0.5 * rc1 * (ax ** float(jja - 1) + ax ** float(jja + 1))
            u = (rx - rc1) / rc21

        p1x, p1y = straight_line_or_circle_arc(za, ra, zc, rc, rcb, u, -1.0)
        p3x, p3y = straight_line_or_circle_arc(zb, rb, zd, rd, rct, u, -1.0)

        for i in range(ia, ib + 1):
            v = 1.0 - float(i - ia) / fiba
            p2x, p2y = straight_line_or_circle_arc(za, ra, zb, rb, rcl, v, 1.0)
            p4x, p4y = straight_line_or_circle_arc(zc, rc, zd, rd, rcr, v, 1.0)

            idx = (j - 1) * arrd.imm + i
            z[idx] = ((1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                      - (1.0 - u) * (1.0 - v) * p1x0 - u * (1.0 - v) * p1x1
                      - (1.0 - u) * v * p3x0 - u * v * p3x1)
            r[idx] = ((1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                      - (1.0 - u) * (1.0 - v) * p1y0 - u * (1.0 - v) * p1y1
                      - (1.0 - u) * v * p3y0 - u * v * p3y1)


def compact_coordinate_values(z, ip, jp):
    """Compact coordinate values in array z[]."""
    k = 0
    for j in range(1, jp + 1):
        l = (j - 1) * arrd.imm
        for i in range(1, ip + 1):
            k += 1
            l += 1
            z[k] = z[l]


def set_z_and_r_coordinates(m, n, i, j, nrow):
    """Set z and r coordinates in the principal mesh block."""

    ia = 2 * n[i - 1] - 1
    ib = 2 * n[i] - 1
    ja = 2 * m[j - 1] - 1
    jb = 2 * m[j] - 1

    # Exponential interpolation factor
    iaxis = (j - 2) * arrd.imax + nrow
    rc1 = mesh.rcz[iaxis - 1]
    rc2 = mesh.rcz[arrd.imax + iaxis - 1]
    fjba = 1.0 / float(jb - ja)
    ax = 0.0
    if rc1 > 0.0 and rc2 > 0.0:
        z10 = mesh.z[iaxis] - rc1
        z20 = mesh.z[arrd.imax + iaxis] - rc2
        if abs(z10 - z20) < 0.001 * rc2:
            ax = (rc2 / rc1) ** fjba

    # Indices for four vertices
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

    rcl = mesh.rcz[iaa]
    rcr = mesh.rcz[iab]
    rct = mesh.rcr[iaa]
    rcb = mesh.rcr[iba]

    set_mesh_point_coordinates(coor.z, coor.r, zba, rba, zaa, raa,
                                zbb, rbb, zab, rab, rcl, rcr, rct, rcb,
                                rc1, rc2, ax, ja, jb, ia, ib)


def read_mesh_data():
    """Read the finite element mesh data from dat_file."""
    global dat_file

    m = IndexedIntArray(0, arrd.jmax + 1)
    n = IndexedIntArray(0, arrd.imax + 1)

    # Find "mesh" line
    ifound, line, it = find_line_in_file(dat_file, "mesh")
    if not ifound:
        error_message("cannot find MESH as the beginning of FE mesh tables")

    # Read z-coordinates
    mcolumn, mrow = read_one_table_data(mesh.z, coor.mp, coor.np, dat_file)

    # Read r-coordinates
    ncolumn, nrow = read_one_table_data(mesh.r, m, n, dat_file)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow)

    # Read radii of curvature in z
    nc, nr = read_one_table_data(mesh.rcz, m, n, dat_file)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, nc, nr)

    # Read radii of curvature in r
    nc, nr = read_one_table_data(mesh.rcr, m, n, dat_file)
    check_principal_mesh_numbers(coor.mp, coor.np, m, n, mcolumn, mrow, nc, nr)

    coor.jcolumn = ncolumn
    coor.irow = nrow

    #[수정 후] 첫 번째 비영(non-zero) 곡률에서 안전하게 zc0 초기화
    # Check and reset values near the axis when rcz near axis != 0
    zc0 = None
    for j in range(1, ncolumn + 1):
        iaxis = (j - 1) * arrd.imax + nrow
        rc_val = mesh.rcz[iaxis - 1]
        if rc_val != 0.0:
            if zc0 is None:
                zc0 = mesh.z[iaxis] - rc_val

            signrc = 1.0 if rc_val > 0.0 else -1.0

            zc = mesh.z[iaxis] - rc_val
            if abs(zc - zc0) < 0.05 * abs(rc_val):
                if mesh.r[iaxis - 1] > abs(rc_val):
                    mesh.r[iaxis - 1] = abs(rc_val)
                mesh.z[iaxis - 1] = (zc0 +
                    math.sqrt(rc_val * rc_val - mesh.r[iaxis - 1] ** 2) * signrc)

    # Set number of finite elements
    coor.il = n[nrow] - 1
    coor.jl = m[ncolumn] - 1

    if coor.il > arrd.imax:
        error_message("Too many mesh lines in r direction")
    if coor.jl > arrd.jmax:
        error_message("Too many mesh lines in z direction")

    coor.ip = 2 * coor.il + 1
    coor.jp = 2 * coor.jl + 1

    # Set z and r coordinates for each principal block
    for j in range(2, ncolumn + 1):
        for i in range(2, nrow + 1):
            set_z_and_r_coordinates(coor.mp, coor.np, i, j, nrow)

    # Compact coordinate values
    compact_coordinate_values(coor.z, coor.ip, coor.jp)
    compact_coordinate_values(coor.r, coor.ip, coor.jp)

    # Set r coordinates at the axis exactly to zero
    ipjp = coor.ip * coor.jp
    for i in range(coor.ip, ipjp + 1, coor.ip):
        coor.r[i] = 0.0


# =============================================================================
# Plot Functions
# =============================================================================

def set_recommended_value():
    """Set recommended centre coordinates and scale. Returns (zc, rc, scale0)."""
    total = coor.ip * coor.jp

    zmin = coor.z[1]
    zmax = coor.z[1]
    rmin = coor.r[1]
    rmax = coor.r[1]

    for i in range(1, total + 1):
        if zmin > coor.z[i]:
            zmin = coor.z[i]
        if zmax < coor.z[i]:
            zmax = coor.z[i]
        if rmin > coor.r[i]:
            rmin = coor.r[i]
        if rmax < coor.r[i]:
            rmax = coor.r[i]

    zc = 0.5 * (zmin + zmax)
    rc = 0.5 * (rmin + rmax)

    width = 0.24
    height = 0.18

    zscale = 0.8 * width / (zmax - zmin) if (zmax - zmin) != 0 else 1.0
    rscale = 0.8 * height / (rmax - rmin) if (rmax - rmin) != 0 else 1.0

    scale = min(zscale, rscale)
    scale = round_scale(scale)

    return zc, rc, scale


def read_plot_data():
    """Read plot data from terminal."""
    zc, rc, scale0 = set_recommended_value()

    if param.units == 'u':
        print("\nEnter z-coordinate of centre of plot (in microns):")
        plot_params.zcen = 1.0e-6 * get_double(1.0e6 * zc)
        print("\nEnter r-coordinate of centre of plot (in microns):")
        plot_params.rcen = 1.0e-6 * get_double(1.0e6 * rc)
    else:
        print("\nEnter z-coordinate of centre of plot (in mm):")
        plot_params.zcen = 1.0e-3 * get_double(1.0e3 * zc)
        print("\nEnter r-coordinate of centre of plot (in mm):")
        plot_params.rcen = 1.0e-3 * get_double(1.0e3 * rc)

    print("\nEnter plot scale:")
    plot_params.scale = get_double(scale0)

    # Fine or coarse mesh
    print("\nEnter F for plotting fine mesh, C for plotting coarse mesh:")
    while True:
        key = read_key(ord('f'))
        if key == ord('f'):
            plot_params.imesh = 1
            break
        if key == ord('c'):
            plot_params.imesh = 2
            break

    # Screen output
    print("\nDo you require screen output ? (y/n)")
    while True:
        key = read_key(ord('y'))
        if key == ord('y'):
            plot_params.igt = 1
            break
        if key == ord('n'):
            plot_params.igt = 0
            break

    # Plotter output
    print("\nDo you require plotter output ? (h = HPGL, p = PostScript or n = None)")
    while True:
        plot_params.ihp = 0
        plot_params.ips = 0
        key = read_key(ord('n'))
        if key in (ord('y'), ord('h')):
            plot_params.ihp = 1
            break
        if key == ord('p'):
            plot_params.ips = 1
            break
        if key == ord('n'):
            break


def initialise_graphics():
    """Initialize the graphics software."""
    plot_params.width, plot_params.height = eminit(
        plot_params.igt, plot_params.ihp, plot_params.ips)

    wscale = plot_params.width / plot_params.scale
    hscale = plot_params.height / plot_params.scale
    plot_params.zmin = plot_params.zcen - 0.5 * wscale
    plot_params.zmax = plot_params.zcen + 0.5 * wscale
    plot_params.rmin = plot_params.rcen - 0.5 * hscale
    plot_params.rmax = plot_params.rcen + 0.5 * hscale

    boun.ya = plot_params.rmin + 0.075 * hscale
    boun.yb = plot_params.rmax - 0.075 * hscale

    emwind(plot_params.zmin, plot_params.zmax, plot_params.rmin, plot_params.rmax)

    empen(BLACK)
    plot_box(plot_params.zmin, plot_params.zmax, plot_params.rmin, plot_params.rmax)


def plot_box(xmin, xmax, ymin, ymax):
    """Draw a box around the plot."""
    emmove(xmin, ymin)
    emdraw(xmax, ymin)
    emdraw(xmax, ymax)
    emdraw(xmin, ymax)
    emdraw(xmin, ymin)


def plot_line_segment(x, y, n1, n2):
    """Draw one line joining a set of points, clipped to boundary."""
    emmove(x[n1], y[n1])

    for n in range(n1 + 1, n2 + 1):
        if y[n] < boun.ya:
            if y[n - 1] >= boun.ya:
                yp = boun.ya
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) / (y[n] - y[n - 1])
                emdraw(xp, yp)
        elif y[n] > boun.yb:
            if y[n - 1] <= boun.yb:
                yp = boun.yb
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) / (y[n] - y[n - 1])
                emdraw(xp, yp)
        else:
            if y[n - 1] < boun.ya:
                yp = boun.ya
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) / (y[n] - y[n - 1])
                emmove(xp, yp)
            elif y[n - 1] > boun.yb:
                yp = boun.yb
                xp = x[n - 1] + (x[n] - x[n - 1]) * (yp - y[n - 1]) / (y[n] - y[n - 1])
                emmove(xp, yp)
            emdraw(x[n], y[n])


def plot_mesh_lines(ja, jb, ia, ib):
    """Draw mesh lines in one block."""
    kmax = max(arrd.imm, arrd.jmm)
    x = IndexedArray(0, kmax + 1)
    y = IndexedArray(0, kmax + 1)

    # Vertical lines (loop in z direction)
    for j in range(ja, jb + 1):
        m_offset = (j - 1) * coor.ip
        for i in range(ia, ib + 1):
            x[i] = coor.z[m_offset + i]
            y[i] = coor.r[m_offset + i]
        plot_line_segment(x, y, ia, ib)

    # Horizontal lines (loop in r direction)
    for i in range(ia, ib + 1):
        for j in range(ja, jb + 1):
            m_offset = (j - 1) * coor.ip + i
            x[j] = coor.z[m_offset]
            y[j] = coor.r[m_offset]
        plot_line_segment(x, y, ja, jb)


def plot_finite_element_mesh():
    """Plot whole finite element mesh layout."""
    empen(CYAN)

    if plot_params.imesh == 1:
        plot_mesh_lines(1, coor.jp, 1, coor.ip)
    else:
        for n in range(1, coor.irow + 1):
            i = 2 * coor.np[n] - 1
            plot_mesh_lines(1, coor.jp, i, i)

        for m in range(1, coor.jcolumn + 1):
            j = 2 * coor.mp[m] - 1
            plot_mesh_lines(j, j, 1, coor.ip)


def plot_electrodes_and_dielectrics():
    """Plot the configuration of electrodes and dielectrics."""
    global dat_file

    ne = 0
    nd = 0

    # Read electrode positions
    while True:
        nvalues, values = read_line_from_file(dat_file)
        if nvalues == 0:
            break
        ne += 1
        if ne <= MMAX:
            ja = int(values[1])
            jb = int(values[2])
            ia = int(values[3])
            ib = int(values[4])
            plot_params.jae[ne] = ja + ja - 1
            plot_params.jbe[ne] = jb + jb - 1
            plot_params.iae[ne] = ia + ia - 1
            plot_params.ibe[ne] = ib + ib - 1
        else:
            error_message("Too many electrode blocks")

    # Read dielectric positions
    while True:
        nvalues, values = read_line_from_file(dat_file)
        if nvalues == 0:
            break
        nd += 1
        if nd <= MMAX:
            ja = int(values[1])
            jb = int(values[2])
            ia = int(values[3])
            ib = int(values[4])
            plot_params.jad[nd] = ja + ja - 1
            plot_params.jbd[nd] = jb + jb - 1
            plot_params.iad[nd] = ia + ia - 1
            plot_params.ibd[nd] = ib + ib - 1
        else:
            error_message("Too many dielectric blocks")

    # Plot dielectrics
    empen(THICK_RED, 2.0)
    for n in range(1, nd + 1):
        plot_mesh_lines(plot_params.jad[n], plot_params.jad[n],
                        plot_params.iad[n], plot_params.ibd[n])
        plot_mesh_lines(plot_params.jad[n], plot_params.jbd[n],
                        plot_params.ibd[n], plot_params.ibd[n])
        plot_mesh_lines(plot_params.jbd[n], plot_params.jbd[n],
                        plot_params.iad[n], plot_params.ibd[n])
        plot_mesh_lines(plot_params.jad[n], plot_params.jbd[n],
                        plot_params.iad[n], plot_params.iad[n])

    # Plot electrodes
    empen(THICK_BLACK, 2.0)
    for n in range(1, ne + 1):
        plot_mesh_lines(plot_params.jae[n], plot_params.jae[n],
                        plot_params.iae[n], plot_params.ibe[n])
        plot_mesh_lines(plot_params.jae[n], plot_params.jbe[n],
                        plot_params.ibe[n], plot_params.ibe[n])
        plot_mesh_lines(plot_params.jbe[n], plot_params.jbe[n],
                        plot_params.iae[n], plot_params.ibe[n])
        plot_mesh_lines(plot_params.jae[n], plot_params.jbe[n],
                        plot_params.iae[n], plot_params.iae[n])


def write_scale_value():
    """Write scale value on plot."""
# [수정 후] mm(1e3)와 microns(1e6) 모두 정확히 대응
    swidth = 0.2
    unit_factor = 1.0e6 if param.units == 'u' else 1.0e3
    svalue0 = unit_factor * swidth * plot_params.width / plot_params.scale
    svalue = real_close_to_a_factor_of_integer(svalue0)
    swidth = svalue * plot_params.scale / (unit_factor * plot_params.width)


    wscale = plot_params.width / plot_params.scale
    hscale = plot_params.height / plot_params.scale
    x1 = plot_params.zcen + 0.5 * swidth * wscale
    x2 = plot_params.zcen - 0.5 * swidth * wscale
    y1 = plot_params.rmin + 0.01 * hscale
    y2 = plot_params.rmin + 0.03 * hscale

    # Plot scale bar
    empen(BLACK)
    emmove(x1, y2)
    emdraw(x1, y1)
    emdraw(x2, y1)
    emdraw(x2, y2)

    # Set scale value string
    if param.units == 'u':
        svalue_disp = 1.0e6 * swidth * plot_params.width / plot_params.scale
        c = f"{svalue_disp:8.3f} um"
    else:
        svalue_disp = 1.0e3 * swidth * plot_params.width / plot_params.scale
        c = f"{svalue_disp:8.3f} mm"

    icol = 41 - len(c) // 2
    irow = 2
    emtext(icol, irow, c)


def write_title():
    """Write title on plot."""
    empen(BLACK)
    icol = 41 - len(title.title) // 2
    irow = 39
    emtext(icol, irow, title.title)


def plot_mesh_layout():
    """Plot the mesh layout of electron source."""
    read_plot_data()
    initialise_graphics()
    plot_finite_element_mesh()
    plot_electrodes_and_dielectrics()
    write_scale_value()
    write_title()
    emfin()


# =============================================================================
# Main Program
# =============================================================================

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
