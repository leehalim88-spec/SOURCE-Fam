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

                             Program SOURCEV

     For computing the potential distributions in electron or ion
        sources using the second-order finite element method,
        with space charge effects, thermal velocity effects
         and magnetic focusing fields taken into account

======================================================================

Python port of SOURCEV.cpp.

The port is generated from the original C by a small C-subset
translator, so the structure, the arithmetic and the order of every
operation follow the original exactly; what changes is only how C
concepts are spelled in Python:

  * 1-based offsets.  The original allocates with

        p = malloc(nh-nl+1);  return p - nl;      /* p[nl..nh] */

    Every new_double_vector(0, nh) therefore becomes a plain list that
    is indexed 1..nh just like the C code, so no index expression had
    to be rewritten.  One spare slot is kept at each end.

  * Structure arrays.  A struct member such as ``char title[133]`` is a
    list of one-character strings with '\\0' as the filler, which is how
    C strings behave.

  * Output pointers.  C writes results back through ``double *x``
    arguments.  Those become small boxes (``x.v``) so that the caller
    sees the new value, exactly as with a C pointer.

  * Integer division truncates towards zero, as in C, and the libc
    maths functions keep C's edge-case behaviour (sqrt of a negative
    number is NaN, atan2(0, 0) is 0).

Verification: the original C was compiled here and run on example1,
example2 and example3, and this port reproduces its .pot and .par
files byte for byte.  verify_sourcev.py repeats that comparison.
"""

import atexit
import math
import struct as _struct_mod
import sys


# **********************************************************************
# **********************************************************************


# global array dimensions


#   NPTS   =   9 = number of points in one second order finite element
#   NPDS   =  16 = number of partial derivatives for one element
#   NFES   =  45 = number of finite element coefficients for one element
#   NCAT   =  20 = maximum permitted number of cathode regions
#   NG     =   4 = number of gaussian integration points on one line
#   NL     =   3 = number of points on one side of element
#   MNG    =  16 = number of gaussian integration points in an element
#   MNLG   = 144 = number of integration points in an element
#   NP     = 720 = number of factorised coefficients in an element

NPTS = 9
NPDS = 16
NFES = 45
NCAT = 20

NG = 4
NL = 3
MNG = 16      # NG * NG
MNLG = 144    # NL * NL * NG * NG
NP = 720      # NFES * NG * NG


# **********************************************************************
# **********************************************************************


# ----------------------------------------------------------------------
# the pieces of C that Python does not have
# ----------------------------------------------------------------------


class _Struct(object):
    """An instance of one of the C structs."""


class _Box(object):
    """A C pointer to a scalar: writes through .v reach the caller."""

    __slots__ = ('v',)

    def __init__(self, v):
        self.v = v


class _Mem(_Box):
    """A pointer to a struct member, so that .v writes the member."""

    __slots__ = ('obj', 'name')

    def __init__(self, obj, name):
        self.obj = obj
        self.name = name

    @property
    def v(self):
        return getattr(self.obj, self.name)

    @v.setter
    def v(self, x):
        setattr(self.obj, self.name, x)


class _Goto(Exception):
    """Raised by a translated goto; caught by the enclosing label block."""

    __slots__ = ('name',)

    def __init__(self, name):
        Exception.__init__(self, name)
        self.name = name


def _zeros(n, kind):
    if kind == 'c':
        return ['\0'] * n
    if kind == 'i':
        return [0] * n
    return [0.0] * n


# ---------------------------------------------------------------- numbers

def _int(x):
    """C's (int) cast: truncate towards zero, chars become their code."""
    if isinstance(x, str):
        return ord(x) if x else 0
    return int(x)


def _idiv(a, b):
    """C's integer division: truncate towards zero, not floor."""
    if b == 0:
        raise ZeroDivisionError('integer division by zero')
    q = abs(a) // abs(b)
    return q if (a < 0) == (b < 0) else -q


def _ddiv(a, b):
    """C's floating point division: x/0 is an infinity, 0/0 is NaN."""
    try:
        return a / b
    except ZeroDivisionError:
        if a != a or a == 0.0:
            return float('nan')
        sign = math.copysign(1.0, a) * math.copysign(1.0, b)
        return float('inf') if sign > 0 else float('-inf')


def _sqrt(x):
    if x < 0.0:
        return float('nan')
    try:
        return math.sqrt(x)
    except (ValueError, OverflowError):
        return float('nan')


def _tan(x):
    try:
        return math.tan(x)
    except (ValueError, OverflowError):
        return float('nan')


def _sin(x):
    try:
        return math.sin(x)
    except (ValueError, OverflowError):
        return float('nan')


def _cos(x):
    try:
        return math.cos(x)
    except (ValueError, OverflowError):
        return float('nan')


def _exp(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float('inf')


def _atan(x):
    return math.atan(x)


def _atan2(y, x):
    if y == 0.0:
        return 0.0 if x >= 0.0 else math.pi
    return math.atan2(y, x)


def _pow(x, y):
    try:
        r = math.pow(x, y)
    except (ValueError, OverflowError):
        return float('nan')
    return r


def _fabs(x):
    return abs(x)


# ---------------------------------------------------------------- strings

def _at(s, i):
    """C's s[i]; anything past the end reads as the terminating NUL."""
    if i < 0:
        return '\0'
    if isinstance(s, str):
        return s[i] if i < len(s) else '\0'
    try:
        c = s[i]
    except (IndexError, TypeError, KeyError):
        return '\0'
    return '\0' if c is None else c


def _cstr(s):
    """The C string held in a char array, up to the terminating NUL."""
    if s is None:
        return ''
    if isinstance(s, str):
        n = s.find('\0')
        return s if n < 0 else s[:n]
    out = []
    i = 0
    while True:
        c = _at(s, i)
        if c == '\0':
            break
        out.append(c)
        i += 1
    return ''.join(out)


def _strlen(s):
    n = 0
    while _at(s, n) != '\0':
        n += 1
    return n


def _store(dst, i, c):
    try:
        dst[i] = c
    except (IndexError, TypeError):
        pass
    return dst


def _strcpy(dst, src):
    i = 0
    while True:
        c = _at(src, i)
        _store(dst, i, c)
        if c == '\0':
            return dst
        i += 1


def _strcat(dst, src):
    n = _strlen(dst)
    i = 0
    while True:
        c = _at(src, i)
        _store(dst, n + i, c)
        if c == '\0':
            return dst
        i += 1


def _strncmp(a, b, n):
    for i in range(n):
        ca = ord(_at(a, i))
        cb = ord(_at(b, i))
        if ca != cb:
            return ca - cb
        if ca == 0:
            return 0
    return 0


def _strcmp(a, b):
    i = 0
    while True:
        ca = ord(_at(a, i))
        cb = ord(_at(b, i))
        if ca != cb:
            return ca - cb
        if ca == 0:
            return 0
        i += 1


def _isspace(c):
    if isinstance(c, int):
        c = chr(c) if 0 <= c < 0x110000 else '\0'
    return c in ' \t\n\v\f\r'


def _isdigit(c):
    if isinstance(c, int):
        c = chr(c) if 0 <= c < 0x110000 else '\0'
    return '0' <= c <= '9'


def _isalpha(c):
    if isinstance(c, int):
        c = chr(c) if 0 <= c < 0x110000 else '\0'
    return ('a' <= c <= 'z') or ('A' <= c <= 'Z')


def _tolower(c):
    if isinstance(c, int):
        c = chr(c) if 0 <= c < 0x110000 else '\0'
    if 'A' <= c <= 'Z':
        return chr(ord(c) + 32)
    return c


# ---------------------------------------------------------------- the files

_OPEN_OUT = []


def _flush_all():
    for fh in _OPEN_OUT:
        try:
            fh.close()
        except Exception:
            pass
    del _OPEN_OUT[:]


atexit.register(_flush_all)


class _TextIn(object):
    """A C FILE* opened for reading, reproducing fgets() exactly."""

    def __init__(self, path):
        with open(path, 'r', errors='replace', newline='') as f:
            self.data = f.read()
        self.pos = 0

    def fgets(self, maxlen):
        if self.pos >= len(self.data):
            return None
        end = self.pos
        n = 0
        while end < len(self.data) and n < maxlen - 1:
            c = self.data[end]
            end += 1
            n += 1
            if c == '\n':
                break
        s = self.data[self.pos:end]
        self.pos = end
        return s

    def rewind(self):
        self.pos = 0

    def close(self):
        pass


class _TextOut(object):
    """A C FILE* opened for writing."""

    def __init__(self, path):
        self.path = path
        self.buf = []
        self.closed = False
        _OPEN_OUT.append(self)

    def write(self, s):
        self.buf.append(s)

    def close(self):
        if self.closed:
            return
        self.closed = True
        with open(self.path, 'w', encoding='latin-1', newline='') as f:
            f.write(''.join(self.buf))

    def rewind(self):
        pass

    def fgets(self, maxlen):
        return None


class _BinOut(object):
    """A C FILE* opened "wb+" for the unformatted trajectory file."""

    def __init__(self, path):
        self.path = path
        self.buf = bytearray()
        self.pos = 0
        self.closed = False
        _OPEN_OUT.append(self)

    def seek(self, offset):
        self.pos = offset
        if len(self.buf) < offset:
            self.buf.extend(b'\x00' * (offset - len(self.buf)))

    def write(self, s):
        data = s.encode('latin-1')
        end = self.pos + len(data)
        if len(self.buf) < end:
            self.buf.extend(b'\x00' * (end - len(self.buf)))
        self.buf[self.pos:end] = bytearray(data)
        self.pos = end

    def write_values(self, values):
        pack = _struct_mod.pack
        data = b''.join(pack('<d', float(v)) for v in values)
        end = self.pos + len(data)
        if len(self.buf) < end:
            self.buf.extend(b'\x00' * (end - len(self.buf)))
        self.buf[self.pos:end] = bytearray(data)
        self.pos = end

    def close(self):
        if self.closed:
            return
        self.closed = True
        with open(self.path, 'wb') as f:
            f.write(bytes(self.buf))

    def rewind(self):
        self.pos = 0

    def fgets(self, maxlen):
        return None


def _fopen(path, mode):
    path = _cstr(path)
    if 'w' in mode:
        if 'b' in mode:
            return _BinOut(path)
        return _TextOut(path)
    return _TextIn(path)


def _rewind(fp):
    fp.rewind()


def _fgets(buf, maxlen, fp):
    s = fp.fgets(int(maxlen))
    if s is None:
        return None
    for i, c in enumerate(s):
        _store(buf, i, c)
    _store(buf, len(s), '\0')
    return buf


def _gets(buf):
    line = sys.stdin.readline()
    if line == '':
        return None
    line = line.rstrip('\n')
    if line.endswith('\r'):
        line = line[:-1]
    _strcpy(buf, line)
    return buf


def _exit(code):
    _flush_all()
    raise SystemExit(int(code))


# ---------------------------------------------------------------- printf

def _sval(a):
    if isinstance(a, list):
        return _cstr(a)
    if isinstance(a, bool):
        return int(a)

    return a


def _fmt(fmt, args):
    if not args:
        return fmt
    vals = tuple(_sval(a) for a in args)
    return fmt % vals


def _printf(fmt, *args):
    sys.stdout.write(_fmt(fmt, args))


def _fprintf(fp, fmt, *args):
    fp.write(_fmt(fmt, args))


def _fputs(s, fp):
    fp.write(_cstr(s))


# ---------------------------------------------------------------- sscanf

_SCAN_DOUBLE = None


def _scan_double(s, i):
    """One %lg conversion at s[i:]: returns (value, chars used) or None."""
    global _SCAN_DOUBLE
    if _SCAN_DOUBLE is None:
        import re
        _SCAN_DOUBLE = re.compile(
            r'[ \t\n\r\f\v]*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)')
    m = _SCAN_DOUBLE.match(s, i)
    if not m:
        return None
    try:
        return float(m.group(1)), len(m.group(0))
    except ValueError:
        return None


def _sscanf_lg_n(s, dst, dst_nc):
    """sscanf(s, "%lg%n", &value, &nc)."""
    text = _cstr(s)
    r = _scan_double(text, 0)
    if r is None:
        return 0
    value, used = r
    dst.v = value
    dst_nc.v = used
    return 1


def _sscanf_n(s, fmt, *dsts):
    """sscanf(s, "%lg%lg...", &a, &b, ...)."""
    text = _cstr(s)
    count = 0
    pos = 0
    for dst in dsts:
        r = _scan_double(text, pos)
        if r is None:
            break
        value, used = r
        pos += used
        dst.v = value
        count += 1
    return count


def _preinc(b):
    """C's prefix ++ applied through a pointer: increment the caller's value."""
    b.v = b.v + 1
    return b.v


def _predec(b):
    """C's prefix -- applied through a pointer: decrement the caller's value."""
    b.v = b.v - 1
    return b.v


# ---------------------------------------------------------------- char arrays

class _CArr(list):
    """A C char array, so that ``line+it`` means "start at offset it"."""

    __slots__ = ()

    def __add__(self, n):
        return _CView(self, int(n))


class _CView(object):
    """A pointer into a char array: what ``char *p = line+it`` holds."""

    __slots__ = ('base', 'off')

    def __init__(self, base, off):
        self.base = base
        self.off = off

    def __getitem__(self, i):
        return self.base[self.off + int(i)]

    def __setitem__(self, i, c):
        self.base[self.off + int(i)] = c

    def __add__(self, n):
        return _CView(self.base, self.off + int(n))

    __radd__ = __add__


def _new_char_array(n):
    return _CArr(['\0'] * n)


def _new_int_array(n):
    return [0] * n


def _new_double_array(n):
    return [0.0] * n


# ---------------------------------------------------------------- allocation
#
# The original returns p-nl so the caller indexes [nl..nh]; every call passes
# nl = 0, so a list of nh+1 entries indexed 0..nh is the same thing.

def new_int_vector(nl, nh):
    return [0] * (int(nh) + 1)


def new_double_vector(nl, nh):
    return [0.0] * (int(nh) + 1)


def new_char_vector(nl, nh):
    return _CArr(['\0'] * (int(nh) + 1))


def delete_int_vector(p, nl):
    return None


def delete_double_vector(p, nl):
    return None


def delete_char_vector(p, nl):
    return None


# ---------------------------------------------------------------- unformatted

def direct_access_write(fp, recno, recl, a, is_, ie):
    offset = (int(recno) - 1) * int(recl)
    nobj = 2 * ray.nstep
    offset2 = nobj * 8
    is1 = int(is_)
    while is1 <= ie:
        ie1 = is1 + nobj - 1
        if ie1 > ie:
            ie1 = ie
        a1 = [a[i] for i in range(is1, ie1 + 1)]
        fp.seek(offset)
        fp.write_values(a1)
        offset += offset2
        is1 += nobj


def open_one_file(root, extension, mode):
    filename = _new_char_array(35)
    _strcpy(filename, root)
    _strcat(filename, '.')
    _strcat(filename, extension)
    io = ' input' if mode[0] == 'r' else 'output'
    path = _cstr(filename)
    try:
        fp = _fopen(path, mode)
    except IOError:
        _printf("\n***** Error - can't open %s file:  %s \n", io, path)
        _exit(1)
        return 0
    _printf("     %s    (%6s) \n", path, io)
    return fp


class _Elem(_Box):
    """A pointer to one element of an array, for ``&a[i]`` arguments."""

    __slots__ = ('arr', 'idx')

    def __init__(self, arr, idx):
        self.arr = arr
        self.idx = int(idx)

    @property
    def v(self):
        return self.arr[self.idx]

    @v.setter
    def v(self, x):
        self.arr[self.idx] = x


# **********************************************************************
# **********************************************************************


# global structures

class _array_dimensions(_Struct):

    def __init__(self):
        self.imax = 0
        self.jmax = 0
        self.imm = 0
        self.jmm = 0
        self.ijm = 0
        self.ijmm = 0
        self.imaxl = 0
        self.jmaxl = 0
        self.jmaxl0 = 0
        self.imml = 0
        self.jmml = 0
        self.ijml = 0
        self.ijmml = 0
        self.jmaxb = 0
        self.lmax = 0
        self.kk = 0
class _title_data(_Struct):

    def __init__(self):
        self.titlee = _new_char_array(133)
        self.titlem = _new_char_array(133)
        self.roote = _new_char_array(31)
        self.rootm = _new_char_array(31)
        self.keywords = [_new_char_array(26) for _ in range(50)]
class _cathode_data(_Struct):

    def __init__(self):
        self.tc = _new_double_array(21)
        self.w = _new_double_array(21)
        self.a = _new_double_array(21)
        self.cjab = _new_double_array(21)
        self.cur = 0.0
        self.curold = 0.0
        self.arc = None
        self.rc = None
        self.vqc = None
        self.zedge = 0.0
        self.redge = 0.0
        self.zedge_min = 0.0
        self.redge_min = 0.0
        self.rcc = None
        self.ec = None
        self.ec0 = None
        self.dec = None
        self.vc = None
        self.vc0 = None
        self.dvc = None
        self.hc = None
        self.cj = None
        self.cj0 = None
        self.ci = None
        self.si = None
        self.sis = None
        self.factor = 0.0
        self.c = 0.0
        self.err_cur = 0.0
        self.err_cur0 = 0.0
        self.it = [_new_int_array(3) for _ in range(21)]
        self.num = 0
        self.kt = 0
        self.ic0 = 0
        self.icd = 0
        self.kst = None
        self.iqc = None
        self.type = None
class _parameters_data(_Struct):

    def __init__(self):
        self.eta = 0.0
        self.eps0 = 0.0
        self.sktm = 0.0
        self.dv = 0.0
        self.mion = 0.0
        self.eion = 0.0
        self.vion = 0.0
        self.aion = 0.0
        self.dt = 0.0
        self.pedge = 0.0
        self.epsv = 0.0
        self.epsc = 0.0
        self.epst = 0.0
        self.ltm = 0
        self.iter = 0
        self.iterm = 0
        self.joutput = 0
        self.m = 0
        self.sym = 0
        self.el = 0
        self.st = 0
        self.axis = 0
        self.root = _new_char_array(31)
        self.lp = '\0'
        self.sc = '\0'
        self.icat = '\0'
        self.electron = '\0'
        self.gion = '\0'
        self.lmis = '\0'
        self.units = '\0'
class _constants_data(_Struct):

    def __init__(self):
        self.e = 0.0
        self.m = 0.0
        self.pi = 0.0
        self.mu0 = 0.0
        self.e0 = 0.0
        self.k = 0.0
        self.h = 0.0
class _liquid_metal_ion_emission(_Struct):

    def __init__(self):
        self.rtip = 0.0
        self.lprot = 0.0
        self.shape = 0.0
        self.denl = 0.0
        self.surt = 0.0
        self.fc = 0.0
        self.cur = 0.0
        self.vi = 0.0
        self.t = 0.0
        self.w = 0.0
        self.h = 0.0
        self.coef = 0.0
        self.coefx = 0.0
        self.icoef = 0
        self.icur = 0
class _mesh_data(_Struct):

    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None
class _electrostatic_gun_data(_Struct):

    def __init__(self):
        self.z = None
        self.r = None
        self.v = None
        self.v0 = None
        self.vsp = None
        self.vrel = None
        self.epsr = None
        self.sl = 0.0
        self.uq = 0.0
        self.vq = 0.0
        self.uq0 = 0.0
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
        self.zcr = None
        self.rcr = None
        self.scr = None
        self.zcr0 = None
        self.rcr0 = None
        self.scr0 = None
        self.f = None
        self.p = None
        self.c0 = None
        self.c = None
        self.rho = None
        self.q = None
        self.area = None
        self.vol = None
        self.vl = None
        self.vo = None
        self.vr = None
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.jelax = 0
        self.iq = 0
        self.jq = 0
        self.jq0 = 0
        self.jqmax = 0
        self.jqmax0 = 0
        self.icr = None
        self.icr0 = None
        self.iqt = 0
        self.jqt = 0
        self.iqi = None
        self.jqi = None
        self.iflag = None
        self.iele = 0
        self.eflag = None
        self.fflag = None
        self.rshift = 0.0
class _magnetic_lens_data(_Struct):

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
        self.iqt = 0
        self.jqt = 0
        self.iqi = None
        self.jqi = None
        self.nsym = 0
        self.ksv = 0
        self.iaxb = 0
        self.iflag = None
        self.imag = 0
        self.fflag = None
class _mag_lens_mesh_data(_Struct):

    def __init__(self):
        self.z = None
        self.r = None
        self.rcz = None
        self.rcr = None
class _mapping_data(_Struct):

    def __init__(self):
        self.a0 = 0.0
        self.a1 = 0.0
        self.a2 = 0.0
        self.a3 = 0.0
        self.a4 = 0.0
        self.a5 = 0.0
        self.a6 = 0.0
        self.a7 = 0.0
        self.a8 = 0.0
        self.b0 = 0.0
        self.b1 = 0.0
        self.b2 = 0.0
        self.b3 = 0.0
        self.b4 = 0.0
        self.b5 = 0.0
        self.b6 = 0.0
        self.b7 = 0.0
        self.b8 = 0.0
class _gaussian_integration_data(_Struct):

    def __init__(self):
        self.xg = None
        self.pp = None
        self.qq = None
        self.ss = None
        self.tt = None
        self.ww = None
class _ray_data(_Struct):

    def __init__(self):
        self.zint = None
        self.rint = None
        self.sint = None
        self.zct = None
        self.rct = None
        self.zexread = 0.0
        self.zexit = 0.0
        self.zenread = 0.0
        self.zleft = 0.0
        self.zent = 0.0
        self.ci = None
        self.cj = None
        self.sem = None
        self.dsem = 0.0
        self.sigma = None
        self.ren = None
        self.renold = None
        self.sig = _new_double_array(5)
        self.out = [None] * 5
        self.zrint = _new_double_array(3)
        self.zq = 0.0
        self.rq = 0.0
        self.xq = 0.0
        self.yq = 0.0
        self.thq = 0.0
        self.zq0 = 0.0
        self.rq0 = 0.0
        self.zdotq = 0.0
        self.xdotq = 0.0
        self.ydotq = 0.0
        self.rp = 0.0
        self.z2 = 0.0
        self.x2 = 0.0
        self.y2 = 0.0
        self.z3 = 0.0
        self.x3 = 0.0
        self.y3 = 0.0
        self.t0 = 0.0
        self.err_ren = 0.0
        self.alpha = 0.0
        self.phi = 0.0
        self.xt0 = 0.0
        self.yt0 = 0.0
        self.zt0 = 0.0
        self.xdt0 = 0.0
        self.ydt0 = 0.0
        self.zdt0 = 0.0
        self.xqi = None
        self.yqi = None
        self.zqi = None
        self.xdi = None
        self.ydi = None
        self.zdi = None
        self.lti = 0
        self.ic0 = 0
        self.icd = 0
        self.lexit = 0
        self.itstep = 0
        self.recl = 0
        self.nstep = 0
        self.icutoff = 0
        self.ihit = 0
        self.iexit = 0
        self.iright = 0
        self.ileft = 0
        self.iouter = 0
        self.kst = None
        self.kexit = None
        self.temi = None

# global instances

arrd = _array_dimensions()
title = _title_data()
cathode = _cathode_data()
param = _parameters_data()
constant = _constants_data()
lmis = _liquid_metal_ion_emission()
mesh = _mesh_data()
ele = _electrostatic_gun_data()
mag = _magnetic_lens_data()
meshl = _mag_lens_mesh_data()
map = _mapping_data()
gauss = _gaussian_integration_data()
ray = _ray_data()

# global file pointers

dat_file = None
par_file = None
pot_file = None
fcs_file = None
ray_file = None
gfcs_file = None
mldat_file = None
mlaxb_file = None
mlpot_file = None



# ---- SOURCEV.cpp line 676 ----
def read_data(argc, argv):
    write_heading()
    open_source_files(argc, argv)
    _printf('\nStep 1 - Reading Data\n\n')
    set_physical_constants()
    set_default_parameters()
    set_keywords()
    check_spelling_of_keywords()
    read_parameters_from_keywords()
    set_source_array_dimensions()
    allocate_source_memory()
    read_electrostatic_source_data()
    read_magnetic_lens_data()
    initialize_some_variables()
    set_source_and_ml_mapping_coefficients()
    read_initial_ray_conditions()

# ---- SOURCEV.cpp line 715 ----
def write_heading():
    _printf('\n\n')
    _printf('     ******************************************************************\n')
    _printf('     *                                                                *\n')
    _printf('     *                          SOURCE V2.0                           *\n')
    _printf('     *                                                                *\n')
    _printf('     * Electron and Ion Source Design Software Using Second-Order FEM *\n')
    _printf('     *                                                                *\n')
    _printf("     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *\n")
    _printf('     *                                                                *\n')
    _printf('     ******************************************************************\n')
    _printf('\n\n')
    _printf('         Program SOURCEV   For Computing Potential Distributions\n')
    _printf('         ---------------   -------------------------------------\n')
    _printf('                           of Electron or Ion Sources\n')
    _printf('                           --------------------------\n')
    _printf('\n\n')

# ---- SOURCEV.cpp line 745 ----
def open_source_files(argc, argv):
    global dat_file, par_file, pot_file
    if (argc > 1):
        _strcpy(param.root, argv[1])
    else:
        _printf('\nEnter Electron Source (or Lens) Root Filename:   ')
        _gets(param.root)
    _printf('\nOpening files:\n\n')
    dat_file = open_one_file(param.root, "dat", "r")
    par_file = open_one_file(param.root, "par", "w")
    pot_file = open_one_file(param.root, "pot", "w")
    _strcpy(title.titlee, param.root)

# ---- SOURCEV.cpp line 804 ----
def set_physical_constants():
    constant.e = 1.6021892e-19
    constant.m = 9.109534e-31
    constant.pi = (4.0 * _atan(1.0))
    constant.mu0 = (4.e-7 * constant.pi)
    constant.e0 = 8.85418782e-12
    constant.k = 1.380662e-23
    constant.h = 6.626176e-34

# ---- SOURCEV.cpp line 821 ----
def set_default_parameters():
    c = 0.0
    c = 2.99792458e8
    param.eta = _ddiv(constant.e, constant.m)
    param.eps0 = _ddiv(param.eta, ((2.0 * c) * c))
    param.eion = 1.0
    param.mion = 56.0
    cathode.num = 1
    cathode.it[1][1] = 1
    cathode.it[1][2] = 1000
    cathode.tc[0] = 300.0
    cathode.tc[1] = 300.0
    cathode.w[0] = 4.5
    cathode.w[1] = 4.5
    cathode.a[0] = 60.e4
    cathode.a[1] = 60.e4
    cathode.kt = 40
    param.sym = 1
    param.axis = 1
    param.el = 0
    param.st = 1
    param.m = 0
    mag.zml = 0.0
    mag.at = 0.0
    mag.iaxb = 0
    param.icat = 'n'
    param.electron = 'n'
    param.gion = 'n'
    param.lmis = 'n'
    param.units = 'm'
    param.joutput = 1
    param.sc = 't'
    param.lp = 'l'
    param.ltm = 15
    param.dt = 0.33
    param.iterm = 10000
    param.epsc = 0.002
    param.epst = 0.002
    param.pedge = 0.99
    param.epsv = 1.e-11
    param.sktm = _sqrt(_ddiv((constant.k * cathode.tc[1]), constant.m))
    param.dv = _ddiv((param.sktm * param.sktm), param.eta)
    lmis.h = 2.72
    lmis.vi = 6.0
    lmis.t = 303.0
    lmis.w = 4.1
    lmis.coef = 1.e12
    lmis.cur = 0.0
    lmis.icoef = 0
    lmis.icur = 0

# ---- SOURCEV.cpp line 908 ----
def set_keywords():
    _strcpy(title.keywords[1], "title")
    _strcpy(title.keywords[2], "units")
    _strcpy(title.keywords[3], "unit")
    _strcpy(title.keywords[4], "rotational symmetry")
    _strcpy(title.keywords[5], "planar symmetry")
    _strcpy(title.keywords[6], "with axis")
    _strcpy(title.keywords[7], "without axis")
    _strcpy(title.keywords[8], "electrostatic lens")
    _strcpy(title.keywords[9], "cathode")
    _strcpy(title.keywords[10], "ion emission")
    _strcpy(title.keywords[11], "gas ion emission")
    _strcpy(title.keywords[12], "liquid metal ion emission")
    _strcpy(title.keywords[13], "magnetic lens")
    _strcpy(title.keywords[14], "space charge")
    _strcpy(title.keywords[15], "relativity")
    _strcpy(title.keywords[16], "energy spread")
    _strcpy(title.keywords[17], "iccg accuracy")
    _strcpy(title.keywords[18], "emission edge definition")
    _strcpy(title.keywords[19], "save trajectories")
    _strcpy(title.keywords[20], "exit plane")
    _strcpy(title.keywords[21], "entrance plane")
    _strcpy(title.keywords[22], "region")
    _strcpy(title.keywords[23], "temperature")
    _strcpy(title.keywords[24], "work function")
    _strcpy(title.keywords[25], "richardson constant")
    _strcpy(title.keywords[26], "emission ability")
    _strcpy(title.keywords[27], "mass")
    _strcpy(title.keywords[28], "charge")
    _strcpy(title.keywords[29], "heat of evaporation")
    _strcpy(title.keywords[30], "ionisation potential")
    _strcpy(title.keywords[31], "ionization potential")
    _strcpy(title.keywords[32], "lmis coefficient")
    _strcpy(title.keywords[33], "tip radius")
    _strcpy(title.keywords[34], "protrusion length")
    _strcpy(title.keywords[35], "shape factor")
    _strcpy(title.keywords[36], "emission current")
    _strcpy(title.keywords[37], "liquid density")
    _strcpy(title.keywords[38], "surface tension")
    _strcpy(title.keywords[39], "axial flux densities")
    _strcpy(title.keywords[40], "position")
    _strcpy(title.keywords[41], "excitation")
    _strcpy(title.keywords[42], "rays")
    _strcpy(title.keywords[43], "cycles")
    _strcpy(title.keywords[44], "time step factor")
    _strcpy(title.keywords[45], "convergence")
    _strcpy(title.keywords[46], "damping")
    _strcpy(title.keywords[47], "cathode current density")
    _strcpy(title.keywords[48], "mesh")

# ---- SOURCEV.cpp line 966 ----
def check_spelling_of_keywords():
    ctest0 = _new_char_array(133)
    ctest = _new_char_array(133)
    line = 0
    icheck = 0
    while (_fgets(ctest0, 132, dat_file) != None):
        line += 1
        reset_ctest(ctest, ctest0, 132)
        icheck = check_keywords(ctest, 1, 48)
        if (_strlen(ctest) == 0):
            continue
        if (icheck == 0):
            _printf('\nWrong spelling of Keyword at Line %d in .dat file\n', line)
            _exit(1)
        else:
            if (icheck == 48):
                break
    if (icheck != 48):
        error_message("Keyword MESH has not been specified in .dat file")
    _rewind(dat_file)

# ---- SOURCEV.cpp line 999 ----
def reset_ctest(ctest, ctest0, k):
    i = 0
    j = 0
    ispace = 0
    for i in range(0, k, 1):
        if ((ctest0[i] == '/') and (ctest0[(i + 1)] == '/')):
            ctest0[i] = '\x00'
            for j in range((i + 1), (k) + 1, 1):
                ctest0[j] = ' '
            break
    for i in range(0, (k) + 1, 1):
        ispace = i
        if (not _isspace(ctest0[i])):
            break
    for i in range(0, ((k - ispace)) + 1, 1):
        ctest[i] = _tolower(_int(ctest0[(i + ispace)]))

# ---- SOURCEV.cpp line 1034 ----
def check_keywords(ctest, it1, it2):
    i = 0
    k = 0
    length = 0
    for i in range(it1, (it2) + 1, 1):
        length = _strlen(title.keywords[i])
        if (not _strncmp(ctest, title.keywords[i], length)):
            k = i
            break
    return k

# ---- SOURCEV.cpp line 1059 ----
def read_parameters_from_keywords():
    read_source_title()
    read_units()
    read_relativity()
    read_rotational_symmetry()
    read_planar_symmetry()
    read_with_axis()
    read_without_axis()
    check_symmetry_conditions()
    read_electrostatic_lens()
    read_cathode_parameters()
    read_gas_ion_emission()
    read_liquid_metal_ion_emission()
    read_magnetic_lens()
    read_space_charge()
    read_energy_spread()
    read_emission_edge_definition()
    read_iccg_accuracy()
    read_save_trajectories()
    read_exit_plane()
    read_entrance_plane()
    read_cathode_j_output()

# ---- SOURCEV.cpp line 1110 ----
def read_source_title():
    i = 0
    i1 = 0
    it = _Box(0)
    ifound = 0
    length = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    title.titlee[0] = ' '
    title.titlee[1] = '\n'
    ifound = find_line(dat_file, "title", line, line_number, it)
    if ifound:
        length = _strlen(line)
        for i1 in range((it.v + 1), (length) + 1, 1):
            if (not _isspace(_int(line[i1]))):
                break
        for i in range(i1, (length) + 1, 1):
            title.titlee[(i - i1)] = line[i]
        title.titlee[((length - i1) + 1)] = '\n'
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1152 ----
def read_units():
    i = 0
    i1 = 0
    it = _Box(0)
    ifound = 0
    ifound1 = 0
    length = 0
    line = _new_char_array(133)
    term = _new_char_array(8)
    line_number = _Box(0)
    ifound = find_line(dat_file, "units", line, line_number, it)
    if (ifound == 0):
        _rewind(dat_file)
        ifound1 = find_line(dat_file, "unit", line, line_number, it)
    if (ifound or ifound1):
        length = _strlen(line)
        for i1 in range((it.v + 1), (length) + 1, 1):
            if (not _isspace(_int(line[i1]))):
                break
        for i in range(i1, (length) + 1, 1):
            term[(i - i1)] = _tolower(_int(line[i]))
        if (_strncmp(term, "mm", 2) == 0):
            param.units = 'm'
        else:
            if (_strncmp(term, "micron", 6) == 0):
                param.units = 'u'
            else:
                error_message("UNIT can only be specifies as mm or microns")
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1198 ----
def read_relativity():
    i = 0
    i1 = 0
    it = _Box(0)
    ifound = 0
    length = 0
    line = _new_char_array(133)
    term = _new_char_array(5)
    line_number = _Box(0)
    ifound = find_line(dat_file, "relativity", line, line_number, it)
    if ifound:
        length = _strlen(line)
        for i1 in range((it.v + 1), (length) + 1, 1):
            if (not _isspace(_int(line[i1]))):
                break
        if (((length - i1) < 3) or ((length - i1) > 4)):
            error_message("RELATIVITY can only be specifies as ON or OFF")
        for i in range(i1, (length) + 1, 1):
            term[(i - i1)] = _tolower(_int(line[i]))
        term[3] = '\x00'
        if (_strcmp(term, "off") == 0):
            param.eps0 = 0.0
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1240 ----
def read_rotational_symmetry():
    it = _Box(0)
    ifound = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ifound = find_line(dat_file, " rotational symmetry", line, line_number, it)
    if ifound:
        param.sym = 1
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1265 ----
def read_planar_symmetry():
    it = _Box(0)
    ifound = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ifound = find_line(dat_file, "planar symmetry", line, line_number, it)
    if ifound:
        param.sym = 0
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1290 ----
def read_with_axis():
    it = _Box(0)
    ifound = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ifound = find_line(dat_file, "with axis", line, line_number, it)
    if ifound:
        param.axis = 1
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1315 ----
def read_without_axis():
    it = _Box(0)
    ifound = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ifound = find_line(dat_file, "without axis", line, line_number, it)
    if ifound:
        param.axis = 0
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1344 ----
def check_symmetry_conditions():
    if ((param.sym == 1) and (param.axis == 1)):
        return
    if ((param.sym == 0) and (param.axis == 1)):
        return
    if ((param.sym == 0) and (param.axis == 0)):
        return
    error_message("\"Without axis\" not permitted with \"Rotational symmetry\"")

# ---- SOURCEV.cpp line 1363 ----
def read_electrostatic_lens():
    it = _Box(0)
    ifound = 0
    istart = 0
    iend = 0
    length = 0
    i = 0
    i1 = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ifound = find_line(dat_file, "electrostatic lens", line, line_number, it)
    if ifound:
        param.el = 1
        length = _strlen(line)
        for i in range(1, (length) + 1, 1):
            if _isalpha(line[i]):
                i1 = (i + 18)
                break
        if (length > (i1 + 1)):
            for i in range(length, i1, -1):
                iend = i
                if (_isalpha(line[i]) or _isdigit(line[i])):
                    break
            for i in range(iend, i1, -1):
                istart = i
                if _isspace(line[i]):
                    istart += 1
                    break
            _strcpy(title.roote, (line + istart))
            title.roote[((iend - istart) + 1)] = '\x00'
        else:
            title.roote[0] = '\x00'
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1417 ----
def read_cathode_parameters():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    it0 = _Box(0)
    it1 = _Box(0)
    it2 = _Box(0)
    it3 = _Box(0)
    it4 = _Box(0)
    ifound = 0
    ifound0 = 0
    ifound1 = 0
    ifound2 = 0
    ifound3 = 0
    ifound4 = 0
    nindex0 = 0
    nindex1 = 0
    nindex2 = 0
    nindex3 = 0
    nindex4 = 0
    nread = 0
    num = 0
    l = 0
    n = 0
    ic1 = _new_int_array(21)
    ic2 = _new_int_array(21)
    icx = _new_int_array(21)
    n0 = _new_int_array(21)
    l0 = 1
    ic0 = 0
    line_number = _Box(0)
    ln0 = 0
    nvalues = 0
    line = _new_char_array(133)
    value = _new_double_array(50)
    tc = _new_double_array(21)
    w = _new_double_array(21)
    a = _new_double_array(21)
    cjab = _new_double_array(21)
    ifound = find_line(dat_file, "cathode", line, line_number, it)
    if ifound:
        param.icat = 'y'
        param.electron = 'y'
        if param.el:
            error_message("Cathode parameters cannot be specified in Electrostatic Lens System")
        while True:
            ifound0 = find_line(dat_file, "region", line, line_number, it0)
            nindex0 = 0
            nvalues = 0
            if ifound0:
                num += 1
                if (num > NCAT):
                    error_message("Too many cathode regions")
                ln0 = line_number.v
                if (num == 1):
                    ic1[1] = 1
                    ic2[1] = arrd.imax
                for i in range(1, (2) + 1, 1):
                    nread = _sscanf_lg_n(((line + it0.v) + nindex0), _Elem(value, i), i1)
                    if (nread < 1):
                        break
                    nindex0 += i1.v
                    nvalues += 1
                if ((((num == 1) and (nvalues != 0)) and (nvalues != 2)) or ((num > 1) and (nvalues != 2))):
                    error_message("REGION should be specified by two integers")
                if (nvalues == 2):
                    ic1[num] = _int(value[1])
                    ic2[num] = _int(value[2])
                tc[num] = tc[(num - 1)]
                w[num] = w[(num - 1)]
                a[num] = a[(num - 1)]
                cjab[num] = 0.0
                _rewind(dat_file)
                for i in range(1, (ln0) + 1, 1):
                    read_line(dat_file, value)
                line_number.v = ln0
                ifound1 = find_line(dat_file, "temperature", line, line_number, it1)
                nindex1 = 0
                nvalues = 0
                if ifound1:
                    for i in range(1, (2) + 1, 1):
                        nread = _sscanf_lg_n(((line + it1.v) + nindex1), _Elem(value, i), i1)
                        if (nread < 1):
                            break
                        nindex1 += i1.v
                        nvalues += 1
                    if (nvalues != 1):
                        error_message("TEMPERATURE should be specified by one parameter")
                    tc[num] = value[1]
                _rewind(dat_file)
                for i in range(1, (ln0) + 1, 1):
                    read_line(dat_file, value)
                line_number.v = ln0
                ifound2 = find_line(dat_file, "work function", line, line_number, it2)
                nindex2 = 0
                nvalues = 0
                if ifound2:
                    for i in range(1, (2) + 1, 1):
                        nread = _sscanf_lg_n(((line + it2.v) + nindex2), _Elem(value, i), i1)
                        if (nread < 1):
                            break
                        nindex2 += i1.v
                        nvalues += 1
                    if (nvalues != 1):
                        error_message("WORK FUNCTION should be specified by one parameter")
                    w[num] = value[1]
                _rewind(dat_file)
                for i in range(1, (ln0) + 1, 1):
                    read_line(dat_file, value)
                line_number.v = ln0
                ifound3 = find_line(dat_file, "richardson constant", line, line_number, it3)
                nindex3 = 0
                nvalues = 0
                if ifound3:
                    for i in range(1, (2) + 1, 1):
                        nread = _sscanf_lg_n(((line + it3.v) + nindex3), _Elem(value, i), i1)
                        if (nread < 1):
                            break
                        nindex3 += i1.v
                        nvalues += 1
                    if (nvalues != 1):
                        error_message("RICHARDSON CONSTANT should be specified by one parameter")
                    a[num] = (1.e4 * value[1])
                _rewind(dat_file)
                for i in range(1, (ln0) + 1, 1):
                    read_line(dat_file, value)
                line_number.v = ln0
                ifound4 = find_line(dat_file, "emission ability", line, line_number, it4)
                nindex4 = 0
                nvalues = 0
                if ifound4:
                    for i in range(1, (2) + 1, 1):
                        nread = _sscanf_lg_n(((line + it4.v) + nindex4), _Elem(value, i), i1)
                        if (nread < 1):
                            break
                        nindex4 += i1.v
                        nvalues += 1
                    if (nvalues != 1):
                        error_message("EMISSION ABILITY should be specified by one parameter")
                    cjab[num] = (1.e4 * value[1])
                _rewind(dat_file)
                for i in range(1, (ln0) + 1, 1):
                    read_line(dat_file, value)
                line_number.v = ln0
            if not ifound0:
                break
    if (num > 0):
        cathode.num = num
        for n in range(1, (num) + 1, 1):
            icx[n] = ic2[n]
        for n in range(1, (num) + 1, 1):
            ic0 = 0
            for l in range(1, (num) + 1, 1):
                if (ic0 < icx[l]):
                    ic0 = icx[l]
                    l0 = l
            n0[n] = l0
            icx[l0] = 0
        for n in range(1, (num) + 1, 1):
            cathode.tc[n] = tc[n0[n]]
            cathode.w[n] = w[n0[n]]
            cathode.a[n] = a[n0[n]]
            cathode.cjab[n] = cjab[n0[n]]
            cathode.it[n][1] = ((2 * ic1[n0[n]]) - 1)
            cathode.it[n][2] = ((2 * ic2[n0[n]]) - 1)
        param.sktm = _sqrt(_ddiv((constant.k * cathode.tc[1]), constant.m))
        param.dv = _ddiv((param.sktm * param.sktm), param.eta)
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1643 ----
def read_gas_ion_emission():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound0 = 0
    ifound1 = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(5)
    c = 0.0
    ifound0 = find_line(dat_file, "gas ion emission", line, line_number, it)
    if (ifound0 == 0):
        _rewind(dat_file)
        ifound1 = find_line(dat_file, "ion emission", line, line_number, it)
    if (ifound0 or ifound1):
        if param.el:
            error_message("Gas Ion Emission parameters cannot be specified in Electrostatic Lens System")
        if (param.icat == 'n'):
            error_message("Gas Ion Emission needs specification of CAHTODE parameters")
        nvalues = 0
        nindex = 0
        for i in range(1, (4) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 4):
            error_message("GAS ION EMISSION should be specified by 4 parameters")
        param.gion = 'y'
        param.electron = 'n'
        param.eion = value[1]
        param.mion = value[2]
        constant.e *= param.eion
        constant.m *= (1836.0 * param.mion)
        param.aion = value[3]
        param.vion = value[4]
        param.eta = _ddiv(constant.e, constant.m)
        c = 2.99792458e8
        param.eps0 = _ddiv(param.eta, ((2.0 * c) * c))
        param.sktm = _sqrt(_ddiv((constant.k * cathode.tc[1]), constant.m))
        param.dv = _ddiv((param.sktm * param.sktm), param.eta)
    _rewind(dat_file)

# ---- SOURCEV.cpp line 1709 ----
def read_liquid_metal_ion_emission():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    it0 = _Box(0)
    it1 = _Box(0)
    it2 = _Box(0)
    it3 = _Box(0)
    it4 = _Box(0)
    it5 = _Box(0)
    it6 = _Box(0)
    it7 = _Box(0)
    it8 = _Box(0)
    ifound = 0
    ifound0 = 0
    ifound1 = 0
    ifound2 = 0
    ifound3 = 0
    ifound4 = 0
    ifound5 = 0
    ifound6 = 0
    ifound7 = 0
    ifound8 = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    lm = 0
    nvalues = 0
    value = _new_double_array(5)
    c = 0.0
    ifound = find_line(dat_file, "liquid metal ion emission", line, line_number, it)
    if ifound:
        param.lmis = 'y'
        lm = line_number.v
        if (param.icat == 'y'):
            error_message("Liquid Metal Ion Emission conflict with Electron or Gas Ion Emission")
        if (param.gion == 'y'):
            error_message("Liquid Metal Ion Emission conflict with Gas Ion Emission")
        if (param.sym == 0):
            error_message("Liquid metal ion emission source cannot be a planar symmetrical system")
        ifound0 = find_line(dat_file, "mass", line, line_number, it0)
        nindex = 0
        nvalues = 0
        if ifound0:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it0.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("MASS should be specified by one value")
            if (value[1] < 1.0):
                error_message("MASS should be greater than 1")
            param.mion = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        ifound1 = find_line(dat_file, "charge", line, line_number, it1)
        nindex = 0
        nvalues = 0
        if ifound1:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it1.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("CHARGE should be specified by one value")
            if (value[1] < 1.0):
                error_message("CHARGE should be greater than 1")
            param.eion = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        ifound2 = find_line(dat_file, "ionisation potential", line, line_number, it2)
        nindex = 0
        nvalues = 0
        if ifound2:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it2.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("IONISATION POTENTIAL should be specified by one value")
            lmis.vi = value[1]
        else:
            _rewind(dat_file)
            for i in range(1, (lm) + 1, 1):
                read_line(dat_file, value)
            ifound3 = find_line(dat_file, "ionization potential", line, line_number, it3)
            nindex = 0
            nvalues = 0
            if ifound3:
                for i in range(1, (2) + 1, 1):
                    nread = _sscanf_lg_n(((line + it3.v) + nindex), _Elem(value, i), i1)
                    if (nread < 1):
                        break
                    nindex += i1.v
                    nvalues += 1
                if (nvalues != 1):
                    error_message("IONIZATION POTENTIAL should be specified by one value")
                lmis.vi = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        ifound4 = find_line(dat_file, "temperature", line, line_number, it4)
        nindex = 0
        nvalues = 0
        if ifound4:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it4.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("TEMPERATURE should be specified by one value")
            lmis.t = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        ifound5 = find_line(dat_file, "work function", line, line_number, it5)
        nindex = 0
        nvalues = 0
        if ifound5:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it5.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("WORK FUNCTION should be specified by one value")
            lmis.w = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        ifound6 = find_line(dat_file, "heat of evaporation", line, line_number, it6)
        nindex = 0
        nvalues = 0
        if ifound6:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it6.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("HEAT OF VAPORATION should be specified by one value")
            lmis.h = value[1]
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        lmis.icoef = 0
        ifound7 = find_line(dat_file, "lmis coefficient", line, line_number, it7)
        nindex = 0
        nvalues = 0
        if ifound7:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it7.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("LMIS COEFFICIENT should be specified by one value")
            lmis.coef = (1.e4 * value[1])
            lmis.icoef = 1
        _rewind(dat_file)
        for i in range(1, (lm) + 1, 1):
            read_line(dat_file, value)
        lmis.icur = 0
        ifound8 = find_line(dat_file, "emission current", line, line_number, it8)
        nindex = 0
        nvalues = 0
        if ifound8:
            if lmis.icoef:
                error_message("LMIS Coefficient and Emission Current cannot be both specified")
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it8.v) + nindex), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("EMISSION CURRENT should be specified by one value")
            lmis.cur = (1.e-6 * value[1])
            lmis.icur = 1
        if ((lmis.icoef == 0) and (lmis.icur == 0)):
            error_message("Either LMIS Coefficient or Emission Current not specified")
        constant.e *= param.eion
        constant.m *= (1836.0 * param.mion)
        c = 2.99792458e8
        param.eta = _ddiv(constant.e, constant.m)
        param.eps0 = _ddiv(param.eta, ((2.0 * c) * c))
        param.sktm = 0.0
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2015 ----
def read_magnetic_lens():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    it1 = _Box(0)
    it2 = _Box(0)
    it3 = _Box(0)
    ifound = 0
    ifound1 = 0
    ifound2 = 0
    ifound3 = 0
    nindex1 = 0
    nindex2 = 0
    nread = 0
    length = 0
    istart = 0
    iend = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    ln0 = 0
    nvalues = 0
    value = _new_double_array(50)
    ifound = find_line(dat_file, "magnetic lens", line, line_number, it)
    if ifound:
        if (param.sym == 0):
            error_message("Program cannot handle planar source with magnetic lens")
        param.m = 1
        length = _strlen(line)
        for i in range(1, (length) + 1, 1):
            if _isalpha(line[i]):
                i1.v = (i + 14)
                break
        if (length > (i1.v + 1)):
            for i in range(length, i1.v, -1):
                iend = i
                if (_isalpha(line[i]) or _isdigit(line[i])):
                    break
            for i in range(iend, i1.v, -1):
                istart = i
                if _isspace(line[i]):
                    istart += 1
                    break
            _strcpy(title.rootm, (line + istart))
            title.rootm[((iend - istart) + 1)] = '\x00'
        else:
            title.rootm[0] = '\x00'
        mag.zml = 0.0
        mag.at = 0.0
        ln0 = line_number.v
        ifound1 = find_line(dat_file, "position", line, line_number, it1)
        nindex1 = 0
        nvalues = 0
        if ifound1:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it1.v) + nindex1), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex1 += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("POSITION should be specified by one value")
            mag.zml = ((1.e-6 * value[1]) if (param.units == 'u') else (1.e-3 * value[1]))
        _rewind(dat_file)
        for i in range(1, (ln0) + 1, 1):
            read_line(dat_file, value)
        line_number.v = ln0
        ifound2 = find_line(dat_file, "excitation", line, line_number, it2)
        nindex2 = 0
        nvalues = 0
        if ifound2:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it2.v) + nindex2), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex2 += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("EXCITATION should be specified by one value")
            mag.at = value[1]
        _rewind(dat_file)
        for i in range(1, (ln0) + 1, 1):
            read_line(dat_file, value)
        line_number.v = ln0
        ifound3 = find_line(dat_file, "axial flux densities", line, line_number, it3)
        if ifound3:
            mag.iaxb = 1
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2151 ----
def read_space_charge():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    it1 = _Box(0)
    it2 = _Box(0)
    it3 = _Box(0)
    it4 = _Box(0)
    ifound = 0
    ifound1 = 0
    ifound2 = 0
    ifound3 = 0
    ifound4 = 0
    nindex1 = 0
    nindex2 = 0
    nindex3 = 0
    nindex4 = 0
    nread = 0
    length = 0
    line_number = _Box(0)
    ln0 = 0
    nvalues = 0
    line = _new_char_array(133)
    term = _new_char_array(8)
    value = _new_double_array(50)
    ifound = find_line(dat_file, "space charge", line, line_number, it)
    if ifound:
        param.lp = 'p'
        length = _strlen(line)
        i1.v = (it.v + 1)
        while (i1.v <= length):
            if (not _isspace(_int(line[i1.v]))):
                break
            i1.v += 1
        if ((length - i1.v) > 1):
            for i in range(i1.v, (length) + 1, 1):
                term[(i - i1.v)] = _tolower(_int(line[i]))
            param.sc = ('m' if (term[0] == 'm') else 't')
        else:
            param.sc = 't'
        ln0 = line_number.v
        if (param.el == 0):
            ifound1 = find_line(dat_file, "rays", line, line_number, it1)
            nindex1 = 0
            nvalues = 0
            if ifound1:
                for i in range(1, (2) + 1, 1):
                    nread = _sscanf_lg_n(((line + it1.v) + nindex1), _Elem(value, i), i1)
                    if (nread < 1):
                        break
                    nindex1 += i1.v
                    nvalues += 1
                if (nvalues != 1):
                    error_message("RAYS should be specified by one value")
                param.ltm = _int(value[1])
        _rewind(dat_file)
        for i in range(1, (ln0) + 1, 1):
            read_line(dat_file, value)
        line_number.v = ln0
        ifound2 = find_line(dat_file, "cycles", line, line_number, it2)
        nindex2 = 0
        nvalues = 0
        if ifound2:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it2.v) + nindex2), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex2 += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("CYCLES should be specified by one value")
            param.iterm = _int(value[1])
        _rewind(dat_file)
        for i in range(1, (ln0) + 1, 1):
            read_line(dat_file, value)
        line_number.v = ln0
        ifound3 = find_line(dat_file, "time step factor", line, line_number, it3)
        nindex3 = 0
        nvalues = 0
        if ifound3:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it3.v) + nindex3), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex3 += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("TIME STEP FACTOR should be specified by one value")
            param.dt = value[1]
        _rewind(dat_file)
        for i in range(1, (ln0) + 1, 1):
            read_line(dat_file, value)
        line_number.v = ln0
        ifound4 = find_line(dat_file, "convergence", line, line_number, it4)
        nindex4 = 0
        nvalues = 0
        if ifound4:
            for i in range(1, (2) + 1, 1):
                nread = _sscanf_lg_n(((line + it4.v) + nindex4), _Elem(value, i), i1)
                if (nread < 1):
                    break
                nindex4 += i1.v
                nvalues += 1
            if (nvalues != 1):
                error_message("CONVERGENCE should be specified by one value")
            param.epst = value[1]
            param.epsc = param.epst
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2310 ----
def read_energy_spread():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(3)
    ifound = find_line(dat_file, "energy spread", line, line_number, it)
    if ifound:
        for i in range(1, (2) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 1):
            error_message("ENERGY SPREAD should be specified by one parameter")
        param.dv = value[1]
    else:
        if (param.lmis == 'y'):
            error_message("ENERGY SPREAD should be specified for Liquid Metal Ion Emission")
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2353 ----
def read_emission_edge_definition():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(3)
    ifound = find_line(dat_file, "emission edge definition", line, line_number, it)
    if ifound:
        for i in range(1, (2) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 1):
            error_message("EMISSION EDGE DEFINITION should be specified by one parameter")
        param.pedge = value[1]
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2393 ----
def read_iccg_accuracy():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(3)
    ifound = find_line(dat_file, "iccg accuracy", line, line_number, it)
    if ifound:
        for i in range(1, (2) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 1):
            error_message("ICCG ACCURACY should be specified by one parameter")
        param.epsv = value[1]
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2434 ----
def read_save_trajectories():
    i = 0
    i1 = 0
    it = _Box(0)
    ifound = 0
    length = 0
    line = _new_char_array(133)
    term = _new_char_array(5)
    line_number = _Box(0)
    if param.lp:
        ifound = find_line(dat_file, "save trajectories", line, line_number, it)
        if ifound:
            length = _strlen(line)
            for i1 in range((it.v + 1), (length) + 1, 1):
                if (not _isspace(_int(line[i1]))):
                    break
            if (((length - i1) < 3) or ((length - i1) > 4)):
                error_message("SAVE TRAJECTORIES can only be specifies as ON or OFF")
            for i in range(i1, (length) + 1, 1):
                term[(i - i1)] = _tolower(_int(line[i]))
            param.st = (1 if (_strncmp(term, "on", 2) == 0) else 0)
        _rewind(dat_file)
    else:
        param.st = 0

# ---- SOURCEV.cpp line 2477 ----
def read_exit_plane():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(3)
    ifound = find_line(dat_file, "exit plane", line, line_number, it)
    if ifound:
        for i in range(1, (2) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 1):
            error_message("EXIT PLANE should be specified by one parameter")
        ray.zexread = ((1.e-3 * value[1]) if (param.units == 'm') else (1.e-6 * value[1]))
    else:
        ray.zexread = 1.e8
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2517 ----
def read_entrance_plane():
    i = 0
    i1 = _Box(0)
    it = _Box(0)
    ifound = 0
    nread = 0
    nindex = 0
    line = _new_char_array(133)
    line_number = _Box(0)
    nvalues = 0
    value = _new_double_array(3)
    ifound = find_line(dat_file, "entrance plane", line, line_number, it)
    if ifound:
        for i in range(1, (2) + 1, 1):
            nread = _sscanf_lg_n(((line + it.v) + nindex), _Elem(value, i), i1)
            if (nread < 1):
                break
            nindex += i1.v
            nvalues += 1
        if (nvalues < 1):
            error_message("ENTRANCE PLANE should be specified by one parameter")
        ray.zenread = ((1.e-3 * value[1]) if (param.units == 'm') else (1.e-6 * value[1]))
    else:
        ray.zenread = (-1.e8)
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2555 ----
def read_cathode_j_output():
    i = 0
    i1 = 0
    it = _Box(0)
    ifound = 0
    length = 0
    line = _new_char_array(133)
    term = _new_char_array(8)
    line_number = _Box(0)
    ifound = find_line(dat_file, "cathode current density", line, line_number, it)
    if ifound:
        length = _strlen(line)
        for i1 in range((it.v + 1), (length) + 1, 1):
            if (not _isspace(_int(line[i1]))):
                break
        for i in range(i1, (length) + 1, 1):
            term[(i - i1)] = _tolower(_int(line[i]))
        if (_strncmp(term, "on", 2) == 0):
            param.joutput = 1
        else:
            if (_strncmp(term, "off", 3) == 0):
                param.joutput = 0
            else:
                error_message("CATHODE CURRENT DENSITY can only be specifies as on or off")
    _rewind(dat_file)

# ---- SOURCEV.cpp line 2595 ----
def set_source_array_dimensions():
    global gfcs_file
    n = 0
    nm = 0
    nvalues = 0
    line_number = _Box(0)
    factor = 0.0
    value = _new_double_array(250)
    it = _Box(0)
    ifound = 0
    ifound1 = 0
    line = _new_char_array(133)
    ifound = find_line(dat_file, "mesh", line, line_number, it)
    if (ifound == 0):
        error_message("Keyword <<Mesh>> has not been specified")
    nvalues = read_line(dat_file, value)
    arrd.jmax = _int(value[nvalues])
    while 1:
        nvalues = read_line(dat_file, value)
        if (nvalues == 0):
            break
        arrd.imax = _int(value[1])
    _rewind(dat_file)
    arrd.imm = ((2 * arrd.imax) - 1)
    arrd.jmm = ((2 * arrd.jmax) - 1)
    arrd.ijm = (arrd.imax * arrd.jmax)
    arrd.ijmm = (arrd.imm * arrd.jmm)
    if ((param.sc == 't') and (cathode.it[1][2] < arrd.imm)):
        param.sc = 'm'
    if (param.sc == 't'):
        arrd.lmax = param.ltm
    else:
        nm = 0
        for n in range(1, (cathode.num) + 1, 1):
            nm += (cathode.it[n][2] - cathode.it[n][1])
        factor = _ddiv(float(param.ltm), float(nm))
        if (factor <= 1.25):
            arrd.kk = 1
        else:
            if (factor <= 2.5):
                arrd.kk = 2
            else:
                arrd.kk = 4
        arrd.lmax = (arrd.kk * nm)
    if (param.el and (param.lp == 'p')):
        if (title.roote[0] == '\x00'):
            _printf('\nEnter Root Filename of Previous Source or Lens:   ')
            _gets(title.roote)
        _printf('\nOpening files:\n\n')
        gfcs_file = open_one_file(title.roote, "fcs", "r")
        _printf('\n')
        ifound1 = find_line(gfcs_file, "thermal", line, line_number, it)
        if ifound1:
            read_line(gfcs_file, value)
            arrd.lmax = 0
            while 1:
                nvalues = read_line(gfcs_file, value)
                if (nvalues != 5):
                    break
                arrd.lmax += 1
            param.ltm = arrd.lmax
            _rewind(gfcs_file)
        else:
            error_message("Wrong ray data in the previous source or lens file .fcs")

# ---- SOURCEV.cpp line 2696 ----
def find_line(fp, key_word, line, line_number, it):
    i = 0
    ifound = 0
    length = 0
    ispace = 0
    word = _new_char_array(133)
    length = _strlen(key_word)
    if (length > 30):
        error_message("Keyword too long")
    else:
        it.v = length
    while (_fgets(line, 132, fp) != None):
        line_number.v += 1
        for i in range(0, (132) + 1, 1):
            ispace = i
            if (not _isspace(line[i])):
                break
        for i in range(0, length, 1):
            word[i] = _tolower(line[(i + ispace)])
        if (not _strncmp(key_word, word, length)):
            it.v += ispace
            ifound = 1
            break
    if ifound:
        return 1
    else:
        return 0

# ---- SOURCEV.cpp line 2751 ----
def read_line(unit, value):
    a = _new_char_array(250)
    nvalues = 0
    nindex = 0
    k = 0
    nread = 0
    nc = _Box(0)
    _fgets(a, 250, unit)
    nvalues = 0
    nindex = 0
    for k in range(1, 250, 1):
        nread = _sscanf_lg_n((a + nindex), _Elem(value, k), nc)
        if (nread < 1):
            break
        nindex += nc.v
        nvalues += 1
    return nvalues

# ---- SOURCEV.cpp line 2783 ----
def error_message(s):
    _printf('\nError - ')
    _printf(_cstr(s))
    _printf('\n')
    _exit(1)

# ---- SOURCEV.cpp line 2800 ----
def allocate_source_memory():
    i = 0
    _printf('Allocating memory for arrays\n')
    cathode.arc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.rc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.vqc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.rcc = new_double_vector(0, (arrd.imm + 1))
    cathode.ec = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.ec0 = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.dec = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.vc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.vc0 = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.dvc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.hc = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.cj = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.cj0 = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.ci = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.si = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.sis = new_double_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.iqc = new_int_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.kst = new_int_vector(0, ((cathode.kt * arrd.imm) + 1))
    cathode.type = new_char_vector(0, ((cathode.kt * arrd.imm) + 1))
    mesh.z = new_double_vector(0, (arrd.ijm + 1))
    mesh.r = new_double_vector(0, (arrd.ijm + 1))
    mesh.rcz = new_double_vector(0, (arrd.ijm + 1))
    mesh.rcr = new_double_vector(0, (arrd.ijm + 1))
    ele.z = new_double_vector(0, (arrd.ijmm + 1))
    ele.r = new_double_vector(0, (arrd.ijmm + 1))
    ele.epsr = new_double_vector(0, (arrd.ijm + 1))
    ele.v = new_double_vector(0, (arrd.ijmm + 1))
    ele.v0 = new_double_vector(0, (arrd.ijmm + 1))
    ele.vsp = new_double_vector(0, (arrd.ijmm + 1))
    ele.vrel = new_double_vector(0, (arrd.ijmm + 1))
    ele.amap = new_double_vector(0, ((arrd.ijm * NPTS) + 1))
    ele.bmap = new_double_vector(0, ((arrd.ijm * NPTS) + 1))
    ele.duv = new_double_vector(0, ((arrd.ijm * NPDS) + 1))
    ele.eflag = new_char_vector(0, (arrd.ijmm + 1))
    ele.fflag = new_char_vector(0, (arrd.ijm + 1))
    ele.iflag = new_int_vector(0, (arrd.ijm + 1))
    ele.f = new_double_vector(0, ((arrd.ijm * NFES) + 1))
    ele.p = new_double_vector(0, ((arrd.ijmm * NPTS) + 1))
    ele.c = new_double_vector(0, (arrd.ijmm + 1))
    ele.c0 = new_double_vector(0, (arrd.ijmm + 1))
    ele.rho = new_double_vector(0, (arrd.ijm + 1))
    ele.q = new_double_vector(0, ((arrd.ijm * NPTS) + 1))
    ele.area = new_double_vector(0, (arrd.ijm + 1))
    ele.vol = new_double_vector(0, (arrd.ijm + 1))
    ele.zcr = new_double_vector(0, (arrd.jmax + 1))
    ele.rcr = new_double_vector(0, (arrd.jmax + 1))
    ele.scr = new_double_vector(0, (arrd.jmax + 1))
    ele.zcr0 = new_double_vector(0, (arrd.jmax + 1))
    ele.rcr0 = new_double_vector(0, (arrd.jmax + 1))
    ele.scr0 = new_double_vector(0, (arrd.jmax + 1))
    ele.icr = new_int_vector(0, (arrd.jmax + 1))
    ele.icr0 = new_int_vector(0, (arrd.jmax + 1))
    ele.vl = new_double_vector(0, (arrd.imm + 1))
    ele.vo = new_double_vector(0, (arrd.jmm + 1))
    ele.vr = new_double_vector(0, (arrd.imm + 1))
    ele.iqi = new_int_vector(0, (arrd.lmax + 1))
    ele.jqi = new_int_vector(0, (arrd.lmax + 1))
    gauss.xg = new_double_vector(0, (NG + 1))
    gauss.pp = new_double_vector(0, (NP + 1))
    gauss.qq = new_double_vector(0, (NP + 1))
    gauss.ss = new_double_vector(0, (NP + 1))
    gauss.tt = new_double_vector(0, (MNLG + 1))
    gauss.ww = new_double_vector(0, (MNG + 1))
    ray.zint = new_double_vector(0, (arrd.lmax + 1))
    ray.rint = new_double_vector(0, (arrd.lmax + 1))
    ray.sint = new_double_vector(0, (arrd.lmax + 1))
    ray.zct = new_double_vector(0, (arrd.lmax + 1))
    ray.rct = new_double_vector(0, (arrd.lmax + 1))
    ray.ci = new_double_vector(0, (arrd.lmax + 1))
    ray.cj = new_double_vector(0, (arrd.lmax + 1))
    ray.kst = new_int_vector(0, (arrd.lmax + 1))
    ray.kexit = new_int_vector(0, (arrd.lmax + 1))
    ray.temi = new_char_vector(0, (arrd.lmax + 1))
    ray.sem = new_double_vector(0, (arrd.imm + 1))
    ray.xqi = new_double_vector(0, (arrd.lmax + 1))
    ray.yqi = new_double_vector(0, (arrd.lmax + 1))
    ray.zqi = new_double_vector(0, (arrd.lmax + 1))
    ray.xdi = new_double_vector(0, (arrd.lmax + 1))
    ray.ydi = new_double_vector(0, (arrd.lmax + 1))
    ray.zdi = new_double_vector(0, (arrd.lmax + 1))
    for i in range(0, (4) + 1, 1):
        ray.out[i] = new_double_vector(0, (arrd.lmax + 1))
    ray.sigma = new_double_vector(0, (arrd.jmm + 1))
    ray.ren = new_double_vector(0, (arrd.jmm + 1))
    ray.renold = new_double_vector(0, (arrd.jmm + 1))

# ---- SOURCEV.cpp line 3030 ----
def read_electrostatic_source_data():
    global fcs_file
    jmax = 0
    read_source_mesh_data()
    read_electrode_data()
    read_boundary_potentials()
    if (param.lp == 'p'):
        _printf('\n')
        fcs_file = open_one_file(param.root, "fcs", "w")
        if param.st:
            jmax = ((ele.jl + mag.jl) if (param.m and (mag.iaxb == 0)) else ele.jl)
            ray.nstep = (_int(_ddiv(10., param.dt)) * jmax)

# ---- SOURCEV.cpp line 3077 ----
def read_source_mesh_data():
    ncolumn = _Box(0)
    nrow = _Box(0)
    ncolumn2 = _Box(0)
    nrow2 = _Box(0)
    i = 0
    j = 0
    k = 0
    ipjp = 0
    iaxis = 0
    i1 = 0
    i2 = 0
    ii = 0
    line_number = _Box(0)
    m = None
    n = None
    m2 = None
    n2 = None
    ncur = 0
    rc = 0.0
    zc0 = 0.0
    zc = 0.0
    signrc = 0.0
    zcat = 0.0
    ifound = 0
    it = _Box(0)
    line = _new_char_array(133)
    m = new_int_vector(0, (arrd.jmax + 1))
    n = new_int_vector(0, (arrd.imax + 1))
    m2 = new_int_vector(0, (arrd.jmax + 1))
    n2 = new_int_vector(0, (arrd.imax + 1))
    ifound = find_line(dat_file, "mesh", line, line_number, it)
    if (not ifound):
        error_message("cannot find MESH as the beginning of FE mesh tables")
    read_one_table_data(mesh.z, m, n, ncolumn, nrow, dat_file, arrd.imax, arrd.jmax)
    read_one_table_data(mesh.r, m2, n2, ncolumn2, nrow2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    read_one_table_data(mesh.rcz, m2, n2, ncolumn2, nrow2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    read_one_table_data(mesh.rcr, m2, n2, ncolumn2, nrow2, dat_file, arrd.imax, arrd.jmax)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    for j in range(1, (ncolumn.v) + 1, 1):
        iaxis = (((j - 1) * arrd.imax) + nrow.v)
        rc = mesh.rcz[(iaxis - 1)]
        if (rc != 0.0):
            if (j == 1):
                zc0 = (mesh.z[iaxis] - rc)
            signrc = (1.0 if (rc > 0.0) else (-1.0))
            zc = (mesh.z[iaxis] - rc)
            if (_fabs((zc - zc0)) < (0.05 * _fabs(rc))):
                if (mesh.r[(iaxis - 1)] > _fabs(rc)):
                    mesh.r[(iaxis - 1)] = _fabs(rc)
                mesh.z[(iaxis - 1)] = (zc0 + (_sqrt(((rc * rc) - (mesh.r[(iaxis - 1)] * mesh.r[(iaxis - 1)]))) * signrc))
    ele.il = (n[nrow.v] - 1)
    ele.jl = (m[ncolumn.v] - 1)
    if (ele.il > arrd.imax):
        error_message("Too many mesh lines in r direction")
    if (ele.jl > arrd.jmax):
        error_message("Too many mesh lines in z direction")
    ele.ip = ((2 * ele.il) + 1)
    ele.jp = ((2 * ele.jl) + 1)
    ncur = nrow.v
    zcat = (-1.e6)
    for k in range(1, (cathode.num) + 1, 1):
        for i in range(1, (nrow.v) + 1, 1):
            if ((n[i] >= _idiv((cathode.it[k][1] + 1), 2)) and (n[i] <= _idiv((cathode.it[k][2] + 1), 2))):
                if ((mesh.rcz[i] > 0.0) and (zcat < mesh.z[i])):
                    zcat = mesh.z[i]
                    ncur = (i + 1)
    for j in range(2, (ncolumn.v) + 1, 1):
        for i in range(2, (nrow.v) + 1, 1):
            set_source_z_and_r_coordinates(m, n, i, j, ncur)
    compact_coordinate_values(ele.z, ele.ip, ele.jp, arrd.imm)
    compact_coordinate_values(ele.r, ele.ip, ele.jp, arrd.imm)
    shift_r_coordinates()
    ipjp = (ele.ip * ele.jp)
    i = ele.ip
    while (i <= ipjp):
        ele.r[i] = 0.0
        i += ele.ip
    for i in range(1, nrow.v, 1):
        i1 = ((2 * n[i]) - 1)
        i2 = ((2 * n[(i + 1)]) - 1)
        for ii in range(i1, i2, 1):
            cathode.rcc[ii] = mesh.rcz[i]
    cathode.rcc[ele.ip] = mesh.rcz[(nrow.v - 1)]
    ray.zent = (ele.z[ele.ip] if (ray.zenread < (-1.e7)) else ray.zenread)
    if (param.lmis == 'y'):
        cathode.num = 1
        for i in range(1, ele.ip, 1):
            if (ele.r[i] > ele.r[(i + 1)]):
                cathode.it[1][1] = i
                cathode.it[1][2] = ele.ip
                break
    if (cathode.it[1][2] > ele.ip):
        cathode.it[1][2] = ele.ip
    delete_int_vector(m, 0)
    delete_int_vector(n, 0)
    delete_int_vector(m2, 0)
    delete_int_vector(n2, 0)

# ---- SOURCEV.cpp line 3254 ----
def read_one_table_data(aux, m, n, ncolumn, nrow, unit, imax, jmax):
    nvalues = 0
    j = 0
    value = None
    value = new_double_vector(0, (jmax + 1))
    nvalues = read_line(unit, value)
    if (nvalues < 2):
        error_message(" Too few principal mesh lines in z direction")
    if (nvalues > jmax):
        error_message("Too many principal mesh lines in z direction")
    ncolumn.v = nvalues
    for j in range(1, (ncolumn.v) + 1, 1):
        m[j] = _int(value[j])
    nrow.v = 0
    while 1:
        nvalues = read_line(unit, value)
        if (nvalues == 0):
            break
        if (nvalues != (ncolumn.v + 1)):
            error_message("Wrong number of coordinates in data table")
        if (_preinc(nrow) > imax):
            error_message("Too many rows of coordinates in data table")
        n[nrow.v] = _int(value[1])
        for j in range(1, (ncolumn.v) + 1, 1):
            if (param.units == 'u'):
                aux[(((j - 1) * imax) + nrow.v)] = (1.e-6 * value[(j + 1)])
            else:
                aux[(((j - 1) * imax) + nrow.v)] = (1.e-3 * value[(j + 1)])
    delete_double_vector(value, 0)

# ---- SOURCEV.cpp line 3321 ----
def check_principal_mesh_numbers(m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2):
    i = 0
    if (ncolumn2 != ncolumn):
        error_message("different column numbers in two input data tables")
    if (nrow2 != nrow):
        error_message("different row numbers in two input data tables")
    for i in range(1, (ncolumn) + 1, 1):
        if (m2[i] != m[i]):
            error_message("different principal mesh numbers in two input data tables")
    for i in range(1, (nrow) + 1, 1):
        if (n2[i] != n[i]):
            error_message("different principal mesh numbers in two input data tables")

# ---- SOURCEV.cpp line 3354 ----
def set_source_z_and_r_coordinates(m, n, i, j, nrow):
    ia = 0
    ib = 0
    ja = 0
    jb = 0
    iaxis = 0
    iaa = 0
    iba = 0
    iab = 0
    ibb = 0
    fjba = 0.0
    rc1 = 0.0
    rc2 = 0.0
    ax = 0.0
    z10 = 0.0
    z20 = 0.0
    zaa = 0.0
    zba = 0.0
    zab = 0.0
    zbb = 0.0
    raa = 0.0
    rba = 0.0
    rab = 0.0
    rbb = 0.0
    rcl = 0.0
    rcr = 0.0
    rct = 0.0
    rcb = 0.0
    ia = ((2 * n[(i - 1)]) - 1)
    ib = ((2 * n[i]) - 1)
    ja = ((2 * m[(j - 1)]) - 1)
    jb = ((2 * m[j]) - 1)
    iaxis = (((j - 2) * arrd.imax) + nrow)
    rc1 = mesh.rcz[(iaxis - 1)]
    rc2 = mesh.rcz[((arrd.imax + iaxis) - 1)]
    fjba = _ddiv(1.0, float((jb - ja)))
    ax = 0.0
    if ((rc1 > 0.0) and (rc2 > 0.0)):
        z10 = set_curvature_centre((iaxis - 1), rc1)
        z20 = set_curvature_centre(((arrd.imax + iaxis) - 1), rc2)
        if (_fabs((z10 - z20)) < (0.001 * rc2)):
            ax = _pow(_ddiv(rc2, rc1), fjba)
    iaa = ((((j - 2) * arrd.imax) + i) - 1)
    iba = (((j - 2) * arrd.imax) + i)
    iab = ((((j - 1) * arrd.imax) + i) - 1)
    ibb = (((j - 1) * arrd.imax) + i)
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
    set_mesh_point_coordinates(ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb, zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, arrd.imm)

# ---- SOURCEV.cpp line 3421 ----
def set_curvature_centre(i, rc):
    z1 = 0.0
    r1 = 0.0
    z2 = 0.0
    r2 = 0.0
    z0 = 0.0
    z21 = 0.0
    r21 = 0.0
    h = 0.0
    b = 0.0
    al = 0.0
    zx = 0.0
    z2 = mesh.z[i]
    r2 = mesh.r[i]
    z1 = mesh.z[(i + 1)]
    r1 = mesh.r[(i + 1)]
    z0 = (0.5 * (z1 + z2))
    z21 = (z2 - z1)
    r21 = (r2 - r1)
    h = (0.5 * _sqrt(((z21 * z21) + (r21 * r21))))
    b = (_sqrt(((rc * rc) - (h * h))) if (_fabs(rc) >= h) else 0.0)
    al = _fabs(_atan2(z21, r21))
    zx = (z0 - (b * _cos(al)))
    return zx

# ---- SOURCEV.cpp line 3458 ----
def set_mesh_point_coordinates(z, r, za, ra, zb, rb, zc, rc, zd, rd, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, imm):
    i = 0
    j = 0
    fjba = 0.0
    fiba = 0.0
    rc21 = 0.0
    rx = 0.0
    u = 0.0
    v = 0.0
    p1x = _Box(0.0)
    p2x = _Box(0.0)
    p3x = _Box(0.0)
    p4x = _Box(0.0)
    p1y = _Box(0.0)
    p2y = _Box(0.0)
    p3y = _Box(0.0)
    p4y = _Box(0.0)
    p1x0 = _Box(0.0)
    p1x1 = _Box(0.0)
    p3x0 = _Box(0.0)
    p3x1 = _Box(0.0)
    p1y0 = _Box(0.0)
    p1y1 = _Box(0.0)
    p3y0 = _Box(0.0)
    p3y1 = _Box(0.0)
    fjba = float((jb - ja))
    fiba = float((ib - ia))
    straight_line_or_circle_arc(p1x0, p1y0, za, ra, zc, rc, rcb, 0.0, (-1.0))
    straight_line_or_circle_arc(p1x1, p1y1, za, ra, zc, rc, rcb, 1.0, (-1.0))
    straight_line_or_circle_arc(p3x0, p3y0, zb, rb, zd, rd, rct, 0.0, (-1.0))
    straight_line_or_circle_arc(p3x1, p3y1, zb, rb, zd, rd, rct, 1.0, (-1.0))
    rc21 = (rc2 - rc1)
    for j in range(ja, (jb) + 1, 1):
        if (ax == 0.0):
            u = _ddiv(float((j - ja)), fjba)
        else:
            rx = ((rc1 * _pow(ax, float((j - ja)))) if ((j - ja) == (2 * _idiv((j - ja), 2))) else ((0.5 * rc1) * (_pow(ax, float(((j - ja) - 1))) + _pow(ax, float(((j - ja) + 1))))))
            u = _ddiv((rx - rc1), rc21)
        straight_line_or_circle_arc(p1x, p1y, za, ra, zc, rc, rcb, u, (-1.0))
        straight_line_or_circle_arc(p3x, p3y, zb, rb, zd, rd, rct, u, (-1.0))
        for i in range(ia, (ib) + 1, 1):
            v = (1.0 - _ddiv(float((i - ia)), fiba))
            straight_line_or_circle_arc(p2x, p2y, za, ra, zb, rb, rcl, v, 1.0)
            straight_line_or_circle_arc(p4x, p4y, zc, rc, zd, rd, rcr, v, 1.0)
            z[(((j - 1) * imm) + i)] = (((((((((1.0 - v) * p1x.v) + ((1.0 - u) * p2x.v)) + (v * p3x.v)) + (u * p4x.v)) - (((1.0 - u) * (1.0 - v)) * p1x0.v)) - ((u * (1 - v)) * p1x1.v)) - (((1.0 - u) * v) * p3x0.v)) - ((u * v) * p3x1.v))
            r[(((j - 1) * imm) + i)] = (((((((((1.0 - v) * p1y.v) + ((1.0 - u) * p2y.v)) + (v * p3y.v)) + (u * p4y.v)) - (((1.0 - u) * (1.0 - v)) * p1y0.v)) - ((u * (1 - v)) * p1y1.v)) - (((1.0 - u) * v) * p3y0.v)) - ((u * v) * p3y1.v))

# ---- SOURCEV.cpp line 3523 ----
def straight_line_or_circle_arc(px, py, x1, y1, x2, y2, rc, t, slt):
    xm = 0.0
    ym = 0.0
    dx = 0.0
    dy = 0.0
    ds = 0.0
    s0 = 0.0
    xc = 0.0
    yc = 0.0
    theta1 = 0.0
    theta2 = 0.0
    theta = 0.0
    signrc = 0.0
    if (rc == 0.0):
        px.v = (x1 + ((x2 - x1) * t))
        py.v = (y1 + ((y2 - y1) * t))
    else:
        signrc = (1.0 if (rc > 0.0) else (-1.0))
        xm = (0.5 * (x1 + x2))
        ym = (0.5 * (y1 + y2))
        dx = (x2 - x1)
        dy = (y2 - y1)
        ds = _sqrt(((dx * dx) + (dy * dy)))
        s0 = ((rc * rc) - ((0.25 * ds) * ds))
        if (s0 < 0.0):
            error_message("Radius of curvature too small")
        else:
            s0 = _sqrt(s0)
        xc = (xm - _ddiv((((signrc * slt) * s0) * dy), ds))
        yc = (ym + _ddiv((((signrc * slt) * s0) * dx), ds))
        theta1 = arctan2((y1 - yc), (x1 - xc))
        theta2 = arctan2((y2 - yc), (x2 - xc))
        if (_fabs((theta2 - theta1)) > (1.01 * constant.pi)):
            if (theta1 < 0.0):
                theta1 += (2. * constant.pi)
            if (theta2 < 0.0):
                theta2 += (2. * constant.pi)
        else:
            if (_fabs((theta2 - theta1)) >= (0.99 * constant.pi)):
                if (slt > 0.0):
                    if ((rc > 0.0) and (theta1 > 0.0)):
                        theta1 -= (2.0 * constant.pi)
                    if ((rc < 0.0) and (theta1 < 0.0)):
                        theta1 += (2.0 * constant.pi)
                if (slt < 0.0):
                    if ((rc > 0.0) and (theta1 < 0.0)):
                        theta1 += (2.0 * constant.pi)
                    if ((rc < 0.0) and (theta1 > 0.0)):
                        theta1 -= (2.0 * constant.pi)
        theta = (theta1 + ((theta2 - theta1) * t))
        px.v = (xc + (_fabs(rc) * _cos(theta)))
        py.v = (yc + (_fabs(rc) * _sin(theta)))

# ---- SOURCEV.cpp line 3587 ----
def arctan2(y, x):
    t = 0.0
    if ((y == 0.0) and (x == 0.0)):
        t = 0.0
    else:
        if (y == 0.0):
            t = (0.0 if (x > 0.0) else constant.pi)
        else:
            t = _atan2(y, x)
    return t

# ---- SOURCEV.cpp line 3607 ----
def compact_coordinate_values(z, ip, jp, imm):
    i = 0
    j = 0
    k = 0
    l = 0
    k = 0
    for j in range(1, (jp) + 1, 1):
        l = ((j - 1) * imm)
        for i in range(1, (ip) + 1, 1):
            z[(k + 1)] = z[(l + 1)]

# ---- SOURCEV.cpp line 3631 ----
def shift_r_coordinates():
    i = 0
    n = 0
    rmin = 0.0
    n = (ele.ip * ele.jp)
    rmin = ele.r[1]
    for i in range(1, (n) + 1, 1):
        if (ele.r[i] < rmin):
            rmin = ele.r[i]
    ele.rshift = ((-rmin) if (rmin < 0.0) else 0.0)
    for i in range(1, (n) + 1, 1):
        ele.r[i] += ele.rshift

# ---- SOURCEV.cpp line 3661 ----
def read_electrode_data():
    i = 0
    j = 0
    k = 0
    ia = 0
    ib = 0
    ja = 0
    jb = 0
    ia2 = 0
    ib2 = 0
    ja2 = 0
    jb2 = 0
    ipjp = 0
    iljl = 0
    nvalues = 0
    value = _new_double_array(50)
    ve = 0.0
    epsr0 = 0.0
    ipjp = (ele.ip * ele.jp)
    for i in range(1, (ipjp) + 1, 1):
        ele.v[i] = 0.0
        ele.eflag[i] = '0'
    iljl = (ele.il * ele.jl)
    for i in range(1, (iljl) + 1, 1):
        ele.iflag[i] = 0
        ele.epsr[i] = 1.0
    ele.jelax = 0
    for i in range(1, (ele.il) + 1, 1):
        ele.iflag[i] = 1
    for i in range(((iljl - ele.il) + 1), (iljl) + 1, 1):
        ele.iflag[i] = 2
    i = 1
    for j in range(1, (ele.jl) + 1, 1):
        ele.iflag[i] += 3
        i += ele.il
    while 1:
        nvalues = read_line(dat_file, value)
        if (nvalues == 0):
            break
        if (nvalues != 5):
            error_message("Wrong in electrode data")
        ja = _int(value[1])
        jb = _int(value[2])
        ia = _int(value[3])
        ib = _int(value[4])
        ve = value[5]
        if (((ib == (ele.il + 1)) and (ja < jb)) and (ja > ele.jelax)):
            ele.jelax = ja
        ja2 = (1 if (ja == 1) else ((ja + ja) - 2))
        jb2 = ((ele.jp - 2) if (jb == (ele.jl + 1)) else ((jb + jb) - 2))
        ia2 = (1 if (ia == 1) else ((ia + ia) - 2))
        ib2 = ((ib + ib) - 2)
        for j in range(ja2, (jb2) + 1, 1):
            k = ((j - 1) * (ele.ip - 1))
            for i in range(ia2, (ib2) + 1, 1):
                ele.v[(k + i)] = ve
                ele.eflag[(k + i)] = '1'
        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 0)
    while 1:
        nvalues = read_line(dat_file, value)
        if (nvalues == 0):
            break
        if (nvalues != 5):
            error_message("Wrong in dielectrics data")
        ja = _int(value[1])
        jb = _int(value[2])
        ia = _int(value[3])
        ib = _int(value[4])
        epsr0 = value[5]
        for j in range(ja, jb, 1):
            k = ((j - 1) * ele.il)
            for i in range(ia, ib, 1):
                ele.epsr[(k + i)] = epsr0
        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 1)

# ---- SOURCEV.cpp line 3785 ----
def set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, il, jl, iflag, id):
    k = 0
    k1 = 0
    k2 = 0
    ka = 0
    kb = 0
    kc = 0
    kd = 0
    if ((ja == 1) and (jb == 1)):
        return
    kc = ((((ja - 1) * il) + ib) - 1)
    kd = ((((jb - 2) * il) + ib) - 1)
    ka = ((kc - (ib - ia)) + 1)
    kb = ((kd - (ib - ia)) + 1)
    if (kc < kd):
        k2 = kc
        while (k2 <= kd):
            k1 = ((k2 - (ib - ia)) + 1)
            if (k1 < k2):
                for k in range(k1, (k2) + 1, 1):
                    iflag[k] = (10 if (id == 0) else 11)
            k2 += il
    if (ja > 2):
        for k in range((ka - il), ((kc - il)) + 1, 1):
            if (iflag[k] < 10):
                iflag[k] += 2
    if (jb < jl):
        for k in range((kb + il), ((kd + il)) + 1, 1):
            if (iflag[k] < 10):
                iflag[k] += 1
    if (ia > 2):
        k = (ka - 1)
        while (k <= (kb - 1)):
            if (iflag[k] < 10):
                iflag[k] += 6
            k += il
    if (ib < il):
        k = (kc + 1)
        while (k <= (kd + 1)):
            iflag[k] += 3
            k += il

# ---- SOURCEV.cpp line 3842 ----
def read_boundary_potentials():
    i = 0
    j = 0
    k = 0
    kmax = 0
    j0 = 0
    j1 = 0
    k0 = 0
    k1 = 0
    ijl0 = 0
    ijp0 = 0
    z1 = None
    r1 = None
    s1 = None
    kmax = (arrd.imm if (arrd.imm > arrd.jmm) else arrd.jmm)
    z1 = new_double_vector(0, (kmax + 1))
    r1 = new_double_vector(0, (kmax + 1))
    s1 = new_double_vector(0, (kmax + 1))
    for i in range(1, (ele.ip) + 1, 1):
        z1[i] = ele.z[i]
        r1[i] = ele.r[i]
    set_arc_lengths_along_boundary(s1, z1, r1, ele.ip)
    read_potentials_along_boundary(ele.vl, s1, (ele.il + 1))
    for i in range(1, (ele.il) + 1, 1):
        if (ele.iflag[i] == 10):
            k0 = ((i + i) - 1)
            k1 = (k0 + 1)
            if ((ele.v[k0] != ele.vl[k0]) or (ele.v[k1] != ele.vl[k1])):
                error_message("Left Boundary Potentials do not agree with Electrode Potentials")
    ele.vcat = ele.vl[cathode.it[1][1]]
    k = 1
    for j in range(1, (ele.jp) + 1, 1):
        z1[j] = ele.z[k]
        r1[j] = ele.r[k]
        k += ele.ip
    set_arc_lengths_along_boundary(s1, z1, r1, ele.jp)
    read_potentials_along_boundary(ele.vo, s1, (ele.jl + 1))
    i = 1
    for j in range(1, (ele.jl) + 1, 1):
        if (ele.iflag[i] == 10):
            j0 = ((j + j) - 1)
            k0 = ((((2 * j) - 2) * (ele.ip - 1)) + 1)
            if (j < ele.jl):
                j1 = (j0 + 1)
                k1 = ((k0 + ele.ip) - 1)
            else:
                j1 = j0
                k1 = k0
            if ((ele.v[k0] != ele.vo[j0]) or (ele.v[k1] != ele.vo[j1])):
                error_message("Outer Boundary Potentials do not agree with Electrode Potentials")
        i += ele.il
    k = (((ele.jp - 1) * ele.ip) + 1)
    for i in range(1, (ele.ip) + 1, 1):
        z1[i] = ele.z[k]
        r1[i] = ele.r[k]
        k += 1
    set_arc_lengths_along_boundary(s1, z1, r1, ele.ip)
    read_potentials_along_boundary(ele.vr, s1, (ele.il + 1))
    ijl0 = ((ele.il * ele.jl) - ele.il)
    ijp0 = ((((ele.ip - 1) * (ele.jp - 2)) - ele.ip) + 1)
    for i in range(1, (ele.il) + 1, 1):
        if (ele.iflag[(ijl0 + i)] == 10):
            j0 = ((i + i) - 1)
            j1 = (j0 + 1)
            k0 = (((ijp0 + i) + i) - 1)
            k1 = (k0 + 1)
            if ((ele.v[k0] != ele.vr[j0]) or (ele.v[k1] != ele.vr[j1])):
                error_message("Right Boundary Potentials do not agree with Electrode Potentials")
    delete_double_vector(z1, 0)
    delete_double_vector(r1, 0)
    delete_double_vector(s1, 0)

# ---- SOURCEV.cpp line 3973 ----
def set_arc_lengths_along_boundary(s1, z1, r1, ip):
    i = 0
    dz = 0.0
    dr = 0.0
    s1[1] = 0.0
    for i in range(2, (ip) + 1, 1):
        dz = (z1[i] - z1[(i - 1)])
        dr = (r1[i] - r1[(i - 1)])
        s1[i] = (s1[(i - 1)] + _sqrt(((dz * dz) + (dr * dr))))

# ---- SOURCEV.cpp line 4000 ----
def read_potentials_along_boundary(vl, s1, iboun):
    nvalues = 0
    ia = 0
    ib = 0
    ia2 = 0
    ib2 = 0
    i = 0
    i2 = 0
    value = _new_double_array(50)
    va = 0.0
    vb = 0.0
    x = 0.0
    nvalues = read_line(dat_file, value)
    if (nvalues != 2):
        error_message("Wrong data in boundary potentials")
    ib = _int(value[1])
    vb = value[2]
    if (ib != 1):
        error_message("Wrong data in boundary potentials")
    while True:
        ia = ib
        va = vb
        nvalues = read_line(dat_file, value)
        if (nvalues != 2):
            error_message("Wrong data in boundary potentials")
        ib = _int(value[1])
        if (ib > iboun):
            error_message("Wrong data in boundary potentials")
        vb = value[2]
        ia2 = ((ia + ia) - 1)
        ib2 = ((ib + ib) - 1)
        x = _ddiv((vb - va), (s1[ib2] - s1[ia2]))
        for i in range(ia, (ib) + 1, 1):
            i2 = ((i + i) - 1)
            vl[i2] = (va + ((s1[i2] - s1[ia2]) * x))
            if (i < ib):
                vl[(i2 + 1)] = (va + ((s1[(i2 + 1)] - s1[ia2]) * x))
        if not (ib != iboun):
            break

# ---- SOURCEV.cpp line 4060 ----
def read_magnetic_lens_data():
    if (param.m == 1):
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

# ---- SOURCEV.cpp line 4091 ----
def open_mag_lens_files():
    global mlaxb_file, mldat_file, mlpot_file
    if (title.rootm[0] == '\x00'):
        _printf('\nEnter Magnetic Lens Root Filename:     ')
        _gets(title.rootm)
    _printf('\nOpening files:\n\n')
    if mag.iaxb:
        mlaxb_file = open_one_file(title.rootm, "axb", "r")
    else:
        mldat_file = open_one_file(title.rootm, "dat", "r")
        mlpot_file = open_one_file(title.rootm, "pot", "r")

# ---- SOURCEV.cpp line 4120 ----
def set_mag_lens_array_dimensions():
    nvalues = 0
    i = 0
    line = _new_char_array(133)
    term = _new_char_array(11)
    value = _new_double_array(250)
    if mag.iaxb:
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        arrd.jmaxb = 0
        while True:
            nvalues = read_line(mlaxb_file, value)
            if (nvalues == 2):
                arrd.jmaxb += 1
            else:
                break
            if not 1:
                break
        _rewind(mlaxb_file)
    else:
        read_line(mlpot_file, value)
        read_line(mlpot_file, value)
        _fgets(line, 132, mlpot_file)
        for i in range(0, (9) + 1, 1):
            term[i] = _tolower(_int(line[(i + 9)]))
        term[10] = '\x00'
        mag.ksv = 0
        if (_strcmp(term, "potentials") == 0):
            mag.ksv = 1
        if (_strcmp(term, "magnetic f") == 0):
            mag.ksv = 2
        if (mag.ksv == 0):
            error_message("Wrong version of magnetic lens program has been used")
        _rewind(mlpot_file)
        read_line(mldat_file, value)
        nvalues = read_line(mldat_file, value)
        mag.nsym = (_int(value[2]) if (nvalues >= 2) else 0)
        read_line(mldat_file, value)
        nvalues = read_line(mldat_file, value)
        arrd.jmaxl0 = _int(value[nvalues])
        arrd.jmaxl = (arrd.jmaxl0 if (mag.nsym == 0) else ((2 * arrd.jmaxl0) - 1))
        while 1:
            nvalues = read_line(mldat_file, value)
            if (nvalues == 0):
                break
            arrd.imaxl = _int(value[1])
        _rewind(mldat_file)
        arrd.imml = ((2 * arrd.imaxl) - 1)
        arrd.jmml = ((2 * arrd.jmaxl) - 1)
        arrd.ijml = (arrd.imaxl * arrd.jmaxl)
        arrd.ijmml = (arrd.imml * arrd.jmml)

# ---- SOURCEV.cpp line 4216 ----
def allocate_mag_lens_memory():
    if mag.iaxb:
        mag.z0 = new_double_vector(0, (arrd.jmaxb + 1))
        mag.b0 = new_double_vector(0, (arrd.jmaxb + 1))
        mag.zax = new_double_vector(0, (arrd.jmm + 1))
        mag.b = new_double_vector(0, (arrd.jmm + 1))
        mag.b1 = new_double_vector(0, (arrd.jmm + 1))
        mag.b2 = new_double_vector(0, (arrd.jmm + 1))
        mag.b3 = new_double_vector(0, (arrd.jmm + 1))
    else:
        meshl.z = new_double_vector(0, (arrd.ijml + 1))
        meshl.r = new_double_vector(0, (arrd.ijml + 1))
        meshl.rcz = new_double_vector(0, (arrd.ijml + 1))
        meshl.rcr = new_double_vector(0, (arrd.ijml + 1))
        mag.z = new_double_vector(0, (arrd.ijmml + 1))
        mag.r = new_double_vector(0, (arrd.ijmml + 1))
        mag.v = new_double_vector(0, (arrd.ijmml + 1))
        mag.amap = new_double_vector(0, ((arrd.ijml * NPTS) + 1))
        mag.bmap = new_double_vector(0, ((arrd.ijml * NPTS) + 1))
        mag.duv = new_double_vector(0, ((arrd.ijml * NPDS) + 1))
        mag.iflag = new_int_vector(0, (arrd.ijml + 1))
        mag.fflag = new_char_vector(0, (arrd.ijml + 1))
        mag.iqi = new_int_vector(0, (arrd.lmax + 1))
        mag.jqi = new_int_vector(0, (arrd.lmax + 1))

# ---- SOURCEV.cpp line 4273 ----
def read_magnetic_lens_title():
    value = _new_double_array(50)
    title.titlem[0] = ' '
    title.titlem[1] = '\n'
    if mag.iaxb:
        _fgets(title.titlem, 132, mlaxb_file)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
        read_line(mlaxb_file, value)
    else:
        _fgets(title.titlem, 132, mldat_file)
        read_line(mldat_file, value)
        read_line(mldat_file, value)

# ---- SOURCEV.cpp line 4310 ----
def read_axial_magnetic_fields():
    i = 0
    j = 0
    ipjp = 0
    value = _new_double_array(50)
    zmin = 0.0
    zmax = 0.0
    dz = 0.0
    b01 = None
    b02 = None
    b03 = None
    mag.jmaxb = arrd.jmaxb
    b01 = new_double_vector(0, (mag.jmaxb + 1))
    b02 = new_double_vector(0, (mag.jmaxb + 1))
    b03 = new_double_vector(0, (mag.jmaxb + 1))
    zmax = ele.z[1]
    zmin = zmax
    ipjp = (ele.ip * ele.jp)
    for i in range(1, (ipjp) + 1, 1):
        if (zmin > ele.z[i]):
            zmin = ele.z[i]
        if (zmax < ele.z[i]):
            zmax = ele.z[i]
    dz = _ddiv((zmax - zmin), float(ele.jp))
    mag.zax[1] = zmin
    for j in range(2, ele.jp, 1):
        mag.zax[j] = (mag.zax[(j - 1)] + dz)
    mag.zax[ele.jp] = zmax
    for i in range(1, (mag.jmaxb) + 1, 1):
        read_line(mlaxb_file, value)
        mag.z0[i] = (((1.e-6 * value[1]) + mag.zml) if (param.units == 'u') else ((1.e-3 * value[1]) + mag.zml))
        mag.b0[i] = value[2]
    _rewind(mlaxb_file)
    calculate_derivatives(mag.z0, mag.b0, mag.jmaxb, b01)
    calculate_derivatives(mag.z0, b01, mag.jmaxb, b02)
    calculate_derivatives(mag.z0, b02, mag.jmaxb, b03)
    interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, mag.zax, mag.b, arrd.jmm)
    interpolate_flux_densities(mag.z0, b01, mag.jmaxb, mag.zax, mag.b1, arrd.jmm)
    interpolate_flux_densities(mag.z0, b02, mag.jmaxb, mag.zax, mag.b2, arrd.jmm)
    interpolate_flux_densities(mag.z0, b03, mag.jmaxb, mag.zax, mag.b3, arrd.jmm)
    delete_double_vector(b01, 0)
    delete_double_vector(b02, 0)
    delete_double_vector(b03, 0)

# ---- SOURCEV.cpp line 4382 ----
def calculate_derivatives(z, b, n, b1):
    i = 0
    s = None
    a = None
    d = None
    s = new_double_vector(0, (n + 1))
    a = new_double_vector(0, (n + 1))
    d = new_double_vector(0, (n + 1))
    calculate_cubic_spline_coefficients(z, b, n, s, a, d)
    for i in range(1, n, 1):
        b1[i] = (_ddiv((b[(i + 1)] - b[i]), d[i]) - _ddiv((((s[i] + s[i]) + s[(i + 1)]) * d[i]), 6.0))
    b1[n] = (_ddiv((b[n] - b[(n - 1)]), d[(n - 1)]) + _ddiv((s[(n - 1)] * d[(n - 1)]), 6.0))
    delete_double_vector(s, 0)
    delete_double_vector(a, 0)
    delete_double_vector(d, 0)

# ---- SOURCEV.cpp line 4416 ----
def calculate_cubic_spline_coefficients(x, y, n, s, a, d):
    i = 0
    j = 0
    p = 0.0
    for i in range(1, n, 1):
        d[i] = (x[(i + 1)] - x[i])
    for i in range(2, n, 1):
        s[i] = (6.0 * (_ddiv((y[(i + 1)] - y[i]), d[i]) - _ddiv((y[i] - y[(i - 1)]), d[(i - 1)])))
        a[i] = (2.0 * (d[(i - 1)] + d[i]))
    for i in range(3, n, 1):
        p = _ddiv(d[(i - 1)], a[(i - 1)])
        s[i] -= (p * s[(i - 1)])
        a[i] -= (p * d[(i - 1)])
    s[(n - 1)] = _ddiv(s[(n - 1)], a[(n - 1)])
    for j in range(2, (n - 1), 1):
        i = (n - j)
        s[i] = _ddiv((s[i] - (d[i] * s[(i + 1)])), a[i])
    s[1] = 0.0
    s[n] = 0.0

# ---- SOURCEV.cpp line 4471 ----
def interpolate_flux_densities(z0, b0, n0, z, b, n):
    _state = 0
    _brk = False
    _LB = {'label1': 1, 'label2': 2, 'label3': 3, 'label4': 4}
    while True:
        try:
            if _state <= 0:
                i = 0
                j = 0
                k = 0
                jp = 0
                s = None
                t = None
                u = None
                h = 0.0
                as_ = 0.0
                bs = 0.0
                cs = 0.0
                ds = 0.0
                d1 = 0.0
                d2 = 0.0
                s = new_double_vector(0, (n0 + 1))
                t = new_double_vector(0, (n0 + 1))
                u = new_double_vector(0, (n0 + 1))
                calculate_cubic_spline_coefficients(z0, b0, n0, s, t, u)
                i = 1
                j = 0
                _state = 1
            if _state <= 1:
                j += 1
                jp = (j + 1)
                if (jp > n0):
                    raise _Goto('label4')
                h = (z0[jp] - z0[j])
                as_ = _ddiv(s[j], (6.0 * h))
                bs = _ddiv(s[jp], (6.0 * h))
                cs = (_ddiv(b0[j], h) - _ddiv((s[j] * h), 6.0))
                ds = (_ddiv(b0[jp], h) - _ddiv((s[jp] * h), 6.0))
                _state = 2
            if _state <= 2:
                if (z[i] <= z0[1]):
                    b[i] = b0[1]
                    raise _Goto('label3')
                if (z[i] >= z0[n0]):
                    b[i] = b0[n0]
                    raise _Goto('label3')
                if (z[i] > z0[jp]):
                    raise _Goto('label1')
                else:
                    d1 = (z0[jp] - z[i])
                    d2 = (z[i] - z0[j])
                    b[i] = ((((((as_ * d1) * d1) * d1) + (((bs * d2) * d2) * d2)) + (cs * d1)) + (ds * d2))
                _state = 3
            if _state <= 3:
                i += 1
                if ((i <= n) and (jp <= n0)):
                    raise _Goto('label2')
                _state = 4
            if _state <= 4:
                if ((jp > n0) and (i < n)):
                    for k in range(1, (n) + 1, 1):
                        b[k] = b0[n0]
                delete_double_vector(s, 0)
                delete_double_vector(t, 0)
                delete_double_vector(u, 0)
                _state = 5
            break
        except _Goto as _g:
            _state = _LB.get(_g.name)
            if _state is None:
                raise
            continue

# ---- SOURCEV.cpp line 4570 ----
def read_magnetic_lens_mesh_data():
    ncolumn = _Box(0)
    nrow = _Box(0)
    ncolumn2 = _Box(0)
    nrow2 = _Box(0)
    i = 0
    j = 0
    k = 0
    l = 0
    ipjp0 = 0
    ipjp = 0
    m = None
    n = None
    m2 = None
    n2 = None
    zsym = 0.0
    m = new_int_vector(0, (arrd.jmaxl0 + 1))
    n = new_int_vector(0, (arrd.imaxl + 1))
    m2 = new_int_vector(0, (arrd.jmaxl0 + 1))
    n2 = new_int_vector(0, (arrd.imaxl + 1))
    read_one_table_data(meshl.z, m, n, ncolumn, nrow, mldat_file, arrd.imaxl, arrd.jmaxl0)
    read_one_table_data(meshl.r, m2, n2, ncolumn2, nrow2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    read_one_table_data(meshl.rcz, m2, n2, ncolumn2, nrow2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    read_one_table_data(meshl.rcr, m2, n2, ncolumn2, nrow2, mldat_file, arrd.imaxl, arrd.jmaxl0)
    check_principal_mesh_numbers(m, n, m2, n2, ncolumn.v, nrow.v, ncolumn2.v, nrow2.v)
    mag.il = (n[nrow.v] - 1)
    mag.jl0 = (m[ncolumn.v] - 1)
    mag.jl = (mag.jl0 if (mag.nsym == 0) else (2 * mag.jl0))
    if (mag.il > arrd.imaxl):
        error_message("Too many mesh lines in r direction")
    if (mag.jl > arrd.jmaxl):
        error_message("Too many mesh lines in z direction")
    mag.ip = ((2 * mag.il) + 1)
    mag.jp0 = ((2 * mag.jl0) + 1)
    mag.jp = ((2 * mag.jl) + 1)
    for j in range(2, (ncolumn.v) + 1, 1):
        for i in range(2, (nrow.v) + 1, 1):
            set_mag_lens_z_and_r_coordinates(m, n, i, j)
    compact_coordinate_values(mag.z, mag.ip, mag.jp0, arrd.imml)
    compact_coordinate_values(mag.r, mag.ip, mag.jp0, arrd.imml)
    if (mag.nsym == 1):
        ipjp0 = (mag.ip * mag.jp0)
        zsym = mag.z[ipjp0]
        for j in range((mag.jp0 + 1), (mag.jp) + 1, 1):
            for i in range(1, (mag.ip) + 1, 1):
                k = (((j - 1) * mag.ip) + i)
                l = (((((2 * mag.jp0) - j) - 1) * mag.ip) + i)
                mag.z[k] = ((2.0 * zsym) - mag.z[l])
                mag.r[k] = mag.r[l]
    ipjp = (mag.ip * mag.jp)
    i = mag.ip
    while (i <= ipjp):
        mag.r[i] = 0.0
        i += mag.ip
    for i in range(1, (ipjp) + 1, 1):
        mag.z[i] += mag.zml
    delete_int_vector(m, 0)
    delete_int_vector(n, 0)
    delete_int_vector(m2, 0)
    delete_int_vector(n2, 0)

# ---- SOURCEV.cpp line 4681 ----
def set_mag_lens_z_and_r_coordinates(m, n, i, j):
    ia = 0
    ib = 0
    ja = 0
    jb = 0
    iaa = 0
    iba = 0
    iab = 0
    ibb = 0
    zaa = 0.0
    zba = 0.0
    zab = 0.0
    zbb = 0.0
    raa = 0.0
    rba = 0.0
    rab = 0.0
    rbb = 0.0
    rcl = 0.0
    rcr = 0.0
    rct = 0.0
    rcb = 0.0
    ia = ((2 * n[(i - 1)]) - 1)
    ib = ((2 * n[i]) - 1)
    ja = ((2 * m[(j - 1)]) - 1)
    jb = ((2 * m[j]) - 1)
    iaa = ((((j - 2) * arrd.imaxl) + i) - 1)
    iba = (((j - 2) * arrd.imaxl) + i)
    iab = ((((j - 1) * arrd.imaxl) + i) - 1)
    ibb = (((j - 1) * arrd.imaxl) + i)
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
    set_mesh_point_coordinates(mag.z, mag.r, zba, rba, zaa, raa, zbb, rbb, zab, rab, rcl, rcr, rct, rcb, 0.0, 0.0, 0.0, ja, jb, ia, ib, arrd.imml)

# ---- SOURCEV.cpp line 4731 ----
def read_polepiece_data():
    i = 0
    j = 0
    ia = 0
    ib = 0
    ja = 0
    jb = 0
    jax = 0
    jbx = 0
    iljl = 0
    nvalues = 0
    value = _new_double_array(50)
    iljl = (mag.il * mag.jl)
    for i in range(1, (iljl) + 1, 1):
        mag.iflag[i] = 0
    for i in range(1, (mag.il) + 1, 1):
        mag.iflag[i] = 1
    for i in range(((iljl - mag.il) + 1), (iljl) + 1, 1):
        mag.iflag[i] = 2
    i = 1
    for j in range(1, (mag.jl) + 1, 1):
        mag.iflag[i] += 3
        i += mag.il
    while 1:
        nvalues = read_line(mldat_file, value)
        if (nvalues == 0):
            break
        if (nvalues != 5):
            error_message("Wrong in polepiece data")
        ja = _int(value[1])
        jb = _int(value[2])
        ia = _int(value[3])
        ib = _int(value[4])
        set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0)
        if (mag.nsym == 1):
            jax = ((2 * (mag.jl0 + 1)) - jb)
            jbx = ((2 * (mag.jl0 + 1)) - ja)
            set_flags_inside_or_adjacent_to_material(jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0)
    if (mag.ksv == 2):
        while True:
            nvalues = read_line(mldat_file, value)
            if (nvalues > 4):
                ja = _int(value[1])
                jb = _int(value[2])
                ia = _int(value[3])
                ib = _int(value[4])
                set_flags_inside_or_adjacent_to_material(ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0)
                if (mag.nsym == 1):
                    jax = ((2 * (mag.jl0 + 1)) - jb)
                    jbx = ((2 * (mag.jl0 + 1)) - ja)
                    set_flags_inside_or_adjacent_to_material(jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0)
            else:
                if (nvalues == 0):
                    break
                else:
                    error_message("Wrong data specifying coil windings")
            if not 1:
                break
    read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    nvalues = read_line(mlpot_file, value)
    if (nvalues > 0):
        mag.ani = value[1]
    else:
        error_message("Wrong version of magnetic lens program has been used")
    _rewind(mlpot_file)

# ---- SOURCEV.cpp line 4838 ----
def read_magnetic_potentials():
    i = 0
    j = 0
    k = 0
    l = 0
    j5 = 0
    ja = 0
    jb = 0
    jc = 0
    ipjp = 0
    ipjp0 = 0
    value = _new_double_array(50)
    factor = 0.0
    vc = 0.0
    pi2 = 0.0
    read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    j5 = (_idiv((mag.jp0 + 4), 5) * 5)
    for jc in range(5, (j5) + 1, 5):
        ja = (jc - 4)
        jb = jc
        if (jb > mag.jp0):
            jb = mag.jp0
        read_line(mlpot_file, value)
        for i in range(1, (mag.ip) + 1, 1):
            read_line(mlpot_file, value)
            k = 1
            for j in range(ja, (jb) + 1, 1):
                mag.v[(((j - 1) * mag.ip) + i)] = value[(k + 1)]
        read_line(mlpot_file, value)
    read_line(mlpot_file, value)
    ipjp = (mag.ip * mag.jp)
    if (mag.nsym == 1):
        if (mag.ksv == 1):
            ipjp0 = (mag.ip * mag.jp0)
            vc = mag.v[ipjp0]
            for j in range((mag.jp0 + 1), (mag.jp) + 1, 1):
                for i in range(1, (mag.ip) + 1, 1):
                    k = (((j - 1) * mag.ip) + i)
                    l = (((((2 * mag.jp0) - j) - 1) * mag.ip) + i)
                    mag.v[k] = ((2.0 * vc) - mag.v[l])
        else:
            for j in range((mag.jp0 + 1), (mag.jp) + 1, 1):
                for i in range(1, (mag.ip) + 1, 1):
                    k = (((j - 1) * mag.ip) + i)
                    l = (((((2 * mag.jp0) - j) - 1) * mag.ip) + i)
                    mag.v[k] = mag.v[l]
    if (mag.ksv == 2):
        pi2 = (8.0 * _atan(1.0))
        for i in range(1, (ipjp) + 1, 1):
            mag.v[i] /= pi2
    factor = _ddiv(mag.at, mag.ani)
    for i in range(1, (ipjp) + 1, 1):
        mag.v[i] *= factor

# ---- SOURCEV.cpp line 4933 ----
def initialize_some_variables():
    i = 0
    j = 0
    ikt = 0
    ijpt = 0
    iljl = 0
    zsmax = 0.0
    zmmax = 0.0
    param.iter = 0
    cathode.curold = 0.0
    ikt = (arrd.imm * cathode.kt)
    for i in range(1, (ikt) + 1, 1):
        cathode.cj0[i] = 0.0
    cathode.c = 0.5
    cathode.err_cur = 1.0
    cathode.err_cur0 = 1.0
    ijpt = (arrd.ijm * NPTS)
    for i in range(1, (ijpt) + 1, 1):
        ele.q[i] = 0.0
    for j in range(1, (arrd.jmax) + 1, 1):
        ray.renold[j] = 0.0
    if ((param.m == 1) and (mag.iaxb == 0)):
        iljl = (mag.il * mag.jl)
        for i in range(1, (iljl) + 1, 1):
            mag.fflag[i] = '0'
    if ((ele.jelax > 0) and (cathode.it[1][2] == ele.ip)):
        ray.zexit = ele.z[(((2 * ele.jelax) - 1) * ele.ip)]
    else:
        zsmax = ele.z[(ele.ip * ele.jp)]
        zmmax = (mag.z[(mag.ip * mag.jp)] if ((param.m == 1) and (mag.iaxb == 0)) else (-1.e7))
        if (zsmax > zmmax):
            ray.zexit = zsmax
        else:
            ray.zexit = zmmax
    if (ray.zexit > ray.zexread):
        ray.zexit = ray.zexread
    ray.zleft = 1.e6
    for i in range(1, (ele.ip) + 1, 1):
        if (ray.zleft > ele.z[i]):
            ray.zleft = ele.z[i]
    ray.t0 = 0.0
    ray.lexit = 0
    ray.recl = (2 * 8)
    ray.itstep = 0

# ---- SOURCEV.cpp line 4999 ----
def set_source_and_ml_mapping_coefficients():
    set_mapping_coefficients_array(ele.z, ele.r, ele.amap, ele.bmap, ele.il, ele.jl)
    if ((param.m == 1) and (mag.iaxb == 0)):
        set_mapping_coefficients_array(mag.z, mag.r, mag.amap, mag.bmap, mag.il, mag.jl)

# ---- SOURCEV.cpp line 5018 ----
def set_mapping_coefficients_array(z, r, amap, bmap, il, jl):
    il1 = 0
    ip = 0
    i = 0
    j = 0
    k = 0
    l = 0
    i2 = 0
    j2 = 0
    kp = 0
    kq = 0
    z1 = 0.0
    z2 = 0.0
    z3 = 0.0
    z4 = 0.0
    z5 = 0.0
    z6 = 0.0
    z7 = 0.0
    z8 = 0.0
    z9 = 0.0
    r1 = 0.0
    r2 = 0.0
    r3 = 0.0
    r4 = 0.0
    r5 = 0.0
    r6 = 0.0
    r7 = 0.0
    r8 = 0.0
    r9 = 0.0
    il1 = (il + 1)
    ip = ((il + il) + 1)
    l = 0
    for j in range(1, (jl) + 1, 1):
        j2 = ((j + j) - 2)
        for i in range(1, (il1) + 1, 1):
            if (i < il1):
                i2 = ((i + i) - 1)
                k = ((j2 * ip) + i2)
                kp = (k + ip)
                kq = (kp + ip)
                z1 = z[k]
                z2 = z[(k + 1)]
                z3 = z[(k + 2)]
                z4 = z[kp]
                z5 = z[(kp + 1)]
                z6 = z[(kp + 2)]
                z7 = z[kq]
                z8 = z[(kq + 1)]
                z9 = z[(kq + 2)]
                r1 = r[k]
                r2 = r[(k + 1)]
                r3 = r[(k + 2)]
                r4 = r[kp]
                r5 = r[(kp + 1)]
                r6 = r[(kp + 2)]
                r7 = r[kq]
                r8 = r[(kq + 1)]
                r9 = r[(kq + 2)]
            else:
                z1 = z3
                z3 = z[k]
                z4 = z6
                z6 = z[kp]
                z7 = z9
                z9 = z[kq]
                r1 = 0.0
                r2 = (-r2)
                r3 = (-r[k])
                r4 = 0.0
                r5 = (-r5)
                r6 = (-r[kp])
                r7 = 0.0
                r8 = (-r8)
                r9 = (-r[kq])
            amap[(l + 1)] = z5
            amap[(l + 2)] = (0.5 * ((-z2) + z8))
            amap[(l + 3)] = (0.5 * (z4 - z6))
            amap[(l + 4)] = (0.25 * ((((-z1) + z3) + z7) - z9))
            amap[(l + 5)] = (0.5 * (((z8 - z5) - z5) + z2))
            amap[(l + 6)] = (0.5 * (((z4 - z5) - z5) + z6))
            amap[(l + 7)] = (0.25 * (((((((z1 - z3) - z4) - z4) + z6) + z6) + z7) - z9))
            amap[(l + 8)] = (0.25 * ((((((((-z1) + z2) + z2) - z3) + z7) - z8) - z8) + z9))
            amap[(l + 9)] = (0.25 * ((((((((((((z1 - z2) - z2) + z3) - z4) - z4) + (4.0 * z5)) - z6) - z6) + z7) - z8) - z8) + z9))
            bmap[(l + 1)] = r5
            bmap[(l + 2)] = (0.5 * ((-r2) + r8))
            bmap[(l + 3)] = (0.5 * (r4 - r6))
            bmap[(l + 4)] = (0.25 * ((((-r1) + r3) + r7) - r9))
            bmap[(l + 5)] = (0.5 * (((r8 - r5) - r5) + r2))
            bmap[(l + 6)] = (0.5 * (((r4 - r5) - r5) + r6))
            bmap[(l + 7)] = (0.25 * (((((((r1 - r3) - r4) - r4) + r6) + r6) + r7) - r9))
            bmap[(l + 8)] = (0.25 * ((((((((-r1) + r2) + r2) - r3) + r7) - r8) - r8) + r9))
            bmap[(l + 9)] = (0.25 * ((((((((((((r1 - r2) - r2) + r3) - r4) - r4) + (4.0 * r5)) - r6) - r6) + r7) - r8) - r8) + r9))
            l += NPTS

# ---- SOURCEV.cpp line 5123 ----
def read_initial_ray_conditions():
    nvalues = 0
    value = _new_double_array(50)
    zi = _Box(0.0)
    xi = _Box(0.0)
    yi = _Box(0.0)
    xdi = _Box(0.0)
    ydi = _Box(0.0)
    vi = _Box(0.0)
    ei = 0.0
    eth = 0.0
    vdot = 0.0
    sina = 0.0
    cosa = 0.0
    sinp = 0.0
    cosp = 0.0
    line = _new_char_array(251)
    if (param.el and (param.lp == 'p')):
        ray.ci[0] = 0.0
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        _fgets(line, 250, gfcs_file)
        _sscanf_n((line + 33), zi)
        read_line(gfcs_file, value)
        _fgets(line, 250, gfcs_file)
        _sscanf_n((line + 33), vi)
        read_line(gfcs_file, value)
        _fgets(line, 250, gfcs_file)
        _sscanf_n((line + 33), _Mem(param, 'dv'))
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        read_line(gfcs_file, value)
        _fgets(line, 250, gfcs_file)
        _sscanf_n((line + 13), xi, yi, xdi, ydi)
        read_line(gfcs_file, value)
        eth = ((vi.v * (1.0 + (param.eps0 * vi.v))) + (param.dv * (1.0 + ((2. * param.eps0) * vi.v))))
        ray.zq = ray.zent
        if (param.units == 'm'):
            ray.xq = (1.e-3 * xi.v)
            ray.yq = (1.e-3 * yi.v)
        else:
            ray.xq = (1.e-6 * xi.v)
            ray.yq = (1.e-6 * yi.v)
        ray.alpha = _atan(xdi.v)
        ray.phi = _atan(ydi.v)
        compute_initial_ray_coordinates()
        vdot = _sqrt(((2. * param.eta) * eth))
        sina = _sin(ray.alpha)
        cosa = _sqrt((1.0 - (sina * sina)))
        sinp = _sin(ray.phi)
        cosp = _sqrt((1.0 - (sinp * sinp)))
        ray.xt0 = ray.xq
        ray.yt0 = ray.yq
        ray.zt0 = ray.zq
        ray.xdt0 = ((vdot * sina) * cosp)
        ray.ydt0 = ((vdot * sina) * sinp)
        ray.zdt0 = (vdot * cosa)
        ele.iqt = ele.iq
        ele.jqt = ele.jq
        if param.m:
            mag.iqt = mag.iq
            mag.jqt = mag.jq
        ray.lti = 0
        while True:
            nvalues = read_line(gfcs_file, value)
            if (nvalues != 5):
                break
            else:
                ray.lti += 1
                ray.ci[ray.lti] = value[1]
                xi.v = value[2]
                yi.v = value[3]
                xdi.v = value[4]
                ydi.v = value[5]
                ei = (vi.v * (1.0 + (param.eps0 * vi.v)))
                ray.zq = ray.zent
                if (param.units == 'm'):
                    ray.xq = (1.e-3 * xi.v)
                    ray.yq = (1.e-3 * yi.v)
                else:
                    ray.xq = (1.e-6 * xi.v)
                    ray.yq = (1.e-6 * yi.v)
                ray.alpha = xdi.v
                ray.phi = ydi.v
                compute_initial_ray_coordinates()
                vdot = _sqrt(((2. * param.eta) * ei))
                sina = _sin(ray.alpha)
                cosa = _sqrt((1.0 - (sina * sina)))
                sinp = _sin(ray.phi)
                cosp = _sqrt((1.0 - (sinp * sinp)))
                ray.xqi[ray.lti] = ray.xq
                ray.yqi[ray.lti] = ray.yq
                ray.zqi[ray.lti] = ray.zq
                ray.xdi[ray.lti] = ((vdot * sina) * cosp)
                ray.ydi[ray.lti] = ((vdot * sina) * sinp)
                ray.zdi[ray.lti] = (vdot * cosa)
                ray.rct[ray.lti] = _sqrt(((ray.xq * ray.xq) + (ray.yq * ray.yq)))
                ray.zct[ray.lti] = ray.zq
                ele.iqi[ray.lti] = ele.iq
                ele.jqi[ray.lti] = ele.jq
                if param.m:
                    mag.iqi[ray.lti] = mag.iq
                    mag.jqi[ray.lti] = mag.jq
            if not 1:
                break
        ele.vcat = (ele.v[ele.ip] - vi.v)

# ---- SOURCEV.cpp line 5280 ----
def compute_initial_ray_coordinates():
    zqe = _Box(0.0)
    xqe = _Box(0.0)
    yqe = _Box(0.0)
    zqm = _Box(0.0)
    xqm = _Box(0.0)
    yqm = _Box(0.0)
    ray.rq = _sqrt(((ray.xq * ray.xq) + (ray.yq * ray.yq)))
    if (ray.zq <= ele.z[ele.ip]):
        set_ray_position_in_el(zqe, xqe, yqe, _Mem(ele, 'iq'), _Mem(ele, 'jq'))
    else:
        compute_initial_parameters(ele.z, ele.r, ele.amap, ele.bmap, zqe, xqe, yqe, _Mem(ele, 'iq'), _Mem(ele, 'jq'), ele.ip, ele.jp)
    ray.zq = zqe.v
    ray.xq = xqe.v
    ray.yq = yqe.v
    if param.m:
        compute_initial_parameters(mag.z, mag.r, mag.amap, mag.bmap, zqm, xqm, yqm, _Mem(mag, 'iq'), _Mem(mag, 'jq'), mag.ip, mag.jp)

# ---- SOURCEV.cpp line 5313 ----
def set_ray_position_in_el(z0, x0, y0, iq, jq):
    i = 0
    l = 0
    loa = 0
    tal = 0.0
    cph = 0.0
    sph = 0.0
    zi = _Box(0.0)
    xi = _Box(0.0)
    yi = _Box(0.0)
    tal = _tan(ray.alpha)
    cph = _cos(ray.phi)
    sph = _sin(ray.phi)
    zi.v = ray.zq
    xi.v = ray.xq
    yi.v = ray.yq
    loa = 0
    jq.v = 1
    for i in range(1, (ele.il) + 1, 1):
        l = (((i - 1) * 2) + 1)
        loa = set_intersection_point(zi, xi, yi, tal, cph, sph, ele.z[l], ele.r[l], ele.z[(l + 1)], ele.r[(l + 1)])
        if loa:
            iq.v = i
            break
        l = (((i - 1) * 2) + 2)
        loa = set_intersection_point(zi, xi, yi, tal, cph, sph, ele.z[l], ele.r[l], ele.z[(l + 1)], ele.r[(l + 1)])
        if loa:
            iq.v = i
            break
    if (loa == 0):
        iq.v = 0
    else:
        z0.v = zi.v
        x0.v = xi.v
        y0.v = yi.v

# ---- SOURCEV.cpp line 5371 ----
def compute_initial_parameters(z, r, am, bm, z0, x0, y0, iq, jq, ip, jp):
    il = 0
    jl = 0
    ijp = 0
    icheck = 0
    i = 0
    j = 0
    l = 0
    loa = 0
    lob = 0
    loc = 0
    tal = 0.0
    cph = 0.0
    sph = 0.0
    z1 = 0.0
    r1 = 0.0
    z2 = 0.0
    r2 = 0.0
    u0 = _Box(0.0)
    v0 = _Box(0.0)
    zi = _Box(0.0)
    xi = _Box(0.0)
    yi = _Box(0.0)
    tal = _tan(ray.alpha)
    cph = _cos(ray.phi)
    sph = _sin(ray.phi)
    il = _idiv((ip - 1), 2)
    jl = _idiv((jp - 1), 2)
    ijp = (ip * jp)
    zi.v = ray.zq
    xi.v = ray.xq
    yi.v = ray.yq
    loa = 0
    lob = 0
    loc = 0
    icheck = 0
    for i in range(1, ip, 1):
        z1 = (z[i] - ray.zq)
        r1 = (r[i] - ray.rq)
        z2 = (z[(i + 1)] - ray.zq)
        r2 = (r[(i + 1)] - ray.rq)
        if (((z1 * r2) - (z2 * r1)) > 0.0):
            icheck = 1
            break
    if (icheck == 0):
        jq.v = 1
        for i in range(1, (il) + 1, 1):
            l = (((i - 1) * 2) + 1)
            loa = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + 1)], r[(l + 1)])
            if loa:
                iq.v = i
                break
            l = (((i - 1) * 2) + 2)
            loa = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + 1)], r[(l + 1)])
            if loa:
                iq.v = i
                break
    if (loa == 0):
        icheck = 0
        for i in range(((ijp - ip) + 1), ijp, 1):
            z1 = (z[i] - ray.zq)
            r1 = (r[i] - ray.rq)
            z2 = (z[(i + 1)] - ray.zq)
            r2 = (r[(i + 1)] - ray.rq)
            if (((z1 * r2) - (z2 * r1)) <= 0.0):
                icheck = 1
                break
        if (icheck == 0):
            jq.v = jl
            for i in range(1, (il) + 1, 1):
                l = (((ijp - ip) + ((i - 1) * 2)) + 1)
                lob = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + 1)], r[(l + 1)])
                if lob:
                    iq.v = i
                    break
                l = (((ijp - ip) + ((i - 1) * 2)) + 2)
                lob = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + 1)], r[(l + 1)])
                if lob:
                    iq.v = i
                    break
    if ((loa == 0) and (lob == 0)):
        icheck = 0
        i = 1
        while (i < (ijp - (2 * ip))):
            z1 = (z[i] - ray.zq)
            r1 = (r[i] - ray.rq)
            z2 = (z[(i + ip)] - ray.zq)
            r2 = (r[(i + ip)] - ray.rq)
            if (((z1 * r2) - (z2 * r1)) <= 0.0):
                icheck = 1
                break
            i += ip
        if (icheck == 0):
            iq.v = 1
            for j in range(1, (jl) + 1, 1):
                l = (((2 * (j - 1)) * ip) + 1)
                loc = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + ele.ip)], r[(l + ele.ip)])
                if loc:
                    jq.v = j
                    break
                l = ((((2 * (j - 1)) + 1) * ip) + 1)
                loc = set_intersection_point(zi, xi, yi, tal, cph, sph, z[l], r[l], z[(l + ele.ip)], r[(l + ele.ip)])
                if loc:
                    jq.v = j
                    break
    if (((loa == 0) and (lob == 0)) and (loc == 0)):
        for i in range(1, (il) + 1, 1):
            for j in range(1, (jl) + 1, 1):
                set_mapping_coefficients_for_one_element(am, bm, i, j, il)
                transfer_z_and_r_to_u_and_v(u0, v0)
                if ((_fabs(u0.v) < 1.0001) and (_fabs(v0.v) < 1.0001)):
                    iq.v = i
                    jq.v = j
    z0.v = zi.v
    x0.v = xi.v
    y0.v = yi.v

# ---- SOURCEV.cpp line 5565 ----
def set_intersection_point(zi, xi, yi, tal, cph, sph, z1, r1, z2, r2):
    lo0 = 0
    zzq = 0.0
    x = 0.0
    y = 0.0
    r = 0.0
    tg = 0.0
    xy = 0.0
    zr1 = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    d = 0.0
    zs1 = 0.0
    zs2 = 0.0
    lo0 = 0
    if (_fabs((z1 - z2)) < 1.e-10):
        zzq = (z1 - ray.zq)
        x = (ray.xq + ((zzq * tal) * cph))
        y = (ray.yq + ((zzq * tal) * sph))
        r = _sqrt(((x * x) + (y * y)))
        if (((r - r1) * (r - r2)) <= 0.0):
            zi.v = z1
            xi.v = x
            yi.v = y
            lo0 = 1
    else:
        tg = _ddiv((r2 - r1), (z2 - z1))
        xy = ((ray.xq * cph) + (ray.yq * sph))
        zr1 = ((z1 * tg) - r1)
        a = ((tal * tal) - (tg * tg))
        b = (2.0 * ((tal * (((-ray.zq) * tal) + xy)) + (tg * zr1)))
        c = (((ray.rq * ray.rq) + ((ray.zq * tal) * (tal - (2.0 * xy)))) - (zr1 * zr1))
        d = ((b * b) - ((4. * a) * c))
        if (d >= 0.0):
            zs1 = _ddiv((0.5 * ((-b) + _sqrt(d))), a)
            zs2 = _ddiv((0.5 * ((-b) - _sqrt(d))), a)
            if (((zs1 - z1) * (zs1 - z2)) <= 0.0):
                zzq = (zs1 - ray.zq)
                xi.v = (ray.xq + ((zzq * tal) * cph))
                yi.v = (ray.yq + ((zzq * tal) * sph))
                zi.v = zs1
                lo0 = 1
            else:
                if (((zs2 - z1) * (zs2 - z2)) <= 0.0):
                    zzq = (zs2 - ray.zq)
                    xi.v = (ray.xq + ((zzq * tal) * cph))
                    yi.v = (ray.yq + ((zzq * tal) * sph))
                    zi.v = zs2
                    lo0 = 1
    return lo0

# ---- SOURCEV.cpp line 5641 ----
def set_fe_coefficients():
    _printf('\nStep 2 - Setting Finite Element Coefficients\n\n')
    set_area_of_each_element()
    set_fe_f_coefficients()
    set_fe_c_coefficients()
    set_fe_p_coefficients()
    reset_p_and_c_inside_electrodes()

# ---- SOURCEV.cpp line 5662 ----
def set_area_of_each_element():
    i = 0
    j = 0
    k = 0
    ij = 0
    ij0 = 0
    ij2 = 0
    for j in range(1, (ele.jl) + 1, 1):
        ij0 = (((j + j) - 1) * ele.ip)
        k = ((j - 1) * ele.il)
        for i in range(1, (ele.il) + 1, 1):
            ij = (((ij0 + i) + i) - 1)
            ij2 = (ij + 2)
            if param.sym:
                ele.area[(k + i)] = ((0.5 * (ele.r[ij] + ele.r[ij2])) * calculate_line_length(ele.z[ij], ele.r[ij], ele.z[ij2], ele.r[ij2]))
            else:
                ele.area[(k + i)] = calculate_line_length(ele.z[ij], ele.r[ij], ele.z[ij2], ele.r[ij2])

# ---- SOURCEV.cpp line 5697 ----
def calculate_line_length(x1, y1, x2, y2):
    length = 0.0
    dx = 0.0
    dy = 0.0
    dx = (x2 - x1)
    dy = (y2 - y1)
    length = _sqrt(((dx * dx) + (dy * dy)))
    return length

# ---- SOURCEV.cpp line 5714 ----
def set_fe_f_coefficients():
    i = 0
    j = 0
    l = 0
    m = 0
    n = 0
    k0 = 0
    im = 0
    ll = 0
    x = 0.0
    y = 0.0
    fz = 0.0
    fr = 0.0
    gz = 0.0
    gr = 0.0
    fz0 = 0.0
    fr0 = 0.0
    gz0 = 0.0
    gr0 = 0.0
    cj = 0.0
    r0 = 0.0
    bc = 0.0
    sm = 0.0
    ca = _new_double_array(17)
    cb = _new_double_array(17)
    cc = _new_double_array(17)
    cd = _new_double_array(17)
    ce = _new_double_array(17)
    ind = [0, 6, 5, 3, 15, 14, 13, 24, 23, 22, 4, 2, 12, 11, 10, 21, 20, 19, 1, 9, 8, 7, 18, 17, 16, 30, 29, 27, 39, 38, 37, 28, 26, 36, 35, 34, 25, 33, 32, 31, 45, 44, 42, 43, 41, 40]
    set_multipliers_for_lagrange_functions()
    l = 0
    ll = 1
    for j in range(1, (ele.jl) + 1, 1):
        k0 = ((j - 1) * ele.il)
        for i in range(1, (ele.il) + 1, 1):
            set_mapping_coefficients_for_one_element(ele.amap, ele.bmap, i, j, ele.il)
            im = 0
            for n in range(1, (NG) + 1, 1):
                y = gauss.xg[n]
                fz0 = (map.b2 + ((2.0 * map.b5) * y))
                fr0 = (-(map.a2 + ((2.0 * map.a5) * y)))
                gz0 = (-(map.b1 + ((map.b3 + (map.b7 * y)) * y)))
                gr0 = (map.a1 + ((map.a3 + (map.a7 * y)) * y))
                for m in range(1, (NG) + 1, 1):
                    im += 1
                    x = gauss.xg[m]
                    fz = (fz0 + (((map.b3 + (map.b6 * x)) + ((2.0 * (map.b7 + (map.b8 * x))) * y)) * x))
                    fr = (fr0 - (((map.a3 + (map.a6 * x)) + ((2.0 * (map.a7 + (map.a8 * x))) * y)) * x))
                    gz = (gz0 - ((2.0 * (map.b4 + ((map.b6 + (map.b8 * y)) * y))) * x))
                    gr = (gr0 + ((2.0 * (map.a4 + ((map.a6 + (map.a8 * y)) * y))) * x))
                    cj = ((fz * gr) - (fr * gz))
                    if param.sym:
                        r0 = ((map.b0 + (((map.b1 + (map.b3 * y)) + ((map.b4 + (map.b6 * y)) * x)) * x)) + ((map.b2 + ((map.b5 + ((map.b7 + (map.b8 * x)) * x)) * y)) * y))
                    else:
                        r0 = 1.0
                    bc = _ddiv(r0, cj)
                    ca[im] = (((fz * fz) + (fr * fr)) * bc)
                    cb[im] = (((gz * gz) + (gr * gr)) * bc)
                    cc[im] = (((fz * gz) + (fr * gr)) * bc)
                    cd[im] = (r0 * cj)
                    ce[im] = cj
            for n in range(1, (NFES) + 1, 1):
                im = ((ind[n] - 1) * MNG)
                sm = 0.0
                for m in range(1, (MNG) + 1, 1):
                    im += 1
                    sm += (((ca[m] * gauss.pp[im]) + (cb[m] * gauss.qq[im])) + (cc[m] * gauss.ss[im]))
                ele.f[(l + n)] = ((ele.epsr[(k0 + i)] * constant.e0) * sm)
            sm = 0.0
            if param.sym:
                for m in range(1, (MNG) + 1, 1):
                    sm += (cd[m] * gauss.ww[m])
                ele.vol[ll] = ((2.0 * constant.pi) * sm)
            else:
                for m in range(1, (MNG) + 1, 1):
                    sm += (ce[m] * gauss.ww[m])
                ele.vol[ll] = sm
            ll += 1
            l += NFES

# ---- SOURCEV.cpp line 5828 ----
def set_multipliers_for_lagrange_functions():
    i = 0
    j = 0
    k = 0
    l = 0
    m = 0
    n = 0
    ip = 0
    istart = 0
    wg = _new_double_array(5)
    a = [_new_double_array(5) for _ in range(4)]
    ap = [_new_double_array(5) for _ in range(4)]
    x = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    c4 = 0.0
    gauss.xg[1] = (-0.861136311594053)
    gauss.xg[2] = (-0.339981043584856)
    gauss.xg[3] = (-gauss.xg[2])
    gauss.xg[4] = (-gauss.xg[1])
    wg[1] = 0.347854845137454
    wg[2] = 0.652145154862546
    wg[3] = wg[2]
    wg[4] = wg[1]
    for i in range(1, (NG) + 1, 1):
        x = gauss.xg[i]
        a[1][i] = ((0.5 * x) * (x - 1.0))
        a[2][i] = (1.0 - (x * x))
        a[3][i] = ((0.5 * x) * (x + 1.0))
        ap[1][i] = (x - 0.5)
        ap[2][i] = ((-2.0) * x)
        ap[3][i] = (x + 0.5)
    ip = 0
    for l in range(1, (NL) + 1, 1):
        for k in range(l, (NL) + 1, 1):
            for j in range(1, (NL) + 1, 1):
                istart = (1 if (k > l) else j)
                for i in range(istart, (NL) + 1, 1):
                    for n in range(1, (NG) + 1, 1):
                        for m in range(1, (NG) + 1, 1):
                            ip += 1
                            c1 = (ap[l][m] * a[j][n])
                            c2 = (a[l][m] * ap[j][n])
                            c3 = (ap[k][m] * a[i][n])
                            c4 = (a[k][m] * ap[i][n])
                            gauss.pp[ip] = (((c1 * c3) * wg[m]) * wg[n])
                            gauss.qq[ip] = (((c2 * c4) * wg[m]) * wg[n])
                            gauss.ss[ip] = ((((c1 * c4) + (c2 * c3)) * wg[m]) * wg[n])
    ip = 0
    for k in range(1, (NL) + 1, 1):
        for j in range(1, (NL) + 1, 1):
            for n in range(1, (NG) + 1, 1):
                for m in range(1, (NG) + 1, 1):
                    gauss.tt[(ip + 1)] = (((a[k][m] * a[j][n]) * wg[m]) * wg[n])
    ip = 0
    for n in range(1, (NG) + 1, 1):
        for m in range(1, (NG) + 1, 1):
            gauss.ww[(ip + 1)] = (wg[m] * wg[n])

# ---- SOURCEV.cpp line 5906 ----
def set_mapping_coefficients_for_one_element(amap, bmap, i, j, il):
    k = 0
    k = ((9 * ((((j - 1) * (il + 1)) + i) - 1)) + 1)
    map.a0 = amap[k]
    map.a1 = amap[(k + 1)]
    map.a2 = amap[(k + 2)]
    map.a3 = amap[(k + 3)]
    map.a4 = amap[(k + 4)]
    map.a5 = amap[(k + 5)]
    map.a6 = amap[(k + 6)]
    map.a7 = amap[(k + 7)]
    map.a8 = amap[(k + 8)]
    map.b0 = bmap[k]
    map.b1 = bmap[(k + 1)]
    map.b2 = bmap[(k + 2)]
    map.b3 = bmap[(k + 3)]
    map.b4 = bmap[(k + 4)]
    map.b5 = bmap[(k + 5)]
    map.b6 = bmap[(k + 6)]
    map.b7 = bmap[(k + 7)]
    map.b8 = bmap[(k + 8)]

# ---- SOURCEV.cpp line 5940 ----
def set_fe_c_coefficients():
    ip1 = 0
    jp1 = 0
    itotal = 0
    it = 0
    i = 0
    j = 0
    k = 0
    l = 0
    m = 0
    n = 0
    v0 = 0.0
    v1 = 0.0
    v2 = 0.0
    v3 = 0.0
    v4 = 0.0
    ip1 = (ele.ip - 1)
    jp1 = (ele.jp - 1)
    itotal = (ip1 * (jp1 - 1))
    it = (ele.il * NFES)
    for i in range(1, (itotal) + 1, 1):
        ele.c0[i] = 0.0
    k = 0
    l = 0
    for i in range(1, (ele.il) + 1, 1):
        m = ((i + i) - 1)
        j = (l + ip1)
        v0 = ele.vl[m]
        v1 = ele.vl[(m + 1)]
        v2 = ele.vl[(m + 2)]
        ele.c0[(l + 1)] = ((((-ele.f[(k + 5)]) * v0) - (ele.f[(k + 13)] * v1)) - (ele.f[(k + 20)] * v2))
        ele.c0[(l + 2)] = ((((-ele.f[(k + 6)]) * v0) - (ele.f[(k + 14)] * v1)) - (ele.f[(k + 21)] * v2))
        ele.c0[(j + 1)] = ((((-ele.f[(k + 8)]) * v0) - (ele.f[(k + 16)] * v1)) - (ele.f[(k + 23)] * v2))
        ele.c0[(j + 2)] = ((((-ele.f[(k + 9)]) * v0) - (ele.f[(k + 17)] * v1)) - (ele.f[(k + 24)] * v2))
        k += NFES
        if (i < ele.il):
            v3 = ele.vl[(m + 3)]
            v4 = ele.vl[(m + 4)]
            ele.c0[(l + 2)] -= (((ele.f[(k + 4)] * v2) + (ele.f[(k + 12)] * v3)) + (ele.f[(k + 19)] * v4))
            ele.c0[(j + 2)] -= (((ele.f[(k + 7)] * v2) + (ele.f[(k + 15)] * v3)) + (ele.f[(k + 22)] * v4))
        l += 2
    k = 0
    l = 0
    for i in range(1, ele.jl, 1):
        m = ((i + i) - 1)
        j = (l + ip1)
        n = (k + it)
        v0 = ele.vo[m]
        v1 = ele.vo[(m + 1)]
        v2 = ele.vo[(m + 2)]
        v3 = ele.vo[(m + 3)]
        v4 = ele.vo[(m + 4)]
        ele.c0[(l + 1)] -= (((ele.f[(k + 5)] * v0) + (ele.f[(k + 26)] * v1)) + (ele.f[(k + 33)] * v2))
        ele.c0[(l + 2)] -= (((ele.f[(k + 6)] * v0) + (ele.f[(k + 27)] * v1)) + (ele.f[(k + 37)] * v2))
        ele.c0[(j + 1)] -= ((((((ele.f[(k + 8)] * v0) + (ele.f[(k + 29)] * v1)) + (ele.f[(k + 41)] * v2)) + (ele.f[(n + 2)] * v2)) + (ele.f[(n + 12)] * v3)) + (ele.f[(n + 15)] * v4))
        ele.c0[(j + 2)] -= ((((((ele.f[(k + 9)] * v0) + (ele.f[(k + 30)] * v1)) + (ele.f[(k + 42)] * v2)) + (ele.f[(n + 3)] * v2)) + (ele.f[(n + 19)] * v3)) + (ele.f[(n + 22)] * v4))
        k = n
        l += (ip1 + ip1)
    ele.c0[(l + 1)] -= (((ele.f[(k + 5)] * v2) + (ele.f[(k + 26)] * v3)) + (ele.f[(k + 33)] * v4))
    ele.c0[(l + 2)] -= (((ele.f[(k + 6)] * v2) + (ele.f[(k + 27)] * v3)) + (ele.f[(k + 37)] * v4))
    v0 = ele.vl[1]
    ele.c0[1] += (ele.f[5] * v0)
    ele.c0[2] += (ele.f[6] * v0)
    ele.c0[(ip1 + 1)] += (ele.f[8] * v0)
    ele.c0[(ip1 + 2)] += (ele.f[9] * v0)
    k = ((ele.jl - 1) * it)
    l = ((itotal - ip1) - ip1)
    for i in range(1, (ele.il) + 1, 1):
        m = ((i + i) - 1)
        j = (l + ip1)
        v1 = ele.vr[(m + 1)]
        v2 = ele.vr[(m + 2)]
        ele.c0[(l + 1)] -= ((ele.f[(k + 16)] * v1) + (ele.f[(k + 17)] * v2))
        ele.c0[(l + 2)] -= ((ele.f[(k + 23)] * v1) + (ele.f[(k + 24)] * v2))
        ele.c0[(j + 1)] -= ((ele.f[(k + 34)] * v1) + (ele.f[(k + 35)] * v2))
        ele.c0[(j + 2)] -= ((ele.f[(k + 38)] * v1) + (ele.f[(k + 39)] * v2))
        if (i > 1):
            v0 = ele.vr[m]
            ele.c0[(l + 1)] -= (ele.f[(k + 15)] * v0)
            ele.c0[(l + 2)] -= (ele.f[(k + 22)] * v0)
            ele.c0[(j + 1)] -= (ele.f[(k + 33)] * v0)
            ele.c0[(j + 2)] -= (ele.f[(k + 37)] * v0)
        k += NFES
        if (i < ele.il):
            v3 = ele.vr[(m + 3)]
            v4 = ele.vr[(m + 4)]
            ele.c0[(l + 2)] -= (((ele.f[(k + 7)] * v2) + (ele.f[(k + 8)] * v3)) + (ele.f[(k + 9)] * v4))
            ele.c0[(j + 2)] -= (((ele.f[(k + 28)] * v2) + (ele.f[(k + 29)] * v3)) + (ele.f[(k + 30)] * v4))
        l += 2

# ---- SOURCEV.cpp line 6059 ----
def set_fe_p_coefficients():
    ip1 = 0
    jp1 = 0
    iss = 0
    it = 0
    ka = 0
    kb = 0
    i = 0
    j = 0
    m0 = 0
    m1 = 0
    m2 = 0
    m3 = 0
    m4 = 0
    k0 = 0
    k1 = 0
    k2 = 0
    ip1 = (ele.ip - 1)
    jp1 = (ele.jp - 1)
    iss = (((jp1 - 1) * ip1) * NPTS)
    it = (ele.il * NFES)
    ka = (ele.il * 13)
    kb = (ele.il * 21)
    for i in range(1, (iss) + 1, 1):
        ele.p[i] = 0.0
    for j in range(1, (ele.jl) + 1, 1):
        m0 = ((j - 1) * it)
        k0 = ((j - 1) * (ka + kb))
        for i in range(1, (ele.il) + 1, 1):
            m1 = (m0 + ((i - 1) * NFES))
            m2 = (m1 + NFES)
            k1 = (k0 + ((i - 1) * 13))
            ele.p[(k1 + 1)] += ele.f[(m1 + 31)]
            ele.p[(k1 + 2)] += ele.f[(m1 + 32)]
            ele.p[(k1 + 4)] += ele.f[(m1 + 34)]
            ele.p[(k1 + 5)] += ele.f[(m1 + 35)]
            ele.p[(k1 + 6)] += ele.f[(m1 + 36)]
            ele.p[(k1 + 10)] += ele.f[(m1 + 38)]
            ele.p[(k1 + 11)] += ele.f[(m1 + 39)]
            if (i > 1):
                ele.p[(k1 + 3)] += ele.f[(m1 + 33)]
                ele.p[(k1 + 9)] += ele.f[(m1 + 37)]
            if (i < ele.il):
                ele.p[(k1 + 6)] += ele.f[(m2 + 25)]
                ele.p[(k1 + 7)] += ele.f[(m2 + 26)]
                ele.p[(k1 + 8)] += ele.f[(m2 + 27)]
                ele.p[(k1 + 11)] += ele.f[(m2 + 28)]
                ele.p[(k1 + 12)] += ele.f[(m2 + 29)]
                ele.p[(k1 + 13)] += ele.f[(m2 + 30)]
            if (j < ele.jl):
                k2 = ((k0 + ka) + ((i - 1) * 21))
                ele.p[(k2 + 1)] += ele.f[(m1 + 43)]
                ele.p[(k2 + 2)] += ele.f[(m1 + 44)]
                ele.p[(k2 + 9)] += ele.f[(m1 + 45)]
                if (i < ele.il):
                    ele.p[(k2 + 9)] += ele.f[(m2 + 40)]
                    ele.p[(k2 + 10)] += ele.f[(m2 + 41)]
                    ele.p[(k2 + 11)] += ele.f[(m2 + 42)]
                m3 = (m1 + it)
                m4 = (m3 + 45)
                ele.p[(k2 + 1)] += ele.f[(m3 + 10)]
                ele.p[(k2 + 2)] += ele.f[(m3 + 11)]
                ele.p[(k2 + 4)] += ele.f[(m3 + 13)]
                ele.p[(k2 + 5)] += ele.f[(m3 + 14)]
                ele.p[(k2 + 7)] += ele.f[(m3 + 16)]
                ele.p[(k2 + 8)] += ele.f[(m3 + 17)]
                ele.p[(k2 + 9)] += ele.f[(m3 + 18)]
                ele.p[(k2 + 13)] += ele.f[(m3 + 20)]
                ele.p[(k2 + 14)] += ele.f[(m3 + 21)]
                ele.p[(k2 + 18)] += ele.f[(m3 + 23)]
                ele.p[(k2 + 19)] += ele.f[(m3 + 24)]
                if (i > 1):
                    ele.p[(k2 + 3)] += ele.f[(m3 + 12)]
                    ele.p[(k2 + 6)] += ele.f[(m3 + 15)]
                    ele.p[(k2 + 12)] += ele.f[(m3 + 19)]
                    ele.p[(k2 + 17)] += ele.f[(m3 + 22)]
                if (i < ele.il):
                    ele.p[(k2 + 9)] += ele.f[(m4 + 1)]
                    ele.p[(k2 + 10)] += ele.f[(m4 + 2)]
                    ele.p[(k2 + 11)] += ele.f[(m4 + 3)]
                    ele.p[(k2 + 14)] += ele.f[(m4 + 4)]
                    ele.p[(k2 + 15)] += ele.f[(m4 + 5)]
                    ele.p[(k2 + 16)] += ele.f[(m4 + 6)]
                    ele.p[(k2 + 19)] += ele.f[(m4 + 7)]
                    ele.p[(k2 + 20)] += ele.f[(m4 + 8)]
                    ele.p[(k2 + 21)] += ele.f[(m4 + 9)]

# ---- SOURCEV.cpp line 6175 ----
def reset_p_and_c_inside_electrodes():
    ip1 = 0
    jp1 = 0
    i0 = 0
    ka = 0
    kb = 0
    i = 0
    j = 0
    k = 0
    l = 0
    m = 0
    n = 0
    ix = 0
    jx = 0
    lx = 0
    l1 = 0
    m1 = 0
    vn = 0.0
    ip1 = (ele.ip - 1)
    jp1 = (ele.jp - 3)
    i0 = _idiv(ip1, 2)
    ka = (i0 * 13)
    kb = (i0 * 21)
    k = 1
    n = 1
    l = (n + ip1)
    for ix in range(2, (ip1) + 1, 2):
        if (ele.eflag[n] == '1'):
            vn = ele.v[n]
            ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
            ele.c0[l] -= (ele.p[(k + 3)] * vn)
            ele.c0[(l + 1)] -= (ele.p[(k + 4)] * vn)
            if (ix != 2):
                ele.c0[(n - 1)] -= (ele.p[(k - 7)] * vn)
                ele.c0[(l - 1)] -= (ele.p[(k + 2)] * vn)
        k += 5
        n += 1
        l += 1
        if (ele.eflag[n] == '1'):
            vn = ele.v[n]
            ele.c0[(n - 1)] -= (ele.p[(k - 4)] * vn)
            ele.c0[(l - 1)] -= (ele.p[(k + 4)] * vn)
            ele.c0[l] -= (ele.p[(k + 5)] * vn)
            if (ix != 2):
                ele.c0[(n - 2)] -= (ele.p[(k - 11)] * vn)
                ele.c0[(l - 2)] -= (ele.p[(k + 3)] * vn)
            if (ix != ip1):
                ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
                ele.c0[(n + 2)] -= (ele.p[(k + 2)] * vn)
                ele.c0[(l + 1)] -= (ele.p[(k + 6)] * vn)
                ele.c0[(l + 2)] -= (ele.p[(k + 7)] * vn)
        k += 8
        n += 1
        l += 1
    j = (k - ka)
    i = (j - kb)
    l1 = (l + ip1)
    m = (n - ip1)
    m1 = (m - ip1)
    for jx in range(2, (jp1) + 1, 2):
        for ix in range(2, (ip1) + 1, 2):
            if (ele.eflag[n] == '1'):
                vn = ele.v[n]
                ele.c0[(m + 1)] -= (ele.p[(j + 9)] * vn)
                ele.c0[m] -= (ele.p[(j + 3)] * vn)
                ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
                ele.c0[l] -= (ele.p[(k + 3)] * vn)
                ele.c0[(l + 1)] -= (ele.p[(k + 4)] * vn)
                if (ix != 2):
                    ele.c0[(n - 1)] -= (ele.p[(k - 12)] * vn)
                    ele.c0[(m - 1)] -= (ele.p[(j - 2)] * vn)
                    ele.c0[(l - 1)] -= (ele.p[(k + 2)] * vn)
                if (jx != 2):
                    ele.c0[(m1 + 1)] -= (ele.p[(i + 17)] * vn)
                    ele.c0[m1] -= (ele.p[(i + 6)] * vn)
                    if (ix != 2):
                        ele.c0[(m1 - 1)] -= (ele.p[(i - 2)] * vn)
                if (jx != jp1):
                    ele.c0[l1] -= (ele.p[(k + 6)] * vn)
                    ele.c0[(l1 + 1)] -= (ele.p[(k + 7)] * vn)
                    if (ix != 2):
                        ele.c0[(l1 - 1)] -= (ele.p[(k + 5)] * vn)
            k += 8
            j += 5
            i += 8
            n += 1
            m += 1
            l += 1
            m1 += 1
            l1 += 1
            if (ele.eflag[n] == '1'):
                vn = ele.v[n]
                ele.c0[(n - 1)] -= (ele.p[(k - 7)] * vn)
                ele.c0[m] -= (ele.p[(j + 5)] * vn)
                ele.c0[(m - 1)] -= (ele.p[(j - 1)] * vn)
                ele.c0[(l - 1)] -= (ele.p[(k + 4)] * vn)
                ele.c0[l] -= (ele.p[(k + 5)] * vn)
                if (ix != 2):
                    ele.c0[(n - 2)] -= (ele.p[(k - 19)] * vn)
                    ele.c0[(m - 2)] -= (ele.p[(j - 6)] * vn)
                    ele.c0[(l - 2)] -= (ele.p[(k + 3)] * vn)
                if (ix != ip1):
                    ele.c0[(m + 2)] -= (ele.p[(j + 16)] * vn)
                    ele.c0[(m + 1)] -= (ele.p[(j + 10)] * vn)
                    ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
                    ele.c0[(n + 2)] -= (ele.p[(k + 2)] * vn)
                    ele.c0[(l + 1)] -= (ele.p[(k + 6)] * vn)
                    ele.c0[(l + 2)] -= (ele.p[(k + 7)] * vn)
                if (jx != 2):
                    ele.c0[m1] -= (ele.p[(i + 10)] * vn)
                    ele.c0[(m1 - 1)] -= (ele.p[(i - 1)] * vn)
                    if (ix != 2):
                        ele.c0[(m1 - 2)] -= (ele.p[(i - 9)] * vn)
                    if (ix != ip1):
                        ele.c0[(m1 + 2)] -= (ele.p[(i + 29)] * vn)
                        ele.c0[(m1 + 1)] -= (ele.p[(i + 18)] * vn)
                if (jx != jp1):
                    ele.c0[(l1 - 1)] -= (ele.p[(k + 9)] * vn)
                    ele.c0[l1] -= (ele.p[(k + 10)] * vn)
                    if (ix != 2):
                        ele.c0[(l1 - 2)] -= (ele.p[(k + 8)] * vn)
                    if (ix != ip1):
                        ele.c0[(l1 + 1)] -= (ele.p[(k + 11)] * vn)
                        ele.c0[(l1 + 2)] -= (ele.p[(k + 12)] * vn)
            k += 13
            j += 8
            i += 13
            n += 1
            m += 1
            l += 1
            m1 += 1
            l1 += 1
        for ix in range(2, (ip1) + 1, 2):
            if (ele.eflag[n] == '1'):
                vn = ele.v[n]
                ele.c0[(m + 1)] -= (ele.p[(j + 12)] * vn)
                ele.c0[m] -= (ele.p[(j + 3)] * vn)
                ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
                if (ix != 2):
                    ele.c0[(n - 1)] -= (ele.p[(k - 7)] * vn)
                    ele.c0[(m - 1)] -= (ele.p[(j - 7)] * vn)
                if (jx != jp1):
                    ele.c0[l] -= (ele.p[(k + 3)] * vn)
                    ele.c0[(l + 1)] -= (ele.p[(k + 4)] * vn)
                    if (ix != 2):
                        ele.c0[(l - 1)] -= (ele.p[(k + 2)] * vn)
            k += 5
            j += 8
            i += 5
            n += 1
            m += 1
            l += 1
            m1 += 1
            l1 += 1
            if (ele.eflag[n] == '1'):
                vn = ele.v[n]
                ele.c0[(n - 1)] -= (ele.p[(k - 4)] * vn)
                ele.c0[m] -= (ele.p[(j + 5)] * vn)
                ele.c0[(m - 1)] -= (ele.p[(j - 4)] * vn)
                if (ix != 2):
                    ele.c0[(n - 2)] -= (ele.p[(k - 11)] * vn)
                    ele.c0[(m - 2)] -= (ele.p[(j - 14)] * vn)
                if (ix != ip1):
                    ele.c0[(m + 2)] -= (ele.p[(j + 24)] * vn)
                    ele.c0[(m + 1)] -= (ele.p[(j + 15)] * vn)
                    ele.c0[(n + 1)] -= (ele.p[(k + 1)] * vn)
                    ele.c0[(n + 2)] -= (ele.p[(k + 2)] * vn)
                if (jx != jp1):
                    ele.c0[(l - 1)] -= (ele.p[(k + 4)] * vn)
                    ele.c0[l] -= (ele.p[(k + 5)] * vn)
                    if (ix != 2):
                        ele.c0[(l - 2)] -= (ele.p[(k + 3)] * vn)
                if (ix != ip1):
                    ele.c0[(l + 1)] -= (ele.p[(k + 6)] * vn)
                    ele.c0[(l + 2)] -= (ele.p[(k + 7)] * vn)
            k += 8
            j += 13
            i += 8
            n += 1
            m += 1
            l += 1
            m1 += 1
            l1 += 1
    k = 1
    n = 1
    for ix in range(2, (ip1) + 1, 2):
        if (ele.eflag[n] == '1'):
            ele.c0[n] = (ele.p[k] * ele.v[n])
            if (ix != 2):
                ele.p[(k - 7)] = 0.0
            for lx in range(1, (4) + 1, 1):
                ele.p[(k + lx)] = 0.0
        k += 5
        n += 1
        if (ele.eflag[n] == '1'):
            ele.c0[n] = (ele.p[k] * ele.v[n])
            ele.p[(k - 4)] = 0.0
            if (ix != 2):
                ele.p[(k - 11)] = 0.0
            for lx in range(1, (7) + 1, 1):
                ele.p[(k + lx)] = 0.0
        k += 8
        n += 1
    j = (k - ka)
    i = (j - kb)
    for jx in range(2, (jp1) + 1, 2):
        for ix in range(2, (ip1) + 1, 2):
            if (ele.eflag[n] == '1'):
                ele.c0[n] = (ele.p[k] * ele.v[n])
                ele.p[(j + 9)] = 0.0
                ele.p[(j + 3)] = 0.0
                if (ix != 2):
                    ele.p[(k - 12)] = 0.0
                    ele.p[(j - 2)] = 0.0
                if (jx != 2):
                    ele.p[(i + 17)] = 0.0
                    ele.p[(i + 6)] = 0.0
                    if (ix != 2):
                        ele.p[(i - 2)] = 0.0
                for lx in range(1, (7) + 1, 1):
                    ele.p[(k + lx)] = 0.0
            k += 8
            j += 5
            i += 8
            n += 1
            if (ele.eflag[n] == '1'):
                ele.c0[n] = (ele.p[k] * ele.v[n])
                ele.p[(k - 7)] = 0.0
                ele.p[(j + 5)] = 0.0
                ele.p[(j - 1)] = 0.0
                if (ix != 2):
                    ele.p[(k - 19)] = 0.0
                    ele.p[(j - 6)] = 0.0
                if (ix != ip1):
                    ele.p[(j + 16)] = 0.0
                    ele.p[(j + 10)] = 0.0
                if (jx != 2):
                    ele.p[(i + 10)] = 0.0
                    ele.p[(i - 1)] = 0.0
                    if (ix != 2):
                        ele.p[(i - 9)] = 0.0
                    if (ix != ip1):
                        ele.p[(i + 29)] = 0.0
                        ele.p[(i + 18)] = 0.0
                for lx in range(1, (12) + 1, 1):
                    ele.p[(k + lx)] = 0.0
            k += 13
            j += 8
            i += 13
            n += 1
        for ix in range(2, (ip1) + 1, 2):
            if (ele.eflag[n] == '1'):
                ele.c0[n] = (ele.p[k] * ele.v[n])
                ele.p[(j + 12)] = 0.0
                ele.p[(j + 3)] = 0.0
                if (ix != 2):
                    ele.p[(k - 7)] = 0.0
                    ele.p[(j - 7)] = 0.0
                for lx in range(1, (4) + 1, 1):
                    ele.p[(k + lx)] = 0.0
            k += 5
            j += 8
            i += 5
            n += 1
            if (ele.eflag[n] == '1'):
                ele.c0[n] = (ele.p[k] * ele.v[n])
                ele.p[(k - 4)] = 0.0
                ele.p[(j + 5)] = 0.0
                ele.p[(j - 4)] = 0.0
                if (ix != 2):
                    ele.p[(k - 11)] = 0.0
                    ele.p[(j - 14)] = 0.0
                if (ix != ip1):
                    ele.p[(j + 24)] = 0.0
                    ele.p[(j + 15)] = 0.0
                for lx in range(1, (7) + 1, 1):
                    ele.p[(k + lx)] = 0.0
            k += 8
            j += 13
            i += 8
            n += 1

# ---- SOURCEV.cpp line 6593 ----
def compute_potentials_and_space_charge():
    i = 0
    k = 0
    ip1 = 0
    ic = 0
    ic0 = 0
    _printf('\nStep 3 - Computing Potentials and Space Charge\n\n')
    compute_potential_distribution()
    if (param.el == 0):
        compute_cathode_current_densities()
        if (ray.icutoff == 1):
            return
    if (param.lp == 'p'):
        while True:
            param.iter += 1
            _printf('\nIteration %d:\n', param.iter)
            compute_trajectories_and_space_charge(0)
            compute_potential_distribution()
            if (param.el == 0):
                compute_cathode_current_densities()
                if (ray.icutoff == 1):
                    break
            if not ((not converged()) and (param.iter < param.iterm)):
                break
    if (param.lmis == 'y'):
        ip1 = (ele.ip - 1)
        ic0 = (ip1 * cathode.kt)
        ic = ic0
        for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
            if (cathode.rcc[i] > 0.0):
                for k in range(1, (cathode.kt) + 1, 1):
                    if (cathode.type[ic] == 'S'):
                        _printf('\n\n')
                        if (lmis.cur > 0.0):
                            error_message("LMIS Emission Current specified too large")
                        else:
                            error_message("LMIS Coefficient specified too large")
                    ic -= 1
    if (((param.lp == 'p') and param.st) and (ray.icutoff != 1)):
        _printf('\nSave trajectories on the following binary file\n\n')
        compute_trajectories_and_space_charge(1)

# ---- SOURCEV.cpp line 6670 ----
def compute_potential_distribution():
    i = 0
    ipjp = 0
    compute_incomplete_choleski_decomposition()
    insert_space_charge_terms()
    set_potential_approximation()
    solve_fe_equations_by_iccg_method()
    add_boundary_potentials_into_potential_array()
    ipjp = (ele.ip * ele.jp)
    if (param.iter == 0):
        for i in range(1, (ipjp) + 1, 1):
            ele.v0[i] = ele.v[i]
    else:
        for i in range(1, (ipjp) + 1, 1):
            ele.vsp[i] = (ele.v[i] - ele.v0[i])

# ---- SOURCEV.cpp line 6714 ----
def compute_incomplete_choleski_decomposition():
    ip1 = 0
    jp1 = 0
    it = 0
    it9 = 0
    i0 = 0
    ka = 0
    kb = 0
    i = 0
    j = 0
    k = _Box(0)
    nd = _Box(0)
    loa = 0
    lob = _Box(0)
    dd0 = 0.0
    xd = 0.0
    eps = 0.0
    ip1 = (ele.ip - 1)
    jp1 = (ele.jp - 3)
    it = (ip1 * (jp1 + 1))
    it9 = (it * NPTS)
    i0 = _idiv(ip1, 2)
    ka = (i0 * 13)
    kb = (i0 * 21)
    dd0 = 0.008
    for i in range(1, (it9) + 1, 1):
        ele.f[i] = 0.0
    xd = 1.0
    while True:
        nd.v = 0
        lob.v = 1
        decompose_first_column(xd, nd, lob)
        k.v = (ka + 1)
        loa = 0
        for j in range(2, (jp1) + 1, 2):
            decompose_two_columns(k, ka, kb, xd, nd, loa, lob)
        eps = _ddiv(float(nd.v), float(it))
        if (lob.v == 1):
            break
        if ((xd > 0.05) and (eps > 0.002)):
            xd -= dd0
            dd0 += dd0
            if (xd < 0.05):
                xd = 0.05
        else:
            break
        if not 1:
            break

# ---- SOURCEV.cpp line 6778 ----
def decompose_first_column(xd, nd, lob):
    i = 0
    k = 0
    l = 0
    m = 0
    n = 0
    ip1 = 0
    c1 = 0.0
    c2 = 0.0
    t = 0.0
    ele.f[1] = ele.p[1]
    for l in range(2, (5) + 1, 1):
        ele.f[l] = _ddiv((ele.p[l] * xd), ele.f[1])
    c1 = (ele.f[1] * ele.f[2])
    t = (ele.p[6] - (c1 * ele.f[2]))
    ele.f[6] = t
    for l in range(7, (13) + 1, 1):
        ele.f[l] = _ddiv((ele.p[l] * xd), t)
    ele.f[10] -= _ddiv((c1 * ele.f[4]), t)
    ele.f[11] -= _ddiv((c1 * ele.f[5]), t)
    ip1 = (ele.ip - 1)
    k = 14
    for i in range(4, (ip1) + 1, 2):
        c1 = (ele.f[(k - 8)] * ele.f[(k - 7)])
        t = (ele.p[k] - (c1 * ele.f[(k - 7)]))
        ele.f[k] = t
        if (t < 0.0):
            lob.v = 0
            nd.v += 1
        ele.f[(k + 1)] = _ddiv((xd * (ele.p[(k + 1)] - (c1 * ele.f[(k - 6)]))), t)
        ele.f[(k + 2)] = _ddiv((xd * (ele.p[(k + 2)] - (c1 * ele.f[(k - 3)]))), t)
        ele.f[(k + 3)] = _ddiv((xd * (ele.p[(k + 3)] - (c1 * ele.f[(k - 2)]))), t)
        ele.f[(k + 4)] = _ddiv((xd * (ele.p[(k + 4)] - (c1 * ele.f[(k - 1)]))), t)
        k += 5
        c1 = (ele.f[(k - 5)] * ele.f[(k - 4)])
        c2 = (ele.f[(k - 13)] * ele.f[(k - 11)])
        t = ((ele.p[k] - (c1 * ele.f[(k - 4)])) - (c2 * ele.f[(k - 11)]))
        ele.f[k] = t
        if (t < 0.0):
            lob.v = 0
            nd.v += 1
        for l in range(1, (7) + 1, 1):
            ele.f[(k + l)] = _ddiv((ele.p[(k + l)] * xd), t)
        for l in range(3, (5) + 1, 1):
            m = (6 - l)
            n = (11 - l)
            ele.f[(k + l)] -= _ddiv(((c1 * ele.f[(k - m)]) + (c2 * ele.f[(k - n)])), t)
        k += 8

# ---- SOURCEV.cpp line 6852 ----
def decompose_two_columns(k, ka, kb, xd, nd, loa, lob):
    lo = 0
    i = 0
    j = 0
    l = 0
    ip1 = 0
    ix = 0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    c4 = 0.0
    c5 = 0.0
    c6 = 0.0
    c7 = 0.0
    c8 = 0.0
    c9 = 0.0
    c10 = 0.0
    c11 = 0.0
    c12 = 0.0
    t = 0.0
    lo = (1 if ((k.v - 1) == ka) else 0)
    ip1 = (ele.ip - 1)
    j = (k.v - ka)
    i = (j - kb)
    for ix in range(2, (ip1) + 1, 2):
        c2 = (ele.f[(j + 5)] * ele.f[(j + 9)])
        c3 = (ele.f[j] * ele.f[(j + 3)])
        t = ((ele.p[k.v] - (c2 * ele.f[(j + 9)])) - (c3 * ele.f[(j + 3)]))
        ele.f[(k.v + 1)] = ((ele.p[(k.v + 1)] - (c2 * ele.f[(j + 10)])) - (c3 * ele.f[(j + 4)]))
        for l in range(2, (7) + 1, 1):
            ele.f[(k.v + l)] = (ele.p[(k.v + l)] * xd)
        if (ix > 2):
            c1 = (ele.f[(k.v - 13)] * ele.f[(k.v - 12)])
            c4 = (ele.f[(j - 8)] * ele.f[(j - 2)])
            t = ((t - (c1 * ele.f[(k.v - 12)])) - (c4 * ele.f[(j - 2)]))
            ele.f[(k.v + 1)] -= ((c1 * ele.f[(k.v - 11)]) + (c4 * ele.f[(j - 1)]))
            ele.f[(k.v + 2)] -= (c1 * ele.f[(k.v - 8)])
            ele.f[(k.v + 3)] -= (c1 * ele.f[(k.v - 7)])
            ele.f[(k.v + 4)] -= (c1 * ele.f[(k.v - 6)])
            ele.f[(k.v + 5)] -= (c1 * ele.f[(k.v - 3)])
            ele.f[(k.v + 6)] -= (c1 * ele.f[(k.v - 2)])
            ele.f[(k.v + 7)] -= (c1 * ele.f[(k.v - 1)])
        if (lo == 0):
            c5 = (ele.f[(i + 8)] * ele.f[(i + 17)])
            c6 = (ele.f[i] * ele.f[(i + 6)])
            t -= ((c5 * ele.f[(i + 17)]) + (c6 * ele.f[(i + 6)]))
            ele.f[(k.v + 1)] -= ((c5 * ele.f[(i + 18)]) + (c6 * ele.f[(i + 7)]))
            if (ix > 2):
                c7 = (ele.f[(i - 13)] * ele.f[(i - 2)])
                t -= (c7 * ele.f[(i - 2)])
                ele.f[(k.v + 1)] -= (c7 * ele.f[(i - 1)])
        ele.f[k.v] = t
        if (t < 0.0):
            lob.v = 0
            nd.v += 1
        for l in range(1, (7) + 1, 1):
            ele.f[(k.v + l)] = _ddiv(ele.f[(k.v + l)], t)
        k.v += 8
        j += 5
        i += 8
        c1 = (ele.f[(k.v - 8)] * ele.f[(k.v - 7)])
        c5 = (ele.f[j] * ele.f[(j + 5)])
        c6 = (ele.f[(j - 5)] * ele.f[(j - 1)])
        t = (((ele.p[k.v] - (c1 * ele.f[(k.v - 7)])) - (c5 * ele.f[(j + 5)])) - (c6 * ele.f[(j - 1)]))
        for l in range(1, (12) + 1, 1):
            ele.f[(k.v + l)] = (ele.p[(k.v + l)] * xd)
        ele.f[(k.v + 1)] -= (c5 * ele.f[(j + 6)])
        ele.f[(k.v + 2)] -= (c5 * ele.f[(j + 7)])
        ele.f[(k.v + 3)] -= (c1 * ele.f[(k.v - 6)])
        ele.f[(k.v + 4)] -= (c1 * ele.f[(k.v - 5)])
        ele.f[(k.v + 5)] -= (c1 * ele.f[(k.v - 4)])
        ele.f[(k.v + 8)] -= (c1 * ele.f[(k.v - 3)])
        ele.f[(k.v + 9)] -= (c1 * ele.f[(k.v - 2)])
        ele.f[(k.v + 10)] -= (c1 * ele.f[(k.v - 1)])
        if (ix > 2):
            c2 = (ele.f[(k.v - 21)] * ele.f[(k.v - 19)])
            c7 = (ele.f[(j - 13)] * ele.f[(j - 6)])
            t -= ((c2 * ele.f[(k.v - 19)]) + (c7 * ele.f[(j - 6)]))
            ele.f[(k.v + 3)] -= (c2 * ele.f[(k.v - 16)])
            ele.f[(k.v + 4)] -= (c2 * ele.f[(k.v - 15)])
            ele.f[(k.v + 5)] -= (c2 * ele.f[(k.v - 14)])
            ele.f[(k.v + 8)] -= (c2 * ele.f[(k.v - 11)])
            ele.f[(k.v + 9)] -= (c2 * ele.f[(k.v - 10)])
            ele.f[(k.v + 10)] -= (c2 * ele.f[(k.v - 9)])
            if (ix < ip1):
                ele.f[(k.v + 2)] -= (c2 * ele.f[(k.v - 18)])
                ele.f[(k.v + 7)] -= (c2 * ele.f[(k.v - 13)])
        if (ix < ip1):
            c3 = (ele.f[(j + 13)] * ele.f[(j + 16)])
            c4 = (ele.f[(j + 8)] * ele.f[(j + 10)])
            t -= ((c3 * ele.f[(j + 16)]) + (c4 * ele.f[(j + 10)]))
            ele.f[(k.v + 1)] -= ((c3 * ele.f[(j + 17)]) + (c4 * ele.f[(j + 11)]))
            ele.f[(k.v + 2)] -= ((c3 * ele.f[(j + 18)]) + (c4 * ele.f[(j + 12)]))
        if (lo == 0):
            c10 = (ele.f[i] * ele.f[(i + 10)])
            c11 = (ele.f[(i - 8)] * ele.f[(i - 1)])
            t -= ((c10 * ele.f[(i + 10)]) + (c11 * ele.f[(i - 1)]))
            ele.f[(k.v + 1)] -= (c10 * ele.f[(i + 11)])
            ele.f[(k.v + 2)] -= (c10 * ele.f[(i + 12)])
            if (ix > 2):
                c12 = (ele.f[(i - 21)] * ele.f[(i - 9)])
                t -= (c12 * ele.f[(i - 9)])
            if (ix < ip1):
                c8 = (ele.f[(i + 21)] * ele.f[(i + 29)])
                c9 = (ele.f[(i + 13)] * ele.f[(i + 18)])
                t -= ((c8 * ele.f[(i + 29)]) + (c9 * ele.f[(i + 18)]))
                ele.f[(k.v + 1)] -= ((c8 * ele.f[(i + 30)]) + (c9 * ele.f[(i + 19)]))
                ele.f[(k.v + 2)] -= ((c8 * ele.f[(i + 31)]) + (c9 * ele.f[(i + 20)]))
        ele.f[k.v] = t
        if (t < 0.0):
            lob.v = 0
            nd.v += 1
        for l in range(1, (12) + 1, 1):
            ele.f[(k.v + l)] = _ddiv(ele.f[(k.v + l)], t)
        k.v += 13
        j += 8
        i += 13
    if (loa == 0):
        for ix in range(2, (ip1) + 1, 2):
            c2 = (ele.f[(j + 8)] * ele.f[(j + 12)])
            c3 = (ele.f[j] * ele.f[(j + 3)])
            t = ((ele.p[k.v] - (c2 * ele.f[(j + 12)])) - (c3 * ele.f[(j + 3)]))
            ele.f[(k.v + 1)] = (((ele.p[(k.v + 1)] * xd) - (c2 * ele.f[(j + 13)])) - (c3 * ele.f[(j + 4)]))
            ele.f[(k.v + 2)] = (ele.p[(k.v + 2)] * xd)
            ele.f[(k.v + 3)] = (((ele.p[(k.v + 3)] * xd) - (c2 * ele.f[(j + 17)])) - (c3 * ele.f[(j + 6)]))
            ele.f[(k.v + 4)] = (((ele.p[(k.v + 4)] * xd) - (c2 * ele.f[(j + 18)])) - (c3 * ele.f[(j + 7)]))
            if (ix > 2):
                c1 = (ele.f[(k.v - 8)] * ele.f[(k.v - 7)])
                c4 = (ele.f[(j - 13)] * ele.f[(j - 7)])
                t -= ((c1 * ele.f[(k.v - 7)]) + (c4 * ele.f[(j - 7)]))
                ele.f[(k.v + 1)] -= ((c1 * ele.f[(k.v - 6)]) + (c4 * ele.f[(j - 6)]))
                ele.f[(k.v + 2)] -= ((((c1 * ele.f[(k.v - 3)]) + (c2 * ele.f[(j + 16)])) + (c3 * ele.f[(j + 5)])) + (c4 * ele.f[(j - 3)]))
                ele.f[(k.v + 3)] -= ((c1 * ele.f[(k.v - 2)]) + (c4 * ele.f[(j - 2)]))
                ele.f[(k.v + 4)] -= ((c1 * ele.f[(k.v - 1)]) + (c4 * ele.f[(j - 1)]))
            ele.f[k.v] = t
            if (t < 0.0):
                lob.v = 0
                nd.v += 1
            for l in range(1, (4) + 1, 1):
                ele.f[(k.v + l)] = _ddiv(ele.f[(k.v + l)], t)
            k.v += 5
            j += 8
            c1 = (ele.f[(k.v - 5)] * ele.f[(k.v - 4)])
            c5 = (ele.f[j] * ele.f[(j + 5)])
            c6 = (ele.f[(j - 8)] * ele.f[(j - 4)])
            t = (((ele.p[k.v] - (c1 * ele.f[(k.v - 4)])) - (c5 * ele.f[(j + 5)])) - (c6 * ele.f[(j - 4)]))
            ele.f[(k.v + 1)] = ((ele.p[(k.v + 1)] * xd) - (c5 * ele.f[(j + 6)]))
            ele.f[(k.v + 2)] = ((ele.p[(k.v + 2)] * xd) - (c5 * ele.f[(j + 7)]))
            ele.f[(k.v + 3)] = (ele.p[(k.v + 3)] * xd)
            ele.f[(k.v + 4)] = ((((ele.p[(k.v + 4)] * xd) - (c1 * ele.f[(k.v - 2)])) - (c5 * ele.f[(j + 9)])) - (c6 * ele.f[(j - 2)]))
            ele.f[(k.v + 5)] = ((((ele.p[(k.v + 5)] * xd) - (c1 * ele.f[(k.v - 1)])) - (c5 * ele.f[(j + 10)])) - (c6 * ele.f[(j - 1)]))
            ele.f[(k.v + 6)] = ((ele.p[(k.v + 6)] * xd) - (c5 * ele.f[(j + 11)]))
            ele.f[(k.v + 7)] = ((ele.p[(k.v + 7)] * xd) - (c5 * ele.f[(j + 12)]))
            if (ix > 2):
                c2 = (ele.f[(k.v - 13)] * ele.f[(k.v - 11)])
                c7 = (ele.f[(j - 21)] * ele.f[(j - 14)])
                t -= ((c2 * ele.f[(k.v - 11)]) + (c7 * ele.f[(j - 14)]))
                if (ix < ip1):
                    ele.f[(k.v + 2)] -= ((c2 * ele.f[(k.v - 10)]) + (c7 * ele.f[(j - 13)]))
                ele.f[(k.v + 3)] -= (((((c1 * ele.f[(k.v - 3)]) + (c2 * ele.f[(k.v - 8)])) + (c5 * ele.f[(j + 8)])) + (c6 * ele.f[(j - 3)])) + (c7 * ele.f[(j - 11)]))
                ele.f[(k.v + 4)] -= ((c2 * ele.f[(k.v - 7)]) + (c7 * ele.f[(j - 10)]))
                ele.f[(k.v + 5)] -= ((c2 * ele.f[(k.v - 6)]) + (c7 * ele.f[(j - 9)]))
            if (ix < ip1):
                c3 = (ele.f[(j + 21)] * ele.f[(j + 24)])
                c4 = (ele.f[(j + 13)] * ele.f[(j + 15)])
                t -= ((c3 * ele.f[(j + 24)]) + (c4 * ele.f[(j + 15)]))
                ele.f[(k.v + 1)] -= ((c3 * ele.f[(j + 25)]) + (c4 * ele.f[(j + 16)]))
                ele.f[(k.v + 2)] -= ((c3 * ele.f[(j + 26)]) + (c4 * ele.f[(j + 17)]))
                if (ix > 2):
                    ele.f[(k.v + 3)] -= (c3 * ele.f[(j + 28)])
                ele.f[(k.v + 5)] -= ((c3 * ele.f[(j + 29)]) + (c4 * ele.f[(j + 18)]))
                ele.f[(k.v + 6)] -= ((c3 * ele.f[(j + 30)]) + (c4 * ele.f[(j + 19)]))
                ele.f[(k.v + 7)] -= ((c3 * ele.f[(j + 31)]) + (c4 * ele.f[(j + 20)]))
            ele.f[k.v] = t
            if (t < 0.0):
                lob.v = 0
                nd.v += 1
            for l in range(1, (7) + 1, 1):
                ele.f[(k.v + l)] = _ddiv(ele.f[(k.v + l)], t)
            k.v += 8
            j += 13

# ---- SOURCEV.cpp line 7103 ----
def insert_space_charge_terms():
    il1 = 0
    jl1 = 0
    ip1 = 0
    jp1 = 0
    it = 0
    il9 = 0
    i = 0
    j = 0
    l = 0
    m = 0
    n = 0
    jj = 0
    l1 = 0
    il1 = (ele.il - 1)
    jl1 = (ele.jl - 1)
    ip1 = (ele.ip - 1)
    jp1 = (ele.jp - 1)
    it = (ip1 * (jp1 - 1))
    il9 = (9 * ele.il)
    l = 0
    n = 0
    for i in range(1, (it) + 1, 1):
        ele.c[i] = ele.c0[i]
    for j in range(1, (jl1) + 1, 1):
        jj = ((j + j) - 1)
        n = (((jj - 1) * ip1) + 1)
        for i in range(1, (il1) + 1, 1):
            m = (n + ip1)
            l1 = (l + il9)
            ele.c[n] += ele.q[(l + 5)]
            ele.c[(n + 1)] += (ele.q[(l + 4)] + ele.q[(l + 15)])
            ele.c[m] += (ele.q[(l + 8)] + ele.q[(l1 + 2)])
            ele.c[(m + 1)] += (((ele.q[(l + 7)] + ele.q[(l + 18)]) + ele.q[(l1 + 1)]) + ele.q[(l1 + 12)])
            l += 9
            n += 2
        m = (n + ip1)
        l1 = (l + il9)
        ele.c[n] += ele.q[(l + 5)]
        ele.c[(n + 1)] += ele.q[(l + 4)]
        ele.c[m] += (ele.q[(l + 8)] + ele.q[(l1 + 2)])
        ele.c[(m + 1)] += (ele.q[(l + 7)] + ele.q[(l1 + 1)])
        l += 9
        n += 2
    for i in range(1, (ip1) + 1, 1):
        ele.c[n] += ele.q[(l + 5)]
        ele.c[(n + 1)] += (ele.q[(l + 4)] + ele.q[(l + 15)])
        l += 9
        n += 2
    ele.c[n] += ele.q[(l + 5)]
    ele.c[(n + 1)] += ele.q[(l + 4)]

# ---- SOURCEV.cpp line 7174 ----
def set_potential_approximation():
    j = 0
    k = 0
    ip1 = 0
    jp2 = 0
    ka = 0
    kb = 0
    kadd = 0
    if (param.iter > 1):
        ip1 = (ele.ip - 1)
        jp2 = (ele.jp - 2)
        for j in range(1, (jp2) + 1, 1):
            kadd = (ele.ip + j)
            kb = (ip1 * j)
            ka = ((kb - ip1) + 1)
            for k in range(ka, (kb) + 1, 1):
                ele.v[k] = ele.v[(k + kadd)]

# ---- SOURCEV.cpp line 7199 ----
def solve_fe_equations_by_iccg_method():
    ip1 = 0
    it = 0
    nitmax = 0
    i = 0
    nit = 0
    a1 = None
    a2 = None
    err = 0.0
    errmax = 0.0
    c1 = 0.0
    c2 = 0.0
    c1new = 0.0
    a = 0.0
    b = 0.0
    vmin = 0.0
    vmax = 0.0
    dv = 0.0
    dvmax = 0.0
    vnew = 0.0
    a1 = new_double_vector(0, (arrd.ijmm + 1))
    a2 = new_double_vector(0, (arrd.ijmm + 1))
    ip1 = (ele.ip - 1)
    it = (ip1 * (ele.jp - 2))
    nitmax = 2500
    errmax = param.epsv
    multiply_fe_matrix(a1, ele.v, ip1, it)
    for i in range(1, (it) + 1, 1):
        a1[i] = (ele.c[i] - a1[i])
    solve_fe_equation_from_decomposed_coefficients(ele.c, a1, ip1, it)
    c1 = 0.0
    for i in range(1, (it) + 1, 1):
        c1 += (a1[i] * ele.c[i])
    for nit in range(1, (nitmax) + 1, 1):
        multiply_fe_matrix(a2, ele.c, ip1, it)
        c2 = 0.0
        for i in range(1, (it) + 1, 1):
            c2 += (a2[i] * ele.c[i])
        a = _ddiv(c1, c2)
        vmin = 0.0
        vmax = 0.0
        dvmax = 0.0
        for i in range(1, (it) + 1, 1):
            dv = (a * ele.c[i])
            vnew = (ele.v[i] + dv)
            if (vnew < vmin):
                vmin = vnew
            else:
                if (vnew > vmax):
                    vmax = vnew
            if (_fabs(dv) > dvmax):
                dvmax = _fabs(dv)
            ele.v[i] = vnew
            a1[i] -= (a * a2[i])
        err = _ddiv(dvmax, (vmax - vmin))
        _printf('     Computing field :   Iteration %3d     Error%9.2e\r', nit, err)
        0
        if (err <= errmax):
            _printf('\n')
            break
        solve_fe_equation_from_decomposed_coefficients(a2, a1, ip1, it)
        c1new = 0.0
        for i in range(1, (it) + 1, 1):
            c1new = (c1new + (a1[i] * a2[i]))
        b = _ddiv(c1new, c1)
        for i in range(1, (it) + 1, 1):
            ele.c[i] = (a2[i] + (b * ele.c[i]))
        c1 = c1new
    delete_double_vector(a1, 0)
    delete_double_vector(a2, 0)

# ---- SOURCEV.cpp line 7312 ----
def multiply_fe_matrix(a, c, ip1, it):
    jp1 = 0
    i0 = 0
    ka = 0
    kb = 0
    k = _Box(0)
    ix = _Box(0)
    jx = 0
    lo = 0
    jp1 = _idiv((it - ip1), ip1)
    i0 = _idiv(ip1, 2)
    ka = (i0 * 13)
    kb = (i0 * 21)
    multiply_fe_matrix_for_first_column(a, c, ip1)
    k.v = (ka + 1)
    ix.v = (ip1 + 1)
    for jx in range(2, (jp1) + 1, 2):
        lo = (jx == jp1)
        multiply_fe_matrix_for_other_columns(a, c, ip1, ix, k, ka, kb, lo)

# ---- SOURCEV.cpp line 7349 ----
def multiply_fe_matrix_for_first_column(a, c, ip1):
    i = 0
    k = 0
    m = 0
    ix = 0
    k = 1
    ix = 1
    m = (ix + ip1)
    for i in range(2, (ip1) + 1, 2):
        a[ix] = ((((ele.p[k] * c[ix]) + (ele.p[(k + 1)] * c[(ix + 1)])) + (ele.p[(k + 3)] * c[m])) + (ele.p[(k + 4)] * c[(m + 1)]))
        if (i > 2):
            a[ix] += ((ele.p[(k - 7)] * c[(ix - 1)]) + (ele.p[(k + 2)] * c[(m - 1)]))
        k += 5
        ix += 1
        m += 1
        a[ix] = ((((ele.p[(k - 4)] * c[(ix - 1)]) + (ele.p[k] * c[ix])) + (ele.p[(k + 4)] * c[(m - 1)])) + (ele.p[(k + 5)] * c[m]))
        if (i > 2):
            a[ix] += ((ele.p[(k - 11)] * c[(ix - 2)]) + (ele.p[(k + 3)] * c[(m - 2)]))
        if (i < ip1):
            a[ix] += ((((ele.p[(k + 1)] * c[(ix + 1)]) + (ele.p[(k + 2)] * c[(ix + 2)])) + (ele.p[(k + 6)] * c[(m + 1)])) + (ele.p[(k + 7)] * c[(m + 2)]))
        k += 8
        ix += 1
        m += 1

# ---- SOURCEV.cpp line 7391 ----
def multiply_fe_matrix_for_other_columns(a, c, ip1, ix, k, ka, kb, lo):
    lo1 = 0
    i = 0
    j = 0
    n0 = 0
    n1 = 0
    m0 = 0
    m1 = 0
    i0 = 0
    lo1 = ((k.v - 1) == ka)
    j = (k.v - ka)
    i = (j - kb)
    n0 = (ix.v - ip1)
    n1 = (n0 - ip1)
    m0 = (ix.v + ip1)
    m1 = (m0 + ip1)
    for i0 in range(2, (ip1) + 1, 2):
        a[ix.v] = ((((((ele.p[(j + 3)] * c[n0]) + (ele.p[(j + 9)] * c[(n0 + 1)])) + (ele.p[k.v] * c[ix.v])) + (ele.p[(k.v + 1)] * c[(ix.v + 1)])) + (ele.p[(k.v + 3)] * c[m0])) + (ele.p[(k.v + 4)] * c[(m0 + 1)]))
        if (i0 > 2):
            a[ix.v] += (((ele.p[(j - 2)] * c[(n0 - 1)]) + (ele.p[(k.v - 12)] * c[(ix.v - 1)])) + (ele.p[(k.v + 2)] * c[(m0 - 1)]))
        if (lo1 == 0):
            a[ix.v] += ((ele.p[(i + 6)] * c[n1]) + (ele.p[(i + 17)] * c[(n1 + 1)]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(i - 2)] * c[(n1 - 1)])
        if (lo == 0):
            a[ix.v] += ((ele.p[(k.v + 6)] * c[m1]) + (ele.p[(k.v + 7)] * c[(m1 + 1)]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(k.v + 5)] * c[(m1 - 1)])
        k.v += 8
        j += 5
        i += 8
        ix.v += 1
        n0 += 1
        n1 += 1
        m0 += 1
        m1 += 1
        a[ix.v] = ((((((ele.p[(j - 1)] * c[(n0 - 1)]) + (ele.p[(j + 5)] * c[n0])) + (ele.p[(k.v - 7)] * c[(ix.v - 1)])) + (ele.p[k.v] * c[ix.v])) + (ele.p[(k.v + 4)] * c[(m0 - 1)])) + (ele.p[(k.v + 5)] * c[m0]))
        if (i0 > 2):
            a[ix.v] += (((ele.p[(j - 6)] * c[(n0 - 2)]) + (ele.p[(k.v - 19)] * c[(ix.v - 2)])) + (ele.p[(k.v + 3)] * c[(m0 - 2)]))
        if (i0 < ip1):
            a[ix.v] += ((((((ele.p[(j + 10)] * c[(n0 + 1)]) + (ele.p[(j + 16)] * c[(n0 + 2)])) + (ele.p[(k.v + 1)] * c[(ix.v + 1)])) + (ele.p[(k.v + 2)] * c[(ix.v + 2)])) + (ele.p[(k.v + 6)] * c[(m0 + 1)])) + (ele.p[(k.v + 7)] * c[(m0 + 2)]))
        if (lo1 == 0):
            a[ix.v] += ((ele.p[(i - 1)] * c[(n1 - 1)]) + (ele.p[(i + 10)] * c[n1]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(i - 9)] * c[(n1 - 2)])
            if (i0 < ip1):
                a[ix.v] += ((ele.p[(i + 18)] * c[(n1 + 1)]) + (ele.p[(i + 29)] * c[(n1 + 2)]))
        if (lo == 0):
            a[ix.v] += ((ele.p[(k.v + 9)] * c[(m1 - 1)]) + (ele.p[(k.v + 10)] * c[m1]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(k.v + 8)] * c[(m1 - 2)])
            if (i0 < ip1):
                a[ix.v] += ((ele.p[(k.v + 11)] * c[(m1 + 1)]) + (ele.p[(k.v + 12)] * c[(m1 + 2)]))
        k.v += 13
        j += 8
        i += 13
        ix.v += 1
        n0 += 1
        n1 += 1
        m0 += 1
        m1 += 1
    for i0 in range(2, (ip1) + 1, 2):
        a[ix.v] = ((((ele.p[(j + 3)] * c[n0]) + (ele.p[(j + 12)] * c[(n0 + 1)])) + (ele.p[k.v] * c[ix.v])) + (ele.p[(k.v + 1)] * c[(ix.v + 1)]))
        if (i0 > 2):
            a[ix.v] += ((ele.p[(j - 7)] * c[(n0 - 1)]) + (ele.p[(k.v - 7)] * c[(ix.v - 1)]))
        if (lo == 0):
            a[ix.v] += ((ele.p[(k.v + 3)] * c[m0]) + (ele.p[(k.v + 4)] * c[(m0 + 1)]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(k.v + 2)] * c[(m0 - 1)])
        k.v += 5
        j += 8
        ix.v += 1
        n0 += 1
        m0 += 1
        a[ix.v] = ((((ele.p[(j - 4)] * c[(n0 - 1)]) + (ele.p[(j + 5)] * c[n0])) + (ele.p[(k.v - 4)] * c[(ix.v - 1)])) + (ele.p[k.v] * c[ix.v]))
        if (i0 > 2):
            a[ix.v] += ((ele.p[(j - 14)] * c[(n0 - 2)]) + (ele.p[(k.v - 11)] * c[(ix.v - 2)]))
        if (i0 < ip1):
            a[ix.v] += ((((ele.p[(j + 15)] * c[(n0 + 1)]) + (ele.p[(j + 24)] * c[(n0 + 2)])) + (ele.p[(k.v + 1)] * c[(ix.v + 1)])) + (ele.p[(k.v + 2)] * c[(ix.v + 2)]))
        if (lo == 0):
            a[ix.v] += ((ele.p[(k.v + 4)] * c[(m0 - 1)]) + (ele.p[(k.v + 5)] * c[m0]))
            if (i0 > 2):
                a[ix.v] += (ele.p[(k.v + 3)] * c[(m0 - 2)])
            if (i0 < ip1):
                a[ix.v] += ((ele.p[(k.v + 6)] * c[(m0 + 1)]) + (ele.p[(k.v + 7)] * c[(m0 + 2)]))
        k.v += 8
        j += 13
        ix.v += 1
        n0 += 1
        m0 += 1

# ---- SOURCEV.cpp line 7525 ----
def solve_fe_equation_from_decomposed_coefficients(c, a, ip1, it):
    jp1 = 0
    i0 = 0
    j0 = 0
    ka = 0
    kb = 0
    ks = 0
    j = 0
    k = _Box(0)
    ix = _Box(0)
    lo = 0
    jp1 = _idiv((it - ip1), ip1)
    i0 = _idiv(ip1, 2)
    j0 = _idiv(jp1, 2)
    ka = (i0 * 13)
    kb = (i0 * 21)
    ks = ((j0 * (ka + kb)) + ka)
    iccg_forward_substitution_for_first_column(c, a, ip1)
    k.v = (ka + 1)
    ix.v = (ip1 + 1)
    for j in range(2, (jp1) + 1, 2):
        iccg_forward_substitution_for_other_columns(c, a, ip1, ix, k, ka, kb)
    iccg_divide_by_diagonal_matrix(c, ip1, it)
    k.v = ks
    ix.v = it
    iccg_backward_substitution_for_last_column(c, ip1, ix, k)
    ix.v = ((it - ip1) + 1)
    k.v = ((ks - ka) + 1)
    for j in range(jp1, (2) - 1, -2):
        lo = (j == jp1)
        iccg_backward_substitution_for_other_columns(c, ip1, ix, k, lo)

# ---- SOURCEV.cpp line 7576 ----
def iccg_forward_substitution_for_first_column(c, a, ip1):
    i = 0
    ix = 0
    k = 0
    ix = 1
    k = 1
    for i in range(2, (ip1) + 1, 2):
        c[ix] = a[ix]
        if (i > 2):
            c[ix] -= (ele.f[(k - 7)] * c[(ix - 1)])
        ix += 1
        k += 5
        c[ix] = (a[ix] - (ele.f[(k - 4)] * c[(ix - 1)]))
        if (i > 2):
            c[ix] -= (ele.f[(k - 11)] * c[(ix - 2)])
        ix += 1
        k += 8

# ---- SOURCEV.cpp line 7606 ----
def iccg_forward_substitution_for_other_columns(c, a, ip1, ix, k, ka, kb):
    lo1 = 0
    i = 0
    j = 0
    l = 0
    n = 0
    i0 = 0
    lo1 = ((k.v - 1) == ka)
    j = (k.v - ka)
    i = (j - kb)
    l = (ix.v - ip1)
    n = (l - ip1)
    for i0 in range(2, (ip1) + 1, 2):
        c[ix.v] = ((a[ix.v] - (ele.f[(j + 9)] * c[(l + 1)])) - (ele.f[(j + 3)] * c[l]))
        if (i0 > 2):
            c[ix.v] -= ((ele.f[(k.v - 12)] * c[(ix.v - 1)]) + (ele.f[(j - 2)] * c[(l - 1)]))
        if (lo1 == 0):
            c[ix.v] -= ((ele.f[(i + 17)] * c[(n + 1)]) + (ele.f[(i + 6)] * c[n]))
            if (i0 > 2):
                c[ix.v] -= (ele.f[(i - 2)] * c[(n - 1)])
        k.v += 8
        j += 5
        i += 8
        ix.v += 1
        l += 1
        n += 1
        c[ix.v] = (((a[ix.v] - (ele.f[(k.v - 7)] * c[(ix.v - 1)])) - (ele.f[(j + 5)] * c[l])) - (ele.f[(j - 1)] * c[(l - 1)]))
        if (i0 > 2):
            c[ix.v] -= ((ele.f[(k.v - 19)] * c[(ix.v - 2)]) + (ele.f[(j - 6)] * c[(l - 2)]))
        if (i0 < ip1):
            c[ix.v] -= ((ele.f[(j + 16)] * c[(l + 2)]) + (ele.f[(j + 10)] * c[(l + 1)]))
        if (lo1 == 0):
            c[ix.v] -= ((ele.f[(i + 10)] * c[n]) + (ele.f[(i - 1)] * c[(n - 1)]))
            if (i0 > 2):
                c[ix.v] -= (ele.f[(i - 9)] * c[(n - 2)])
            if (i0 < ip1):
                c[ix.v] -= ((ele.f[(i + 29)] * c[(n + 2)]) + (ele.f[(i + 18)] * c[(n + 1)]))
        k.v += 13
        j += 8
        i += 13
        ix.v += 1
        l += 1
        n += 1
    for i0 in range(2, (ip1) + 1, 2):
        c[ix.v] = ((a[ix.v] - (ele.f[(j + 12)] * c[(l + 1)])) - (ele.f[(j + 3)] * c[l]))
        if (i0 > 2):
            c[ix.v] -= ((ele.f[(k.v - 7)] * c[(ix.v - 1)]) + (ele.f[(j - 7)] * c[(l - 1)]))
        k.v += 5
        j += 8
        ix.v += 1
        l += 1
        c[ix.v] = (((a[ix.v] - (ele.f[(k.v - 4)] * c[(ix.v - 1)])) - (ele.f[(j + 5)] * c[l])) - (ele.f[(j - 4)] * c[(l - 1)]))
        if (i0 > 2):
            c[ix.v] -= ((ele.f[(k.v - 11)] * c[(ix.v - 2)]) + (ele.f[(j - 14)] * c[(l - 2)]))
        if (i0 < ip1):
            c[ix.v] -= ((ele.f[(j + 24)] * c[(l + 2)]) + (ele.f[(j + 15)] * c[(l + 1)]))
        k.v += 8
        j += 13
        ix.v += 1
        l += 1

# ---- SOURCEV.cpp line 7693 ----
def iccg_divide_by_diagonal_matrix(c, ip1, it):
    jp1 = 0
    ix = 0
    i = 0
    j = 0
    k = 0
    jp1 = _idiv((it - ip1), ip1)
    ix = 1
    k = 1
    for i in range(2, (ip1) + 1, 2):
        c[ix] = _ddiv(c[ix], ele.f[k])
        k += 5
        ix += 1
        c[ix] = _ddiv(c[ix], ele.f[k])
        k += 8
        ix += 1
    for j in range(2, (jp1) + 1, 2):
        for i in range(2, (ip1) + 1, 2):
            c[ix] = _ddiv(c[ix], ele.f[k])
            k += 8
            ix += 1
            c[ix] = _ddiv(c[ix], ele.f[k])
            k += 13
            ix += 1
        for i in range(2, (ip1) + 1, 2):
            c[ix] = _ddiv(c[ix], ele.f[k])
            k += 5
            ix += 1
            c[ix] = _ddiv(c[ix], ele.f[k])
            k += 8
            ix += 1

# ---- SOURCEV.cpp line 7750 ----
def iccg_backward_substitution_for_last_column(c, ip1, ix, k):
    k0 = 0
    k1 = 0
    k2 = 0
    i = 0
    k1 = 8
    k2 = 5
    k0 = ((k1 + k2) - 1)
    ix.v -= 1
    k.v -= k0
    c[ix.v] -= (ele.f[(k.v + 1)] * c[(ix.v + 1)])
    for i in range(4, (ip1) + 1, 2):
        ix.v -= 1
        k.v -= k1
        c[ix.v] -= ((ele.f[(k.v + 1)] * c[(ix.v + 1)]) + (ele.f[(k.v + 2)] * c[(ix.v + 2)]))
        ix.v -= 1
        k.v -= k2
        c[ix.v] -= (ele.f[(k.v + 1)] * c[(ix.v + 1)])

# ---- SOURCEV.cpp line 7789 ----
def iccg_backward_substitution_for_other_columns(c, ip1, ix, k, lo):
    i = 0
    l = 0
    n = 0
    l = (ix.v + ip1)
    n = (l + ip1)
    for i in range(ip1, (2) - 1, -2):
        k.v -= 13
        ix.v -= 1
        l -= 1
        n -= 1
        c[ix.v] -= ((ele.f[(k.v + 4)] * c[(l - 1)]) + (ele.f[(k.v + 5)] * c[l]))
        if (i < ip1):
            c[ix.v] -= ((((ele.f[(k.v + 1)] * c[(ix.v + 1)]) + (ele.f[(k.v + 2)] * c[(ix.v + 2)])) + (ele.f[(k.v + 6)] * c[(l + 1)])) + (ele.f[(k.v + 7)] * c[(l + 2)]))
        if (i > 2):
            c[ix.v] -= (ele.f[(k.v + 3)] * c[(l - 2)])
        if (lo == 0):
            c[ix.v] -= ((ele.f[(k.v + 9)] * c[(n - 1)]) + (ele.f[(k.v + 10)] * c[n]))
            if (i < ip1):
                c[ix.v] -= ((ele.f[(k.v + 11)] * c[(n + 1)]) + (ele.f[(k.v + 12)] * c[(n + 2)]))
            if (i > 2):
                c[ix.v] -= (ele.f[(k.v + 8)] * c[(n - 2)])
        k.v -= 8
        ix.v -= 1
        l -= 1
        n -= 1
        c[ix.v] -= (((ele.f[(k.v + 1)] * c[(ix.v + 1)]) + (ele.f[(k.v + 3)] * c[l])) + (ele.f[(k.v + 4)] * c[(l + 1)]))
        if (i > 2):
            c[ix.v] -= (ele.f[(k.v + 2)] * c[(l - 1)])
        if (lo == 0):
            c[ix.v] -= ((ele.f[(k.v + 6)] * c[n]) + (ele.f[(k.v + 7)] * c[(n + 1)]))
            if (i > 2):
                c[ix.v] -= (ele.f[(k.v + 5)] * c[(n - 1)])
    for i in range(ip1, (2) - 1, -2):
        k.v -= 8
        ix.v -= 1
        l -= 1
        c[ix.v] -= ((ele.f[(k.v + 4)] * c[(l - 1)]) + (ele.f[(k.v + 5)] * c[l]))
        if (i < ip1):
            c[ix.v] -= ((((ele.f[(k.v + 1)] * c[(ix.v + 1)]) + (ele.f[(k.v + 2)] * c[(ix.v + 2)])) + (ele.f[(k.v + 6)] * c[(l + 1)])) + (ele.f[(k.v + 7)] * c[(l + 2)]))
        if (i > 2):
            c[ix.v] -= (ele.f[(k.v + 3)] * c[(l - 2)])
        k.v -= 5
        ix.v -= 1
        l -= 1
        c[ix.v] -= (((ele.f[(k.v + 1)] * c[(ix.v + 1)]) + (ele.f[(k.v + 3)] * c[l])) + (ele.f[(k.v + 4)] * c[(l + 1)]))
        if (i > 2):
            c[ix.v] -= (ele.f[(k.v + 2)] * c[(l - 1)])

# ---- SOURCEV.cpp line 7863 ----
def add_boundary_potentials_into_potential_array():
    i = 0
    j = 0
    k = 0
    ka = 0
    kb = 0
    kadd = 0
    ip1 = 0
    jp2 = 0
    i0 = 0
    j0 = 0
    k0 = 0
    kc = 0
    k1 = 0
    ip1 = (ele.ip - 1)
    jp2 = (ele.jp - 2)
    for j in range(jp2, (1) - 1, -1):
        kadd = (ele.ip + j)
        kb = (ip1 * j)
        ka = ((kb - ip1) + 1)
        for k in range(ka, (kb) + 1, 1):
            ele.v[(k + kadd)] = ele.v[k]
    kadd = ((ele.jp - 1) * ele.ip)
    for i in range(1, (ele.ip) + 1, 1):
        ele.v[i] = ele.vl[i]
        ele.v[(i + kadd)] = ele.vr[i]
    k = 1
    for j in range(2, (ele.jp) + 1, 1):
        k += ele.ip
        ele.v[k] = ele.vo[j]
    for j in range(1, (ele.il) + 1, 1):
        for i in range(1, (ele.il) + 1, 1):
            k = (((j - 1) * ele.il) + i)
            if (ele.iflag[k] == 10):
                i0 = ((i + i) - 1)
                j0 = ((j + j) - 1)
                k0 = (((j0 - 1) * ele.ip) + i0)
                k1 = ((k0 + ele.ip) + ele.ip)
                kc = ((k0 + ele.ip) + 1)
                ele.v[k0] = ele.v[kc]
                ele.v[(k0 + 1)] = ele.v[kc]
                ele.v[(k0 + 2)] = ele.v[kc]
                ele.v[(kc - 1)] = ele.v[kc]
                ele.v[(kc + 1)] = ele.v[kc]
                ele.v[k1] = ele.v[kc]
                ele.v[(k1 + 1)] = ele.v[kc]
                ele.v[(k1 + 2)] = ele.v[kc]

# ---- SOURCEV.cpp line 7928 ----
def compute_cathode_current_densities():
    if (param.iter == 0):
        set_cumulative_lengths_on_cathode()
        set_cathode_fields(ele.v0, cathode.ec0, cathode.vc0)
        compute_current_densities_on_cathode(cathode.ec0, cathode.vc0)
        if (param.lp == 'p'):
            reset_current_densities_on_cathode()
    else:
        adjust_vsp_for_new_current_densities()
    if (param.sc == 't'):
        compute_current_density_for_ray_tubes()

# ---- SOURCEV.cpp line 7959 ----
def set_cumulative_lengths_on_cathode():
    i = 0
    ip1 = 0
    ic0 = 0
    ic = 0
    k = 0
    darc = 0.0
    rc0 = 0.0
    za0 = 0.0
    zb0 = 0.0
    ra0 = 0.0
    rb0 = 0.0
    wid = 0.0
    warc = 0.0
    factor = 0.0
    rk = 0.0
    zm = 0.0
    rm = 0.0
    dz = 0.0
    dr = 0.0
    dl = 0.0
    d0 = 0.0
    signrc = 0.0
    z0 = 0.0
    r0 = 0.0
    alpha = 0.0
    alphaa = 0.0
    alphab = 0.0
    ip1 = (ele.ip - 1)
    ic0 = (ip1 * cathode.kt)
    ic = ic0
    warc = 0.0
    cathode.arc[(ic0 + 1)] = 0.0
    cathode.rc[(ic0 + 1)] = 0.0
    cathode.iqc[(ic0 + 1)] = ele.il
    cathode.vqc[(ic0 + 1)] = 1.0
    cathode.sis[(ic0 + 1)] = 0.0
    for i in range(ip1, (1) - 1, -1):
        rc0 = cathode.rcc[i]
        za0 = ele.z[(i + 1)]
        zb0 = ele.z[i]
        ra0 = ele.r[(i + 1)]
        rb0 = ele.r[i]
        wid = _ddiv(calculate_line_length(za0, ra0, zb0, rb0), float(cathode.kt))
        for k in range(1, (cathode.kt) + 1, 1):
            factor = _ddiv((float(k) - 0.5), float(cathode.kt))
            if (rc0 == 0.0):
                rk = (ra0 + (factor * (rb0 - ra0)))
            else:
                zm = (0.5 * (za0 + zb0))
                rm = (0.5 * (ra0 + rb0))
                dz = (zb0 - zm)
                dr = (rb0 - rm)
                dl = _sqrt(((dz * dz) + (dr * dr)))
                d0 = ((rc0 * rc0) - (dl * dl))
                if (d0 < 0.0):
                    error_message("Cathode radius of curvature too small")
                else:
                    d0 = _sqrt(d0)
                signrc = (1.0 if (rc0 > 0.0) else (-1.0))
                z0 = (zm - _ddiv(((d0 * dr) * signrc), dl))
                r0 = (rm + _ddiv(((d0 * dz) * signrc), dl))
                alphaa = _atan2(_fabs((ra0 - r0)), _fabs((za0 - z0)))
                alphab = _atan2(_fabs((rb0 - r0)), _fabs((zb0 - z0)))
                if (_fabs((alphab - alphaa)) > constant.pi):
                    if (alphaa < alphab):
                        alphaa += (2. * constant.pi)
                    else:
                        alphab += (2. * constant.pi)
                alpha = (alphaa + (factor * (alphab - alphaa)))
                rk = (r0 + ((rc0 * signrc) * _sin(alpha)))
            cathode.si[ic] = ((((2. * constant.pi) * rk) * wid) if param.sym else wid)
            cathode.sis[ic] = (cathode.sis[(ic + 1)] + cathode.si[ic])
            warc += wid
            cathode.arc[ic] = warc
            cathode.rc[ic] = rk
            if ((2 * _idiv(i, 2)) == i):
                cathode.vqc[ic] = (0.0 - _ddiv(float((cathode.kt - k)), float(cathode.kt)))
            else:
                cathode.vqc[ic] = (1.0 - _ddiv(float((cathode.kt - k)), float(cathode.kt)))
            cathode.iqc[ic] = _idiv((i + 1), 2)
            ic -= 1
    ray.sem[ele.ip] = 0.0
    for i in range(ip1, (1) - 1, -1):
        k = (i * cathode.kt)
        darc = (cathode.kt * (cathode.arc[(k - 1)] - cathode.arc[k]))
        ray.sem[i] = (ray.sem[(i + 1)] + darc)

# ---- SOURCEV.cpp line 8070 ----
def set_cathode_fields(v, ec, vc):
    ip1 = 0
    ic0 = 0
    ic = 0
    idiode = 0
    i = 0
    i1 = 0
    k = 0
    rc0 = 0.0
    rci = 0.0
    za0 = 0.0
    zb0 = 0.0
    ra0 = 0.0
    rb0 = 0.0
    za1 = 0.0
    zb1 = 0.0
    ra1 = 0.0
    rb1 = 0.0
    va1 = 0.0
    vb1 = 0.0
    h0 = 0.0
    z01 = 0.0
    r01 = 0.0
    z0n = 0.0
    r0n = 0.0
    zm = 0.0
    rm = 0.0
    dz = 0.0
    dr = 0.0
    dl = 0.0
    d0 = 0.0
    signrc = 0.0
    z0 = 0.0
    r0 = 0.0
    alphaa = 0.0
    alphab = 0.0
    alpha = 0.0
    factor = 0.0
    h1x = 0.0
    h2x = _Box(0.0)
    v1x = 0.0
    v2x = _Box(0.0)
    h = 0.0
    vax = 0.0
    ip1 = (ele.ip - 1)
    ic0 = (ip1 * cathode.kt)
    ic = ic0
    idiode = ((ele.ip + ele.ip) if param.sym else ele.ip)
    for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
        rc0 = cathode.rcc[i]
        za0 = ele.z[(i + 1)]
        zb0 = ele.z[i]
        ra0 = ele.r[(i + 1)]
        rb0 = ele.r[i]
        i1 = (i + idiode)
        za1 = ele.z[(i1 + 1)]
        zb1 = ele.z[i1]
        ra1 = ele.r[(i1 + 1)]
        rb1 = ele.r[i1]
        va1 = (ele.v[(i1 + 1)] - ele.vcat)
        vb1 = (ele.v[i1] - ele.vcat)
        if (rc0 != 0.0):
            zm = (0.5 * (za0 + zb0))
            rm = (0.5 * (ra0 + rb0))
            dz = (zb0 - zm)
            dr = (rb0 - rm)
            dl = _sqrt(((dz * dz) + (dr * dr)))
            d0 = ((rc0 * rc0) - (dl * dl))
            if (d0 < 0.0):
                error_message("Cathode radius of culvature too small")
            else:
                d0 = _sqrt(d0)
            signrc = (1.0 if (rc0 > 0.0) else (-1.0))
            z0 = (zm - _ddiv(((d0 * dr) * signrc), dl))
            r0 = (rm + _ddiv(((d0 * dz) * signrc), dl))
            rci = ((0.5 * signrc) * (calculate_line_length(z0, r0, za1, ra1) + calculate_line_length(z0, r0, zb1, rb1)))
        for k in range(1, (cathode.kt) + 1, 1):
            factor = _ddiv((float(k) - 0.5), float(cathode.kt))
            if (rc0 == 0.0):
                z01 = (za0 + (factor * (zb0 - za0)))
                r01 = (ra0 + (factor * (rb0 - ra0)))
                z0n = (za1 + (factor * (zb1 - za1)))
                r0n = (ra1 + (factor * (rb1 - ra1)))
            else:
                alphaa = arctan2((ra0 - r0), (za0 - z0))
                alphab = arctan2((rb0 - r0), (zb0 - z0))
                if (_fabs((alphab - alphaa)) >= constant.pi):
                    if (alphaa < alphab):
                        alphaa += (2. * constant.pi)
                    else:
                        alphab += (2. * constant.pi)
                alpha = (alphaa + (factor * (alphab - alphaa)))
                z01 = (z0 + ((rc0 * signrc) * _cos(alpha)))
                r01 = (r0 + ((rc0 * signrc) * _sin(alpha)))
                alphaa = arctan2((ra1 - r0), (za1 - z0))
                alphab = arctan2((rb1 - r0), (zb1 - z0))
                if (_fabs((alphab - alphaa)) > constant.pi):
                    if (alphaa < alphab):
                        alphaa += (2. * constant.pi)
                    else:
                        alphab += (2. * constant.pi)
                alpha = (alphaa + (factor * (alphab - alphaa)))
                z0n = (z0 + ((rci * signrc) * _cos(alpha)))
                r0n = (r0 + ((rci * signrc) * _sin(alpha)))
            h1x = calculate_line_length(z01, r01, z0n, r0n)
            v1x = (va1 + (factor * (vb1 - va1)))
            if (rc0 == 0.0):
                z01 = (za0 + (factor * (zb0 - za0)))
                r01 = (ra0 + (factor * (rb0 - ra0)))
                dz = (zb0 - za0)
                dr = (rb0 - ra0)
                dl = _sqrt(((dz * dz) + (dr * dr)))
                h0 = calculate_line_length(za0, ra0, zb0, zb1)
                z0n = (z01 + _ddiv((h0 * dr), dl))
                r0n = (r01 - _ddiv((h0 * dz), dl))
            else:
                alphaa = arctan2((ra0 - r0), (za0 - z0))
                alphab = arctan2((rb0 - r0), (zb0 - z0))
                if (_fabs((alphab - alphaa)) > constant.pi):
                    if (alphaa < alphab):
                        alphaa += (2. * constant.pi)
                    else:
                        alphab += (2. * constant.pi)
                alpha = (alphaa + (factor * (alphab - alphaa)))
                z01 = (z0 + ((rc0 * signrc) * _cos(alpha)))
                r01 = (r0 + ((rc0 * signrc) * _sin(alpha)))
                z0n = (z0 + ((rci * signrc) * _cos(alpha)))
                r0n = (r0 + ((rci * signrc) * _sin(alpha)))
            set_intersection_between_mesh_and_normal_line(h2x, v2x, z01, r01, z0n, r0n, v, idiode)
            if (rc0 != 0.0):
                h2x.v = calculate_line_length(z01, r01, z0n, r0n)
            if (h2x.v < h1x):
                h = h2x.v
                vax = v2x.v
            else:
                h = h1x
                vax = v1x
            vc[ic] = vax
            ec[ic] = (_ddiv((vax * (rc0 + h)), (rc0 * h)) if (param.sym and (rc0 > 0.0)) else _ddiv(vax, h))
            cathode.hc[ic] = h
            ic -= 1

# ---- SOURCEV.cpp line 8269 ----
def set_intersection_between_mesh_and_normal_line(hx, vx, x1, y1, x2, y2, v, imesh):
    i = 0
    i1 = 0
    x3 = 0.0
    y3 = 0.0
    x4 = 0.0
    y4 = 0.0
    xc = _Box(0.0)
    yc = _Box(0.0)
    h3c = 0.0
    h4c = 0.0
    for i in range(1, ele.ip, 1):
        i1 = (i + imesh)
        x3 = ele.z[i1]
        y3 = ele.r[i1]
        x4 = ele.z[(i1 + 1)]
        y4 = ele.r[(i1 + 1)]
        set_intersection_coordinates_between_two_lines(xc, yc, x1, y1, x2, y2, x3, y3, x4, y4)
        if ((((x3 - xc.v) * (x4 - xc.v)) <= 0.0) and (((y3 - yc.v) * (y4 - yc.v)) <= 0.0)):
            hx.v = _sqrt((((x1 - xc.v) * (x1 - xc.v)) + ((y1 - yc.v) * (y1 - yc.v))))
            h3c = _sqrt((((x3 - xc.v) * (x3 - xc.v)) + ((y3 - yc.v) * (y3 - yc.v))))
            h4c = _sqrt((((x4 - xc.v) * (x4 - xc.v)) + ((y4 - yc.v) * (y4 - yc.v))))
            vx.v = ((v[i1] + _ddiv(((v[(i1 + 1)] - v[i1]) * h3c), (h3c + h4c))) - ele.vcat)
            break

# ---- SOURCEV.cpp line 8305 ----
def compute_current_densities_on_cathode(ec, vc):
    ip1 = 0
    ic0 = 0
    ic = 0
    i = 0
    k = 0
    cur = 0.0
    factor = 0.0
    ip1 = (ele.ip - 1)
    ic0 = (ip1 * cathode.kt)
    ic = ic0
    cur = 0.0
    for i in range(1, (ic0) + 1, 1):
        cathode.cj[i] = 0.0
        cathode.ci[i] = 0.0
        cathode.kst[i] = 0
    for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
        for k in range(1, (cathode.kt) + 1, 1):
            cathode.cj[ic] = calculate_cathode_current_density(ec[ic], vc[ic], i, ic)
            cur += (cathode.cj[ic] * cathode.si[ic])
            cathode.ci[ic] = cur
            ic -= 1
    if (((param.lmis == 'y') and lmis.icur) and (cathode.ci[(ic + 1)] > 0.0)):
        factor = _ddiv(lmis.cur, cathode.ci[(ic + 1)])
        lmis.coefx = (factor * lmis.coef)
        ic = ic0
        for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
            for k in range(1, (cathode.kt) + 1, 1):
                cathode.cj[ic] *= factor
                cathode.ci[ic] *= factor
                ic -= 1
    set_emission_edge(1.0)

# ---- SOURCEV.cpp line 8370 ----
def calculate_cathode_current_density(ec, vc, i, l):
    cjc = 0.0
    cj1 = 0.0
    cj2 = 0.0
    cj3 = 0.0
    cjm = 0.0
    cj0 = 0.0
    hem = 0.0
    lambda_ = 0.0
    d0 = 0.0
    d = 0.0
    ad2 = 0.0
    y = 0.0
    v = 0.0
    t = 0.0
    b = 0.0
    p = 0.0
    sp = 0.0
    dphi = 0.0
    c = 0.0
    q = 0.0
    sq = 0.0
    ec0 = 0.0
    vce = 0.0
    vwe = 0.0
    cf = 0.0
    n = 0
    icat = 0
    if (vc <= 0.0):
        cjc = 0.0
    else:
        icat = (-1)
        for n in range(1, (cathode.num) + 1, 1):
            if ((i >= cathode.it[n][1]) and (i < cathode.it[n][2])):
                icat = n
        if (icat < 0):
            cjc = 0.0
            cathode.kst[l] = 0
            cathode.type[l] = 'N'
        else:
            if (param.electron == 'y'):
                if (cathode.cjab[icat] > 0.0):
                    cjm = cathode.cjab[icat]
                    cathode.type[l] = 'R'
                else:
                    cj1 = ((((cathode.a[icat] * cathode.tc[icat]) * cathode.tc[icat]) * _exp(_ddiv(((-11608.7) * cathode.w[icat]), cathode.tc[icat]))) * _exp(_ddiv((0.4403 * _sqrt(ec)), cathode.tc[icat])))
                    if (ec < 1.e8):
                        cj2 = 0.0
                    else:
                        hem = _ddiv(constant.h, _sqrt(((2.0 * constant.e) * constant.m)))
                        lambda_ = _ddiv(hem, _sqrt(cathode.w[icat]))
                        d0 = _ddiv(((0.25 * constant.e) * ec), constant.pi)
                        d = (d0 * lambda_)
                        ad2 = _ddiv(((cathode.a[icat] * d) * d), (constant.k * constant.k))
                        y = _ddiv(_sqrt(_ddiv(d0, constant.e0)), cathode.w[icat])
                        v = (1.0 - _pow(y, 1.69))
                        t = (1.0 + (0.1107 * _pow(y, 1.33)))
                        b = _ddiv((2.0 * v), (3.0 * t))
                        cj2 = (ad2 * _exp(_ddiv((((-b) * constant.e) * cathode.w[icat]), d)))
                        p = _ddiv((constant.k * cathode.tc[icat]), d)
                        if (p < 1.e-3):
                            sp = 1.0
                        else:
                            if (p <= 0.7):
                                sp = _ddiv((constant.pi * p), _sin((constant.pi * p)))
                            else:
                                sp = _ddiv((0.7 * constant.pi), _sin((0.7 * constant.pi)))
                        cj2 *= sp
                    if (ec <= 0.0):
                        cj3 = 0.0
                    else:
                        dphi = _sqrt(_ddiv(((0.25 * constant.e) * ec), (constant.pi * constant.e0)))
                        c = _ddiv(((constant.h * ec) * _sqrt(constant.e)), (((2. * constant.pi) * constant.pi) * _sqrt((constant.m * dphi))))
                        q = _ddiv(c, (constant.k * cathode.tc[icat]))
                        if (q < 1.e-3):
                            sq = 1.0
                        else:
                            if (q <= 0.7):
                                sq = _ddiv((constant.pi * q), _sin((constant.pi * q)))
                            else:
                                sq = _ddiv((0.7 * constant.pi), _sin((0.7 * constant.pi)))
                        cj3 = (cj1 * sq)
                    if ((cj1 > cj2) and (cj1 > cj3)):
                        cjm = cj1
                        cathode.type[l] = 'R'
                    else:
                        if (cj2 > cj3):
                            cjm = cj2
                            cathode.type[l] = 'F'
                        else:
                            cjm = cj3
                            if (sq < 1.05):
                                cathode.type[l] = 'R'
                            else:
                                cathode.type[l] = 'E'
            else:
                if (param.gion == 'y'):
                    b = 4.6e7
                    c = 7.6e-4
                    ec0 = (0.01 * ec)
                    vce = (param.vion - (c * _sqrt(ec0)))
                    if (vce < 0.0):
                        error_message("Wrong gas ion emission coefficients")
                    else:
                        vce = _sqrt(vce)
                    vwe = _ddiv((param.vion - cathode.w[icat]), ec0)
                    cjm = ((1.e4 * param.aion) * _exp((((-b) * _sqrt(vce)) * vwe)))
                    cathode.type[l] = 'I'
            if (param.lmis == 'y'):
                if (ec >= 0.0):
                    cf = _sqrt(_ddiv(constant.e, ((4. * constant.pi) * constant.e0)))
                    q = (((lmis.h + (param.eion * lmis.vi)) - lmis.w) - (cf * _sqrt(ec)))
                    if (q < 0.0):
                        q = 0.0
                    cjm = (lmis.coef * _exp(_ddiv(((-constant.e) * q), (constant.k * lmis.t))))
                else:
                    cjm = 0.0
                cathode.type[l] = 'L'
            cj0 = _ddiv(((((4.0 * constant.e0) * _sqrt((2.0 * param.eta))) * vc) * _sqrt(vc)), ((9.0 * cathode.hc[l]) * cathode.hc[l]))
            if ((cathode.type[l] == 'R') and (_ddiv(cjm, cj0) < 0.33)):
                cathode.type[l] = 'N'
            cjc = (cj0 if (cj0 < cjm) else cjm)
            if (cj0 < cjm):
                cathode.kst[l] = 1
                cathode.type[l] = 'S'
    return cjc

# ---- SOURCEV.cpp line 8571 ----
def set_emission_edge(pedge):
    ip1 = 0
    ic0 = 0
    ic1 = 0
    i = 0
    k = 0
    l = 0
    kc = 0
    cur = 0.0
    factor = 0.0
    ip1 = (ele.ip - 1)
    ic0 = (ip1 * cathode.kt)
    ic1 = (((cathode.it[cathode.num][1] - 1) * cathode.kt) + 1)
    cur = cathode.ci[ic1]
    ray.icutoff = 0
    if (cur == 0.0):
        cathode.ic0 = ic0
        cathode.icd = (ic0 + 1)
        cathode.cur = 0.0
        ray.icutoff = 1
    else:
        _state = 0
        _brk = False
        _LB = {'label0': 1}
        while True:
            try:
                if _state <= 0:
                    l = ic0
                    for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
                        for k in range(1, (cathode.kt) + 1, 1):
                            if (cathode.ci[l] > 0.0):
                                ray.icd = i
                                cathode.icd = (l + 1)
                                factor = _ddiv(float((k - 1)), float(cathode.kt))
                                cathode.zedge_min = (ele.z[(i + 1)] + (factor * (ele.z[i] - ele.z[(i + 1)])))
                                cathode.redge_min = (ele.r[(i + 1)] + (factor * (ele.r[i] - ele.r[(i + 1)])))
                                raise _Goto('label0')
                            l -= 1
                    _state = 1
                if _state <= 1:
                    l = ic0
                    for i in range(ip1, (cathode.it[cathode.num][1]) - 1, -1):
                        for k in range(1, (cathode.kt) + 1, 1):
                            if (cathode.ci[l] >= (pedge * cur)):
                                ray.ic0 = i
                                cathode.ic0 = l
                                cathode.cur = cathode.ci[l]
                                factor = _ddiv(float(k), float(cathode.kt))
                                cathode.zedge = (ele.z[(i + 1)] + (factor * (ele.z[i] - ele.z[(i + 1)])))
                                cathode.redge = (ele.r[(i + 1)] + (factor * (ele.r[i] - ele.r[(i + 1)])))
                                kc = 1
                                break
                            l -= 1
                        if kc:
                            break
                    _state = 2
                break
            except _Goto as _g:
                _state = _LB.get(_g.name)
                if _state is None:
                    raise
                continue
    if (param.iter == 0):
        cathode.curold = cathode.cur
        ray.dsem = _ddiv(cathode.arc[cathode.ic0], float(param.ltm))

# ---- SOURCEV.cpp line 8657 ----
def adjust_vsp_for_new_current_densities():
    set_cathode_fields(ele.v, cathode.ec, cathode.vc)
    set_increment_of_cathode_fields()
    determine_factor_for_new_current()
    set_emission_edge(1.0)
    set_new_potentials()
    reset_current_densities_on_cathode()
    reset_potentials_adjacent_to_cathode()

# ---- SOURCEV.cpp line 8680 ----
def set_increment_of_cathode_fields():
    ipk = 0
    i = 0
    ipk = ((ele.ip - 1) * cathode.kt)
    for i in range(1, (ipk) + 1, 1):
        cathode.dec[i] = (cathode.ec[i] - cathode.ec0[i])
        cathode.dvc[i] = (cathode.vc[i] - cathode.vc0[i])

# ---- SOURCEV.cpp line 8699 ----
def determine_factor_for_new_current():
    _state = 0
    _brk = False
    _LB = {'label': 1, 'start': 2, 'end': 3}
    while True:
        try:
            if _state <= 0:
                curp = 0.0
                factor0 = 0.0
                factor1 = 0.0
                factorx = 0.0
                dfactor = 0.0
                epsilon0 = 0.0
                epsilon1 = 0.0
                epsilonx = 0.0
                curp = cathode.curold
                factor0 = 0.0
                set_new_cathode_fields(factor0)
                compute_current_densities_on_cathode(cathode.ec, cathode.vc)
                epsilon0 = cathode.cur
                factor1 = 1.0
                _state = 1
            if _state <= 1:
                set_new_cathode_fields(factor1)
                compute_current_densities_on_cathode(cathode.ec, cathode.vc)
                epsilon1 = (cathode.cur - (factor1 * curp))
                if (epsilon1 > 0.0):
                    factor1 *= 2.0
                    raise _Goto('label')
                _state = 2
            if _state <= 2:
                dfactor = (factor1 - factor0)
                factorx = (factor0 + (0.5 * dfactor))
                set_new_cathode_fields(factorx)
                compute_current_densities_on_cathode(cathode.ec, cathode.vc)
                epsilonx = (cathode.cur - (factorx * curp))
                if (_fabs(epsilonx) < ((0.5 * param.epsc) * curp)):
                    raise _Goto('end')
                if ((epsilonx * epsilon0) < 0.0):
                    factor1 = factorx
                    epsilon1 = epsilonx
                    raise _Goto('start')
                if ((epsilonx * epsilon1) < 0.0):
                    factor0 = factorx
                    epsilon0 = epsilonx
                    raise _Goto('start')
                _state = 3
            if _state <= 3:
                cathode.factor = factorx
                return
                _state = 4
            break
        except _Goto as _g:
            _state = _LB.get(_g.name)
            if _state is None:
                raise
            continue

# ---- SOURCEV.cpp line 8766 ----
def set_new_cathode_fields(factor):
    ipk = 0
    i = 0
    ipk = ((ele.ip - 1) * cathode.kt)
    for i in range(1, (ipk) + 1, 1):
        cathode.ec[i] = (cathode.ec0[i] + (factor * cathode.dec[i]))
        cathode.vc[i] = (cathode.vc0[i] + (factor * cathode.dvc[i]))

# ---- SOURCEV.cpp line 8785 ----
def set_new_potentials():
    i = 0
    ipjp = 0
    ipjp = (ele.ip * ele.jp)
    for i in range(1, (ipjp) + 1, 1):
        ele.v[i] = (ele.v0[i] + (cathode.factor * ele.vsp[i]))

# ---- SOURCEV.cpp line 8800 ----
def reset_current_densities_on_cathode():
    i = 0
    ipk = 0
    cjc = 0.0
    cur = 0.0
    ipk = ((ele.ip - 1) * cathode.kt)
    if (_fabs(cathode.err_cur) > (1.5 * _fabs(cathode.err_cur0))):
        cathode.c *= 0.8
    else:
        if ((param.iter >= 10) and (_fabs(cathode.err_cur) > (1.25 * _fabs(cathode.err_cur0)))):
            cathode.c *= 0.8
        else:
            if ((param.iter >= 20) and (_fabs(cathode.err_cur) > _fabs(cathode.err_cur0))):
                cathode.c *= 0.8
    if (param.iter > 0):
        for i in range(ipk, (cathode.ic0) - 1, -1):
            cjc = cathode.cj[i]
            cathode.cj[i] = ((cathode.c * cjc) + ((1.0 - cathode.c) * cathode.cj0[i]))
            cur += (cathode.cj[i] * cathode.si[i])
            cathode.ci[i] = cur
        for i in range(cathode.ic0, 1, -1):
            cathode.ci[(i - 1)] = cathode.ci[i]
        set_emission_edge(1.0)
    for i in range(1, (ipk) + 1, 1):
        cathode.cj0[i] = cathode.cj[i]
    cathode.err_cur0 = cathode.err_cur

# ---- SOURCEV.cpp line 8851 ----
def reset_potentials_adjacent_to_cathode():
    i = 0
    ip1 = 0
    ic0 = 0
    ic = 0
    ipi = 0
    ipi2 = 0
    kst = 0
    ip1 = (ele.ip - 1)
    ic0 = (ip1 * cathode.kt)
    ic = ic0
    for i in range(ele.ip, ray.ic0, -1):
        if (i == ele.ip):
            kst = cathode.kst[ic]
        else:
            kst = cathode.kst[(ic + 1)]
        if kst:
            ipi = (ele.ip + i)
            ipi2 = (ele.ip + ipi)
            ele.v[ipi] = (((ele.v[ipi2] - ele.vcat) * _pow(0.5, 1.3333333333)) + ele.vcat)
        ic -= cathode.kt
        if (ic < cathode.ic0):
            break

# ---- SOURCEV.cpp line 8897 ----
def compute_current_density_for_ray_tubes():
    i = 0
    k = 0
    l = 0
    ip1 = 0
    k0 = 0
    ci = None
    si = None
    factori = 0.0
    dsem0 = 0.0
    seml = 0.0
    arc0 = 0.0
    eps = 0.0
    ci = new_double_vector(0, (arrd.lmax + 1))
    si = new_double_vector(0, (arrd.lmax + 1))
    ray.lti = param.ltm
    l = 0
    seml = ray.dsem
    arc0 = cathode.arc[cathode.ic0]
    eps = (0.001 * seml)
    ci[0] = 0.0
    si[0] = 0.0
    ray.ci[0] = 0.0
    ip1 = (ele.ip - 1)
    for i in range(ip1, (ray.ic0) - 1, -1):
        while True:
            if (seml > (ray.sem[i] + eps)):
                break
            else:
                l += 1
                k0 = ((i - 1) * cathode.kt)
                for k in range(cathode.kt, (1) - 1, -1):
                    if ((seml <= (cathode.arc[(k0 + k)] + eps)) and (seml >= (cathode.arc[((k0 + k) + 1)] - eps))):
                        factori = _ddiv((seml - cathode.arc[((k0 + k) + 1)]), (cathode.arc[(k0 + k)] - cathode.arc[((k0 + k) + 1)]))
                        if param.sym:
                            ci[l] = (cathode.ci[((k0 + k) + 1)] + ((factori * factori) * (cathode.ci[(k0 + k)] - cathode.ci[((k0 + k) + 1)])))
                            si[l] = (cathode.sis[((k0 + k) + 1)] + ((factori * factori) * (cathode.sis[(k0 + k)] - cathode.sis[((k0 + k) + 1)])))
                        else:
                            ci[l] = (cathode.ci[((k0 + k) + 1)] + (factori * (cathode.ci[(k0 + k)] - cathode.ci[((k0 + k) + 1)])))
                            si[l] = (cathode.sis[((k0 + k) + 1)] + (factori * (cathode.sis[(k0 + k)] - cathode.sis[((k0 + k) + 1)])))
                        ray.temi[l] = cathode.type[(k0 + k)]
                        ray.kst[l] = cathode.kst[(k0 + k)]
                        ray.ci[l] = (ci[l] - ci[(l - 1)])
                        ray.cj[l] = _ddiv(ray.ci[l], (si[l] - si[(l - 1)]))
                        break
                dsem0 = (ray.dsem if ((seml + ray.dsem) < arc0) else (arc0 - seml))
                if (seml >= arc0):
                    ray.lti = l
                if (l >= ray.lti):
                    break
                seml += dsem0
            if not 1:
                break
        if (l >= ray.lti):
            break
    delete_double_vector(ci, 0)
    delete_double_vector(si, 0)

# ---- SOURCEV.cpp line 8989 ----
def set_intersection_coordinates_between_two_lines(xc, yc, x1, y1, x2, y2, x3, y3, x4, y4):
    a = 0.0
    b = 0.0
    if (x1 == x2):
        xc.v = x1
        if (x3 != x4):
            yc.v = (y3 + _ddiv(((y4 - y3) * (xc.v - x3)), (x4 - x3)))
        else:
            yc.v = (y3 if (x1 == x3) else 1.e6)
    else:
        if (y1 == y2):
            yc.v = y1
            xc.v = (1.e6 if (y3 == y4) else (x3 + _ddiv(((x4 - x3) * (yc.v - y3)), (y4 - y3))))
            if (y3 != y4):
                xc.v = (x3 + _ddiv(((x4 - x3) * (yc.v - y3)), (y4 - y3)))
            else:
                xc.v = (x3 if (y1 == y3) else 1.e6)
        else:
            if (x3 == x4):
                xc.v = x3
                yc.v = (y1 + _ddiv(((y2 - y1) * (xc.v - x1)), (x2 - x1)))
            else:
                if (y3 == y4):
                    yc.v = y3
                    xc.v = (x1 + _ddiv(((x2 - x1) * (yc.v - y1)), (y2 - y1)))
                else:
                    a = _ddiv((x2 - x1), (y2 - y1))
                    b = _ddiv((x4 - x3), (y4 - y3))
                    if (_fabs((a - b)) > 1.e-10):
                        yc.v = _ddiv((((x3 - x1) + (a * y1)) - (b * y3)), (a - b))
                        xc.v = (x1 + (a * (yc.v - y1)))
                    else:
                        yc.v = 1.e6
                        xc.v = yc.v

# ---- SOURCEV.cpp line 9051 ----
def compute_trajectories_and_space_charge(kk):
    global ray_file
    itraj = 0
    zrx = _new_double_array(3)
    if kk:
        ray_file = open_one_file(param.root, "ray", "wb+")
    if (param.el == 0):
        set_initial_conditions_for_trajectories(kk)
    initialize_raytrace_values()
    if ((kk == 0) and (param.sc == 't')):
        compute_thermal_trajectory()
    for itraj in range(1, (ray.lti) + 1, 1):
        compute_trajectory_and_space_charge(itraj, 1, kk)
    _printf('\n')
    if kk:
        zrx[1] = (-1.e8)
        zrx[2] = (-1.e8)
        ray.itstep += 1
        direct_access_write(ray_file, ray.itstep, ray.recl, zrx, 1, 2)
    set_space_charge_densities()
    if (param.el == 0):
        set_space_charge_densities_adjacent_to_cathode()
    if (kk == 0):
        set_space_charge_terms_used_in_fe_equations()

# ---- SOURCEV.cpp line 9097 ----
def set_initial_conditions_for_trajectories(kk):
    i = 0
    l = 0
    ip1 = 0
    ip2 = 0
    n = 0
    k = 0
    ic = 0
    kkt = 0
    l0 = 0
    icat = 0
    n0 = 0
    n1 = 0
    h0 = 0.0
    uint = 0.0
    stc = 0.0
    seml = 0.0
    dsem0 = 0.0
    rc0 = 0.0
    za0 = 0.0
    ra0 = 0.0
    zb0 = 0.0
    rb0 = 0.0
    zba0 = 0.0
    rba0 = 0.0
    factor = 0.0
    dz = 0.0
    dr = 0.0
    dl = 0.0
    zm = 0.0
    rm = 0.0
    d0 = 0.0
    z0 = 0.0
    r0 = 0.0
    arc0 = 0.0
    alphaa = 0.0
    alphab = 0.0
    alpha = 0.0
    signrc = 0.0
    cur = 0.0
    dfactor = 0.0
    ip1 = (ele.ip - 1)
    ip2 = (ele.ip + ele.ip)
    h0 = (ele.z[ip2] - ele.z[ele.ip])
    arc0 = cathode.arc[cathode.ic0]
    if (param.sc == 'm'):
        ic = (ip1 * cathode.kt)
        kkt = _idiv(cathode.kt, arrd.kk)
    ray.ci[0] = 0.0
    l = 0
    seml = ray.dsem
    for i in range(ip1, (ray.ic0) - 1, -1):
        l0 = l
        rc0 = cathode.rcc[i]
        icat = 0
        for n in range(1, (cathode.num) + 1, 1):
            if ((i >= cathode.it[n][1]) and (i < cathode.it[n][2])):
                icat = n
        if icat:
            if (param.lp == 'l'):
                uint = 0.1
            else:
                if (param.sc == 't'):
                    if ray.kst[(l + 1)]:
                        uint = 2.0
                    else:
                        uint = (1.0 if (ray.temi[(l + 1)] == 'R') else 0.1)
                else:
                    if cathode.kst[ic]:
                        uint = 2.0
                    else:
                        uint = (1.0 if (cathode.type[ic] == 'R') else 0.1)
            if (cathode.it[1][2] < ele.ip):
                uint = 0.1
            stc = (uint * h0)
            za0 = ele.z[(i + 1)]
            ra0 = ele.r[(i + 1)]
            zb0 = ele.z[i]
            rb0 = ele.r[i]
            if (param.sc == 'm'):
                if (rc0 == 0.0):
                    dz = (zb0 - za0)
                    dr = (rb0 - ra0)
                    dl = _sqrt(((dz * dz) + (dr * dr)))
                    dfactor = _ddiv(1., float(arrd.kk))
                    factor = (0.5 * dfactor)
                    for k in range(1, (arrd.kk) + 1, 1):
                        l += 1
                        zba0 = (za0 + (factor * dz))
                        rba0 = (ra0 + (factor * dr))
                        factor += dfactor
                        ray.zct[l] = zba0
                        ray.rct[l] = rba0
                        ray.zint[l] = (zba0 + _ddiv((stc * dr), dl))
                        ray.rint[l] = (rba0 - _ddiv((stc * dz), dl))
                        ray.sint[l] = _ddiv((-dz), dl)
                else:
                    zm = (0.5 * (za0 + zb0))
                    rm = (0.5 * (ra0 + rb0))
                    dz = (zb0 - zm)
                    dr = (rb0 - rm)
                    dl = _sqrt(((dz * dz) + (dr * dr)))
                    d0 = ((rc0 * rc0) - (dl * dl))
                    if (d0 < 0.0):
                        error_message("Cathode radius of curvature too small")
                    else:
                        d0 = _sqrt(d0)
                    signrc = ((-1.0) if (rc0 < 0.0) else 1.0)
                    z0 = (zm - _ddiv(((signrc * d0) * dr), dl))
                    r0 = (rm + _ddiv(((signrc * d0) * dz), dl))
                    alphaa = arctan2((ra0 - r0), (za0 - z0))
                    alphab = arctan2((rb0 - r0), (zb0 - z0))
                    if (_fabs((alphab - alphaa)) >= constant.pi):
                        if (alphaa < alphab):
                            alphaa += (2.0 * constant.pi)
                        else:
                            alphab += (2.0 * constant.pi)
                    if (_fabs((alphab - alphaa)) >= constant.pi):
                        error_message("in computing alphaa or alphab")
                    dfactor = _ddiv(1., float(arrd.kk))
                    factor = (0.5 * dfactor)
                    for k in range(1, (arrd.kk) + 1, 1):
                        l += 1
                        alpha = (alphaa + (factor * (alphab - alphaa)))
                        factor += dfactor
                        ray.zct[l] = (z0 + ((signrc * rc0) * _cos(alpha)))
                        ray.rct[l] = (r0 + ((signrc * rc0) * _sin(alpha)))
                        ray.zint[l] = (z0 + ((signrc * (rc0 + stc)) * _cos(alpha)))
                        ray.rint[l] = (r0 + ((signrc * (rc0 + stc)) * _sin(alpha)))
                        ray.sint[l] = (signrc * _sin(alpha))
            else:
                while True:
                    if (seml > (1.0001 * ray.sem[i])):
                        break
                    else:
                        l += 1
                        if (l > arrd.lmax):
                            break
                        factor = _ddiv((seml - ray.sem[(i + 1)]), (ray.sem[i] - ray.sem[(i + 1)]))
                        if (rc0 == 0.0):
                            zba0 = (za0 + (factor * (zb0 - za0)))
                            rba0 = (ra0 + (factor * (rb0 - ra0)))
                            dz = (zb0 - za0)
                            dr = (rb0 - ra0)
                            dl = _sqrt(((dz * dz) + (dr * dr)))
                            ray.zct[l] = zba0
                            ray.rct[l] = rba0
                            ray.zint[l] = (zba0 + _ddiv((stc * dr), dl))
                            ray.rint[l] = (rba0 - _ddiv((stc * dz), dl))
                            ray.sint[l] = _ddiv((-dz), dl)
                        else:
                            zm = (0.5 * (za0 + zb0))
                            rm = (0.5 * (ra0 + rb0))
                            dz = (zb0 - zm)
                            dr = (rb0 - rm)
                            dl = _sqrt(((dz * dz) + (dr * dr)))
                            d0 = ((rc0 * rc0) - (dl * dl))
                            if (d0 < 0.0):
                                error_message("Cathode radius of curvature too small")
                            else:
                                d0 = _sqrt(d0)
                            signrc = ((-1.0) if (rc0 < 0.0) else 1.0)
                            z0 = (zm - _ddiv(((signrc * d0) * dr), dl))
                            r0 = (rm + _ddiv(((signrc * d0) * dz), dl))
                            alphaa = arctan2((ra0 - r0), (za0 - z0))
                            alphab = arctan2((rb0 - r0), (zb0 - z0))
                            if (_fabs((alphab - alphaa)) >= constant.pi):
                                if (alphaa < alphab):
                                    alphaa += (2.0 * constant.pi)
                                else:
                                    alphab += (2.0 * constant.pi)
                            if (_fabs((alphab - alphaa)) >= constant.pi):
                                error_message("in computing alphaa or alphab")
                            alpha = (alphaa + (factor * (alphab - alphaa)))
                            ray.zct[l] = (z0 + ((signrc * rc0) * _cos(alpha)))
                            ray.rct[l] = (r0 + ((signrc * rc0) * _sin(alpha)))
                            ray.zint[l] = (z0 + ((signrc * (rc0 + stc)) * _cos(alpha)))
                            ray.rint[l] = (r0 + ((signrc * (rc0 + stc)) * _sin(alpha)))
                            ray.sint[l] = (signrc * _sin(alpha))
                    dsem0 = (ray.dsem if ((seml + ray.dsem) < arc0) else (arc0 - seml))
                    if ((seml < arc0) and (l < ray.lti)):
                        seml += dsem0
                    else:
                        break
                    if not 1:
                        break
        if (param.sc == 'm'):
            l = l0
            n1 = 0
            for k in range(1, (arrd.kk) + 1, 1):
                n0 = (n1 + 1)
                n1 = (cathode.kt if (k == arrd.kk) else (k * kkt))
                cur = 0.0
                for n in range(n0, (n1) + 1, 1):
                    cur += (cathode.cj[ic] * cathode.si[ic])
                    ic -= 1
                if icat:
                    l += 1
                    ray.ci[l] = cur
    if (param.sc == 'm'):
        ray.lti = l
        if kk:
            cur = 0.0
            for l in range(1, (ray.lti) + 1, 1):
                cur += ray.ci[l]
            factor = (_ddiv(cathode.cur, cur) if (cur != 0.0) else 1.0)
            for l in range(1, (ray.lti) + 1, 1):
                ray.ci[l] *= factor

# ---- SOURCEV.cpp line 9377 ----
def initialize_raytrace_values():
    i = 0
    j = 0
    k = 0
    iljl = 0
    ipjp = 0
    iljl = (ele.il * ele.jl)
    for i in range(1, (iljl) + 1, 1):
        ele.rho[i] = 0.0
        ele.fflag[i] = '0'
    k = 0
    for j in range(1, (ele.jl) + 1, 1):
        k += (ele.ip + ele.ip)
        ray.ren[j] = 0.0
        ele.rcr0[j] = 0.0
        ele.zcr0[j] = ele.z[k]
        ele.scr0[j] = 0.0
        ele.icr0[j] = ele.il
    ele.jqmax0 = ele.jl
    ipjp = (ele.ip * ele.jp)
    for i in range(1, (ipjp) + 1, 1):
        ele.vrel[i] = ((ele.v[i] - ele.vcat) * (1.0 + (param.eps0 * (ele.v[i] - ele.vcat))))

# ---- SOURCEV.cpp line 9424 ----
def compute_thermal_trajectory():
    va = _Box(0.0)
    xout = _Box(0.0)
    yout = _Box(0.0)
    xslope = _Box(0.0)
    yslope = _Box(0.0)
    if (param.el == 0):
        set_initial_thermal_ray(va)
    else:
        set_initial_thermal_ray_for_lens(va)
    if (va.v > 0.0):
        compute_one_trajectory_by_ps_method(param.sktm, ray.sigma, xout, yout, xslope, yslope, 0, 0)
    ray.sig[1] = xout.v
    ray.sig[2] = yout.v
    ray.sig[3] = xslope.v
    ray.sig[4] = yslope.v

# ---- SOURCEV.cpp line 9452 ----
def set_initial_thermal_ray(va2):
    i = 0
    j = 0
    k = 0
    ia = 0
    ib = 0
    ia1 = 0
    ib1 = 0
    h = 0.0
    ss = 0.0
    va1 = 0.0
    vas = 0.0
    vat = 0.0
    vi = 0.0
    t = 0.0
    ra = 0.0
    rb = 0.0
    za = 0.0
    zb = 0.0
    sina = 0.0
    vdot = 0.0
    iskip = 0
    h = (ele.z[(ele.ip + ele.ip)] - ele.z[ele.ip])
    ss = (0.5 * h)
    va2.v = (ele.v[(3 * ele.ip)] - ele.vcat)
    vas = (va2.v * _pow(0.5, 1.333333333))
    vat = (0.5 * va2.v)
    va1 = (ele.v[(ele.ip + ele.ip)] - ele.vcat)
    if ((va2.v > 0.0) and (va1 > 0.0)):
        if (_fabs((va1 - vas)) < _fabs((va1 - vat))):
            vi = (va1 * _pow(0.5, 1.333333333))
            vi *= (1. + (param.eps0 * vi))
            t = _ddiv((3.0 * ss), _sqrt(((2.0 * param.eta) * vi)))
        else:
            vi = (0.5 * ele.vrel[(2 * ele.ip)])
            t = _ddiv((2.0 * ss), _sqrt(((2.0 * param.eta) * vi)))
        ele.jq = 1
        ray.xq = (param.sktm * t)
        ray.yq = 0.0
        ray.thq = 0.0
        ray.rq = ray.xq
        for i in range(ele.il, (1) - 1, -1):
            iskip = 0
            for k in range(1, (0) - 1, -1):
                ib = ((i + i) + k)
                for j in range(1, (2) + 1, 1):
                    ia = (ib - 1)
                    ia1 = (ia + ele.ip)
                    ib1 = (ib + ele.ip)
                    ra = (0.5 * (ele.r[ia] + ele.r[ia1]))
                    rb = (0.5 * (ele.r[ib] + ele.r[ib1]))
                    za = (0.5 * (ele.z[ia] + ele.z[ia1]))
                    zb = (0.5 * (ele.z[ib] + ele.z[ib1]))
                    if ((ray.rq >= rb) and (ray.rq <= ra)):
                        ray.zq = (zb + _ddiv(((za - zb) * (ray.rq - rb)), (ra - rb)))
                        ele.iq = i
                        iskip = 1
                        break
                if iskip:
                    break
            if iskip:
                break
        vdot = _sqrt((((2.0 * param.eta) * vi) + (param.sktm * param.sktm)))
        sina = _ddiv(param.sktm, vdot)
        ray.zdotq = (vdot * _sqrt((1.0 - (sina * sina))))
        ray.xdotq = (vdot * sina)
        ray.ydotq = 0.0
    else:
        ray.zq = (ele.z[ele.ip] + ss)
        ray.xq = 0.0
        ray.yq = 0.0
        ray.rq = 0.0
        ray.zdotq = 0.0
        ray.xdotq = 0.0
        ray.ydotq = 0.0
        ele.iq = ele.il
        ele.jq = 1
    ray.zq0 = ray.zq
    ray.rq0 = ray.rq
    ray.iexit = 0
    ray.iright = 0
    ray.ileft = 0
    ray.iouter = 0
    ele.uq0 = (-1.0)
    ele.jq0 = 1
    mag.iq = mag.il
    mag.jq = 1
    for j in range(1, (ele.jl) + 1, 1):
        ray.sigma[j] = 0.0

# ---- SOURCEV.cpp line 9583 ----
def set_initial_thermal_ray_for_lens(va):
    j = 0
    ray.xq = ray.xt0
    ray.yq = ray.yt0
    ray.zq = ray.zt0
    ray.thq = arctan2(ray.yq, ray.xq)
    ray.rq = _sqrt(((ray.xq * ray.xq) + (ray.yq * ray.yq)))
    ray.xdotq = ray.xdt0
    ray.ydotq = ray.ydt0
    ray.zdotq = ray.zdt0
    va.v = (1.0 if (((ray.xdotq * ray.xdotq) + (ray.ydotq * ray.ydotq)) + (ray.zdotq * ray.zdotq)) else 0.0)
    ele.iq = ele.iqt
    ele.jq = ele.jqt
    if param.m:
        mag.iq = mag.iqt
        mag.jq = mag.jqt
    ray.zq0 = ray.zq
    ray.rq0 = ray.rq
    ray.iexit = 0
    ray.iright = 0
    ray.ileft = 0
    ray.iouter = 0
    ele.uq0 = (-1.0)
    ele.jq0 = ele.jq
    for j in range(1, (ele.jl) + 1, 1):
        ray.sigma[j] = 0.0

# ---- SOURCEV.cpp line 9637 ----
def compute_one_trajectory_by_ps_method(veli, ren, xout, yout, xslope, yslope, itraj, kk):
    zrx = None
    zrx2 = None
    iflag = 1
    i = 0
    istep = 4
    kexit = 0
    zexit = 0.0
    if kk:
        zrx = new_double_vector(0, (((2 * iflag) * ray.nstep) + 2))
    ray.kexit[itraj] = 0
    zexit = ray.zexit
    while True:
        compute_electrostatic_and_magnetic_fields(veli, ren)
        if (ray.ihit == 1):
            break
        if ((ele.iele == 0) and (mag.imag == 0)):
            if (param.m == 0):
                if (ele.jq >= ele.jl):
                    ray.iright = 1
                if (ele.jq < 1):
                    ray.ileft = 1
                if (ele.iq <= 1):
                    ray.iouter = 1
            else:
                if ((ele.jq >= ele.jl) and (mag.jq >= mag.jl)):
                    ray.iright = 1
                if (ele.jq < 1):
                    ray.ileft = 1
                if ((ele.iq <= 1) and (mag.iq <= 1)):
                    ray.iouter = 1
            break
        compute_next_step_of_trajectory_by_ps_method(zexit, itraj)
        if kk:
            istep += 1
            if (istep > ((2 * iflag) * ray.nstep)):
                iflag += 1
                if (iflag == (2 * _idiv(iflag, 2))):
                    zrx2 = new_double_vector(0, (((2 * iflag) * ray.nstep) + 2))
                    for i in range(1, (((2 * (iflag - 1)) * ray.nstep)) + 1, 1):
                        zrx2[i] = zrx[i]
                else:
                    zrx = new_double_vector(0, (((2 * iflag) * ray.nstep) + 2))
                    for i in range(1, (((2 * (iflag - 1)) * ray.nstep)) + 1, 1):
                        zrx[i] = zrx2[i]
            if (iflag != (2 * _idiv(iflag, 2))):
                zrx[istep] = ray.zq
                istep += 1
                zrx[istep] = ray.rq
            else:
                zrx2[istep] = ray.zq
                istep += 1
                zrx2[istep] = ray.rq
        if ((ray.iexit == 1) and (kexit == 0)):
            kexit = 1
            xout.v = ray.xq
            yout.v = ray.yq
            xslope.v = _ddiv(ray.xdotq, ray.zdotq)
            yslope.v = _ddiv(ray.ydotq, ray.zdotq)
            ray.kexit[itraj] = 1
        if (ray.iouter == 1):
            break
        if (ray.iright == 1):
            break
        if (ray.ileft == 1):
            break
        if ray.iexit:
            break
        if not 1:
            break
    if kk:
        if (iflag != (2 * _idiv(iflag, 2))):
            zrx[1] = float(istep)
            zrx[2] = 0.0
            zrx[3] = ray.zrint[1]
            zrx[4] = ray.zrint[2]
        else:
            zrx2[1] = float(istep)
            zrx2[2] = 0.0
            zrx2[3] = ray.zrint[1]
            zrx2[4] = ray.zrint[2]
        ray.itstep += 1
        if (iflag != (2 * _idiv(iflag, 2))):
            direct_access_write(ray_file, ray.itstep, ray.recl, zrx, 1, istep)
        else:
            direct_access_write(ray_file, ray.itstep, ray.recl, zrx2, 1, istep)
        ray.itstep += (_idiv(istep, 2) - 1)
    if kk:
        delete_double_vector(zrx, 0)
        if (iflag > 1):
            delete_double_vector(zrx2, 0)

# ---- SOURCEV.cpp line 9777 ----
def compute_electrostatic_and_magnetic_fields(veli, ren):
    ihite = _Box(0)
    ihitm = _Box(0)
    compute_electrostatic_field_components(veli, ren, ihite)
    if (param.m == 1):
        compute_magnetic_field_components(ihitm)
    ray.ihit = (1 if (ihite.v or ihitm.v) else 0)

# ---- SOURCEV.cpp line 9798 ----
def compute_electrostatic_field_components(veli, ren, ihite):
    ichecke = 0
    imeshe = 0
    fl = _Box(0)
    nm = 0
    i1 = 0
    i2 = 0
    j1 = 0
    j2 = 0
    i = 0
    j = 0
    k = 0
    veng1 = 0.0
    veng2 = 0.0
    ichecke = check_point_inside_mesh(ele.z, ele.r, ele.ip, ele.jp, fl)
    if (ichecke != 1):
        ele.ez = 0.0
        ele.er = 0.0
        ele.ezz = 0.0
        ele.err = 0.0
        ele.ezr = 0.0
        ele.iele = 0
        if fl.v:
            ihite.v = 1
    else:
        while True:
            ele.iele = 1
            imeshe = compute_field_components(ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag, _Mem(ele, 'sl'), _Mem(ele, 'uq'), _Mem(ele, 'vq'), ele.iq, ele.jq, ele.il, 1.0)
            if imeshe:
                if (ele.iflag[(((ele.jq - 1) * ele.il) + ele.iq)] >= 10):
                    ele.jqmax = (ele.jq - 1)
                    ihite.v = 1
                    break
                if (ele.vi <= 0.0):
                    ele.jqmax = (ele.jq - 1)
                    ihite.v = 1
                    break
                if ((ele.uq >= 0.0) and (ele.uq0 <= 0.0)):
                    set_crossing_point(ren)
                if ((veli == 0.0) and (ele.jq == 1)):
                    veng1 = ((2.0 * param.eta) * ele.vi)
                    veng2 = (((ray.zdotq * ray.zdotq) + (ray.xdotq * ray.xdotq)) + (ray.ydotq * ray.ydotq))
                    if (veng2 > 0.0):
                        ray.zdotq *= _sqrt(_ddiv(veng1, veng2))
                        ray.xdotq *= _sqrt(_ddiv(veng1, veng2))
                        ray.ydotq *= _sqrt(_ddiv(veng1, veng2))
                ele.uq0 = ele.uq
                ray.zq0 = ray.zq
                ray.rq0 = ray.rq
                break
            else:
                ele.jqmax = ele.jl
                if (ele.uq >= 1.0001):
                    ele.jq += 1
                    if (ele.jq > ele.jl):
                        ele.jqmax = ele.jl
                        ele.iele = 0
                        ele.jq = ele.jl
                        break
                else:
                    if (ele.uq < (-1.0001)):
                        ele.jq -= 1
                        if (ele.jq < 1):
                            ele.jqmax = 1
                            ihite.v = 1
                            ele.jq = 1
                            break
                    else:
                        if (ele.vq > 1.0001):
                            ele.iq -= 1
                            if (ele.iq < 1):
                                ele.jqmax = (ele.jq - 1)
                                ele.iele = 0
                                ele.iq = 1
                                break
                        else:
                            if ((ele.vq < (-1.0001)) and (ele.iq < ele.il)):
                                ele.iq += 1
                if ((nm + 1) > (ele.il + ele.jl)):
                    _state = 0
                    _brk = False
                    _LB = {'label1': 1}
                    while True:
                        try:
                            if _state <= 0:
                                i1 = ((ele.iq - 2) if (ele.iq > 2) else 1)
                                i2 = ((ele.iq + 2) if (ele.iq < (ele.il - 1)) else ele.il)
                                j1 = ((ele.jq - 2) if (ele.jq > 2) else 1)
                                j2 = ((ele.jq + 2) if (ele.jq < (ele.jl - 1)) else ele.jl)
                                for i in range(i1, (i2) + 1, 1):
                                    for j in range(j1, (j2) + 1, 1):
                                        k = compute_field_components(ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag, _Mem(ele, 'sl'), _Mem(ele, 'uq'), _Mem(ele, 'vq'), i, j, ele.il, 1.0)
                                        if k:
                                            ele.iq = i
                                            ele.jq = j
                                            raise _Goto('label1')
                                for i in range(1, (ele.il) + 1, 1):
                                    for j in range(1, (ele.jl) + 1, 1):
                                        k = compute_field_components(ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag, _Mem(ele, 'sl'), _Mem(ele, 'uq'), _Mem(ele, 'vq'), i, j, ele.il, 1.0)
                                        if k:
                                            ele.iq = i
                                            ele.jq = j
                                            raise _Goto('label1')
                                error_message("The Source-element where the ray lies not found")
                                _state = 1
                            if _state <= 1:
                                _brk = True
                                break
                                _state = 2
                            break
                        except _Goto as _g:
                            _state = _LB.get(_g.name)
                            if _state is None:
                                raise
                            continue
                    if _brk:
                        break
            if not 1:
                break

# ---- SOURCEV.cpp line 9970 ----
def check_point_inside_mesh(z, r, ip, jp, fl):
    icheck = 0
    inl = 0
    inr = 0
    ino = 0
    i = 0
    ipjp = 0
    ijp1 = 0
    z1 = 0.0
    r1 = 0.0
    z2 = 0.0
    r2 = 0.0
    ipjp = (ip * jp)
    ijp1 = ((ipjp - ip) + 1)
    fl.v = 0
    if (ray.zq < ray.zleft):
        fl.v = 1
        return icheck
    else:
        for i in range(1, ip, 1):
            z1 = z[i]
            r1 = r[i]
            z2 = z[(i + 1)]
            r2 = r[(i + 1)]
            if ((((r2 - ray.rq) * (z1 - ray.zq)) - ((r1 - ray.rq) * (z2 - ray.zq))) >= 0.0):
                inl = 1
                break
        if inl:
            for i in range(ijp1, ipjp, 1):
                z1 = z[i]
                r1 = r[i]
                z2 = z[(i + 1)]
                r2 = r[(i + 1)]
                if ((((r2 - ray.rq) * (z1 - ray.zq)) - ((r1 - ray.rq) * (z2 - ray.zq))) < ((-1.e-6) * _fabs((r1 - r2)))):
                    inr = 1
                    break
        if (inl and inr):
            i = 1
            while (i < ijp1):
                z1 = z[i]
                r1 = r[i]
                z2 = z[(i + ip)]
                r2 = r[(i + ip)]
                if ((((r2 - ray.rq) * (z1 - ray.zq)) - ((r1 - ray.rq) * (z2 - ray.zq))) <= 0.0):
                    ino = 1
                    break
                i += ip
        icheck = ((inl * inr) * ino)
        return icheck

# ---- SOURCEV.cpp line 10056 ----
def compute_field_components(v, duv, amap, bmap, iflag, fflag, sl, uq, vq, iq, jq, il, coef):
    imesh = 0
    jq0 = 0
    dl1 = 0.0
    dl2 = 0.0
    u0 = _Box(0.0)
    v0 = _Box(0.0)
    vi = _Box(0.0)
    ez = _Box(0.0)
    er = _Box(0.0)
    ezz = _Box(0.0)
    err = _Box(0.0)
    ezr = _Box(0.0)
    rqabs = 0.0
    rq0 = 0.0
    h = 0.0
    r1 = 0.0
    r2 = 0.0
    u1 = _Box(0.0)
    u2 = _Box(0.0)
    v1 = _Box(0.0)
    v2 = _Box(0.0)
    ez1 = _Box(0.0)
    er1 = _Box(0.0)
    ez2 = _Box(0.0)
    er2 = _Box(0.0)
    ezz1 = _Box(0.0)
    ezz2 = _Box(0.0)
    err1 = _Box(0.0)
    err2 = _Box(0.0)
    ezr1 = _Box(0.0)
    ezr2 = _Box(0.0)
    mez1 = 0.0
    mez2 = 0.0
    mer1 = 0.0
    mer2 = 0.0
    mezz1 = 0.0
    mezz2 = 0.0
    merr1 = 0.0
    merr2 = 0.0
    mezr1 = 0.0
    mezr2 = 0.0
    r1s = 0.0
    r2s = 0.0
    r1t = 0.0
    r2t = 0.0
    r12 = 0.0
    r2s1s = 0.0
    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)
    dl1 = (2.0 * _sqrt(((map.a1 * map.a1) + (map.b1 * map.b1))))
    dl2 = (2.0 * _sqrt(((map.a2 * map.a2) + (map.b2 * map.b2))))
    sl.v = (dl1 if (dl1 < dl2) else dl2)
    transfer_z_and_r_to_u_and_v(u0, v0)
    uq.v = u0.v
    vq.v = v0.v
    if ((_fabs(u0.v) > 1.0001) or (_fabs(v0.v) > 1.0001)):
        imesh = 0
    else:
        if (fflag[(((jq - 1) * il) + iq)] == '0'):
            set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq, il)
        compute_potential_and_field(vi, ez, er, ezz, err, ezr, v, amap, bmap, duv, u0.v, v0.v, coef, iq, jq, il)
        if (coef == 1.0):
            ele.vi = vi.v
            ele.ez = ez.v
            ele.er = er.v
            ele.ezz = ezz.v
            ele.err = err.v
            ele.ezr = ezr.v
        else:
            mag.vi = vi.v
            if (mag.ksv == 1):
                mag.ez = ez.v
                mag.er = er.v
                mag.ezz = ezz.v
                mag.err = err.v
                mag.ezr = ezr.v
            else:
                rqabs = _fabs(ray.rq)
                if (iq == mag.il):
                    rq0 = ray.rq
                    h = mag.r[((((((jq + jq) - 2) * mag.ip) + iq) + iq) - 1)]
                    r1 = (0.01 * h)
                    if (rqabs < r1):
                        ray.rq = r1
                        transfer_z_and_r_to_u_and_v(u1, v1)
                        jq0 = jq
                        if (u1.v > 1.0001):
                            jq0 = (jq + 1)
                            set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                            transfer_z_and_r_to_u_and_v(u1, v1)
                            if (fflag[(((jq0 - 1) * il) + iq)] == '0'):
                                set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                        if (u1.v < (-1.0001)):
                            jq0 = (jq - 1)
                            set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                            transfer_z_and_r_to_u_and_v(u1, v1)
                            if (fflag[(((jq0 - 1) * il) + iq)] == '0'):
                                set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                        compute_potential_and_field(vi, ez1, er1, ezz1, err1, ezr1, v, amap, bmap, duv, u1.v, v1.v, coef, iq, jq0, il)
                        r2 = (2.0 * r1)
                        ray.rq = r2
                        transfer_z_and_r_to_u_and_v(u2, v2)
                        jq0 = jq
                        if (u2.v > 1.0001):
                            jq0 = (jq + 1)
                            set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                            transfer_z_and_r_to_u_and_v(u2, v2)
                            if (fflag[(((jq0 - 1) * il) + iq)] == '0'):
                                set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                        if (u2.v < (-1.0001)):
                            jq0 = (jq - 1)
                            set_mapping_coefficients_for_one_element(amap, bmap, iq, jq0, il)
                            transfer_z_and_r_to_u_and_v(u2, v2)
                            if (fflag[(((jq0 - 1) * il) + iq)] == '0'):
                                set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq0, il)
                        compute_potential_and_field(vi, ez2, er2, ezz2, err2, ezr2, v, amap, bmap, duv, u2.v, v2.v, coef, iq, jq0, il)
                        mez1 = _ddiv(er1.v, (coef * r1))
                        mer1 = _ddiv((-ez1.v), (coef * r1))
                        mez2 = _ddiv(er2.v, (coef * r2))
                        mer2 = _ddiv((-ez2.v), (coef * r2))
                        mezz1 = _ddiv(ezr1.v, (coef * r1))
                        mezz2 = _ddiv(ezr2.v, (coef * r2))
                        merr1 = _ddiv((-(ezr1.v - _ddiv(ez1.v, r1))), (coef * r1))
                        merr2 = _ddiv((-(ezr2.v - _ddiv(ez2.v, r2))), (coef * r2))
                        mezr1 = _ddiv((-ezz1.v), (coef * r1))
                        mezr2 = _ddiv((-ezz2.v), (coef * r2))
                        r1s = (r1 * r1)
                        r2s = (r2 * r2)
                        r1t = (r1 * r1s)
                        r2t = (r2 * r2s)
                        r12 = (r1 * r2)
                        r2s1s = (r2s - r1s)
                        ray.rq = rq0
                        mag.ez = (_ddiv(((mez1 * r2s) - (mez2 * r1s)), r2s1s) - _ddiv((((mez1 - mez2) * rq0) * rq0), r2s1s))
                        mag.er = _ddiv((((-((mer2 * r1t) - (mer1 * r2t))) + ((((mer2 * r1) - (mer1 * r2)) * rq0) * rq0)) * rqabs), (r12 * r2s1s))
                        mag.ezz = (_ddiv(((mezz1 * r2s) - (mezz2 * r1s)), r2s1s) - _ddiv((((mezz1 - mezz2) * rq0) * rq0), r2s1s))
                        mag.err = (_ddiv(((merr1 * r2s) - (merr2 * r1s)), r2s1s) - _ddiv((((merr1 - merr2) * rq0) * rq0), r2s1s))
                        mag.ezr = _ddiv((((-((mezr2 * r1t) - (mezr1 * r2t))) + ((((mezr2 * r1) - (mezr1 * r2)) * rq0) * rq0)) * rqabs), (r12 * r2s1s))
                    else:
                        mag.ez = _ddiv(er.v, (coef * rqabs))
                        mag.er = _ddiv((-ez.v), (coef * rqabs))
                        mag.ezz = _ddiv(ezr.v, (coef * rqabs))
                        mag.err = _ddiv((-(ezr.v - _ddiv(ez.v, rqabs))), (coef * rqabs))
                        mag.ezr = _ddiv((-ezz.v), (coef * rqabs))
                else:
                    mag.ez = _ddiv(er.v, (coef * rqabs))
                    mag.er = _ddiv((-ez.v), (coef * rqabs))
                    mag.ezz = _ddiv(ezr.v, (coef * rqabs))
                    mag.err = _ddiv((-(ezr.v - _ddiv(ez.v, rqabs))), (coef * rqabs))
                    mag.ezr = _ddiv((-ezz.v), (coef * rqabs))
        imesh = 1
    return imesh

# ---- SOURCEV.cpp line 10245 ----
def transfer_z_and_r_to_u_and_v(uq, vq):
    za0 = 0.0
    rb0 = 0.0
    c0 = 0.0
    z = 0.0
    r = 0.0
    u0 = 0.0
    v0 = 0.0
    u = 0.0
    v = 0.0
    dz = 0.0
    dr = 0.0
    fz = 0.0
    fr = 0.0
    gz = 0.0
    gr = 0.0
    cj = 0.0
    n = 0
    za0 = (ray.zq - map.a0)
    rb0 = (ray.rq - map.b0)
    c0 = ((map.a1 * map.b2) - (map.a2 * map.b1))
    u0 = _ddiv(((map.b2 * za0) - (map.a2 * rb0)), c0)
    v0 = _ddiv(((map.a1 * rb0) - (map.b1 * za0)), c0)
    n = 0
    while True:
        z = ((map.a0 + (((map.a1 + (map.a3 * v0)) + ((map.a4 + (map.a6 * v0)) * u0)) * u0)) + ((map.a2 + ((map.a5 + ((map.a7 + (map.a8 * u0)) * u0)) * v0)) * v0))
        r = ((map.b0 + (((map.b1 + (map.b3 * v0)) + ((map.b4 + (map.b6 * v0)) * u0)) * u0)) + ((map.b2 + ((map.b5 + ((map.b7 + (map.b8 * u0)) * u0)) * v0)) * v0))
        dz = (z - ray.zq)
        dr = (r - ray.rq)
        fz = ((map.b2 + ((map.b3 + (map.b6 * u0)) * u0)) + ((2. * (map.b5 + ((map.b7 + (map.b8 * u0)) * u0))) * v0))
        fr = ((map.a2 + ((map.a3 + (map.a6 * u0)) * u0)) + ((2. * (map.a5 + ((map.a7 + (map.a8 * u0)) * u0))) * v0))
        gz = ((map.b1 + ((map.b3 + (map.b7 * v0)) * v0)) + ((2. * (map.b4 + ((map.b6 + (map.b8 * v0)) * v0))) * u0))
        gr = ((map.a1 + ((map.a3 + (map.a7 * v0)) * v0)) + ((2. * (map.a4 + ((map.a6 + (map.a8 * v0)) * v0))) * u0))
        cj = ((fz * gr) - (fr * gz))
        if (cj == 0.0):
            break
        fz = _ddiv(fz, cj)
        fr = _ddiv((-fr), cj)
        gz = _ddiv((-gz), cj)
        gr = _ddiv(gr, cj)
        u = (u0 - ((fz * dz) + (fr * dr)))
        v = (v0 - ((gz * dz) + (gr * dr)))
        if ((_fabs((u - u0)) < 1.e-5) and (_fabs((v - v0)) < 1.e-5)):
            break
        if ((n + 1) > 500):
            break
        u0 = u
        v0 = v
        if not 1:
            break
    uq.v = u
    vq.v = v

# ---- SOURCEV.cpp line 10311 ----
def set_potential_derivatives_to_u_v(duv, v, amap, bmap, iflag, fflag, iq, jq, il):
    ip = 0
    k = 0
    l = 0
    m = 0
    kk = 0
    lo0 = 0
    lo1 = 0
    lo2 = 0
    lo3 = 0
    lo4 = 0
    uvc = _new_double_array(9)
    uvv = _new_double_array(9)
    uvm = _new_double_array(5)
    ip = ((il + il) + 1)
    k = (((jq - 1) * il) + iq)
    kk = (((((2 * (jq - 1)) * ip) + iq) + iq) - 1)
    l = (16 * (k - 1))
    fflag[k] = '1'
    if (iflag[k] < 10):
        lo0 = (1 if (iq == il) else 0)
        lo1 = (1 if (((iflag[k] == 1) or (iflag[k] == 4)) or (iflag[k] == 7)) else 0)
        lo2 = (1 if (((iflag[k] == 2) or (iflag[k] == 5)) or (iflag[k] == 8)) else 0)
        lo3 = (1 if (((iflag[k] == 3) or (iflag[k] == 4)) or (iflag[k] == 5)) else 0)
        lo4 = (1 if (((iflag[k] == 6) or (iflag[k] == 7)) or (iflag[k] == 8)) else 0)
        compute_cross_term_derivatives(uvc, v, kk, il)
        compute_derivatives_at_vertices(uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4)
        compute_derivatives_at_middle_nodes(uvm, uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4)
        for m in range(1, (8) + 1, 1):
            duv[(l + m)] = uvv[m]
        for m in range(1, (4) + 1, 1):
            duv[((l + m) + 8)] = uvm[m]
        for m in range(1, (4) + 1, 1):
            duv[((l + m) + 12)] = uvc[m]

# ---- SOURCEV.cpp line 10373 ----
def compute_cross_term_derivatives(uvc, v, k, il):
    m = 0
    n = 0
    ip = 0
    v1 = 0.0
    v2 = 0.0
    v3 = 0.0
    v4 = 0.0
    v5 = 0.0
    v6 = 0.0
    v7 = 0.0
    v8 = 0.0
    v9 = 0.0
    ip = ((il + il) + 1)
    m = (k + ip)
    n = (m + ip)
    v1 = v[k]
    v2 = v[(k + 1)]
    v3 = v[(k + 2)]
    v4 = v[m]
    v5 = v[(m + 1)]
    v6 = v[(m + 2)]
    v7 = v[n]
    v8 = v[(n + 1)]
    v9 = v[(n + 2)]
    uvc[1] = ((((((((((-2.25) * v1) + (3.0 * v2)) - (0.75 * v3)) + (3.0 * v4)) - (4.0 * v5)) + v6) - (0.75 * v7)) + v8) - (0.25 * v9))
    uvc[2] = (((((((((0.75 * v1) - (3.0 * v2)) + (2.25 * v3)) - v4) + (4.0 * v5)) - (3.0 * v6)) + (0.25 * v7)) - v8) + (0.75 * v9))
    uvc[3] = (((((((((0.75 * v1) - v2) + (0.25 * v3)) - (3.0 * v4)) + (4.0 * v5)) - v6) + (2.25 * v7)) - (3.0 * v8)) + (0.75 * v9))
    uvc[4] = ((((((((((-0.25) * v1) + v2) - (0.75 * v3)) + v4) - (4.0 * v5)) + (3.0 * v6)) - (0.75 * v7)) + (3.0 * v8)) - (2.25 * v9))
    uvc[5] = ((((0.75 * (v3 - v1)) - v6) + v4) + (0.25 * (v9 - v7)))
    uvc[6] = (((((-0.25) * (v3 - v9)) + v2) - v8) - (0.75 * (v1 - v7)))
    uvc[7] = (((((-0.25) * (v3 - v1)) + v6) - v4) - (0.75 * (v9 - v7)))
    uvc[8] = ((((0.75 * (v3 - v9)) - v2) + v8) + (0.25 * (v1 - v7)))

# ---- SOURCEV.cpp line 10423 ----
def compute_derivatives_at_vertices(uvv, uvc, v, amap, bmap, k, iq, jq, il, lo0, lo1, lo2, lo3, lo4):
    l = 0
    m = 0
    n = 0
    ip = 0
    s = _new_double_array(65)
    a = _new_double_array(26)
    ai1 = _new_double_array(26)
    ai2 = _new_double_array(26)
    ai3 = _new_double_array(26)
    ai4 = _new_double_array(26)
    p = _new_double_array(26)
    t1b = 0.0
    t2b = 0.0
    t1d = 0.0
    t2d = 0.0
    t1 = 0.0
    t2 = 0.0
    t3 = 0.0
    pai0 = 0.0
    v1 = 0.0
    v2 = 0.0
    v3 = 0.0
    v4 = 0.0
    v6 = 0.0
    v7 = 0.0
    v8 = 0.0
    v9 = 0.0
    for l in range(1, (64) + 1, 1):
        s[l] = 0.0
    t1b = 0.0
    t2b = 0.0
    t1d = 0.0
    t2d = 0.0
    ip = ((il + il) + 1)
    m = (k + ip)
    n = (m + ip)
    v1 = v[k]
    v2 = v[(k + 1)]
    v3 = v[(k + 2)]
    v4 = v[m]
    v6 = v[(m + 2)]
    v7 = v[n]
    v8 = v[(n + 1)]
    v9 = v[(n + 2)]
    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)
    set_derivatives_of_z_r_to_u_v(a, (-1.0), 1.0)
    set_elements_of_inverse_array(ai1, a)
    set_derivatives_of_z_r_to_u_v(a, (-1.0), (-1.0))
    set_elements_of_inverse_array(ai2, a)
    set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
    set_elements_of_inverse_array(ai3, a)
    set_derivatives_of_z_r_to_u_v(a, 1.0, (-1.0))
    set_elements_of_inverse_array(ai4, a)
    if lo1:
        if lo2:
            s[1] = 1.0
            uvv[1] = (0.5 * (v7 - v1))
            s[19] = 1.0
            uvv[3] = (0.5 * (v9 - v3))
        else:
            s[1] = 1.0
            s[5] = (-1.0)
            uvv[1] = ((-2.0) * (((v1 - v4) - v4) + v7))
            s[19] = 1.0
            s[23] = (-1.0)
            uvv[3] = ((-2.0) * (((v3 - v6) - v6) + v9))
    else:
        m = (k - ip)
        n = (m - ip)
        set_mapping_coefficients_for_one_element(amap, bmap, iq, (jq - 1), il)
        set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
        multiply_matrices_a_and_ai(a, ai1, p)
        t1 = ((((-5.5) * v1) + (8.0 * v4)) - (2.5 * v7))
        t2 = ((((-2.5) * v3) + (8.0 * v2)) - (5.5 * v1))
        t3 = ((((-0.5) * v[n]) + (4.0 * v[m])) - (3.5 * v[k]))
        s[1] = (((3.0 * p[1]) - p[3]) + (4.0 * p[13]))
        s[2] = (((3.0 * p[6]) - p[8]) - (4.0 * p[18]))
        s[4] = p[18]
        s[5] = (-p[13])
        uvv[1] = ((((p[23] * uvc[1]) + (p[13] * t1)) + (p[18] * t2)) - t3)
        set_derivatives_of_z_r_to_u_v(a, 1.0, (-1.0))
        multiply_matrices_a_and_ai(a, ai2, p)
        t1 = ((((-5.5) * v3) + (8.0 * v6)) - (2.5 * v9))
        t2 = ((((-5.5) * v3) + (8.0 * v2)) - (2.5 * v1))
        t3 = ((((-0.5) * v[(n + 2)]) + (4. * v[(m + 2)])) - (3.5 * v[(k + 2)]))
        if lo0:
            pai0 = _ddiv(p[23], ai2[25])
            s[18] = ((-p[18]) + (pai0 * ai2[20]))
            s[19] = ((((3.0 * p[1]) - p[3]) + (4.0 * p[13])) + (pai0 * (ai2[5] - (4.0 * ai2[15]))))
            s[20] = ((((3.0 * p[6]) - p[8]) + (4.0 * p[18])) + (pai0 * (ai2[10] - (4.0 * ai2[20]))))
            s[23] = ((-p[13]) + (pai0 * ai2[15]))
            uvv[3] = ((((p[13] - (pai0 * ai2[15])) * t1) + (p[18] - (pai0 * ai2[20]))) - t3)
            t1b = t1
            t2b = t2
        else:
            s[18] = (-p[18])
            s[19] = (((3.0 * p[1]) - p[3]) + (4.0 * p[13]))
            s[20] = (((3.0 * p[6]) - p[8]) + (4.0 * p[18]))
            s[23] = (-p[13])
            uvv[3] = ((((p[23] * uvc[2]) + (p[13] * t1)) + (p[18] * t2)) - t3)
    if lo2:
        if lo1:
            s[37] = 1.0
            uvv[5] = (0.5 * (v7 - v1))
            s[55] = 1.0
            uvv[7] = (0.5 * (v9 - v3))
        else:
            s[33] = (-1.0)
            s[37] = 1.0
            uvv[5] = (2.0 * (((v1 - v4) - v4) + v7))
            s[51] = (-1.0)
            s[55] = 1.0
            uvv[7] = (2.0 * (((v3 - v6) - v6) + v9))
    else:
        l = ((k + ip) + ip)
        m = (l + ip)
        n = (m + ip)
        set_mapping_coefficients_for_one_element(amap, bmap, iq, (jq + 1), il)
        set_derivatives_of_z_r_to_u_v(a, (-1.0), 1.0)
        multiply_matrices_a_and_ai(a, ai3, p)
        t1 = ((((-2.5) * v1) + (8.0 * v4)) - (5.5 * v7))
        t2 = ((((-2.5) * v9) + (8.0 * v8)) - (5.5 * v7))
        t3 = ((((-3.5) * v[l]) + (4.0 * v[m])) - (0.5 * v[n]))
        s[33] = p[13]
        s[37] = (-(((3.0 * p[1]) + p[3]) + (4.0 * p[13])))
        s[38] = (-(((3.0 * p[6]) + p[8]) + (4.0 * p[18])))
        s[40] = p[18]
        uvv[5] = ((((p[23] * uvc[3]) + (p[13] * t1)) + (p[18] * t2)) - t3)
        set_derivatives_of_z_r_to_u_v(a, (-1.0), (-1.0))
        multiply_matrices_a_and_ai(a, ai4, p)
        t1 = ((((-2.5) * v3) + (8.0 * v6)) - (5.5 * v9))
        t2 = ((((-5.5) * v9) + (8.0 * v8)) - (2.5 * v7))
        t3 = ((((-3.5) * v[(l + 2)]) + (4.0 * v[(m + 2)])) - (0.5 * v[(n + 2)]))
        if lo0:
            pai0 = _ddiv(p[23], ai4[25])
            s[51] = (p[13] - (pai0 * ai4[15]))
            s[54] = ((-p[18]) + (pai0 * ai4[20]))
            s[55] = (((((-3.) * p[1]) - p[3]) - (4.0 * p[13])) + (pai0 * (ai4[5] + (4.0 * ai4[15]))))
            s[56] = (((((-3.) * p[6]) - p[8]) + (4.0 * p[18])) + (pai0 * (ai4[10] - (4.0 * ai4[20]))))
            uvv[7] = ((((p[13] + (pai0 * ai4[15])) * t1) + ((p[18] - (pai0 * ai4[20])) * t2)) - t3)
            t1d = t1
            t2d = t2
        else:
            s[51] = p[13]
            s[54] = (-p[18])
            s[55] = (-(((3.0 * p[1]) + p[3]) + (4.0 * p[13])))
            s[56] = (-(((3.0 * p[6]) + p[8]) - (4.0 * p[18])))
            uvv[7] = ((((p[23] * uvc[4]) + (p[13] * t1)) + (p[18] * t2)) - t3)
    if lo3:
        if lo4:
            s[10] = 1.0
            uvv[2] = (0.5 * (v1 - v3))
            s[46] = 1.0
            uvv[6] = (0.5 * (v7 - v9))
        else:
            s[10] = 1.0
            s[12] = (-1.0)
            uvv[2] = (2.0 * (((v1 - v2) - v2) + v3))
            s[46] = 1.0
            s[48] = (-1.0)
            uvv[6] = (2.0 * (((v7 - v8) - v8) + v9))
    else:
        n = ((k + ip) + ip)
        set_mapping_coefficients_for_one_element(amap, bmap, (iq - 1), jq, il)
        set_derivatives_of_z_r_to_u_v(a, (-1.0), (-1.0))
        multiply_matrices_a_and_ai(a, ai1, p)
        t1 = ((((-5.5) * v1) + (8.0 * v4)) - (2.5 * v7))
        t2 = ((((-2.5) * v3) + (8.0 * v2)) - (5.5 * v1))
        t3 = ((((-3.5) * v[k]) + (4.0 * v[(k - 1)])) - (0.5 * v[(k - 2)]))
        s[9] = (-(((3.0 * p[2]) + p[4]) - (4.0 * p[14])))
        s[10] = (-(((3.0 * p[7]) + p[9]) + (4.0 * p[19])))
        s[12] = p[19]
        s[13] = (-p[14])
        uvv[2] = ((((p[24] * uvc[1]) + (p[14] * t1)) + (p[19] * t2)) - t3)
        set_derivatives_of_z_r_to_u_v(a, 1.0, (-1.0))
        multiply_matrices_a_and_ai(a, ai3, p)
        t1 = ((((-2.5) * v1) + (8.0 * v4)) - (5.5 * v7))
        t2 = ((((-2.5) * v9) + (8.0 * v8)) - (5.5 * v7))
        t3 = ((((-3.5) * v[n]) + (4.0 * v[(n - 1)])) - (0.5 * v[(n - 2)]))
        s[41] = p[14]
        s[45] = (-(((3.0 * p[2]) + p[4]) + (4.0 * p[14])))
        s[46] = (-(((3.0 * p[7]) + p[9]) + (4.0 * p[19])))
        s[48] = p[19]
        uvv[6] = ((((p[24] * uvc[3]) + (p[14] * t1)) + (p[19] * t2)) - t3)
    if lo4:
        if lo3:
            s[28] = 1.0
            uvv[4] = (0.5 * (v1 - v3))
            s[64] = 1.0
            uvv[8] = (0.5 * (v7 - v9))
        else:
            s[26] = (-1.0)
            s[28] = 1.0
            uvv[4] = ((-2.0) * (((v1 - v2) - v2) + v3))
            s[62] = (-1.0)
            s[64] = 1.0
            uvv[8] = ((-2.0) * (((v7 - v8) - v8) + v9))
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
            n = ((k + ip) + ip)
            set_mapping_coefficients_for_one_element(amap, bmap, (iq + 1), jq, il)
            set_derivatives_of_z_r_to_u_v(a, (-1.0), 1.0)
            multiply_matrices_a_and_ai(a, ai2, p)
            t1 = ((((-5.5) * v3) + (8.0 * v6)) - (2.5 * v9))
            t2 = ((((-5.5) * v3) + (8.0 * v2)) - (2.5 * v1))
            t3 = ((((-0.5) * v[(k + 4)]) + (4.0 * v[(k + 3)])) - (3.5 * v[(k + 2)]))
            s[26] = (-p[19])
            s[27] = (((3.0 * p[2]) - p[4]) + (4.0 * p[14]))
            s[28] = (((3.0 * p[7]) - p[9]) + (4.0 * p[19]))
            s[31] = (-p[14])
            uvv[4] = ((((p[24] * uvc[2]) + (p[14] * t1)) + (p[19] * t2)) - t3)
            set_derivatives_of_z_r_to_u_v(a, 1.0, 1.0)
            multiply_matrices_a_and_ai(a, ai4, p)
            t1 = ((((-2.5) * v3) + (8.0 * v6)) - (5.5 * v9))
            t2 = ((((-5.5) * v9) + (8.0 * v8)) - (2.5 * v7))
            t3 = ((((-0.5) * v[(n + 4)]) + (4.0 * v[(n + 3)])) - (3.5 * v[(n + 2)]))
            s[59] = p[14]
            s[62] = (-p[19])
            s[63] = (((3.0 * p[2]) - p[4]) - (4.0 * p[14]))
            s[64] = (((3.0 * p[7]) - p[9]) + (4.0 * p[19]))
            uvv[8] = ((((p[24] * uvc[4]) + (p[14] * t1)) + (p[19] * t2)) - t3)
    solve_full_matrix_equation(s, uvv, 8)
    if lo0:
        uvc[2] = _ddiv((-((((ai2[5] * uvv[3]) + (ai2[10] * uvv[4])) + (ai2[15] * ((t1b - (4.0 * uvv[3])) + uvv[7]))) + (ai2[20] * ((t2b - (4.0 * uvv[4])) + uvv[2])))), ai2[25])
        uvc[4] = _ddiv((-((((ai4[5] * uvv[7]) + (ai4[10] * uvv[8])) + (ai4[15] * ((t1d - uvv[3]) + (4.0 * uvv[7])))) + (ai4[20] * ((t2d - (4.0 * uvv[8])) + uvv[6])))), ai4[25])

# ---- SOURCEV.cpp line 10761 ----
def set_derivatives_of_z_r_to_u_v(a, u, v):
    zu = 0.0
    zv = 0.0
    zuu = 0.0
    zvv = 0.0
    zuv = 0.0
    ru = 0.0
    rv = 0.0
    ruu = 0.0
    rvv = 0.0
    ruv = 0.0
    zu = ((((map.a1 + (map.a3 * v)) + ((2.0 * map.a4) * u)) + ((map.a7 * v) * v)) + (((2.0 * (map.a6 + (map.a8 * v))) * u) * v))
    zv = ((((map.a2 + (map.a3 * u)) + ((2.0 * map.a5) * v)) + ((map.a6 * u) * u)) + (((2.0 * (map.a7 + (map.a8 * u))) * u) * v))
    ru = ((((map.b1 + (map.b3 * v)) + ((2.0 * map.b4) * u)) + ((map.b7 * v) * v)) + (((2.0 * (map.b6 + (map.b8 * v))) * u) * v))
    rv = ((((map.b2 + (map.b3 * u)) + ((2.0 * map.b5) * v)) + ((map.b6 * u) * u)) + (((2.0 * (map.b7 + (map.b8 * u))) * u) * v))
    zuu = (2.0 * (map.a4 + ((map.a6 + (map.a8 * v)) * v)))
    zvv = (2.0 * (map.a5 + ((map.a7 + (map.a8 * u)) * u)))
    zuv = (map.a3 + (2.0 * (((map.a6 * u) + (map.a7 * v)) + (((2.0 * map.a8) * u) * v))))
    ruu = (2.0 * (map.b4 + ((map.b6 + (map.b8 * v)) * v)))
    rvv = (2.0 * (map.b5 + ((map.b7 + (map.b8 * u)) * u)))
    ruv = (map.b3 + (2.0 * (((map.b6 * u) + (map.b7 * v)) + (((2.0 * map.b8) * u) * v))))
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
    a[13] = (zu * zu)
    a[14] = (zv * zv)
    a[15] = (zu * zv)
    a[16] = 0.0
    a[17] = 0.0
    a[18] = (ru * ru)
    a[19] = (rv * rv)
    a[20] = (ru * rv)
    a[21] = 0.0
    a[22] = 0.0
    a[23] = ((2.0 * zu) * ru)
    a[24] = ((2.0 * zv) * rv)
    a[25] = ((zu * rv) + (zv * ru))

# ---- SOURCEV.cpp line 10824 ----
def set_elements_of_inverse_array(ai, a):
    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c02 = 0.0
    uz = 0.0
    vz = 0.0
    ur = 0.0
    vr = 0.0
    uzz = 0.0
    vzz = 0.0
    urr = 0.0
    vrr = 0.0
    uzr = 0.0
    vzr = 0.0
    c0 = ((a[1] * a[7]) - (a[2] * a[6]))
    c1 = ((((a[3] * a[7]) + (a[1] * a[10])) - (a[5] * a[6])) - (a[2] * a[8]))
    c2 = ((((a[5] * a[7]) + (a[1] * a[9])) - (a[4] * a[6])) - (a[2] * a[10]))
    c02 = (c0 * c0)
    uz = _ddiv(a[7], c0)
    vz = _ddiv((-a[6]), c0)
    ur = _ddiv((-a[2]), c0)
    vr = _ddiv(a[1], c0)
    uzz = ((_ddiv(((a[10] * c0) - (a[7] * c1)), c02) * uz) + (_ddiv(((a[9] * c0) - (a[7] * c2)), c02) * vz))
    vzz = ((_ddiv((-((a[8] * c0) - (a[6] * c1))), c02) * uz) - (_ddiv(((a[10] * c0) - (a[6] * c2)), c02) * vz))
    urr = ((_ddiv((-((a[5] * c0) - (a[2] * c1))), c02) * ur) - (_ddiv(((a[4] * c0) - (a[2] * c2)), c02) * vr))
    vrr = ((_ddiv(((a[3] * c0) - (a[1] * c1)), c02) * ur) + (_ddiv(((a[5] * c0) - (a[1] * c2)), c02) * vr))
    uzr = ((_ddiv(((a[10] * c0) - (a[7] * c1)), c02) * ur) + (_ddiv(((a[9] * c0) - (a[7] * c2)), c02) * vr))
    vzr = ((_ddiv((-((a[8] * c0) - (a[6] * c1))), c02) * ur) - (_ddiv(((a[10] * c0) - (a[6] * c2)), c02) * vr))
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
    ai[13] = (uz * uz)
    ai[14] = (ur * ur)
    ai[15] = (uz * ur)
    ai[16] = 0.0
    ai[17] = 0.0
    ai[18] = (vz * vz)
    ai[19] = (vr * vr)
    ai[20] = (vz * vr)
    ai[21] = 0.0
    ai[22] = 0.0
    ai[23] = ((2.0 * uz) * vz)
    ai[24] = ((2.0 * ur) * vr)
    ai[25] = ((uz * vr) + (ur * vz))

# ---- SOURCEV.cpp line 10890 ----
def multiply_matrices_a_and_ai(a, ai, p):
    i = 0
    j = 0
    k = 0
    l = 0
    m = 0
    n = 0
    sum = 0.0
    for i in range(1, (5) + 1, 1):
        for j in range(1, (5) + 1, 1):
            sum = 0.0
            for k in range(1, (5) + 1, 1):
                l = (((k - 1) * 5) + i)
                m = (((j - 1) * 5) + k)
                sum += (a[l] * ai[m])
            n = (((j - 1) * 5) + i)
            p[n] = sum

# ---- SOURCEV.cpp line 10922 ----
def solve_full_matrix_equation(a, b, ll):
    l0 = 0
    l2 = 0
    ia = 0
    i1 = 0
    i2 = 0
    la = 0
    lb = 0
    lc = 0
    ma = 0
    i = 0
    k = 0
    l = 0
    n = 0
    x = 0.0
    y = 0.0
    l0 = (ll - 1)
    l2 = (ll * ll)
    ia = (-ll)
    for l in range(1, (l0) + 1, 1):
        ia += ll
        i1 = (ia + l)
        i2 = (ia + ll)
        x = a[i1]
        if (x == 0.0):
            error_message("diagonal element of matrix is zero ")
        for i in range(i1, (i2) + 1, 1):
            a[i] = _ddiv(a[i], x)
        b[l] = _ddiv(b[l], x)
        la = (l + 1)
        ma = ((l - 1) * ll)
        for k in range(la, (ll) + 1, 1):
            ma += ll
            y = a[(ma + l)]
            for n in range(l, (ll) + 1, 1):
                a[(n + ma)] -= (y * a[(ia + n)])
            b[k] = (b[k] - (y * b[l]))
    b[ll] = _ddiv(b[ll], a[l2])
    la = ll
    for l in range(1, (l0) + 1, 1):
        la -= 1
        lb = (la * ll)
        lc = ((lb - l) + 1)
        x = b[la]
        i = la
        for k in range(lc, (lb) + 1, 1):
            x -= (a[k] * b[(i + 1)])
        b[la] = x

# ---- SOURCEV.cpp line 10988 ----
def compute_derivatives_at_middle_nodes(uvm, uvv, uvc, v, amap, bmap, k, iq, jq, il, lo0, lo1, lo2, lo3, lo4):
    m = 0
    n = 0
    l = 0
    ip = 0
    a = _new_double_array(26)
    ai1 = _new_double_array(26)
    ai2 = _new_double_array(26)
    ai3 = _new_double_array(26)
    ai4 = _new_double_array(26)
    p = _new_double_array(26)
    v1 = 0.0
    v2 = 0.0
    v3 = 0.0
    v4 = 0.0
    v5 = 0.0
    v6 = 0.0
    v7 = 0.0
    v8 = 0.0
    v9 = 0.0
    a1 = 0.0
    b1 = 0.0
    c1 = 0.0
    a2 = 0.0
    b2 = 0.0
    c2 = 0.0
    vvl = 0.0
    vvr = 0.0
    vuu = 0.0
    vud = 0.0
    t = 0.0
    ip = ((il + il) + 1)
    m = (k + ip)
    n = (m + ip)
    v1 = v[k]
    v2 = v[(k + 1)]
    v3 = v[(k + 2)]
    v4 = v[m]
    v5 = v[(m + 1)]
    v6 = v[(m + 2)]
    v7 = v[n]
    v8 = v[(n + 1)]
    v9 = v[(n + 2)]
    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)
    set_derivatives_of_z_r_to_u_v(a, (-1.0), 0.0)
    set_elements_of_inverse_array(ai1, a)
    set_derivatives_of_z_r_to_u_v(a, 0.0, 1.0)
    set_elements_of_inverse_array(ai2, a)
    set_derivatives_of_z_r_to_u_v(a, 1.0, 0.0)
    set_elements_of_inverse_array(ai3, a)
    set_derivatives_of_z_r_to_u_v(a, 0.0, (-1.0))
    set_elements_of_inverse_array(ai4, a)
    if lo1:
        a1 = 1.0
        b1 = (-1.0)
        c1 = ((-2.0) * (((v2 - v5) - v5) + v8))
    else:
        m = (k - ip)
        n = (m - ip)
        vvl = ((0.75 * (v1 - v3)) - (0.25 * (uvv[2] + uvv[4])))
        set_mapping_coefficients_for_one_element(amap, bmap, iq, (jq - 1), il)
        set_derivatives_of_z_r_to_u_v(a, 1.0, 0.0)
        multiply_matrices_a_and_ai(a, ai1, p)
        a1 = (((3.0 * p[1]) - p[3]) + (4.0 * p[13]))
        b1 = (-p[13])
        c1 = ((((((((p[8] - (3.0 * p[6])) * vvl) - (p[13] * (((5.5 * v2) - (8.0 * v5)) + (2.5 * v8)))) + ((2.0 * p[18]) * ((((v3 - v2) - v2) + v1) + (0.25 * (uvv[4] - uvv[2]))))) + (p[23] * uvc[5])) + (0.5 * v[(n + 1)])) - (4. * v[(m + 1)])) + (3.5 * v[(k + 1)]))
    if lo2:
        a2 = (-1.0)
        b2 = 1.0
        c2 = (2.0 * (((v2 - v5) - v5) + v8))
    else:
        l = ((k + ip) + ip)
        m = (l + ip)
        n = (m + ip)
        vvr = ((0.75 * (v7 - v9)) - (0.25 * (uvv[6] + uvv[8])))
        set_mapping_coefficients_for_one_element(amap, bmap, iq, (jq + 1), il)
        set_derivatives_of_z_r_to_u_v(a, (-1.0), 0.0)
        multiply_matrices_a_and_ai(a, ai3, p)
        a2 = p[13]
        b2 = (-(((3.0 * p[1]) + p[3]) + (4. * p[13])))
        c2 = ((((((((p[8] + (3.0 * p[6])) * vvr) - (p[13] * (((2.5 * v2) - (8.0 * v5)) + (5.5 * v8)))) + ((2.0 * p[18]) * ((((v9 - v8) - v8) + v7) + (0.25 * (uvv[8] - uvv[6]))))) + (p[23] * uvc[7])) + (3.5 * v[(l + 1)])) - (4.0 * v[(m + 1)])) + (0.5 * v[(n + 1)]))
    if (lo1 and lo2):
        uvm[1] = (0.5 * (v8 - v2))
        uvm[3] = uvm[1]
    else:
        t = ((a2 * b1) - (a1 * b2))
        uvm[1] = _ddiv(((c2 * b1) - (c1 * b2)), t)
        uvm[3] = _ddiv((-((c2 * a1) - (c1 * a2))), t)
    if lo3:
        a1 = 1.0
        b1 = (-1.0)
        c1 = (2.0 * (((v4 - v5) - v5) + v6))
    else:
        m = (k + ip)
        vuu = ((0.75 * (v7 - v1)) - (0.25 * (uvv[1] + uvv[5])))
        set_mapping_coefficients_for_one_element(amap, bmap, (iq - 1), jq, il)
        set_derivatives_of_z_r_to_u_v(a, 0.0, (-1.0))
        multiply_matrices_a_and_ai(a, ai2, p)
        a1 = (-(((3.0 * p[7]) + p[9]) + (4.0 * p[19])))
        b1 = p[19]
        c1 = ((((((((p[4] + (3. * p[2])) * vuu) + ((2.0 * p[14]) * ((((v1 - v4) - v4) + v7) + (0.25 * (uvv[1] - uvv[5]))))) - (p[19] * (((2.5 * v6) - (8. * v5)) + (5.5 * v4)))) + (p[24] * uvc[6])) + (3.5 * v[m])) - (4. * v[(m - 1)])) + (0.5 * v[(m - 2)]))
    if lo4:
        a2 = (-1.0)
        b2 = 1.0
        c2 = ((-2.0) * (((v4 - v5) - v5) + v6))
    else:
        m = (k + ip)
        if lo0:
            a2 = 0.0
            b2 = ai4[7]
            c2 = ((-ai4[2]) * (((((-0.75) * v3) + (0.75 * v9)) - (0.25 * uvv[3])) - (0.25 * uvv[7])))
        else:
            vud = ((0.75 * (v9 - v3)) - (0.25 * (uvv[3] + uvv[7])))
            set_mapping_coefficients_for_one_element(amap, bmap, (iq + 1), jq, il)
            set_derivatives_of_z_r_to_u_v(a, 0.0, 1.0)
            multiply_matrices_a_and_ai(a, ai4, p)
            a2 = (-p[19])
            b2 = (((3.0 * p[7]) - p[9]) + (4.0 * p[19]))
            c2 = ((((((((p[4] - (3.0 * p[2])) * vud) + ((2.0 * p[14]) * ((((v3 - v6) - v6) + v9) + (0.25 * (uvv[3] - uvv[7]))))) - (p[19] * (((5.5 * v6) - (8. * v5)) + (2.5 * v4)))) + (p[24] * uvc[8])) + (3.5 * v[(m + 2)])) - (4.0 * v[(m + 3)])) + (0.5 * v[(m + 4)]))
    if (lo3 and lo4):
        uvm[2] = (0.5 * (v4 - v6))
        uvm[4] = uvm[2]
    else:
        t = ((a2 * b1) - (a1 * b2))
        uvm[2] = _ddiv(((c2 * b1) - (c1 * b2)), t)
        uvm[4] = _ddiv((-((c2 * a1) - (c1 * a2))), t)

# ---- SOURCEV.cpp line 11176 ----
def compute_potential_and_field(vi, ez, er, ezz, err, ezr, v, amap, bmap, duv, uq, vq, coef, iq, jq, il):
    ii = 0
    jj = 0
    ip = 0
    k = 0
    k1 = 0
    k2 = 0
    l = 0
    ceta = 0.0
    vux = 0.0
    vvx = 0.0
    vuux = 0.0
    vvvx = 0.0
    vuvx = 0.0
    vx = _new_double_array(26)
    a = _new_double_array(26)
    ai = _new_double_array(26)
    anu = _new_double_array(6)
    anv = _new_double_array(6)
    anu1 = _new_double_array(6)
    anv1 = _new_double_array(6)
    anu2 = _new_double_array(6)
    anv2 = _new_double_array(6)
    ceta = (coef * param.eta)
    ii = ((iq + iq) - 1)
    jj = ((jq + jq) - 2)
    ip = ((il + il) + 1)
    k = ((jj * ip) + ii)
    k1 = (k + ip)
    k2 = (k1 + ip)
    l = (16 * ((((jq - 1) * il) + iq) - 1))
    vx[1] = v[(k + 2)]
    vx[2] = v[(k + 1)]
    vx[3] = v[k]
    vx[4] = duv[(l + 4)]
    vx[5] = duv[(l + 2)]
    vx[6] = v[(k1 + 2)]
    vx[7] = v[(k1 + 1)]
    vx[8] = v[k1]
    vx[9] = duv[(l + 12)]
    vx[10] = duv[(l + 10)]
    vx[11] = v[(k2 + 2)]
    vx[12] = v[(k2 + 1)]
    vx[13] = v[k2]
    vx[14] = duv[(l + 8)]
    vx[15] = duv[(l + 6)]
    vx[16] = duv[(l + 3)]
    vx[17] = duv[(l + 9)]
    vx[18] = duv[(l + 1)]
    vx[19] = duv[(l + 14)]
    vx[20] = duv[(l + 13)]
    vx[21] = duv[(l + 7)]
    vx[22] = duv[(l + 11)]
    vx[23] = duv[(l + 5)]
    vx[24] = duv[(l + 16)]
    vx[25] = duv[(l + 15)]
    if ((coef == 1.0) and (jq == 1)):
        vx[4] = 0.0
        vx[5] = 0.0
    set_shape_function_and_derivatives(anu, anu1, anu2, uq)
    set_shape_function_and_derivatives(anv, anv1, anv2, vq)
    vi.v = compute_potential_derivatives(anu, anv, vx)
    vux = compute_potential_derivatives(anu1, anv, vx)
    vvx = compute_potential_derivatives(anu, anv1, vx)
    vuux = compute_potential_derivatives(anu2, anv, vx)
    vvvx = compute_potential_derivatives(anu, anv2, vx)
    vuvx = compute_potential_derivatives(anu1, anv1, vx)
    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il)
    set_derivatives_of_z_r_to_u_v(a, uq, vq)
    set_elements_of_inverse_array(ai, a)
    ez.v = (ceta * ((vux * ai[1]) + (vvx * ai[6])))
    er.v = (ceta * ((vux * ai[2]) + (vvx * ai[7])))
    ezz.v = (ceta * (((((vux * ai[3]) + (vvx * ai[8])) + (vuux * ai[13])) + (vvvx * ai[18])) + (vuvx * ai[23])))
    err.v = (ceta * (((((vux * ai[4]) + (vvx * ai[9])) + (vuux * ai[14])) + (vvvx * ai[19])) + (vuvx * ai[24])))
    ezr.v = (ceta * (((((vux * ai[5]) + (vvx * ai[10])) + (vuux * ai[15])) + (vvvx * ai[20])) + (vuvx * ai[25])))

# ---- SOURCEV.cpp line 11276 ----
def set_shape_function_and_derivatives(an, an1, an2, x):
    x2 = 0.0
    x3 = 0.0
    x4 = 0.0
    x2 = (x * x)
    x3 = (x2 * x)
    x4 = (x2 * x2)
    an[1] = (((((-0.75) * x) + x2) + (0.25 * x3)) - (0.5 * x4))
    an[2] = ((1.0 - (2.0 * x2)) + x4)
    an[3] = ((((0.75 * x) + x2) - (0.25 * x3)) - (0.5 * x4))
    an[4] = ((-0.25) * (((x - x2) - x3) + x4))
    an[5] = ((-0.25) * (((x + x2) - x3) - x4))
    an1[1] = ((((-0.75) + (2.0 * x)) + (0.75 * x2)) - (2.0 * x3))
    an1[2] = ((-4.0) * (x - x3))
    an1[3] = (((0.75 + (2.0 * x)) - (0.75 * x2)) - (2.0 * x3))
    an1[4] = ((-0.25) * (((1.0 - (2.0 * x)) - (3.0 * x2)) + (4.0 * x3)))
    an1[5] = ((-0.25) * (((1.0 + (2.0 * x)) - (3.0 * x2)) - (4.0 * x3)))
    an2[1] = ((2.0 + (1.5 * x)) - (6.0 * x2))
    an2[2] = ((-4.0) * (1.0 - (3.0 * x2)))
    an2[3] = ((2.0 - (1.5 * x)) - (6.0 * x2))
    an2[4] = ((-0.5) * (((-1.0) - (3.0 * x)) + (6.0 * x2)))
    an2[5] = ((-0.5) * ((1.0 - (3.0 * x)) - (6.0 * x2)))

# ---- SOURCEV.cpp line 11314 ----
def compute_potential_derivatives(au, av, vx):
    sum = 0.0
    i = 0
    j = 0
    k = 0
    sum = 0.0
    k = 0
    for i in range(1, (5) + 1, 1):
        for j in range(1, (5) + 1, 1):
            sum += ((au[i] * av[j]) * vx[(k + 1)])
    return sum

# ---- SOURCEV.cpp line 11339 ----
def set_crossing_point(ren):
    i = 0
    j = 0
    kq = 0
    xcr = _Box(0.0)
    ycr = _Box(0.0)
    zqcr = 0.0
    rqcr = 0.0
    kq = ((((((2 * ele.jq) - 1) * ele.ip) + ele.iq) + ele.iq) - 1)
    set_intersection_coordinates_between_two_lines(xcr, ycr, ray.zq0, ray.rq0, ray.zq, ray.rq, ele.z[kq], ele.r[kq], ele.z[(kq + 2)], ele.r[(kq + 2)])
    ele.zcr[ele.jq] = xcr.v
    ele.rcr[ele.jq] = ycr.v
    ele.scr[ele.jq] = arctan2((ray.rq - ray.rq0), (ray.zq - ray.zq0))
    ele.icr[ele.jq] = ele.iq
    if (ycr.v > ren[ele.jq]):
        ren[ele.jq] = ycr.v
    if (ele.jq > (ele.jq0 + 1)):
        for j in range((ele.jq0 + 1), ele.jq, 1):
            i = ele.iq
            while True:
                kq = ((((((2 * j) - 1) * ele.ip) + i) + i) - 1)
                set_intersection_coordinates_between_two_lines(xcr, ycr, ray.zq, ray.rq, ele.zcr[ele.jq0], ele.rcr[ele.jq0], ele.z[kq], ele.r[kq], ele.z[(kq + 2)], ele.r[(kq + 2)])
                if ((ycr.v >= ele.r[(kq + 2)]) and (ycr.v <= ele.r[kq])):
                    break
                else:
                    if (ycr.v < ele.r[(kq + 2)]):
                        i += 1
                    if (ycr.v > ele.r[kq]):
                        i -= 1
                if not 1:
                    break
            ele.zcr[j] = xcr.v
            ele.rcr[j] = ycr.v
            zqcr = (ray.zq - ele.zcr[ele.jq0])
            rqcr = (ray.rq - ele.rcr[ele.jq0])
            ele.scr[j] = arctan2(rqcr, zqcr)
            ele.icr[j] = i
            if (ren[j] < ycr.v):
                ren[j] = ycr.v
    ele.jq0 = ele.jq

# ---- SOURCEV.cpp line 11403 ----
def compute_magnetic_field_components(ihitm):
    icheckm = 0
    imeshm = 0
    fl = _Box(0)
    nm = 0
    i1 = 0
    i2 = 0
    j1 = 0
    j2 = 0
    i = 0
    j = 0
    k = 0
    dz = 0.0
    bax = 0.0
    bax1 = 0.0
    bax2 = 0.0
    bax3 = 0.0
    r2 = 0.0
    if mag.iaxb:
        for j in range(1, ele.jp, 1):
            if ((ray.zq >= mag.zax[j]) and (ray.zq <= mag.zax[(j + 1)])):
                break
        dz = _ddiv((ray.zq - mag.zax[j]), (mag.zax[(j + 1)] - mag.zax[j]))
        bax = (mag.b[j] + ((mag.b[(j + 1)] - mag.b[j]) * dz))
        bax1 = (mag.b1[j] + ((mag.b1[(j + 1)] - mag.b1[j]) * dz))
        bax2 = (mag.b2[j] + ((mag.b2[(j + 1)] - mag.b2[j]) * dz))
        bax3 = (mag.b3[j] + ((mag.b3[(j + 1)] - mag.b3[j]) * dz))
        r2 = (ray.rq * ray.rq)
        mag.ez = (param.eta * (bax - ((0.25 * bax2) * r2)))
        mag.er = ((param.eta * (((-0.5) * bax1) + ((0.0625 * bax3) * r2))) * ray.rq)
        mag.ezz = (param.eta * (bax1 - (((0.25 * bax3) * r2) * ray.rq)))
        mag.err = (param.eta * (((-0.5) * bax1) + _ddiv(((3.0 * bax3) * r2), 16.0)))
        mag.ezr = ((((-param.eta) * 0.5) * bax2) * ray.rq)
    else:
        icheckm = check_point_inside_mesh(mag.z, mag.r, mag.ip, mag.jp, fl)
        if (icheckm != 1):
            mag.ez = 0.0
            mag.er = 0.0
            mag.ezz = 0.0
            mag.err = 0.0
            mag.ezr = 0.0
            mag.imag = ((-1) if ((ray.zq < mag.z[1]) and (_fabs(ray.rq) < mag.r[1])) else 0)
        else:
            while True:
                mag.imag = 1
                imeshm = compute_field_components(mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag, _Mem(mag, 'sl'), _Mem(mag, 'uq'), _Mem(mag, 'vq'), mag.iq, mag.jq, mag.il, constant.mu0)
                if imeshm:
                    if (mag.iflag[(((mag.jq - 1) * mag.il) + mag.iq)] >= 10):
                        ihitm.v = 1
                    break
                else:
                    if (mag.uq > 1.0001):
                        mag.jq += 1
                        if (mag.jq > mag.jl):
                            mag.imag = 0
                            break
                    else:
                        if (mag.uq < (-1.0001)):
                            mag.jq -= 1
                            if (mag.jq < 1):
                                mag.imag = (-1)
                                break
                        else:
                            if (mag.vq > 1.0001):
                                mag.iq -= 1
                                if (mag.iq < 1):
                                    mag.imag = 0
                                    break
                            else:
                                if ((mag.vq < (-1.0001)) and (mag.iq < mag.il)):
                                    mag.iq += 1
                    if ((nm + 1) > (mag.il + mag.jl)):
                        _state = 0
                        _brk = False
                        _LB = {'label1': 1}
                        while True:
                            try:
                                if _state <= 0:
                                    i1 = ((mag.iq - 2) if (mag.iq > 2) else 1)
                                    i2 = ((mag.iq + 2) if (mag.iq < (mag.il - 1)) else mag.il)
                                    j1 = ((mag.jq - 2) if (mag.jq > 2) else 1)
                                    j2 = ((mag.jq + 2) if (mag.jq < (mag.jl - 1)) else mag.jl)
                                    for i in range(i1, (i2) + 1, 1):
                                        for j in range(j1, (j2) + 1, 1):
                                            k = compute_field_components(mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag, _Mem(mag, 'sl'), _Mem(mag, 'uq'), _Mem(mag, 'vq'), i, j, mag.il, constant.mu0)
                                            if k:
                                                mag.iq = i
                                                mag.jq = j
                                                raise _Goto('label1')
                                    for i in range(1, (mag.il) + 1, 1):
                                        for j in range(1, (mag.jl) + 1, 1):
                                            k = compute_field_components(mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag, _Mem(mag, 'sl'), _Mem(mag, 'uq'), _Mem(mag, 'vq'), i, j, mag.il, constant.mu0)
                                            if k:
                                                mag.iq = i
                                                mag.jq = j
                                                raise _Goto('label1')
                                    error_message("The mag-element where the ray lies not found")
                                    _state = 1
                                if _state <= 1:
                                    _brk = True
                                    break
                                    _state = 2
                                break
                            except _Goto as _g:
                                _state = _LB.get(_g.name)
                                if _state is None:
                                    raise
                                continue
                        if _brk:
                            break
                if not 1:
                    break

# ---- SOURCEV.cpp line 11564 ----
def compute_next_step_of_trajectory_by_ps_method(zexit, itraj):
    _state = 0
    _brk = False
    _LB = {'start': 1}
    while True:
        try:
            if _state <= 0:
                t = 0.0
                tm = 0.0
                veq2 = 0.0
                aeq = 0.0
                ds = 0.0
                zq0 = 0.0
                xq0 = 0.0
                yq0 = 0.0
                zdotq0 = 0.0
                xdotq0 = 0.0
                ydotq0 = 0.0
                k = 0
                kexit = 0
                veq2 = (((ray.xdotq * ray.xdotq) + (ray.ydotq * ray.ydotq)) + (ray.zdotq * ray.zdotq))
                t = ray.t0
                if (ele.iele == 1):
                    aeq = _sqrt(((ele.ez * ele.ez) + (ele.er * ele.er)))
                    ds = (ele.sl * param.dt)
                    if ((aeq * ds) > (1.e-5 * veq2)):
                        t = _ddiv(((-_sqrt(veq2)) + _sqrt((veq2 + ((2.0 * aeq) * ds)))), aeq)
                    else:
                        if (veq2 > 0.0):
                            t = _ddiv(ds, _sqrt(veq2))
                    ray.t0 = t
                if (mag.imag == 1):
                    ds = (mag.sl * param.dt)
                    tm = t
                    if (veq2 > 0.0):
                        tm = _ddiv(ds, _sqrt(veq2))
                    if ((ele.iele != 1) or (ele.iele and (tm < t))):
                        t = tm
                zq0 = ray.zq
                xq0 = ray.xq
                yq0 = ray.yq
                ray.rp = _sqrt(((xq0 * xq0) + (yq0 * yq0)))
                zdotq0 = ray.zdotq
                xdotq0 = ray.xdotq
                ydotq0 = ray.ydotq
                _state = 1
            if _state <= 1:
                set_acceleration_components()
                ray.xq = (xq0 + ((ray.xdotq + (((0.5 * ray.x2) + _ddiv((ray.x3 * t), 6.0)) * t)) * t))
                ray.yq = (yq0 + ((ray.ydotq + (((0.5 * ray.y2) + _ddiv((ray.y3 * t), 6.0)) * t)) * t))
                ray.zq = (zq0 + ((ray.zdotq + (((0.5 * ray.z2) + _ddiv((ray.z3 * t), 6.0)) * t)) * t))
                ray.rq = _sqrt(((ray.xq * ray.xq) + (ray.yq * ray.yq)))
                ray.thq = arctan2(ray.yq, ray.xq)
                ray.xdotq = (xdotq0 + ((ray.x2 + ((0.5 * ray.x3) * t)) * t))
                ray.ydotq = (ydotq0 + ((ray.y2 + ((0.5 * ray.y3) * t)) * t))
                ray.zdotq = (zdotq0 + ((ray.z2 + ((0.5 * ray.z3) * t)) * t))
                if (((kexit == 0) and (ray.zq >= zexit)) and (zq0 <= zexit)):
                    ray.iexit = 1
                    t *= _ddiv(_fabs((zexit - zq0)), (ray.zq - zq0))
                    kexit = 1
                    raise _Goto('start')
                if ((param.lp == 'p') and (param.sc == 'm')):
                    k = (((ele.jq - 1) * ele.il) + ele.iq)
                    ele.rho[k] += (ray.ci[itraj] * t)
                _state = 2
            break
        except _Goto as _g:
            _state = _LB.get(_g.name)
            if _state is None:
                raise
            continue

# ---- SOURCEV.cpp line 11643 ----
def set_acceleration_components():
    cthq = 0.0
    sthq = 0.0
    cthq2 = 0.0
    sthq2 = 0.0
    ex = 0.0
    ey = 0.0
    exx = 0.0
    eyy = 0.0
    exy = 0.0
    exz = 0.0
    eyz = 0.0
    ext = 0.0
    eyt = 0.0
    ezt = 0.0
    cthq = _cos(ray.thq)
    sthq = _sin(ray.thq)
    cthq2 = (cthq * cthq)
    sthq2 = (sthq * sthq)
    if ((mag.imag == 1) or mag.iaxb):
        ex = (mag.er * cthq)
        ey = (mag.er * sthq)
        exx = (mag.err * cthq2)
        eyy = (mag.err * sthq2)
        exy = ((mag.err * sthq) * cthq)
        exz = (mag.ezr * cthq)
        eyz = (mag.ezr * sthq)
        ray.x2 = ((ey * ray.zdotq) - (mag.ez * ray.ydotq))
        ray.y2 = ((mag.ez * ray.xdotq) - (ex * ray.zdotq))
        ray.z2 = ((ex * ray.ydotq) - (ey * ray.xdotq))
        ext = (((exx * ray.xdotq) + (exy * ray.ydotq)) + (exz * ray.zdotq))
        eyt = (((exy * ray.xdotq) + (eyy * ray.ydotq)) + (eyz * ray.zdotq))
        ezt = (((exz * ray.xdotq) + (eyz * ray.ydotq)) + (mag.ezz * ray.zdotq))
        ray.x3 = ((((ey * ray.z2) + (eyt * ray.zdotq)) - (mag.ez * ray.y2)) - (ezt * ray.ydotq))
        ray.y3 = ((((mag.ez * ray.x2) + (ezt * ray.xdotq)) - (ex * ray.z2)) - (ext * ray.zdotq))
        ray.z3 = ((((ex * ray.y2) + (ext * ray.ydotq)) - (ey * ray.x2)) - (eyt * ray.xdotq))
    else:
        ray.x2 = 0.0
        ray.y2 = 0.0
        ray.z2 = 0.0
        ray.x3 = 0.0
        ray.y3 = 0.0
        ray.z3 = 0.0
    if (ele.iele == 1):
        ex = (ele.er * cthq)
        ey = (ele.er * sthq)
        exx = (ele.err * cthq2)
        eyy = (ele.err * sthq2)
        exy = ((ele.err * sthq) * cthq)
        exz = (ele.ezr * cthq)
        eyz = (ele.ezr * sthq)
        ray.x2 += ex
        ray.y2 += ey
        ray.z2 += ele.ez
        ray.x3 += (((exx * ray.xdotq) + (exy * ray.ydotq)) + (exz * ray.zdotq))
        ray.y3 += (((exy * ray.xdotq) + (eyy * ray.ydotq)) + (eyz * ray.zdotq))
        ray.z3 += (((exz * ray.xdotq) + (eyz * ray.ydotq)) + (ele.ezz * ray.zdotq))

# ---- SOURCEV.cpp line 11724 ----
def compute_trajectory_and_space_charge(itraj, ipt, kk):
    vi = _Box(0.0)
    xout = _Box(0.0)
    yout = _Box(0.0)
    xslope = _Box(0.0)
    yslope = _Box(0.0)
    if (kk == 1):
        ray.zrint[1] = ray.zct[itraj]
        ray.zrint[2] = ray.rct[itraj]
    if ipt:
        _printf('     Computing rays  :   Ray %d\r', itraj)
        0
    set_initial_velocity_of_trajectory(itraj, vi)
    if (ele.vi < 0.0):
        return
    compute_one_trajectory_by_ps_method(0.0, ray.ren, xout, yout, xslope, yslope, itraj, kk)
    ray.out[1][itraj] = xout.v
    ray.out[2][itraj] = yout.v
    ray.out[3][itraj] = xslope.v
    ray.out[4][itraj] = yslope.v
    if (ray.iexit == 1):
        ray.lexit = itraj
    if (ipt and (param.sc == 't')):
        compute_current_over_velocity_for_ray_tube(itraj)

# ---- SOURCEV.cpp line 11767 ----
def set_initial_velocity_of_trajectory(itraj, vi):
    i = 0
    j = 0
    imeshe = 0
    vdot = 0.0
    if (param.el == 0):
        ray.zq = ray.zint[itraj]
        ray.rq = ray.rint[itraj]
        ray.xq = ray.rq
        ray.yq = 0.0
        ray.thq = 0.0
        for j in range(1, (2) + 1, 1):
            for i in range(ele.il, (1) - 1, -1):
                imeshe = compute_field_components(ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag, _Mem(ele, 'sl'), _Mem(ele, 'uq'), _Mem(ele, 'vq'), i, j, ele.il, 1.0)
                if imeshe:
                    ele.iq = i
                    ele.jq = j
                    break
            if imeshe:
                break
        if (imeshe != 1):
            error_message("Wrong initial trajectory conditions")
        vi.v = ele.vi
        if (ele.vi < 0.0):
            return
        vdot = _sqrt((((2.0 * param.eta) * ele.vi) * (1.0 + (param.eps0 * ele.vi))))
        ray.zdotq = (vdot * _sqrt((1.0 - (ray.sint[itraj] * ray.sint[itraj]))))
        ray.xdotq = (vdot * ray.sint[itraj])
        ray.ydotq = 0.0
    else:
        ray.xq = ray.xqi[itraj]
        ray.yq = ray.yqi[itraj]
        ray.zq = ray.zqi[itraj]
        ray.rq = _sqrt(((ray.xq * ray.xq) + (ray.yq * ray.yq)))
        ray.thq = arctan2(ray.yq, ray.xq)
        ray.xdotq = ray.xdi[itraj]
        ray.ydotq = ray.ydi[itraj]
        ray.zdotq = ray.zdi[itraj]
        ele.iq = ele.iqi[itraj]
        ele.jq = ele.jqi[itraj]
        vi.v = (1.0 if (((ray.xdotq * ray.xdotq) + (ray.ydotq * ray.ydotq)) + (ray.zdotq * ray.zdotq)) else 0.0)
    ray.zq0 = ray.zct[itraj]
    ray.rq0 = ray.rct[itraj]
    ray.iexit = 0
    ray.iright = 0
    ray.iouter = 0
    ele.uq0 = (-1.0)
    ele.zcr[1] = ray.zq
    ele.rcr[1] = ray.rq
    if (param.el == 0):
        ele.jq0 = 1
        mag.iq = mag.il
        mag.jq = 1
    else:
        ele.jq0 = ele.jq
        if param.m:
            mag.iq = mag.iqi[itraj]
            mag.jq = mag.jqi[itraj]

# ---- SOURCEV.cpp line 11932 ----
def compute_current_over_velocity_for_ray_tube(itraj):
    cit = 0.0
    sig = 0.0
    re = 0.0
    zu = 0.0
    ru = 0.0
    su = 0.0
    zl = 0.0
    rl = 0.0
    sl = 0.0
    zc = 0.0
    rc = 0.0
    alpha = 0.0
    beta = 0.0
    j = 0
    jtmax = 0
    iu = 0
    il = 0
    cit = ray.ci[itraj]
    jtmax = (ele.jqmax if (ele.jqmax < ele.jqmax0) else ele.jqmax0)
    for j in range(2, (jtmax) + 1, 1):
        sig = ray.sigma[j]
        if (ele.rcr[j] >= ele.rcr0[j]):
            zu = ele.zcr[j]
            ru = ele.rcr[j]
            su = ele.scr[j]
            iu = ele.icr[j]
            zl = ele.zcr0[j]
            rl = ele.rcr0[j]
            sl = ele.scr0[j]
            il = ele.icr0[j]
        else:
            zu = ele.zcr0[j]
            ru = ele.rcr0[j]
            su = ele.scr0[j]
            iu = ele.icr0[j]
            zl = ele.zcr[j]
            rl = ele.rcr[j]
            sl = ele.scr[j]
            il = ele.icr[j]
        if (itraj == 1):
            zc = ele.zcr0[j]
            rc = 0.0
            su = ele.scr[j]
            sl = 0.0
            alpha = 0.0
            re = ele.rcr[j]
        else:
            zc = (0.5 * (zu + zl))
            rc = (0.5 * (ru + rl))
            alpha = (0.5 * (su + sl))
            beta = arctan2((zu - zl), (ru - rl))
            re = ((ru - rc) * _cos((alpha + beta)))
        compute_i_over_v_in_one_mesh_column(cit, zc, rc, zu, ru, su, iu, zl, rl, sl, il, alpha, re, sig, j, itraj)
    ele.jqmax0 = ele.jqmax
    for j in range(1, (ele.jqmax) + 1, 1):
        ele.zcr0[j] = ele.zcr[j]
        ele.rcr0[j] = ele.rcr[j]
        ele.scr0[j] = ele.scr[j]
        ele.icr0[j] = ele.icr[j]

# ---- SOURCEV.cpp line 12030 ----
def compute_i_over_v_in_one_mesh_column(cit, zc, rc, zu, ru, su, iu, zl, rl, sl, il, alpha, re, sigma, j, itraj):
    res = 0.0
    tarea = 0.0
    rex = 0.0
    x0 = _Box(0.0)
    y0 = _Box(0.0)
    i = 0
    ix = _new_int_array(9)
    i0 = _Box(0)
    rsig = _new_double_array(5)
    zx = _new_double_array(9)
    rx = _new_double_array(9)
    sx = _new_double_array(9)
    cix = _new_double_array(8)
    res = (10.0 if (_fabs(sigma) <= (0.1 * _fabs(re))) else _fabs(_ddiv(re, sigma)))
    if (res >= 10.0):
        tarea = compute_cross_section_area_of_ray_tube(zu, ru, zl, rl)
        set_i_over_v_in_relevant_elements(tarea, cit, zu, ru, su, iu, zl, rl, sl, il, j)
    else:
        calculate_ratio_of_r_and_sigma(rsig, res)
        for i in range(1, (4) + 1, 1):
            rex = (rsig[i] * sigma)
            calculate_intersection_point(x0, y0, i0, zc, rc, alpha, rex, j, 1.0)
            zx[(i + 4)] = x0.v
            rx[(i + 4)] = y0.v
            sx[(i + 4)] = su
            ix[(i + 4)] = i0.v
            if (itraj == 1):
                zx[(5 - i)] = zc
                rx[(5 - i)] = 0.0
                sx[(5 - i)] = 0.0
                ix[(5 - i)] = ele.il
            else:
                calculate_intersection_point(x0, y0, i0, zc, rc, alpha, rex, j, (-1.0))
                zx[(5 - i)] = x0.v
                rx[(5 - i)] = y0.v
                sx[(5 - i)] = sl
                ix[(5 - i)] = i0.v
        assign_appropriate_currents(cix, zx, rx, cit)
        for i in range(1, (7) + 1, 1):
            tarea = compute_cross_section_area_of_ray_tube(zx[(i + 1)], rx[(i + 1)], zx[i], rx[i])
            set_i_over_v_in_relevant_elements(tarea, cix[i], zx[(i + 1)], rx[(i + 1)], sx[(i + 1)], ix[(i + 1)], zx[i], rx[i], sx[i], ix[i], j)

# ---- SOURCEV.cpp line 12115 ----
def compute_cross_section_area_of_ray_tube(zu, ru, zl, rl):
    area = 0.0
    r0 = 0.0
    zc = _Box(0.0)
    rc = _Box(0.0)
    if ((ru * rl) >= 0.0):
        r0 = ((0.5 * _fabs((ru + rl))) if param.sym else 1.0)
        area = (r0 * calculate_line_length(zu, ru, zl, rl))
    else:
        set_intersection_coordinates_between_two_lines(zc, rc, zu, ru, zl, rl, zu, 0.0, zl, 0.0)
        if param.sym:
            area = (((0.5 * _fabs(ru)) * calculate_line_length(zu, ru, zc.v, 0.0)) + ((0.5 * _fabs(rl)) * calculate_line_length(zl, rl, zc.v, 0.0)))
        else:
            area = (calculate_line_length(zu, ru, zc.v, 0.0) + calculate_line_length(zl, rl, zc.v, 0.0))
    return area

# ---- SOURCEV.cpp line 12150 ----
def set_i_over_v_in_relevant_elements(tarea, cit, zu, ru, su, iu, zl, rl, sl, il, j):
    i = 0
    k = 0
    ij0 = 0
    k0 = 0
    il0 = 0
    iu0 = 0
    ij = 0
    zc = _Box(0.0)
    rc = _Box(0.0)
    ij0 = (((j + j) - 1) * ele.ip)
    k0 = ((j - 1) * ele.il)
    if ((ru >= 0.0) and (rl >= 0.0)):
        il0 = ((il + 1) if (il < ele.il) else ele.il)
        iu0 = ((iu - 1) if (iu > 1) else 1)
        for i in range(il0, (iu0) - 1, -1):
            k = (k0 + i)
            ij = (((ij0 + i) + i) - 1)
            set_i_over_v_in_one_element(tarea, cit, zu, ru, su, zl, rl, sl, k, ij)
    else:
        if ((ru <= 0.0) and (rl <= 0.0)):
            iu0 = ((iu + 1) if (iu < ele.il) else ele.il)
            il0 = ((il - 1) if (il > 1) else 1)
            for i in range(iu0, (il0) - 1, -1):
                k = (k0 + i)
                ij = (((ij0 + i) + i) - 1)
                set_i_over_v_in_one_element(tarea, cit, zl, (-rl), (-sl), zu, (-ru), (-su), k, ij)
        else:
            set_intersection_coordinates_between_two_lines(zc, rc, zu, ru, zl, rl, zu, 0.0, zl, 0.0)
            iu0 = ((iu - 1) if (iu > 1) else 1)
            for i in range(ele.il, (iu0) - 1, -1):
                k = (k0 + i)
                ij = (((ij0 + i) + i) - 1)
                set_i_over_v_in_one_element(tarea, cit, zu, ru, su, zc.v, 0.0, 0.0, k, ij)
            il0 = ((il - 1) if (il > 1) else il)
            for i in range(ele.il, (il0) - 1, -1):
                k = (k0 + i)
                ij = (((ij0 + i) + i) - 1)
                set_i_over_v_in_one_element(tarea, cit, zl, (-rl), (-sl), zc.v, 0.0, 0.0, k, ij)

# ---- SOURCEV.cpp line 12231 ----
def set_i_over_v_in_one_element(tarea, cit, zu, ru, su, zl, rl, sl, k, ij):
    zmu = 0.0
    rmu = 0.0
    vmu = 0.0
    zml = 0.0
    rml = 0.0
    vml = 0.0
    dumu = 0.0
    duml = 0.0
    dlmu = 0.0
    dlml = 0.0
    dmul = 0.0
    zu0 = 0.0
    ru0 = 0.0
    vu = 0.0
    zl0 = 0.0
    rl0 = 0.0
    vl = 0.0
    carea = 0.0
    v0 = 0.0
    sul = 0.0
    szr = 0.0
    vel = 0.0
    zmu = ele.z[ij]
    rmu = ele.r[ij]
    vmu = (ele.v[ij] - ele.vcat)
    zml = ele.z[(ij + 2)]
    rml = ele.r[(ij + 2)]
    vml = (ele.v[(ij + 2)] - ele.vcat)
    dumu = calculate_line_length(zu, ru, zmu, rmu)
    duml = calculate_line_length(zu, ru, zml, rml)
    dlmu = calculate_line_length(zl, rl, zmu, rmu)
    dlml = calculate_line_length(zl, rl, zml, rml)
    dmul = calculate_line_length(zmu, rmu, zml, rml)
    if ((((dumu <= dmul) and (duml <= dmul)) or ((dlmu <= dmul) and (dlml <= dmul))) or ((((duml > dmul) and (dlmu > dmul)) and (duml > dumu)) and (dlmu > dlml))):
        if ((dumu <= dmul) and (duml <= dmul)):
            zu0 = zu
            ru0 = ru
            vu = (vmu + _ddiv(((vml - vmu) * dumu), dmul))
        else:
            zu0 = zmu
            ru0 = rmu
            vu = vmu
        if ((dlmu <= dmul) and (dlml <= dmul)):
            zl0 = zl
            rl0 = rl
            vl = (vmu + _ddiv(((vml - vmu) * dlmu), dmul))
        else:
            zl0 = zml
            rl0 = rml
            vl = vml
        if param.sym:
            carea = ((0.5 * (ru0 + rl0)) * calculate_line_length(zu0, ru0, zl0, rl0))
        else:
            carea = calculate_line_length(zu0, ru0, zl0, rl0)
        v0 = (0.5 * (vu + vl))
        if (v0 < 0.0):
            return
        sul = (0.5 * (su + sl))
        szr = arctan2((zmu - zml), (rmu - rml))
        vel = (_sqrt(((2.0 * param.eta) * v0)) * _cos((sul + szr)))
        if (vel > 0.0):
            if (tarea > 0.0):
                ele.rho[k] += _ddiv((cit * carea), (vel * tarea))
            else:
                ele.rho[k] += _ddiv(cit, vel)

# ---- SOURCEV.cpp line 12333 ----
def calculate_ratio_of_r_and_sigma(rsig, res):
    rsx1 = [0.0, 0.52, 0.62, 0.96, 1.70, 2.76, 3.80, 4.81, 5.82, 6.82, 7.83, 8.83]
    rsx2 = [0.0, 0.97, 1.14, 1.65, 2.50, 3.56, 4.57, 5.59, 6.60, 7.60, 8.61, 9.62]
    rsx3 = [0.0, 1.39, 1.60, 2.21, 3.16, 4.21, 5.21, 6.25, 7.26, 8.27, 9.28, 10.28]
    rsx4 = [0.0, 1.97, 2.17, 3.00, 4.00, 5.03, 6.04, 7.05, 8.06, 9.07, 10.08, 11.09]
    ires = 0
    ires = (_int(res) + 1)
    if (ires < 1):
        ires = 1
    if (ires > 10):
        ires = 10
    rsig[1] = (rsx1[ires] + ((rsx1[(ires + 1)] - rsx1[ires]) * (res - float((ires - 1)))))
    rsig[2] = (rsx2[ires] + ((rsx2[(ires + 1)] - rsx2[ires]) * (res - float((ires - 1)))))
    rsig[3] = (rsx3[ires] + ((rsx3[(ires + 1)] - rsx3[ires]) * (res - float((ires - 1)))))
    rsig[4] = (rsx4[ires] + ((rsx4[(ires + 1)] - rsx4[ires]) * (res - float((ires - 1)))))

# ---- SOURCEV.cpp line 12364 ----
def calculate_intersection_point(x0, y0, i0, zc, rc, alpha, r, j, asign):
    i = 0
    ij0 = 0
    ij = 0
    flag = 0
    z0 = 0.0
    r0 = 0.0
    zx = 0.0
    rx = 0.0
    z1 = 0.0
    r1 = 0.0
    z2 = 0.0
    r2 = 0.0
    xc = _Box(0.0)
    yc = _Box(0.0)
    sc1 = 0.0
    sc2 = 0.0
    s12 = 0.0
    ij0 = (((j + j) - 1) * ele.ip)
    z0 = (zc - ((asign * r) * _sin(alpha)))
    r0 = (rc + ((asign * r) * _cos(alpha)))
    zx = (z0 + (0.001 * _cos(alpha)))
    rx = (r0 + (0.001 * _sin(alpha)))
    for i in range(ele.il, (1) - 1, -1):
        ij = (((ij0 + i) + i) - 1)
        z1 = ele.z[ij]
        r1 = ele.r[ij]
        z2 = ele.z[(ij + 2)]
        r2 = ele.r[(ij + 2)]
        set_intersection_coordinates_between_two_lines(xc, yc, z0, r0, zx, rx, z1, r1, z2, r2)
        if (yc.v < 0):
            set_intersection_coordinates_between_two_lines(xc, yc, z0, r0, zx, rx, z1, (-r1), z2, (-r2))
        sc1 = calculate_line_length(xc.v, _fabs(yc.v), z1, r1)
        sc2 = calculate_line_length(xc.v, _fabs(yc.v), z2, r2)
        s12 = calculate_line_length(z1, r1, z2, r2)
        if ((sc1 <= s12) and (sc2 <= s12)):
            x0.v = xc.v
            y0.v = yc.v
            i0.v = i
            flag = 1
    if (flag == 0):
        x0.v = ele.z[(ij0 + 1)]
        y0.v = ele.z[(ij0 + 1)]
        i0.v = 1
        for i in range(ele.il, (1) - 1, -1):
            ij = (((ij0 + i) + i) - 1)
            z1 = ele.z[ij]
            r1 = ele.r[ij]
            z2 = ele.z[(ij + 2)]
            r2 = ele.r[(ij + 2)]
            if ((r0 <= r1) and (r0 >= r2)):
                x0.v = ((0.5 * (z1 + z2)) if (r2 == r1) else (z1 + _ddiv(((z2 - z1) * (r0 - r1)), (r2 - r1))))
                y0.v = r0
                i0.v = i

# ---- SOURCEV.cpp line 12446 ----
def assign_appropriate_currents(cix, zx, rx, cit):
    csum = 0.0
    cj0 = 0.0
    area = 0.0
    cur = _new_double_array(8)
    i = 0
    for i in range(1, (7) + 1, 1):
        if ((i == 1) or (i == 7)):
            cj0 = 0.25
        if ((i == 2) or (i == 6)):
            cj0 = 0.5
        if ((i == 3) or (i == 5)):
            cj0 = 0.75
        if (i == 4):
            cj0 = 1.0
        area = compute_cross_section_area_of_ray_tube(zx[(i + 1)], rx[(i + 1)], zx[i], rx[i])
        cur[i] = (cj0 * area)
        csum += cur[i]
    for i in range(1, (7) + 1, 1):
        cix[i] = _ddiv((cit * cur[i]), csum)

# ---- SOURCEV.cpp line 12486 ----
def set_space_charge_densities():
    i = 0
    j = 0
    k = 0
    k0 = 0
    for j in range(2, (ele.jl) + 1, 1):
        k0 = ((j - 1) * ele.il)
        for i in range(1, (ele.il) + 1, 1):
            k = (k0 + i)
            if (param.sc == 't'):
                if param.sym:
                    ele.rho[k] = _ddiv(ele.rho[k], ((2.0 * constant.pi) * ele.area[k]))
                else:
                    ele.rho[k] = _ddiv(ele.rho[k], ele.area[k])
            else:
                ele.rho[k] = _ddiv(ele.rho[k], ele.vol[k])

# ---- SOURCEV.cpp line 12519 ----
def set_space_charge_densities_adjacent_to_cathode():
    i = 0
    l = 0
    ip1 = 0
    ipi = 0
    icl = 0
    ia = 0
    ib = 0
    ic = 0
    ii = 0
    n = 0
    k = 0
    ip2 = 0
    icat = 0
    semm = None
    seml = None
    cj0 = None
    dx = 0.0
    dy = 0.0
    ds = 0.0
    x1 = 0.0
    y1 = 0.0
    x2 = 0.0
    y2 = 0.0
    x3 = 0.0
    y3 = 0.0
    x4 = 0.0
    y4 = 0.0
    z0 = 0.0
    r0 = 0.0
    x0 = _Box(0.0)
    y0 = _Box(0.0)
    sem0 = 0.0
    cjsum = 0.0
    v0 = 0.0
    rhoa = 0.0
    rhob = 0.0
    area1 = 0.0
    area2 = 0.0
    cj1 = 0.0
    cj2 = 0.0
    rho1 = 0.0
    rho2 = 0.0
    if (param.sc == 't'):
        semm = new_double_vector(0, (arrd.imm + 1))
        seml = new_double_vector(0, (arrd.lmax + 1))
        cj0 = new_double_vector(0, (arrd.imm + 1))
        ip1 = (ele.ip - 1)
        semm[ele.ip] = 0.0
        for i in range(ip1, (ray.ic0) - 1, -1):
            ipi = (ele.ip + i)
            dx = (ele.z[ipi] - ele.z[(ipi + 1)])
            dy = (ele.r[ipi] - ele.r[(ipi + 1)])
            semm[i] = (semm[(i + 1)] + _sqrt(((dx * dx) + (dy * dy))))
        z0 = ele.z[(ele.ip + ele.ip)]
        r0 = 0.0
        for l in range(1, (ray.lti) + 1, 1):
            x1 = ray.zct[l]
            y1 = ray.rct[l]
            x2 = ray.zint[l]
            y2 = ray.rint[l]
            for i in range(1, (ip1) + 1, 1):
                ipi = (ele.ip + i)
                x3 = ele.z[ipi]
                y3 = ele.r[ipi]
                x4 = ele.z[(ipi + 1)]
                y4 = ele.r[(ipi + 1)]
                set_intersection_coordinates_between_two_lines(x0, y0, x1, y1, x2, y2, x3, y3, x4, y4)
                if ((((x3 - x0.v) * (x4 - x0.v)) <= 0.0) and (((y3 - y0.v) * (y4 - y0.v)) <= 0.0)):
                    dx = (x0.v - z0)
                    dy = (y0.v - r0)
                    ds = _sqrt(((dx * dx) + (dy * dy)))
                    z0 = x0.v
                    r0 = y0.v
                    break
            seml[l] = (ds if (l == 1) else (seml[(l - 1)] + ds))
        for i in range(ele.ip, ray.ic0, -1):
            cjsum = 0.0
            if (i == ele.ip):
                for l in range(1, (ray.lti) + 1, 1):
                    if (seml[l] <= semm[(i - 1)]):
                        sem0 = (seml[l] if (l == 1) else (seml[l] - seml[(l - 1)]))
                        cjsum += (ray.cj[l] * sem0)
                    else:
                        sem0 = (semm[(i - 1)] if (l == 1) else (semm[(i - 1)] - seml[(l - 1)]))
                        cjsum += (ray.cj[l] * sem0)
                        break
            else:
                for l in range(1, (ray.lti) + 1, 1):
                    if (seml[l] > semm[i]):
                        if (l == 1):
                            sem0 = semm[i]
                        else:
                            sem0 = (seml[(l - 1)] if (seml[(l - 1)] > semm[i]) else semm[i])
                        if (seml[l] <= semm[(i - 1)]):
                            cjsum += (ray.cj[l] * (seml[l] - sem0))
                        else:
                            cjsum += (ray.cj[l] * (semm[(i - 1)] - sem0))
                            break
            cj0[i] = _ddiv(cjsum, (semm[(i - 1)] - semm[i]))
        icl = _idiv((ray.ic0 + 1), 2)
        ia = (ele.ip + ele.ip)
        for i in range(ele.il, (icl) - 1, -1):
            ii = ((i + i) + 1)
            ib = (ia - 1)
            v0 = ((0.5 * (ele.v[ia] + ele.v[ib])) - ele.vcat)
            rhoa = (0.0 if (v0 <= 0.0) else _ddiv(cj0[ii], _sqrt(((2.0 * param.eta) * v0))))
            ic = (ib - 1)
            v0 = ((0.5 * (ele.v[ib] + ele.v[ic])) - ele.vcat)
            rhob = (0.0 if (v0 <= 0.0) else _ddiv(cj0[(ii - 1)], _sqrt(((2.0 * param.eta) * v0))))
            ele.rho[i] = (0.5 * (rhoa + rhob))
            ia = ic
        delete_double_vector(semm, 0)
        delete_double_vector(seml, 0)
        delete_double_vector(cj0, 0)
    else:
        ip1 = (ele.ip - 1)
        ip2 = (ele.ip - 2)
        l = 0
        ic = (ip1 * cathode.kt)
        for i in range(ip2, (ray.ic0) - 1, -2):
            area2 = 0.0
            area1 = area2
            for k in range(1, (cathode.kt) + 1, 1):
                area1 += cathode.si[ic]
                ic -= 1
            for k in range(1, (cathode.kt) + 1, 1):
                area2 += cathode.si[ic]
                ic -= 1
            icat = 0
            for n in range(1, (cathode.num) + 1, 1):
                if ((i >= cathode.it[n][1]) and (i < cathode.it[n][2])):
                    icat = 1
            if icat:
                if (arrd.kk == 1):
                    cj1 = _ddiv(ray.ci[(l + 1)], area1)
                    l += 1
                else:
                    if (arrd.kk == 2):
                        cj1 = _ddiv((ray.ci[(l + 1)] + ray.ci[(l + 2)]), area1)
                        l += 2
                    else:
                        cj1 = _ddiv((((ray.ci[(l + 1)] + ray.ci[(l + 2)]) + ray.ci[(l + 3)]) + ray.ci[(l + 4)]), area1)
                        l += 4
                ia = ((i + ele.ip) + 1)
                ib = (ia + 1)
                v0 = ((0.5 * (ele.v[ia] + ele.v[ib])) - ele.vcat)
                rho1 = (0.0 if (v0 <= 0.0) else _ddiv(cj1, _sqrt(((2.0 * param.eta) * v0))))
                if (arrd.kk == 1):
                    cj2 = _ddiv(ray.ci[(l + 1)], area2)
                    l += 1
                else:
                    if (arrd.kk == 2):
                        cj2 = _ddiv((ray.ci[(l + 1)] + ray.ci[(l + 2)]), area2)
                        l += 2
                    else:
                        cj2 = _ddiv((((ray.ci[(l + 1)] + ray.ci[(l + 2)]) + ray.ci[(l + 3)]) + ray.ci[(l + 4)]), area2)
                        l += 4
                ib = ia
                ia = (ib - 1)
                v0 = ((0.5 * (ele.v[ia] + ele.v[ib])) - ele.vcat)
                rho2 = (0.0 if (v0 <= 0.0) else _ddiv(cj2, _sqrt(((2.0 * param.eta) * v0))))
                ele.rho[_idiv((i + 1), 2)] = (0.5 * (rho1 + rho2))

# ---- SOURCEV.cpp line 12739 ----
def set_space_charge_terms_used_in_fe_equations():
    i = 0
    j = 0
    k = 0
    l = 0
    m = 0
    n = 0
    ij9 = 0
    im = 0
    iw = 0
    x = 0.0
    y = 0.0
    fz0 = 0.0
    fr0 = 0.0
    gz0 = 0.0
    gr0 = 0.0
    fz = 0.0
    fr = 0.0
    gz = 0.0
    gr = 0.0
    cj = 0.0
    r0 = 0.0
    cd = _new_double_array(17)
    sm = 0.0
    ij9 = ((9 * ele.il) * ele.jl)
    for i in range(1, (ij9) + 1, 1):
        ele.q[i] = 0.0
    k = 1
    l = 0
    for j in range(1, (ele.jl) + 1, 1):
        for i in range(1, (ele.il) + 1, 1):
            set_mapping_coefficients_for_one_element(ele.amap, ele.bmap, i, j, ele.il)
            im = 0
            for n in range(1, (NG) + 1, 1):
                y = gauss.xg[n]
                fz0 = (map.b2 + ((2.0 * map.b5) * y))
                fr0 = ((-map.a2) - ((2.0 * map.a5) * y))
                gz0 = ((-map.b1) - ((map.b3 + (map.b7 * y)) * y))
                gr0 = (map.a1 + ((map.a3 + (map.a7 * y)) * y))
                for m in range(1, (NG) + 1, 1):
                    x = gauss.xg[m]
                    fz = (fz0 + (((map.b3 + (map.b6 * x)) + ((2.0 * (map.b7 + (map.b8 * x))) * y)) * x))
                    fr = (fr0 - (((map.a3 + (map.a6 * x)) + ((2.0 * (map.a7 + (map.a8 * x))) * y)) * x))
                    gz = (gz0 - ((2.0 * (map.b4 + ((map.b6 + (map.b8 * y)) * y))) * x))
                    gr = (gr0 + ((2.0 * (map.a4 + ((map.a6 + (map.a8 * y)) * y))) * x))
                    cj = ((fz * gr) - (fr * gz))
                    if param.sym:
                        r0 = ((map.b0 + (((map.b1 + (map.b3 * y)) + ((map.b4 + (map.b6 * y)) * x)) * x)) + ((map.b2 + ((map.b5 + ((map.b7 + (map.b8 * x)) * x)) * y)) * y))
                    else:
                        r0 = 1.0
                    cd[(im + 1)] = (r0 * cj)
            for n in range(1, (9) + 1, 1):
                iw = ((n - 1) * MNG)
                sm = 0.0
                for m in range(1, (MNG) + 1, 1):
                    sm += (cd[m] * gauss.tt[(iw + m)])
                ele.q[(l + n)] = ((-sm) * ele.rho[k])
            k += 1
            l += 9

# ---- SOURCEV.cpp line 12807 ----
def converged():
    iconv = 0
    iadj = 0
    rsum = 0.0
    errr = 0.0
    j = 0
    if (param.el == 0):
        cathode.err_cur = (1.0 if (param.iter <= 1) else _ddiv(_fabs((cathode.cur - cathode.curold)), cathode.cur))
    for j in range(1, (ele.jl) + 1, 1):
        if (ray.ren[j] != 1.e6):
            rsum += _fabs(ray.ren[j])
            errr += _fabs((ray.ren[j] - ray.renold[j]))
    ray.err_ren = _fabs(_ddiv(errr, rsum))
    if (param.el == 0):
        if (lmis.icur == 0):
            iadj = 0
            if (((param.lmis == 'y') and (lmis.cur > 0.0)) and (param.iter > 1)):
                if (_fabs((cathode.cur - lmis.cur)) > (0.01 * lmis.cur)):
                    iadj = 1
                    lmis.coef *= _ddiv((lmis.cur * lmis.cur), (cathode.cur * cathode.cur))
            if iadj:
                _printf('\nLMIS Coef = %9.3e A/cm2\n', (1.e-4 * lmis.coef))
            _printf('     Computing errors:   Current%8.4f   Envelope%8.4f\n', cathode.err_cur, ray.err_ren)
            if ((param.sym == 1) and (param.axis == 1)):
                if (cathode.cur < 1.e-8):
                    _printf('\n     Current = %12.5f pA\n', (1.e12 * cathode.cur))
                else:
                    if (cathode.cur > 1.e-2):
                        _printf('\n     Current = %12.5f A\n', cathode.cur)
                    else:
                        _printf('\n     Current = %12.5f uA\n', (1.e6 * cathode.cur))
            else:
                if ((param.sym == 0) and (param.axis == 1)):
                    if (cathode.cur < 0.5e-8):
                        _printf('\n     Current = %11.4f pA/m\n', (2.0e12 * cathode.cur))
                    else:
                        if (cathode.cur > 0.5e-2):
                            _printf('\n     Current = %11.4f  A/m\n', (2.0 * cathode.cur))
                        else:
                            _printf('\n     Current = %11.4f uA/m\n', (2.0e6 * cathode.cur))
                else:
                    if ((param.sym == 0) and (param.axis == 0)):
                        if (cathode.cur < 1.0e-8):
                            _printf('\n     Current = %11.4f pA/m\n', (1.0e12 * cathode.cur))
                        else:
                            if (cathode.cur > 1.0e-2):
                                _printf('\n     Current = %11.4f  A/m\n', (1.0 * cathode.cur))
                            else:
                                _printf('\n     Current = %11.4f uA/m\n', (1.0e6 * cathode.cur))
                    else:
                        _printf('\nError - invalid symmetry conditions\n')
            iconv = (1 if ((cathode.err_cur <= param.epsc) and (ray.err_ren <= param.epst)) else 0)
            if (iadj and iconv):
                lmis.coef *= _ddiv(lmis.cur, cathode.cur)
                iconv = 0
        else:
            lmis.icoef = 1
            lmis.icur = 0
            lmis.coef = lmis.coefx
            iconv = 0
            _printf('\nLMIS Coef         = %9.3e A/cm2', (1.e-4 * lmis.coefx))
            _printf(' Error of envelope =%7.4f\n', ray.err_ren)
        cathode.curold = cathode.cur
    else:
        _printf('\nError of envelope =%7.4f\n', ray.err_ren)
        iconv = (1 if (ray.err_ren <= param.epst) else 0)
    for j in range(1, (ele.jl) + 1, 1):
        ray.renold[j] = ray.ren[j]
    return iconv

# ---- SOURCEV.cpp line 12940 ----
def write_out_results():
    _printf('\nStep 4 - Writing Out Results\n\n')
    write_out_source_parameters()
    if (param.lp == 'p'):
        write_out_trajectories_at_exit_plane()
    write_out_potentials()

# ---- SOURCEV.cpp line 12957 ----
def write_out_source_parameters():
    i = 0
    ipjp = 0
    arc_length_min = 0.0
    arc_length_max = 0.0
    arc0 = 0.0
    rc0 = 0.0
    cj0 = 0.0
    _fputs(title.titlee, par_file)
    if (param.m == 1):
        _fputs(title.titlem, par_file)
        _fprintf(par_file, '\n')
    else:
        _fprintf(par_file, '\n\n')
    _fprintf(par_file, 'Axial potential distribution in electron source\n\n')
    if (param.units == 'u'):
        _fprintf(par_file, '      Z(microns)            V(Volts)\n\n')
    else:
        _fprintf(par_file, '  Z(millimetres)            V(Volts)\n\n')
    ipjp = (ele.ip * ele.jp)
    i = ele.ip
    while (i <= ipjp):
        if (param.units == 'u'):
            _fprintf(par_file, ' %15.6f%20.11e\n', (1.e6 * ele.z[i]), ele.v[i])
        else:
            _fprintf(par_file, ' %15.9f%20.11e\n', (1.e3 * ele.z[i]), ele.v[i])
        i += ele.ip
    _fprintf(par_file, '                                                  ')
    _fprintf(par_file, '                          1\n\n\n 1111\n\n')
    if param.el:
        _fprintf(par_file, 'Main Electrostatic Lens Parameters :\n\n')
    else:
        _fprintf(par_file, 'Main Source Parameters :\n\n')
    _fprintf(par_file, '\nInput Data:\n-----------\n\n')
    if param.sym:
        if param.el:
            _fprintf(par_file, 'Rotational Symmetry Lens\n\n')
        else:
            _fprintf(par_file, 'Rotational Symmetry Source\n\n')
    else:
        if param.el:
            _fprintf(par_file, 'Planar Symmetry Lens\n\n')
        else:
            _fprintf(par_file, 'Planar Symmetry Source\n\n')
    if (param.units == 'm'):
        _fprintf(par_file, 'Units          millimetres\n\n')
    else:
        _fprintf(par_file, 'Units          microns\n\n')
    if (param.el == 0):
        if (param.icat == 'y'):
            for i in range(1, (cathode.num) + 1, 1):
                _fprintf(par_file, '\n   Cathode Region (Mesh Line Number)    = %6d%6d\n\n', _idiv((cathode.it[i][1] + 1), 2), _idiv((cathode.it[i][2] + 1), 2))
                if (cathode.cjab[i] > 0.0):
                    _fprintf(par_file, '   Emission Ability           (A/cm**2) = %12.3f\n', (1.e-4 * cathode.cjab[i]))
                else:
                    _fprintf(par_file, '   Temperature                      (K) = %12.3f\n', cathode.tc[i])
                    _fprintf(par_file, '   Work Function                   (eV) = %12.3f\n', cathode.w[i])
                    if param.electron:
                        _fprintf(par_file, '   Richardson Constant   (A/cm**2/K**2) = %12.3f\n', (1.e-4 * cathode.a[i]))
            if (param.gion == 'y'):
                _fprintf(par_file, '\nGas Ion Emission:\n')
                _fprintf(par_file, '\n   Ion Charge                           = %9.3f of proton', param.eion)
                _fprintf(par_file, '\n   Ion Mass                             = %9.3f of proton', param.mion)
                _fprintf(par_file, '\n   Ionisation Potential             (V) = %9.3f', param.vion)
                _fprintf(par_file, '\n   Emission Constant          (A/cm**2) = %11.3e\n\n', param.aion)
        else:
            _fprintf(par_file, 'Liquid Metal Ion Emission:\n')
            _fprintf(par_file, '\n   Ion Charge                           = %9.3f of proton', param.eion)
            _fprintf(par_file, '\n   Ion Mass                             = %9.3f of proton', param.mion)
            _fprintf(par_file, '\n   Temperature              (degrees K) = %9.3f', lmis.t)
            _fprintf(par_file, '\n   Ionisation Potential             (V) = %9.3f', lmis.vi)
            _fprintf(par_file, '\n   Work Function                   (eV) = %9.3f', lmis.w)
            _fprintf(par_file, '\n   Heat of Evaporation             (eV) = %9.3f', lmis.h)
            if (lmis.cur > 0.0):
                _fprintf(par_file, '\n   Emission Current (Required)     (uA) = %9.3f', (1.e6 * lmis.cur))
            _fprintf(par_file, '\n   LMIS Coefficient           (A/cm**2) = %11.3e\n\n', (1.e-4 * lmis.coef))
        _fprintf(par_file, '\nEmission_edge_definition                = %12.3f\n\n', param.pedge)
    _fprintf(par_file, 'Energy Spread                      (eV) = %13.4f\n\n', param.dv)
    if (param.eps0 == 0.0):
        _fprintf(par_file, 'Relativistic Effect                     =       OFF\n\n')
    else:
        _fprintf(par_file, 'Relativistic Effect                     =       ON\n\n')
    if (param.lp == 'l'):
        _fprintf(par_file, 'Space Charge Effect                     =       OFF\n\n')
    else:
        _fprintf(par_file, 'Space Charge Effect                     =       ON\n')
        _fprintf(par_file, '   Number of Rays (Used)                = %8d\n', ray.lti)
        _fprintf(par_file, '   Time Step Factor                     = %12.3f\n\n', param.dt)
    if (param.el == 1):
        if (param.units == 'm'):
            _fprintf(par_file, 'Entrance Plane                     (mm) = %12.3f\n\n', (1.e3 * ray.zent))
        else:
            _fprintf(par_file, 'Entrance Plane                     (um) = %12.3f\n\n', (1.e6 * ray.zent))
    if (param.units == 'm'):
        _fprintf(par_file, 'Exit Plane                         (mm) = %12.3f\n\n', (1.e3 * ray.zexit))
    else:
        _fprintf(par_file, 'Exit Plane                         (um) = %12.3f\n\n', (1.e6 * ray.zexit))
    if param.m:
        _fprintf(par_file, 'Magnetic Lens\n\n')
        if (param.units == 'm'):
            _fprintf(par_file, '   Position                        (mm) = %12.3f\n', (1.e3 * mag.zml))
        else:
            _fprintf(par_file, '   Position                        (um) = %12.3f\n', (1.e6 * mag.zml))
        _fprintf(par_file, '   Excitation                      (AT) = %12.3f\n\n', mag.at)
    if (param.el == 0):
        _fprintf(par_file, '\nComputed Results:\n-----------------\n\n')
        _fprintf(par_file, '\n')
        if (ray.icutoff == 1):
            _fprintf(par_file, 'Emission current = 0\n')
        else:
            if param.sym:
                if (cathode.cur < 1.e-8):
                    _fprintf(par_file, 'Total Emission Current             (pA) = %15.6f\n\n', (1.e12 * cathode.cur))
                else:
                    if (cathode.cur > 1.e-2):
                        _fprintf(par_file, 'Total Emission Current              (A) = %15.6f\n\n', cathode.cur)
                    else:
                        _fprintf(par_file, 'Total Emission Current             (uA) = %15.6f\n\n', (1.e6 * cathode.cur))
            else:
                if (cathode.cur < 1.e-8):
                    _fprintf(par_file, 'Total Emission Current           (pA/M) = %15.6f\n\n', (2.e12 * cathode.cur))
                else:
                    if (cathode.cur > 1.e-2):
                        _fprintf(par_file, 'Total Emission Current            (A/M) = %15.6f\n\n', (2. * cathode.cur))
                    else:
                        _fprintf(par_file, 'Total Emission Current           (uA/M) = %15.6f\n\n', (2.e6 * cathode.cur))
            set_emission_edge(param.pedge)
            arc_length_min = cathode.arc[cathode.icd]
            arc_length_max = cathode.arc[cathode.ic0]
            if (arc_length_min > 1.e-3):
                _fprintf(par_file, 'Minimum Emission arc length        (mm) = %15.6f\n', (1.e3 * arc_length_min))
            else:
                if (arc_length_min < 1.e-6):
                    _fprintf(par_file, 'Minimum Emission arc length        (nm) = %15.6f\n', (1.e9 * arc_length_min))
                else:
                    _fprintf(par_file, 'Minimum Emission arc length        (um) = %15.6f\n', (1.e6 * arc_length_min))
            if (_fabs(cathode.zedge_min) > 1.e-3):
                _fprintf(par_file, '              Z-Coordinates        (mm) = %15.6f\n', (1.e3 * cathode.zedge_min))
            else:
                if (_fabs(cathode.zedge_min) < 1.e-6):
                    _fprintf(par_file, '              Z-Coordinates        (nm) = %15.6f\n', (1.e9 * cathode.zedge_min))
                else:
                    _fprintf(par_file, '              Z-Coordinates        (um) = %15.6f\n', (1.e6 * cathode.zedge_min))
            if (cathode.redge_min > 1.e-3):
                _fprintf(par_file, '              R-Coordinates        (mm) = %15.6f\n\n', (1.e3 * cathode.redge_min))
            else:
                if (cathode.redge_min < 1.e-6):
                    _fprintf(par_file, '              R-Coordinates        (nm) = %15.6f\n\n', (1.e9 * cathode.redge_min))
                else:
                    _fprintf(par_file, '              R-Coordinates        (um) = %15.6f\n\n', (1.e6 * cathode.redge_min))
            if (arc_length_max > 1.e-3):
                _fprintf(par_file, 'Maximum Emission arc length        (mm) = %15.6f\n', (1.e3 * arc_length_max))
            else:
                if (arc_length_max < 1.e-6):
                    _fprintf(par_file, 'Maximum Emission arc length        (nm) = %15.6f\n', (1.e9 * arc_length_max))
                else:
                    _fprintf(par_file, 'Maximum Emission arc length        (um) = %15.6f\n', (1.e6 * arc_length_max))
            if (_fabs(cathode.zedge) > 1.e-3):
                _fprintf(par_file, '              Z-Coordinates        (mm) = %15.6f\n', (1.e3 * cathode.zedge))
            else:
                if (_fabs(cathode.zedge) < 1.e-6):
                    _fprintf(par_file, '              Z-Coordinates        (nm) = %15.6f\n', (1.e9 * cathode.zedge))
                else:
                    _fprintf(par_file, '              Z-Coordinates        (um) = %15.6f\n', (1.e6 * cathode.zedge))
            if (cathode.redge > 1.e-3):
                _fprintf(par_file, '              R-Coordinates        (mm) = %15.6f\n\n', (1.e3 * cathode.redge))
            else:
                if (cathode.redge < 1.e-6):
                    _fprintf(par_file, '              R-Coordinates        (nm) = %15.6f\n\n', (1.e9 * cathode.redge))
                else:
                    _fprintf(par_file, '              R-Coordinates        (um) = %15.6f\n\n', (1.e6 * cathode.redge))
            if (param.lp != 'l'):
                _fprintf(par_file, '\nConvergence Errors:\n\n')
                _fprintf(par_file, 'Error of Current                        = %9.3f %%\n', (100.0 * cathode.err_cur))
                _fprintf(par_file, 'Error of Envelope                       = %9.3f %%\n', (100.0 * ray.err_ren))
    else:
        if (param.lp != 'l'):
            _fprintf(par_file, '\nConvergence Errors:\n\n')
            _fprintf(par_file, 'Error of Envelope                       = %9.3f %%\n', (100.0 * ray.err_ren))
    if param.joutput:
        _fprintf(par_file, '\n\nCathode Current Density Distribution:\n\n')
        if (arc_length_max > 1.e-3):
            _fprintf(par_file, '  Arc Length      Radius   J_cathode  Radial   R-Portion\n')
            _fprintf(par_file, '        (mm)        (mm)   (A/cm**2)    Mesh     in Mesh\n\n')
        else:
            if (arc_length_max < 1.e-6):
                _fprintf(par_file, '  Arc Length      Radius   J_cathode  Radial   R-Portion\n')
                _fprintf(par_file, '        (nm)        (nm)   (A/cm**2)    Mesh     in Mesh\n\n')
            else:
                _fprintf(par_file, '  Arc Length      Radius   J_cathode  Radial   R-Portion\n')
                _fprintf(par_file, '        (um)        (um)   (A/cm**2)    Mesh     in Mesh\n\n')
        cathode.cj[cathode.icd] = cathode.cj[(cathode.icd - 1)]
        for i in range(cathode.icd, (cathode.ic0) - 1, -1):
            cj0 = cathode.cj[i]
            if (cj0 < 0.0):
                cj0 = 0.0
            arc0 = cathode.arc[i]
            rc0 = cathode.rc[i]
            if (arc_length_max > 1.e-3):
                if (cj0 < 1.e6):
                    _fprintf(par_file, ' %11.6f %11.6f %11.6f  %6d  %10.6f\n', (1.e3 * arc0), (1.e3 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])
                else:
                    _fprintf(par_file, ' %11.6f %11.6f %11.3f  %6d  %10.6f\n', (1.e3 * arc0), (1.e3 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])
            else:
                if (arc_length_max < 1.e-6):
                    if (cj0 < 1.e6):
                        _fprintf(par_file, ' %11.6f %11.6f %11.6f  %6d  %10.6f\n', (1.e9 * arc0), (1.e9 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])
                    else:
                        _fprintf(par_file, ' %11.6f %11.6f %11.3f  %6d  %10.6f\n', (1.e9 * arc0), (1.e9 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])
                else:
                    if (cj0 < 1.e6):
                        _fprintf(par_file, ' %11.6f %11.6f %11.6f  %6d  %10.6f\n', (1.e6 * arc0), (1.e6 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])
                    else:
                        _fprintf(par_file, ' %11.6f %11.6f %11.3f  %6d  %10.6f\n', (1.e6 * arc0), (1.e6 * rc0), (1.e-4 * cj0), cathode.iqc[i], cathode.vqc[i])

# ---- SOURCEV.cpp line 13326 ----
def write_out_trajectories_at_exit_plane():
    l = 0
    _fputs(title.titlee, fcs_file)
    if (param.m == 1):
        _fputs(title.titlem, fcs_file)
    else:
        _fprintf(fcs_file, '\n')
    _fprintf(fcs_file, '\n')
    if (param.units == 'm'):
        _fprintf(fcs_file, 'Exit Plane                (mm) = %16.6f\n\n', (1.e3 * ray.zexit))
    else:
        _fprintf(fcs_file, 'Exit Plane                (um) = %16.6f\n\n', (1.e6 * ray.zexit))
    _fprintf(fcs_file, 'Beam Energy at Exit Plane (eV) = %16.6f\n\n', (ele.v[(ele.ip * ele.jp)] - ele.vcat))
    _fprintf(fcs_file, 'Energy Spread             (eV) = %16.6f\n\n', param.dv)
    _fprintf(fcs_file, '\nComputed Trajectory Data at exit plane :\n\n')
    if (param.units == 'm'):
        _fprintf(fcs_file, '\n  Current (A)      Xexit (mm)      Yexit (mm)          Xslope          Yslope\n\n')
    else:
        _fprintf(fcs_file, '\n  Current (A)      Xexit (um)      Yexit (um)          Xslope          Yslope\n\n')
    if (param.m == 0):
        ray.sig[2] = 0.0
        ray.sig[4] = 0.0
    if (param.units == 'm'):
        _fprintf(fcs_file, '  Thermal Ray%16.8e%16.8e%16.8e%16.8e\n', (1.e3 * ray.sig[1]), (1.e3 * ray.sig[2]), ray.sig[3], ray.sig[4])
    else:
        _fprintf(fcs_file, '  Thermal Ray%16.8e%16.8e%16.8e%16.8e\n', (1.e6 * ray.sig[1]), (1.e6 * ray.sig[2]), ray.sig[3], ray.sig[4])
    _fprintf(fcs_file, '\n')
    for l in range(1, (ray.lexit) + 1, 1):
        if ray.kexit[l]:
            if (param.m == 0):
                ray.out[2][l] = 0.0
                ray.out[4][l] = 0.0
            if (param.units == 'm'):
                _fprintf(fcs_file, '%13.5e%16.8e%16.8e%16.8e%16.8e\n', ray.ci[l], (1.e3 * ray.out[1][l]), (1.e3 * ray.out[2][l]), ray.out[3][l], ray.out[4][l])
            else:
                _fprintf(fcs_file, '%13.5e%16.8e%16.8e%16.8e%16.8e\n', ray.ci[l], (1.e3 * ray.out[1][l]), (1.e3 * ray.out[2][l]), ray.out[3][l], ray.out[4][l])
    _fprintf(fcs_file, '\n')

# ---- SOURCEV.cpp line 13400 ----
def write_out_potentials():
    jm = 0
    i = 0
    j = 0
    k = 0
    ja = 0
    jb = 0
    jc = 0
    _fputs(title.titlee, pot_file)
    _fprintf(pot_file, ' \n')
    _fprintf(pot_file, ' Computed potentials at each mesh point\n\n')
    jm = (_idiv((ele.jp + 4), 5) * 5)
    for jc in range(5, (jm) + 1, 5):
        ja = (jc - 4)
        jb = (ele.jp if (jc > ele.jp) else jc)
        _fprintf(pot_file, '     ')
        for j in range(ja, (jb) + 1, 1):
            _fprintf(pot_file, '%20d', j)
        _fprintf(pot_file, '\n')
        for i in range(1, (ele.ip) + 1, 1):
            _fprintf(pot_file, '%5d', i)
            for j in range(ja, (jb) + 1, 1):
                k = (((j - 1) * ele.ip) + i)
                _fprintf(pot_file, '%20.11e', ele.v[k])
            _fprintf(pot_file, '\n')
        _fprintf(pot_file, '\n')
    _fprintf(pot_file, '\n')

def main(argv=None):
    if argv is None:
        argv = sys.argv
    read_data(len(argv), argv)
    set_fe_coefficients()
    compute_potentials_and_space_charge()
    write_out_results()
    _flush_all()
    return 0


if __name__ == "__main__":
    sys.exit(main())
