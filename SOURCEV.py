#!/usr/bin/env python3
"""
======================================================================
             SOURCE V2.0 - SOURCEV (Exact Flow-Tube & Fast Edition)
   Exact Physics & High-Speed Python 3 / SciPy Port of Program SOURCEV:
   - Exact Flow-Tube ('t') & Direct-Mesh ('m') Space-Charge Methods
   - Thermal Trajectory (sigma) & 7-Subtube Gaussian Thermal Spreading
   - Exact Analytical Cathode-Adjacent Space Charge & Child's Law Reset
   - Relativistic Potential (vrel) Ray-Tracing & Fast Pre-Factorized LU
======================================================================
"""

import sys
import os
import math
import time
import struct
import traceback
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import factorized
from scipy.interpolate import CubicSpline


# =============================================================================
# Global Constants & Data Structures
# =============================================================================

NPTS = 9
NCAT = 20
NG = 4
NL = 3


class PhysicalConstants:
    def __init__(self):
        self.e = 1.6021892e-19
        self.m = 9.109534e-31
        self.pi = 4.0 * math.atan(1.0)
        self.mu0 = 4.0e-7 * self.pi
        self.e0 = 8.85418782e-12
        self.k = 1.380662e-23
        self.h = 6.626176e-34
        self.c_light = 2.99792458e8


class Parameters:
    def __init__(self, const: PhysicalConstants):
        self.eta = const.e / const.m
        self.eps0 = self.eta / (2.0 * const.c_light ** 2)
        self.eion = 1.0
        self.mion = 56.0
        self.aion = 0.0
        self.vion = 0.0

        self.sym = 1          # 1: rotational, 0: planar
        self.axis = 1         # 1: with axis, 0: without axis
        self.el = 0           # 0: source, 1: electrostatic lens
        self.st = 1           # 1: save trajectories
        self.m = 0            # 1: magnetic lens present

        self.icat = 'n'
        self.electron = 'n'
        self.gion = 'n'
        self.lmis = 'n'
        self.units = 'm'      # 'm': mm, 'u': microns
        self.joutput = 1

        self.sc = 't'         # 't': flow tube, 'm': direct mesh
        self.lp = 'l'         # 'l': Laplace, 'p': Poisson
        self.ltm = 15
        self.dt = 0.33
        self.iter = 0
        self.iterm = 1000
        self.epsc = 0.002
        self.epst = 0.002
        self.pedge = 0.99
        self.epsv = 1.0e-11

        self.sktm = math.sqrt(const.k * 300.0 / const.m)
        self.dv = (self.sktm ** 2) / self.eta
        self.root = ""
        self.titlee = ""
        self.titlem = ""
        self.roote = ""
        self.rootm = ""


class CathodeData:
    def __init__(self):
        self.num = 1
        self.it = [[0, 0, 0] for _ in range(NCAT + 1)]
        self.it[1] = [0, 1, 1000]
        self.tc = [300.0] * (NCAT + 1)
        self.w = [4.5] * (NCAT + 1)
        self.a = [60.0e4] * (NCAT + 1)
        self.cjab = [0.0] * (NCAT + 1)
        self.kt = 40

        self.cur = 0.0
        self.curold = 0.0
        self.factor = 1.0
        self.c = 0.5
        self.err_cur = 1.0
        self.err_cur0 = 1.0
        self.ic0 = 0
        self.icd = 0
        self.zedge = 0.0
        self.redge = 0.0
        self.zedge_min = 0.0
        self.redge_min = 0.0

        self.rcc = None
        self.arc = None
        self.rc = None
        self.zc = None
        self.si = None
        self.sis = None
        self.hc = None
        self.ec0 = None
        self.vc0 = None
        self.ec = None
        self.vc = None
        self.cj = None
        self.cj0 = None
        self.ci = None
        self.iqc = None
        self.vqc = None
        self.kst = None
        self.etype = None


class LMISData:
    def __init__(self):
        self.h = 2.72
        self.vi = 6.0
        self.t = 303.0
        self.w = 4.1
        self.coef = 1.0e12
        self.coefx = 1.0e12
        self.cur = 0.0
        self.icoef = 0
        self.icur = 0


class MagneticData:
    def __init__(self):
        self.zml = 0.0
        self.at = 0.0
        self.iaxb = 0
        self.z0 = None
        self.b0 = None
        self.spline = None


# =============================================================================
# Helper Parsing & Exact C Geometry Functions
# =============================================================================

KEYWORDS = [
    "", "title", "units", "unit", "rotational symmetry", "planar symmetry",
    "with axis", "without axis", "electrostatic lens", "cathode",
    "ion emission", "gas ion emission", "liquid metal ion emission",
    "magnetic lens", "space charge", "relativity", "energy spread",
    "iccg accuracy", "emission edge definition", "save trajectories",
    "exit plane", "entrance plane", "region", "temperature",
    "work function", "richardson constant", "emission ability", "mass",
    "charge", "heat of evaporation", "ionisation potential",
    "ionization potential", "lmis coefficient", "tip radius",
    "protrusion length", "shape factor", "emission current",
    "liquid density", "surface tension", "axial flux densities",
    "position", "excitation", "rays", "cycles", "time step factor",
    "convergence", "damping", "cathode current density", "mesh"
]


def error_message(msg: str):
    print(f"\n***** Error - {msg}")
    sys.exit(1)


def strip_comment(line: str) -> str:
    idx = line.find("//")
    if idx != -1:
        line = line[:idx]
    return line


def parse_floats_from_line(line: str):
    clean = strip_comment(line).strip()
    if not clean:
        return []
    vals = []
    for tok in clean.split():
        try:
            vals.append(float(tok))
        except ValueError:
            break
    return vals


def arctan2_safe(y: float, x: float) -> float:
    if y == 0.0 and x == 0.0:
        return 0.0
    elif y == 0.0:
        return 0.0 if x > 0.0 else math.pi
    return math.atan2(y, x)


def set_intersection_between_two_lines(x1, y1, x2, y2, x3, y3, x4, y4):
    """Exact port of C set_intersection_coordinates_between_two_lines()."""
    if x1 == x2:
        xc = x1
        if x3 != x4:
            yc = y3 + (y4 - y3) * (xc - x3) / (x4 - x3)
        else:
            yc = y3 if (x1 == x3) else 1.0e6
    elif y1 == y2:
        yc = y1
        if y3 != y4:
            xc = x3 + (x4 - x3) * (yc - y3) / (y4 - y3)
        else:
            xc = x3 if (y1 == y3) else 1.0e6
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


def straight_line_or_circle_arc(x1, y1, x2, y2, rc, t, slt):
    pi = math.pi
    if rc == 0.0:
        return x1 + (x2 - x1) * t, y1 + (y2 - y1) * t

    signrc = 1.0 if rc > 0.0 else -1.0
    xm = 0.5 * (x1 + x2)
    ym = 0.5 * (y1 + y2)
    dx = x2 - x1
    dy = y2 - y1
    ds = math.hypot(dx, dy)
    s0 = rc * rc - 0.25 * ds * ds
    if s0 < 0.0:
        error_message("Radius of curvature too small in mesh table")
    s0 = math.sqrt(s0)
    xc = xm - signrc * slt * s0 * dy / ds
    yc = ym + signrc * slt * s0 * dx / ds
    theta1 = arctan2_safe(y1 - yc, x1 - xc)
    theta2 = arctan2_safe(y2 - yc, x2 - xc)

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
        elif slt < 0.0:
            if rc > 0.0 and theta1 < 0.0:
                theta1 += 2.0 * pi
            if rc < 0.0 and theta1 > 0.0:
                theta1 -= 2.0 * pi

    theta = theta1 + (theta2 - theta1) * t
    px = xc + abs(rc) * math.cos(theta)
    py = yc + abs(rc) * math.sin(theta)
    return px, py


def calculate_ratio_of_r_and_sigma(res: float):
    """Exact Cutler-Hines Gaussian thermal spreading table from SOURCEV."""
    rsx1 = [0.0, 0.52, 0.62, 0.96, 1.70, 2.76, 3.80, 4.81, 5.82, 6.82, 7.83, 8.83]
    rsx2 = [0.0, 0.97, 1.14, 1.65, 2.50, 3.56, 4.57, 5.59, 6.60, 7.60, 8.61, 9.62]
    rsx3 = [0.0, 1.39, 1.60, 2.21, 3.16, 4.21, 5.21, 6.25, 7.26, 8.27, 9.28, 10.28]
    rsx4 = [0.0, 1.97, 2.17, 3.00, 4.00, 5.03, 6.04, 7.05, 8.06, 9.07, 10.08, 11.09]
    ires = int(res) + 1
    if ires < 1:
        ires = 1
    if ires > 10:
        ires = 10
    frac = res - float(ires - 1)
    return [
        0.0,
        rsx1[ires] + (rsx1[ires + 1] - rsx1[ires]) * frac,
        rsx2[ires] + (rsx2[ires + 1] - rsx2[ires]) * frac,
        rsx3[ires] + (rsx3[ires + 1] - rsx3[ires]) * frac,
        rsx4[ires] + (rsx4[ires + 1] - rsx4[ires]) * frac,
    ]


# =============================================================================
# Core Solver Class: SOURCEV
# =============================================================================

class SourceVSolver:
    def __init__(self, root_name: str):
        self.const = PhysicalConstants()
        self.param = Parameters(self.const)
        self.cathode = CathodeData()
        self.lmis = LMISData()
        self.mag = MagneticData()

        self.param.root = root_name
        self.param.titlee = root_name

        self.imax = 0
        self.jmax = 0
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.kk_direct = 1

        self.Z = None
        self.R = None

        self.V = None
        self.V0 = None
        self.Vsp = None
        self.Vrel = None
        self.fixed_mask = None
        self.fixed_val = None
        self.vcat = 0.0

        self.epsr = None
        self.elem_is_electrode = None
        self.elem_area = None
        self.elem_vol_no2pi = None
        self.rho = None

        self.amap = None
        self.bmap = None

        # Pre-cached fast lookup lists
        self._amap_list = None
        self._bmap_list = None
        self._el_sl_list = None
        self._el_bbox_zmin = None
        self._el_bbox_zmax = None
        self._el_bbox_rmin = None
        self._el_bbox_rmax = None
        self._np_zmin = None
        self._np_zmax = None
        self._np_rmin = None
        self._np_rmax = None
        self._elem_elec_list = None
        self._elem_gauss_rJ_w = None
        self._elem_dofs = None

        self.K_free = None
        self._solve_lu = None
        self.free_indices = None
        self.rhs_dirichlet = None

        # Exact Ray & Flow-Tube structures (1-based indexing where matching C)
        self.zexread = 1.0e8
        self.zenread = -1.0e8
        self.zexit = 0.0
        self.icutoff = 0
        self.ray_ic0 = 1
        self.ray_icd = 1
        self.ray_dsem = 0.0
        self.ray_sem = None
        self.ray_lti = 15
        self.ray_ci = None
        self.ray_cj = None
        self.ray_temi = None
        self.ray_kst = None
        self.ray_zct = None
        self.ray_rct = None
        self.ray_zint = None
        self.ray_rint = None
        self.ray_sint = None
        self.ray_sigma = None

        self.trajectories = []
        self.thermal_sig = [0.0, 0.0, 0.0, 0.0]
        self.ren = None
        self.renold = None
        self.err_ren = 1.0

    def nid(self, j: int, i: int) -> int:
        return j * self.ip + i

    # -------------------------------------------------------------------------
    # STEP 1: Read Input Data & Generate Second-Order Mesh
    # -------------------------------------------------------------------------
    def read_data(self):
        dat_path = f"{self.param.root}.dat"
        if not os.path.exists(dat_path):
            error_message(f"can't open input file: {dat_path}")

        print(f"\nOpening files:\n\n     {dat_path}    ( input)")
        print(f"     {self.param.root}.par    (output)")
        print(f"     {self.param.root}.pot    (output)")

        with open(dat_path, "r", encoding="utf-8", errors="ignore") as f:
            raw_lines = f.readlines()

        print("\nStep 1 - Reading Data\n")
        mesh_line_idx = self._check_keywords_and_find_mesh(raw_lines)
        header_lines = raw_lines[:mesh_line_idx]
        body_lines = raw_lines[mesh_line_idx + 1:]

        self._parse_header_keywords(header_lines)
        print("Allocating memory for arrays\n")
        if self.param.lp == 'p':
            print(f"     {self.param.root}.fcs    (output)")
        self._build_mesh_and_boundaries(body_lines)
        if self.param.m == 1:
            self._read_magnetic_lens()
        self._initialize_variables()
        self._compute_mapping_coefficients()

    def _check_keywords_and_find_mesh(self, lines):
        for idx, raw in enumerate(lines):
            clean = strip_comment(raw).strip().lower()
            if not clean:
                continue
            matched = 0
            for kw_idx in range(1, len(KEYWORDS)):
                if clean.startswith(KEYWORDS[kw_idx]):
                    matched = kw_idx
                    break
            if matched == 0:
                error_message(f"Wrong spelling of Keyword at Line {idx + 1} in .dat file")
            if KEYWORDS[matched] == "mesh":
                return idx
        error_message("Keyword MESH has not been specified in .dat file")

    def _parse_header_keywords(self, header_lines):
        for raw in header_lines:
            clean = strip_comment(raw).strip()
            low = clean.lower()
            if not low:
                continue

            if low.startswith("title"):
                rest = clean[5:].strip()
                if rest:
                    self.param.titlee = rest
            elif low.startswith("units") or low.startswith("unit"):
                kw_len = 5 if low.startswith("units") else 4
                u = low[kw_len:].strip()
                if u.startswith("mm"):
                    self.param.units = 'm'
                elif u.startswith("micron"):
                    self.param.units = 'u'
                else:
                    error_message("UNIT can only be specified as mm or microns")
            elif low.startswith("relativity"):
                arg = low[10:].strip()
                if arg.startswith("off"):
                    self.param.eps0 = 0.0
            elif low.startswith("rotational symmetry"):
                self.param.sym = 1
            elif low.startswith("planar symmetry"):
                self.param.sym = 0
            elif low.startswith("with axis"):
                self.param.axis = 1
            elif low.startswith("without axis"):
                self.param.axis = 0
            elif low.startswith("electrostatic lens"):
                self.param.el = 1
                parts = clean[18:].strip().split()
                if parts:
                    self.param.roote = parts[-1]
            elif low.startswith("energy spread"):
                vals = parse_floats_from_line(clean[13:])
                if not vals:
                    error_message("ENERGY SPREAD requires one parameter")
                self.param.dv = vals[0]
            elif low.startswith("emission edge definition"):
                vals = parse_floats_from_line(clean[24:])
                if vals:
                    self.param.pedge = vals[0]
            elif low.startswith("iccg accuracy"):
                vals = parse_floats_from_line(clean[13:])
                if vals:
                    self.param.epsv = vals[0]
            elif low.startswith("save trajectories"):
                arg = low[17:].strip()
                self.param.st = 1 if arg.startswith("on") else 0
            elif low.startswith("cathode current density"):
                arg = low[23:].strip()
                self.param.joutput = 1 if arg.startswith("on") else 0

        if self.param.sym == 1 and self.param.axis == 0:
            error_message('"Without axis" not permitted with "Rotational symmetry"')

        unit_scale = 1.0e-6 if self.param.units == 'u' else 1.0e-3

        i = 0
        n_lines = len(header_lines)
        cat_regions = []

        while i < n_lines:
            clean = strip_comment(header_lines[i]).strip()
            low = clean.lower()

            if low.startswith("exit plane"):
                vals = parse_floats_from_line(clean[10:])
                if vals:
                    self.zexread = vals[0] * unit_scale

            elif low.startswith("entrance plane"):
                vals = parse_floats_from_line(clean[14:])
                if vals:
                    self.zenread = vals[0] * unit_scale

            elif low.startswith("cathode") and not low.startswith("cathode current"):
                self.param.icat = 'y'
                self.param.electron = 'y'

            elif low.startswith("region"):
                vals = parse_floats_from_line(clean[6:])
                ic1 = int(vals[0]) if len(vals) >= 2 else 1
                ic2 = int(vals[1]) if len(vals) >= 2 else 1000
                reg = {"ic1": ic1, "ic2": ic2, "tc": 300.0, "w": 4.5, "a": 60.0e4, "cjab": 0.0}
                if cat_regions:
                    reg["tc"] = cat_regions[-1]["tc"]
                    reg["w"] = cat_regions[-1]["w"]
                    reg["a"] = cat_regions[-1]["a"]
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sub_low = sub.lower()
                    if sub_low.startswith("temperature"):
                        v = parse_floats_from_line(sub[11:])
                        if v:
                            reg["tc"] = v[0]
                    elif sub_low.startswith("work function"):
                        v = parse_floats_from_line(sub[13:])
                        if v:
                            reg["w"] = v[0]
                    elif sub_low.startswith("richardson constant"):
                        v = parse_floats_from_line(sub[19:])
                        if v:
                            reg["a"] = 1.0e4 * v[0]
                    elif sub_low.startswith("emission ability"):
                        v = parse_floats_from_line(sub[16:])
                        if v:
                            reg["cjab"] = 1.0e4 * v[0]
                    elif sub_low and any(sub_low.startswith(k) for k in [
                        "region", "space charge", "magnetic lens", "gas ion",
                        "ion emission", "liquid metal", "exit plane", "energy spread"
                    ]):
                        break
                    j += 1
                cat_regions.append(reg)
                i = j - 1

            elif low.startswith("gas ion emission") or low.startswith("ion emission"):
                kw_len = 16 if low.startswith("gas ion emission") else 12
                vals = parse_floats_from_line(clean[kw_len:])
                if len(vals) < 4:
                    error_message("GAS ION EMISSION requires 4 parameters")
                self.param.gion = 'y'
                self.param.electron = 'n'
                self.param.eion, self.param.mion, self.param.aion, self.param.vion = vals[:4]
                self.const.e *= self.param.eion
                self.const.m *= 1836.0 * self.param.mion
                self.param.eta = self.const.e / self.const.m
                self.param.eps0 = self.param.eta / (2.0 * self.const.c_light ** 2)

            elif low.startswith("liquid metal ion emission"):
                self.param.lmis = 'y'
                self.param.electron = 'n'
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sl = sub.lower()
                    if sl.startswith("mass"):
                        self.param.mion = parse_floats_from_line(sub[4:])[0]
                    elif sl.startswith("charge"):
                        self.param.eion = parse_floats_from_line(sub[6:])[0]
                    elif sl.startswith("ionisation potential") or sl.startswith("ionization potential"):
                        self.lmis.vi = parse_floats_from_line(sub[20:])[0]
                    elif sl.startswith("temperature"):
                        self.lmis.t = parse_floats_from_line(sub[11:])[0]
                    elif sl.startswith("work function"):
                        self.lmis.w = parse_floats_from_line(sub[13:])[0]
                    elif sl.startswith("heat of evaporation"):
                        self.lmis.h = parse_floats_from_line(sub[19:])[0]
                    elif sl.startswith("lmis coefficient"):
                        self.lmis.coef = 1.0e4 * parse_floats_from_line(sub[16:])[0]
                        self.lmis.icoef = 1
                    elif sl.startswith("emission current"):
                        self.lmis.cur = 1.0e-6 * parse_floats_from_line(sub[16:])[0]
                        self.lmis.icur = 1
                    elif sl and any(sl.startswith(k) for k in ["space charge", "magnetic lens", "energy spread", "exit plane"]):
                        break
                    j += 1
                self.const.e *= self.param.eion
                self.const.m *= 1836.0 * self.param.mion
                self.param.eta = self.const.e / self.const.m
                self.param.eps0 = self.param.eta / (2.0 * self.const.c_light ** 2)
                self.param.sktm = 0.0
                i = j - 1

            elif low.startswith("magnetic lens"):
                self.param.m = 1
                parts = clean[13:].strip().split()
                if parts:
                    self.param.rootm = parts[-1]
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sl = sub.lower()
                    if sl.startswith("position"):
                        v = parse_floats_from_line(sub[8:])
                        if v:
                            self.mag.zml = v[0] * unit_scale
                    elif sl.startswith("excitation"):
                        v = parse_floats_from_line(sub[10:])
                        if v:
                            self.mag.at = v[0]
                    elif sl.startswith("axial flux densities"):
                        self.mag.iaxb = 1
                    elif sl and not any(sl.startswith(k) for k in ["position", "excitation", "axial flux"]):
                        break
                    j += 1
                i = j - 1

            elif low.startswith("space charge"):
                self.param.lp = 'p'
                arg = low[12:].strip()
                self.param.sc = 'm' if arg.startswith('m') else 't'
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sl = sub.lower()
                    if sl.startswith("rays"):
                        v = parse_floats_from_line(sub[4:])
                        if v:
                            self.param.ltm = int(v[0])
                    elif sl.startswith("cycles"):
                        v = parse_floats_from_line(sub[6:])
                        if v:
                            self.param.iterm = int(v[0])
                    elif sl.startswith("time step factor"):
                        v = parse_floats_from_line(sub[16:])
                        if v:
                            self.param.dt = v[0]
                    elif sl.startswith("convergence"):
                        v = parse_floats_from_line(sub[11:])
                        if v:
                            self.param.epsc = self.param.epst = v[0]
                    elif sl and not any(sl.startswith(k) for k in ["rays", "cycles", "time step", "convergence", "damping"]):
                        break
                    j += 1
                i = j - 1

            i += 1

        if cat_regions:
            cat_regions.sort(key=lambda r: r["ic2"], reverse=True)
            self.cathode.num = len(cat_regions)
            for idx_r, reg in enumerate(cat_regions, start=1):
                self.cathode.tc[idx_r] = reg["tc"]
                self.cathode.w[idx_r] = reg["w"]
                self.cathode.a[idx_r] = reg["a"]
                self.cathode.cjab[idx_r] = reg["cjab"]
                self.cathode.it[idx_r][1] = 2 * reg["ic1"] - 1
                self.cathode.it[idx_r][2] = 2 * reg["ic2"] - 1
            if self.param.lmis != 'y':
                self.param.sktm = math.sqrt(self.const.k * self.cathode.tc[1] / self.const.m)
                if not any("energy spread" in strip_comment(l).lower() for l in header_lines):
                    self.param.dv = (self.param.sktm ** 2) / self.param.eta

    # -------------------------------------------------------------------------
    # Mesh Tables, Electrodes, Dielectrics, and Boundary Potentials
    # -------------------------------------------------------------------------
    def _build_mesh_and_boundaries(self, body_lines):
        ptr = 0
        total_lines = len(body_lines)
        unit_scale = 1.0e-6 if self.param.units == 'u' else 1.0e-3

        def next_table_block():
            nonlocal ptr
            while ptr < total_lines and len(parse_floats_from_line(body_lines[ptr])) == 0:
                ptr += 1
            block = []
            while ptr < total_lines:
                vals = parse_floats_from_line(body_lines[ptr])
                ptr += 1
                if len(vals) == 0:
                    break
                block.append(vals)
            return block

        t_z = next_table_block()
        t_r = next_table_block()
        t_rcz = next_table_block()
        t_rcr = next_table_block()

        if not t_z or not t_r:
            error_message("Incomplete MESH coordinate tables in .dat file")

        m_cols = [int(v) for v in t_z[0]]
        ncolumn = len(m_cols)
        nrow = len(t_z) - 1
        n_rows = [int(row[0]) for row in t_z[1:]]

        self.jmax = m_cols[-1]
        self.imax = n_rows[-1]
        self.jl = self.jmax - 1
        self.il = self.imax - 1
        self.jp = 2 * self.jl + 1
        self.ip = 2 * self.il + 1

        for r_idx in range(1, self.cathode.num + 1):
            if self.cathode.it[r_idx][2] > self.ip:
                self.cathode.it[r_idx][2] = self.ip

        if self.param.sc == 't' and self.cathode.it[1][2] < self.ip:
            self.param.sc = 'm'

        if self.param.sc == 'm':
            nm = sum(self.cathode.it[n][2] - self.cathode.it[n][1] for n in range(1, self.cathode.num + 1))
            fac = float(self.param.ltm) / max(1.0, float(nm))
            if fac <= 1.25:
                self.kk_direct = 1
            elif fac <= 2.5:
                self.kk_direct = 2
            else:
                self.kk_direct = 4

        mz = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_z[1:]], dtype=float)
        mr = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_r[1:]], dtype=float)
        mrcz = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_rcz[1:]], dtype=float)
        mrcr = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_rcr[1:]], dtype=float)

        self.cathode.rcc = np.zeros(self.ip + 1, dtype=float)
        for i_blk in range(1, nrow):
            ia = 2 * (n_rows[i_blk - 1] - 1) + 1
            ib = 2 * (n_rows[i_blk] - 1) + 1
            rc_left = mrcz[i_blk - 1, 0]
            for i_semi in range(ia, ib):
                self.cathode.rcc[i_semi] = rc_left

        zc0 = None
        for j in range(ncolumn):
            rc_val = mrcz[nrow - 2, j]
            if rc_val != 0.0:
                if zc0 is None:
                    zc0 = mz[nrow - 1, j] - rc_val
                signrc = 1.0 if rc_val > 0.0 else -1.0
                zc = mz[nrow - 1, j] - rc_val
                if abs(zc - zc0) < 0.05 * abs(rc_val):
                    if mr[nrow - 2, j] > abs(rc_val):
                        mr[nrow - 2, j] = abs(rc_val)
                    mz[nrow - 2, j] = zc0 + math.sqrt(rc_val ** 2 - mr[nrow - 2, j] ** 2) * signrc

        self.Z = np.zeros((self.jp, self.ip), dtype=float)
        self.R = np.zeros((self.jp, self.ip), dtype=float)

        for j in range(1, ncolumn):
            ja = 2 * (m_cols[j - 1] - 1)
            jb = 2 * (m_cols[j] - 1)
            fjba = float(jb - ja)

            rc1 = mrcz[nrow - 2, j - 1]
            rc2 = mrcz[nrow - 2, j]
            ax_exp = 0.0
            if rc1 > 0.0 and rc2 > 0.0:
                z10 = mz[nrow - 1, j - 1] - rc1
                z20 = mz[nrow - 1, j] - rc2
                if abs(z10 - z20) < 0.001 * rc2:
                    ax_exp = (rc2 / rc1) ** (1.0 / fjba)

            for i in range(1, nrow):
                ia = 2 * (n_rows[i - 1] - 1)
                ib = 2 * (n_rows[i] - 1)
                fiba = float(ib - ia)

                zaa, raa = mz[i - 1, j - 1], mr[i - 1, j - 1]
                zba, rba = mz[i, j - 1], mr[i, j - 1]
                zab, rab = mz[i - 1, j], mr[i - 1, j]
                zbb, rbb = mz[i, j], mr[i, j]

                rcl = mrcz[i - 1, j - 1]
                rcr = mrcz[i - 1, j]
                rct = mrcr[i - 1, j - 1]
                rcb = mrcr[i, j - 1]

                p1x0, p1y0 = straight_line_or_circle_arc(zba, rba, zbb, rbb, rcb, 0.0, -1.0)
                p1x1, p1y1 = straight_line_or_circle_arc(zba, rba, zbb, rbb, rcb, 1.0, -1.0)
                p3x0, p3y0 = straight_line_or_circle_arc(zaa, raa, zab, rab, rct, 0.0, -1.0)
                p3x1, p3y1 = straight_line_or_circle_arc(zaa, raa, zab, rab, rct, 1.0, -1.0)

                rc21 = rc2 - rc1
                for jn in range(ja, jb + 1):
                    if ax_exp == 0.0 or abs(rc21) < 1e-30:
                        u = float(jn - ja) / fjba
                    else:
                        jja = jn - ja
                        if jja % 2 == 0:
                            rx = rc1 * (ax_exp ** float(jja))
                        else:
                            rx = 0.5 * rc1 * (ax_exp ** float(jja - 1) + ax_exp ** float(jja + 1))
                        u = (rx - rc1) / rc21

                    p1x, p1y = straight_line_or_circle_arc(zba, rba, zbb, rbb, rcb, u, -1.0)
                    p3x, p3y = straight_line_or_circle_arc(zaa, raa, zab, rab, rct, u, -1.0)

                    for in_node in range(ia, ib + 1):
                        v = 1.0 - float(in_node - ia) / fiba
                        p2x, p2y = straight_line_or_circle_arc(zba, rba, zaa, raa, rcl, v, 1.0)
                        p4x, p4y = straight_line_or_circle_arc(zbb, rbb, zab, rab, rcr, v, 1.0)

                        self.Z[jn, in_node] = (
                            (1.0 - v) * p1x + (1.0 - u) * p2x + v * p3x + u * p4x
                            - (1.0 - u) * (1.0 - v) * p1x0 - u * (1.0 - v) * p1x1
                            - (1.0 - u) * v * p3x0 - u * v * p3x1
                        )
                        self.R[jn, in_node] = (
                            (1.0 - v) * p1y + (1.0 - u) * p2y + v * p3y + u * p4y
                            - (1.0 - u) * (1.0 - v) * p1y0 - u * (1.0 - v) * p1y1
                            - (1.0 - u) * v * p3y0 - u * v * p3y1
                        )

        if self.param.axis == 1:
            self.R[:, self.ip - 1] = 0.0

        self.V = np.zeros((self.jp, self.ip), dtype=float)
        self.V0 = np.zeros((self.jp, self.ip), dtype=float)
        self.Vsp = np.zeros((self.jp, self.ip), dtype=float)
        self.fixed_mask = np.zeros((self.jp, self.ip), dtype=bool)
        self.fixed_val = np.zeros((self.jp, self.ip), dtype=float)

        self.epsr = np.ones((self.jl, self.il), dtype=float)
        self.elem_is_electrode = np.zeros((self.jl, self.il), dtype=bool)
        self.jelax = 0

        elec_block = next_table_block()
        for row in elec_block:
            if len(row) != 5:
                error_message("Wrong in electrode data (expected 5 numbers: ja jb ia ib V)")
            ja, jb, ia, ib = int(row[0]), int(row[1]), int(row[2]), int(row[3])
            ve = row[4]
            if ib == self.il + 1 and ja < jb and ja > self.jelax:
                self.jelax = ja

            jn_start, jn_end = 2 * (ja - 1), 2 * (jb - 1)
            in_start, in_end = 2 * (ia - 1), 2 * (ib - 1)
            self.fixed_mask[jn_start:jn_end + 1, in_start:in_end + 1] = True
            self.fixed_val[jn_start:jn_end + 1, in_start:in_end + 1] = ve

            if jb > ja and ib > ia:
                self.elem_is_electrode[ja - 1:jb - 1, ia - 1:ib - 1] = True

        saved_ptr = ptr
        maybe_diel = next_table_block()
        if maybe_diel and len(maybe_diel[0]) == 5:
            for row in maybe_diel:
                if len(row) != 5:
                    error_message("Wrong in dielectrics data")
                ja, jb, ia, ib = int(row[0]), int(row[1]), int(row[2]), int(row[3])
                self.epsr[ja - 1:jb - 1, ia - 1:ib - 1] = row[4]
        else:
            if maybe_diel and len(maybe_diel[0]) == 2:
                ptr = saved_ptr

        def read_boundary_1d(coords_z, coords_r, max_idx_1based):
            nonlocal ptr
            n_pts = len(coords_z)
            s_arc = np.zeros(n_pts, dtype=float)
            for k in range(1, n_pts):
                s_arc[k] = s_arc[k - 1] + math.hypot(coords_z[k] - coords_z[k - 1], coords_r[k] - coords_r[k - 1])

            while ptr < total_lines and len(parse_floats_from_line(body_lines[ptr])) == 0:
                ptr += 1

            pts = []
            while ptr < total_lines:
                vals = parse_floats_from_line(body_lines[ptr])
                ptr += 1
                if not vals:
                    if pts and pts[-1][0] == max_idx_1based:
                        break
                    continue
                if len(vals) != 2:
                    error_message("Wrong data in boundary potentials (expected: mesh_index potential)")
                ib_idx = int(vals[0])
                vb_val = vals[1]
                pts.append((ib_idx, vb_val))
                if ib_idx == max_idx_1based:
                    break

            if not pts or pts[0][0] != 1 or pts[-1][0] != max_idx_1based:
                error_message("Boundary potential indices must start at 1 and end at boundary maximum")

            v_out = np.zeros(n_pts, dtype=float)
            for p_i in range(len(pts) - 1):
                idx_a = 2 * (pts[p_i][0] - 1)
                idx_b = 2 * (pts[p_i + 1][0] - 1)
                va, vb = pts[p_i][1], pts[p_i + 1][1]
                ds_tot = s_arc[idx_b] - s_arc[idx_a]
                for k in range(idx_a, idx_b + 1):
                    frac = (s_arc[k] - s_arc[idx_a]) / ds_tot if ds_tot > 0 else 0.0
                    v_out[k] = va + frac * (vb - va)
            return v_out

        vl = read_boundary_1d(self.Z[0, :], self.R[0, :], self.il + 1)
        vo = read_boundary_1d(self.Z[:, 0], self.R[:, 0], self.jl + 1)
        vr = read_boundary_1d(self.Z[self.jp - 1, :], self.R[self.jp - 1, :], self.il + 1)

        self.fixed_mask[0, :] = True
        self.fixed_val[0, :] = vl
        self.fixed_mask[:, 0] = True
        self.fixed_val[:, 0] = vo
        self.fixed_mask[self.jp - 1, :] = True
        self.fixed_val[self.jp - 1, :] = vr

        cat_node_0 = self.cathode.it[1][1] - 1
        self.vcat = vl[cat_node_0]
        self.V[self.fixed_mask] = self.fixed_val[self.fixed_mask]

    def _read_magnetic_lens(self):
        if self.mag.iaxb == 1:
            axb_path = f"{self.param.rootm}.axb"
            if not os.path.exists(axb_path):
                error_message(f"can't open magnetic axial flux file: {axb_path}")
            print(f"     {axb_path}    ( input)")
            unit_scale = 1.0e-6 if self.param.units == 'u' else 1.0e-3
            with open(axb_path, "r", encoding="utf-8", errors="ignore") as f:
                lines = f.readlines()
            self.param.titlem = lines[0].strip() if lines else ""
            z_list, b_list = [], []
            for raw in lines[7:]:
                vals = parse_floats_from_line(raw)
                if len(vals) != 2:
                    break
                z_list.append(vals[0] * unit_scale + self.mag.zml)
                b_list.append(vals[1] * self.mag.at if self.mag.at != 0.0 else vals[1])
            self.mag.z0 = np.array(z_list, dtype=float)
            self.mag.b0 = np.array(b_list, dtype=float)
            if len(self.mag.z0) >= 4:
                self.mag.spline = CubicSpline(self.mag.z0, self.mag.b0, bc_type="natural")

    def _initialize_variables(self):
        self.param.iter = 0
        self.cathode.curold = 0.0
        self.rho = np.zeros((self.jl, self.il), dtype=float)
        self.ren = np.zeros(self.jl + 2, dtype=float)
        self.renold = np.zeros(self.jl + 2, dtype=float)
        self.ray_sigma = np.zeros(self.jl + 2, dtype=float)

        max_rays = max(self.param.ltm + 5, self.ip * 4 + 5)
        self.ray_ci = np.zeros(max_rays, dtype=float)
        self.ray_cj = np.zeros(max_rays, dtype=float)
        self.ray_temi = ['N'] * max_rays
        self.ray_kst = np.zeros(max_rays, dtype=int)
        self.ray_zct = np.zeros(max_rays, dtype=float)
        self.ray_rct = np.zeros(max_rays, dtype=float)
        self.ray_zint = np.zeros(max_rays, dtype=float)
        self.ray_rint = np.zeros(max_rays, dtype=float)
        self.ray_sint = np.zeros(max_rays, dtype=float)

        if self.jelax > 0 and self.cathode.it[1][2] == self.ip:
            self.zexit = self.Z[2 * (self.jelax - 1), self.ip - 1]
        else:
            self.zexit = self.Z[self.jp - 1, self.ip - 1]
        if self.zexit > self.zexread:
            self.zexit = self.zexread

    def _compute_mapping_coefficients(self):
        j0 = 2 * np.arange(self.jl)[:, None]
        i0 = 2 * np.arange(self.il)[None, :]

        z1, z2, z3 = self.Z[j0, i0],     self.Z[j0, i0 + 1],     self.Z[j0, i0 + 2]
        z4, z5, z6 = self.Z[j0 + 1, i0], self.Z[j0 + 1, i0 + 1], self.Z[j0 + 1, i0 + 2]
        z7, z8, z9 = self.Z[j0 + 2, i0], self.Z[j0 + 2, i0 + 1], self.Z[j0 + 2, i0 + 2]

        r1, r2, r3 = self.R[j0, i0],     self.R[j0, i0 + 1],     self.R[j0, i0 + 2]
        r4, r5, r6 = self.R[j0 + 1, i0], self.R[j0 + 1, i0 + 1], self.R[j0 + 1, i0 + 2]
        r7, r8, r9 = self.R[j0 + 2, i0], self.R[j0 + 2, i0 + 1], self.R[j0 + 2, i0 + 2]

        def build_poly(c1, c2, c3, c4, c5, c6, c7, c8, c9):
            out = np.zeros((self.jl, self.il, 9), dtype=float)
            out[:, :, 0] = c5
            out[:, :, 1] = 0.5 * (-c2 + c8)
            out[:, :, 2] = 0.5 * (c4 - c6)
            out[:, :, 3] = 0.25 * (-c1 + c3 + c7 - c9)
            out[:, :, 4] = 0.5 * (c8 - 2.0 * c5 + c2)
            out[:, :, 5] = 0.5 * (c4 - 2.0 * c5 + c6)
            out[:, :, 6] = 0.25 * (c1 - c3 - 2.0 * c4 + 2.0 * c6 + c7 - c9)
            out[:, :, 7] = 0.25 * (-c1 + 2.0 * c2 - c3 + c7 - 2.0 * c8 + c9)
            out[:, :, 8] = 0.25 * (c1 - 2.0 * c2 + c3 - 2.0 * c4 + 4.0 * c5 - 2.0 * c6 + c7 - 2.0 * c8 + c9)
            return out

        self.amap = build_poly(z1, z2, z3, z4, z5, z6, z7, z8, z9)
        self.bmap = build_poly(r1, r2, r3, r4, r5, r6, r7, r8, r9)

        z_stack = np.stack([z1, z2, z3, z4, z5, z6, z7, z8, z9], axis=-1)
        r_stack = np.stack([r1, r2, r3, r4, r5, r6, r7, r8, r9], axis=-1)
        z_min_raw, z_max_raw = z_stack.min(axis=-1), z_stack.max(axis=-1)
        r_min_raw, r_max_raw = r_stack.min(axis=-1), r_stack.max(axis=-1)
        tol_z = 0.2 * (z_max_raw - z_min_raw + 1e-12)
        tol_r = 0.2 * (r_max_raw - r_min_raw + 1e-12)

        self._np_zmin = (z_min_raw - tol_z)
        self._np_zmax = (z_max_raw + tol_z)
        self._np_rmin = (r_min_raw - tol_r)
        self._np_rmax = (r_max_raw + tol_r)

        sl_arr = np.minimum(
            2.0 * np.hypot(self.amap[:, :, 1], self.bmap[:, :, 1]),
            2.0 * np.hypot(self.amap[:, :, 2], self.bmap[:, :, 2])
        )

        self._amap_list = [[tuple(self.amap[j, i]) for i in range(self.il)] for j in range(self.jl)]
        self._bmap_list = [[tuple(self.bmap[j, i]) for i in range(self.il)] for j in range(self.jl)]
        self._el_sl_list = sl_arr.tolist()
        self._el_bbox_zmin = self._np_zmin.tolist()
        self._el_bbox_zmax = self._np_zmax.tolist()
        self._el_bbox_rmin = self._np_rmin.tolist()
        self._el_bbox_rmax = self._np_rmax.tolist()
        self._elem_elec_list = self.elem_is_electrode.tolist()

    # -------------------------------------------------------------------------
    # STEP 2: Vectorized 9-Node FEM Stiffness Matrix Assembly
    # -------------------------------------------------------------------------
    def set_fe_coefficients(self):
        print("\nStep 2 - Setting Finite Element Coefficients\n")

        jm = 2 * np.arange(self.jl)[:, None] + 1
        iu = 2 * np.arange(self.il)[None, :]
        ilow = iu + 2
        dl = np.hypot(self.Z[jm, iu] - self.Z[jm, ilow], self.R[jm, iu] - self.R[jm, ilow])
        if self.param.sym == 1:
            self.elem_area = 0.5 * (self.R[jm, iu] + self.R[jm, ilow]) * dl
        else:
            self.elem_area = dl

        xg = np.array([-0.861136311594053, -0.339981043584856,
                        0.339981043584856,  0.861136311594053])
        wg = np.array([ 0.347854845137454,  0.652145154862546,
                        0.652145154862546,  0.347854845137454])

        gp_x = np.zeros(16)
        gp_y = np.zeros(16)
        gp_w = np.zeros(16)
        gp_N = np.zeros((16, 9))
        gp_dNu = np.zeros((16, 9))
        gp_dNv = np.zeros((16, 9))

        gp = 0
        for ny in range(NG):
            eta = xg[ny]
            Nv = [0.5 * eta * (eta + 1.0), 1.0 - eta * eta, 0.5 * eta * (eta - 1.0)]
            dNv = [eta + 0.5, -2.0 * eta, eta - 0.5]
            for mx in range(NG):
                xi = xg[mx]
                Nu = [0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)]
                dNu = [xi - 0.5, -2.0 * xi, xi + 0.5]
                gp_x[gp] = xi
                gp_y[gp] = eta
                gp_w[gp] = wg[mx] * wg[ny]
                loc = 0
                for k_u in range(3):
                    for k_v in range(3):
                        gp_N[gp, loc] = Nu[k_u] * Nv[k_v]
                        gp_dNu[gp, loc] = dNu[k_u] * Nv[k_v]
                        gp_dNv[gp, loc] = Nu[k_u] * dNv[k_v]
                        loc += 1
                gp += 1

        self._gp_N = gp_N

        n_elem = self.jl * self.il
        A = self.amap.reshape(n_elem, 9)
        B = self.bmap.reshape(n_elem, 9)
        x = gp_x[None, :]
        y = gp_y[None, :]
        w = gp_w[None, :]

        dz_du = (A[:, 1:2] + A[:, 3:4]*y + 2.0*A[:, 4:5]*x + A[:, 6:7]*y*y
                 + 2.0*A[:, 7:8]*x*y + 2.0*A[:, 8:9]*x*y*y)
        dz_dv = (A[:, 2:3] + A[:, 3:4]*x + 2.0*A[:, 5:6]*y + A[:, 6:7]*x*y
                 + A[:, 7:8]*x*x + 2.0*A[:, 8:9]*x*x*y)
        # Note exact dz_dv term 2*a[6]*x*y:
        dz_dv = (A[:, 2:3] + A[:, 3:4]*x + 2.0*A[:, 5:6]*y + 2.0*A[:, 6:7]*x*y
                 + A[:, 7:8]*x*x + 2.0*A[:, 8:9]*x*x*y)
        dr_du = (B[:, 1:2] + B[:, 3:4]*y + 2.0*B[:, 4:5]*x + B[:, 6:7]*y*y
                 + 2.0*B[:, 7:8]*x*y + 2.0*B[:, 8:9]*x*y*y)
        dr_dv = (B[:, 2:3] + B[:, 3:4]*x + 2.0*B[:, 5:6]*y + 2.0*B[:, 6:7]*x*y
                 + B[:, 7:8]*x*x + 2.0*B[:, 8:9]*x*x*y)

        detJ = dz_du * dr_dv - dz_dv * dr_du
        absJ = np.abs(detJ)

        if self.param.sym == 1:
            r0 = (B[:, 0:1] + B[:, 1:2]*x + B[:, 2:3]*y + B[:, 3:4]*x*y + B[:, 4:5]*x*x
                  + B[:, 5:6]*y*y + B[:, 6:7]*x*y*y + B[:, 7:8]*x*x*y + B[:, 8:9]*x*x*y*y)
            r0 = np.maximum(0.0, r0)
        else:
            r0 = np.ones_like(absJ)

        rJ_w = r0 * absJ * w
        self._elem_gauss_rJ_w = rJ_w
        self.elem_vol_no2pi = rJ_w.sum(axis=1).reshape(self.jl, self.il)

        invJ = 1.0 / detJ
        dN_dz = (dr_dv[:, :, None] * gp_dNu[None, :, :] - dr_du[:, :, None] * gp_dNv[None, :, :]) * invJ[:, :, None]
        dN_dr = (-dz_dv[:, :, None] * gp_dNu[None, :, :] + dz_du[:, :, None] * gp_dNv[None, :, :]) * invJ[:, :, None]

        perm_e = (self.epsr.ravel() * self.const.e0)[:, None]
        weight = (perm_e * rJ_w)[:, :, None, None]

        Ke_all = np.sum(
            weight * (dN_dz[:, :, :, None] * dN_dz[:, :, None, :] + dN_dr[:, :, :, None] * dN_dr[:, :, None, :]),
            axis=1
        )

        j_grid, i_grid = np.meshgrid(2 * np.arange(self.jl), 2 * np.arange(self.il), indexing="ij")
        j_base = j_grid.ravel()[:, None]
        i_base = i_grid.ravel()[:, None]
        du_off = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2])[None, :]
        dv_off = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2])[None, :]
        elem_dofs = (j_base + du_off) * self.ip + (i_base + dv_off)
        self._elem_dofs = elem_dofs

        rows = np.repeat(elem_dofs, 9, axis=1).ravel()
        cols = np.tile(elem_dofs, (1, 9)).ravel()
        vals = Ke_all.ravel()

        n_dofs = self.jp * self.ip
        K_full = sparse.csc_matrix((vals, (rows, cols)), shape=(n_dofs, n_dofs))

        fixed_flat = self.fixed_mask.ravel()
        self.free_indices = np.where(~fixed_flat)[0]
        fixed_indices = np.where(fixed_flat)[0]

        self.K_free = K_full[self.free_indices, :][:, self.free_indices].tocsc()
        self._solve_lu = factorized(self.K_free)

        K_fc = K_full[self.free_indices, :][:, fixed_indices]
        self.rhs_dirichlet = -K_fc.dot(self.fixed_val.ravel()[fixed_indices])

    # -------------------------------------------------------------------------
    # STEP 3a: Solve Potential Distribution
    # -------------------------------------------------------------------------
    def compute_potential_distribution(self, q_nodal=None):
        rhs = self.rhs_dirichlet.copy()
        if q_nodal is not None:
            rhs += q_nodal.ravel()[self.free_indices]

        v_free = self._solve_lu(rhs)
        denom = float(np.linalg.norm(rhs))
        residual = float(np.linalg.norm(self.K_free.dot(v_free) - rhs) / (denom if denom > 1e-30 else 1.0))
        print(f"     Computing field :   Sparse LU Solve     Error {residual:.2e}")

        v_new = self.fixed_val.ravel().copy()
        v_new[self.free_indices] = v_free
        self.V = v_new.reshape((self.jp, self.ip))

        if self.param.iter == 0:
            self.V0 = self.V.copy()
        else:
            self.Vsp = self.V - self.V0

    # -------------------------------------------------------------------------
    # STEP 3b: Exact Cathode Surface Fields, Emission & Ray-Tube Currents
    # -------------------------------------------------------------------------
    def _setup_cathode_discretization(self):
        """Exact port of C set_cumulative_lengths_on_cathode()."""
        kt = self.cathode.kt
        ip1 = self.ip - 1
        ic0 = ip1 * kt
        n_sub = ic0 + 2

        self.cathode.arc = np.zeros(n_sub)
        self.cathode.rc = np.zeros(n_sub)
        self.cathode.zc = np.zeros(n_sub)
        self.cathode.si = np.zeros(n_sub)
        self.cathode.sis = np.zeros(n_sub)
        self.cathode.hc = np.zeros(n_sub)
        self.cathode.ec0 = np.zeros(n_sub)
        self.cathode.vc0 = np.zeros(n_sub)
        self.cathode.ec = np.zeros(n_sub)
        self.cathode.vc = np.zeros(n_sub)
        self.cathode.cj = np.zeros(n_sub)
        self.cathode.cj0 = np.zeros(n_sub)
        self.cathode.ci = np.zeros(n_sub)
        self.cathode.iqc = np.zeros(n_sub, dtype=int)
        self.cathode.vqc = np.zeros(n_sub, dtype=float)
        self.cathode.kst = np.zeros(n_sub, dtype=int)
        self.cathode.etype = ['N'] * n_sub

        self.cathode.arc[ic0 + 1] = 0.0
        self.cathode.rc[ic0 + 1] = 0.0
        self.cathode.sis[ic0 + 1] = 0.0
        self.cathode.iqc[ic0 + 1] = self.il
        self.cathode.vqc[ic0 + 1] = 1.0

        ic = ic0
        warc = 0.0
        for i_semi in range(ip1, 0, -1):
            rc0 = self.cathode.rcc[i_semi]
            za0, ra0 = self.Z[0, i_semi], self.R[0, i_semi]
            zb0, rb0 = self.Z[0, i_semi - 1], self.R[0, i_semi - 1]
            wid = math.hypot(zb0 - za0, rb0 - ra0) / float(kt)

            for k in range(1, kt + 1):
                fac = (float(k) - 0.5) / float(kt)
                if rc0 == 0.0:
                    zk = za0 + fac * (zb0 - za0)
                    rk = ra0 + fac * (rb0 - ra0)
                else:
                    zm, rm = 0.5 * (za0 + zb0), 0.5 * (ra0 + rb0)
                    dz, dr = zb0 - zm, rb0 - rm
                    dl = math.hypot(dz, dr)
                    d0 = math.sqrt(max(0.0, rc0 * rc0 - dl * dl))
                    signrc = 1.0 if rc0 > 0.0 else -1.0
                    z0 = zm - d0 * dr * signrc / dl
                    r0 = rm + d0 * dz * signrc / dl
                    alphaa = math.atan2(abs(ra0 - r0), abs(za0 - z0))
                    alphab = math.atan2(abs(rb0 - r0), abs(zb0 - z0))
                    if abs(alphab - alphaa) > self.const.pi:
                        if alphaa < alphab:
                            alphaa += 2.0 * self.const.pi
                        else:
                            alphab += 2.0 * self.const.pi
                    alp = alphaa + fac * (alphab - alphaa)
                    zk = z0 + rc0 * signrc * math.cos(alp)
                    rk = r0 + rc0 * signrc * math.sin(alp)

                rk = max(0.0, rk)
                self.cathode.si[ic] = (2.0 * self.const.pi * rk * wid) if self.param.sym == 1 else wid
                self.cathode.sis[ic] = self.cathode.sis[ic + 1] + self.cathode.si[ic]
                warc += wid
                self.cathode.arc[ic] = warc
                self.cathode.rc[ic] = rk
                self.cathode.zc[ic] = zk
                if 2 * (i_semi // 2) == i_semi:
                    self.cathode.vqc[ic] = 0.0 - float(kt - k) / float(kt)
                else:
                    self.cathode.vqc[ic] = 1.0 - float(kt - k) / float(kt)
                self.cathode.iqc[ic] = (i_semi + 1) // 2
                ic -= 1

        self.ray_sem = np.zeros(self.ip + 2, dtype=float)
        self.ray_sem[self.ip] = 0.0
        for i_semi in range(ip1, 0, -1):
            k = i_semi * kt
            darc = kt * (self.cathode.arc[k - 1] - self.cathode.arc[k]) if k > 1 else self.cathode.arc[1]
            self.ray_sem[i_semi] = self.ray_sem[i_semi + 1] + darc

    def _evaluate_cathode_fields(self, V_arr):
        kt = self.cathode.kt
        ip1 = self.ip - 1
        n_sub = ip1 * kt + 2
        ec = np.zeros(n_sub)
        vc = np.zeros(n_sub)

        j_diode = 2 if self.param.sym == 1 else 1
        min_semi = self.cathode.it[self.cathode.num][1]
        Z_diode = self.Z[j_diode].tolist()
        R_diode = self.R[j_diode].tolist()
        V_diode = V_arr[j_diode].tolist()

        ic = ip1 * kt
        for i_semi in range(ip1, min_semi - 1, -1):
            rc0 = self.cathode.rcc[i_semi]
            za0, ra0 = self.Z[0, i_semi], self.R[0, i_semi]
            zb0, rb0 = self.Z[0, i_semi - 1], self.R[0, i_semi - 1]

            za1, ra1 = Z_diode[i_semi], R_diode[i_semi]
            zb1, rb1 = Z_diode[i_semi - 1], R_diode[i_semi - 1]
            va1 = V_diode[i_semi] - self.vcat
            vb1 = V_diode[i_semi - 1] - self.vcat

            z0_c = r0_c = rci = signrc = 0.0
            if rc0 != 0.0:
                zm, rm = 0.5 * (za0 + zb0), 0.5 * (ra0 + rb0)
                dz, dr = zb0 - zm, rb0 - rm
                dl = math.hypot(dz, dr)
                d0 = math.sqrt(max(0.0, rc0 * rc0 - dl * dl))
                signrc = 1.0 if rc0 > 0.0 else -1.0
                z0_c = zm - d0 * dr * signrc / dl
                r0_c = rm + d0 * dz * signrc / dl
                rci = 0.5 * signrc * (math.hypot(za1 - z0_c, ra1 - r0_c) + math.hypot(zb1 - z0_c, rb1 - r0_c))

            for k in range(1, kt + 1):
                fac = (k - 0.5) / kt
                if rc0 == 0.0:
                    z01 = za0 + fac * (zb0 - za0)
                    r01 = ra0 + fac * (rb0 - ra0)
                    z0n = za1 + fac * (zb1 - za1)
                    r0n = ra1 + fac * (rb1 - ra1)
                else:
                    aa = arctan2_safe(ra0 - r0_c, za0 - z0_c)
                    ab = arctan2_safe(rb0 - r0_c, zb0 - z0_c)
                    if abs(ab - aa) >= self.const.pi:
                        if aa < ab:
                            aa += 2.0 * self.const.pi
                        else:
                            ab += 2.0 * self.const.pi
                    alp = aa + fac * (ab - aa)
                    z01 = z0_c + rc0 * signrc * math.cos(alp)
                    r01 = r0_c + rc0 * signrc * math.sin(alp)

                    aa1 = arctan2_safe(ra1 - r0_c, za1 - z0_c)
                    ab1 = arctan2_safe(rb1 - r0_c, zb1 - z0_c)
                    if abs(ab1 - aa1) > self.const.pi:
                        if aa1 < ab1:
                            aa1 += 2.0 * self.const.pi
                        else:
                            ab1 += 2.0 * self.const.pi
                    alp1 = aa1 + fac * (ab1 - aa1)
                    z0n = z0_c + rci * signrc * math.cos(alp1)
                    r0n = r0_c + rci * signrc * math.sin(alp1)

                h1x = math.hypot(z0n - z01, r0n - r01)
                v1x = va1 + fac * (vb1 - va1)

                h2x = 1.0e30
                v2x = v1x
                if rc0 == 0.0:
                    dz_s, dr_s = zb0 - za0, rb0 - ra0
                    dl_s = max(1e-15, math.hypot(dz_s, dr_s))
                    h0_est = max(h1x * 2.0, 1e-3)
                    zn_dir = z01 + h0_est * dr_s / dl_s
                    rn_dir = r01 - h0_est * dz_s / dl_s
                else:
                    zn_dir, rn_dir = z0n, r0n

                for m_i in range(self.ip - 1):
                    x3, y3 = Z_diode[m_i], R_diode[m_i]
                    x4, y4 = Z_diode[m_i + 1], R_diode[m_i + 1]
                    xc, yc = set_intersection_between_two_lines(z01, r01, zn_dir, rn_dir, x3, y3, x4, y4)
                    if (x3 - xc) * (x4 - xc) <= 1e-20 and (y3 - yc) * (y4 - yc) <= 1e-20:
                        h2x = math.hypot(xc - z01, yc - r01)
                        h3c = math.hypot(xc - x3, yc - y3)
                        h4c = math.hypot(xc - x4, yc - y4)
                        v2x = V_diode[m_i] + (V_diode[m_i + 1] - V_diode[m_i]) * h3c / max(1e-20, h3c + h4c) - self.vcat
                        break

                if rc0 != 0.0:
                    h2x = math.hypot(z0n - z01, r0n - r01)

                if h2x < h1x:
                    h, vax = max(1e-12, h2x), v2x
                else:
                    h, vax = max(1e-12, h1x), v1x

                vc[ic] = vax
                ec[ic] = (vax * (rc0 + h) / (rc0 * h)) if (self.param.sym == 1 and rc0 > 0.0) else (vax / h)
                self.cathode.hc[ic] = h
                ic -= 1

        return ec, vc

    def _calculate_point_current_density(self, ec_val: float, vc_val: float, i_semi: int, ic: int) -> float:
        if vc_val <= 0.0:
            self.cathode.etype[ic] = 'N'
            self.cathode.kst[ic] = 0
            return 0.0

        icat = 0
        for n in range(1, self.cathode.num + 1):
            if self.cathode.it[n][1] <= i_semi < self.cathode.it[n][2]:
                icat = n
                break
        if icat == 0:
            self.cathode.etype[ic] = 'N'
            self.cathode.kst[ic] = 0
            return 0.0

        c = self.const
        cjm = 0.0
        etype = 'N'

        if self.param.electron == 'y':
            if self.cathode.cjab[icat] > 0.0:
                cjm = self.cathode.cjab[icat]
                etype = 'R'
            else:
                A = self.cathode.a[icat]
                Tc = self.cathode.tc[icat]
                W = self.cathode.w[icat]
                ec_pos = max(0.0, ec_val)

                exp_arg1 = -11608.7 * W / Tc + 0.4403 * math.sqrt(ec_pos) / Tc
                cj1 = A * (Tc ** 2) * math.exp(min(100.0, exp_arg1))

                cj2 = 0.0
                if ec_pos >= 1.0e8:
                    hem = c.h / math.sqrt(2.0 * c.e * c.m)
                    lam = hem / math.sqrt(W)
                    d0 = 0.25 * c.e * ec_pos / c.pi
                    d = d0 * lam
                    ad2 = A * (d ** 2) / (c.k ** 2)
                    y = math.sqrt(d0 / c.e0) / W
                    if y < 1.0:
                        v_fn = 1.0 - (y ** 1.69)
                        t_fn = 1.0 + 0.1107 * (y ** 1.33)
                        b_fn = 2.0 * v_fn / (3.0 * t_fn)
                        cj2 = ad2 * math.exp(max(-200.0, -b_fn * c.e * W / d))
                        p = c.k * Tc / d
                        if p < 1.0e-3:
                            sp = 1.0
                        elif p <= 0.7:
                            sp = (c.pi * p) / math.sin(c.pi * p)
                        else:
                            sp = (0.7 * c.pi) / math.sin(0.7 * c.pi)
                        cj2 *= sp

                cj3 = 0.0
                sq = 1.0
                if ec_pos > 0.0:
                    dphi = math.sqrt(0.25 * c.e * ec_pos / (c.pi * c.e0))
                    c_es = c.h * ec_pos * math.sqrt(c.e) / (2.0 * (c.pi ** 2) * math.sqrt(c.m * dphi))
                    q = c_es / (c.k * Tc)
                    if q < 1.0e-3:
                        sq = 1.0
                    elif q <= 0.7:
                        sq = (c.pi * q) / math.sin(c.pi * q)
                    else:
                        sq = (0.7 * c.pi) / math.sin(0.7 * c.pi)
                    cj3 = cj1 * sq

                if cj1 >= cj2 and cj1 >= cj3:
                    cjm, etype = cj1, 'R'
                elif cj2 >= cj3:
                    cjm, etype = cj2, 'F'
                else:
                    cjm = cj3
                    etype = 'R' if sq < 1.05 else 'E'

        elif self.param.gion == 'y':
            b_g, c_g = 4.6e7, 7.6e-4
            ec0 = max(1e-6, 0.01 * ec_val)
            vce = self.param.vion - c_g * math.sqrt(ec0)
            if vce < 0.0:
                error_message("Electric field too high in Gas Ion Emission model")
            vwe = (self.param.vion - self.cathode.w[icat]) / ec0
            cjm = 1.0e4 * self.param.aion * math.exp(max(-200.0, -b_g * math.sqrt(math.sqrt(vce)) * vwe))
            etype = 'I'

        elif self.param.lmis == 'y':
            if ec_val >= 0.0:
                cf = math.sqrt(c.e / (4.0 * c.pi * c.e0))
                q = max(0.0, self.lmis.h + self.param.eion * self.lmis.vi - self.lmis.w - cf * math.sqrt(ec_val))
                cjm = self.lmis.coef * math.exp(max(-200.0, -c.e * q / (c.k * self.lmis.t)))
            etype = 'L'

        hc = self.cathode.hc[ic]
        cj0 = 4.0 * c.e0 * math.sqrt(2.0 * self.param.eta) * vc_val * math.sqrt(vc_val) / (9.0 * hc * hc)

        if etype == 'R' and cj0 > 0 and (cjm / cj0) < 0.33:
            etype = 'N'

        if cj0 < cjm:
            cjc = cj0
            etype = 'S'
            self.cathode.kst[ic] = 1
        else:
            cjc = cjm
            self.cathode.kst[ic] = 0

        self.cathode.etype[ic] = etype
        return cjc

    def _compute_surface_currents(self, ec_arr, vc_arr, pedge_factor: float = None):
        kt = self.cathode.kt
        ip1 = self.ip - 1
        ic_max = ip1 * kt
        self.cathode.cj.fill(0.0)
        self.cathode.ci.fill(0.0)

        cur = 0.0
        ic = ic_max
        min_semi = self.cathode.it[self.cathode.num][1]
        si_arr = self.cathode.si
        for i_semi in range(ip1, min_semi - 1, -1):
            for _ in range(1, kt + 1):
                val = self._calculate_point_current_density(ec_arr[ic], vc_arr[ic], i_semi, ic)
                self.cathode.cj[ic] = val
                cur += val * si_arr[ic]
                self.cathode.ci[ic] = cur
                ic -= 1
        if ic > 0:
            self.cathode.ci[1:ic + 1] = cur

        if self.param.lmis == 'y' and self.lmis.icur == 1 and cur > 0.0:
            fac = self.lmis.cur / cur
            self.lmis.coefx = fac * self.lmis.coef
            self.cathode.cj *= fac
            self.cathode.ci *= fac
            cur = self.lmis.cur

        pe = self.param.pedge if pedge_factor is None else pedge_factor
        self._set_emission_edge(pe)
        return self.cathode.cur

    def _set_emission_edge(self, pedge_val: float):
        """Exact port of C set_emission_edge()."""
        kt = self.cathode.kt
        ip1 = self.ip - 1
        ic0 = ip1 * kt
        min_semi = self.cathode.it[self.cathode.num][1]
        ic1 = (min_semi - 1) * kt + 1
        cur = self.cathode.ci[ic1]

        self.icutoff = 0
        if cur == 0.0:
            self.cathode.ic0 = ic0
            self.cathode.icd = ic0 + 1
            self.cathode.cur = 0.0
            self.icutoff = 1
        else:
            l_ptr = ic0
            found0 = False
            for i_semi in range(ip1, min_semi - 1, -1):
                for k in range(1, kt + 1):
                    if self.cathode.ci[l_ptr] > 0.0:
                        self.ray_icd = i_semi
                        self.cathode.icd = l_ptr + 1
                        fac = float(k - 1) / float(kt)
                        self.cathode.zedge_min = self.Z[0, i_semi] + fac * (self.Z[0, i_semi - 1] - self.Z[0, i_semi])
                        self.cathode.redge_min = self.R[0, i_semi] + fac * (self.R[0, i_semi - 1] - self.R[0, i_semi])
                        found0 = True
                        break
                    l_ptr -= 1
                if found0:
                    break

            l_ptr = ic0
            kc = False
            for i_semi in range(ip1, min_semi - 1, -1):
                for k in range(1, kt + 1):
                    if self.cathode.ci[l_ptr] >= pedge_val * cur:
                        self.ray_ic0 = i_semi
                        self.cathode.ic0 = l_ptr
                        self.cathode.cur = self.cathode.ci[l_ptr]
                        fac = float(k) / float(kt)
                        self.cathode.zedge = self.Z[0, i_semi] + fac * (self.Z[0, i_semi - 1] - self.Z[0, i_semi])
                        self.cathode.redge = self.R[0, i_semi] + fac * (self.R[0, i_semi - 1] - self.R[0, i_semi])
                        kc = True
                        break
                    l_ptr -= 1
                if kc:
                    break

        if self.param.iter == 0:
            self.cathode.curold = self.cathode.cur
            self.ray_dsem = self.cathode.arc[self.cathode.ic0] / float(self.param.ltm)

    def _compute_current_density_for_ray_tubes(self):
        """Exact port of C compute_current_density_for_ray_tubes()."""
        kt = self.cathode.kt
        ip1 = self.ip - 1
        self.ray_lti = self.param.ltm
        l_ray = 0
        seml = self.ray_dsem
        arc0 = self.cathode.arc[self.cathode.ic0]
        eps = 0.001 * max(1e-20, seml)

        ci_cum = np.zeros(self.param.ltm + 5, dtype=float)
        si_cum = np.zeros(self.param.ltm + 5, dtype=float)
        self.ray_ci.fill(0.0)
        self.ray_cj.fill(0.0)

        for i_semi in range(ip1, self.ray_ic0 - 1, -1):
            while True:
                if seml > self.ray_sem[i_semi] + eps:
                    break
                l_ray += 1
                k0 = (i_semi - 1) * kt
                for k in range(kt, 0, -1):
                    if seml <= self.cathode.arc[k0 + k] + eps and seml >= self.cathode.arc[k0 + k + 1] - eps:
                        denom = self.cathode.arc[k0 + k] - self.cathode.arc[k0 + k + 1]
                        factori = (seml - self.cathode.arc[k0 + k + 1]) / denom if denom != 0.0 else 0.0
                        w_interp = (factori * factori) if self.param.sym == 1 else factori
                        ci_cum[l_ray] = self.cathode.ci[k0 + k + 1] + w_interp * (self.cathode.ci[k0 + k] - self.cathode.ci[k0 + k + 1])
                        si_cum[l_ray] = self.cathode.sis[k0 + k + 1] + w_interp * (self.cathode.sis[k0 + k] - self.cathode.sis[k0 + k + 1])
                        self.ray_temi[l_ray] = self.cathode.etype[k0 + k]
                        self.ray_kst[l_ray] = self.cathode.kst[k0 + k]
                        self.ray_ci[l_ray] = ci_cum[l_ray] - ci_cum[l_ray - 1]
                        dsi = si_cum[l_ray] - si_cum[l_ray - 1]
                        self.ray_cj[l_ray] = self.ray_ci[l_ray] / dsi if dsi > 0.0 else 0.0
                        break

                dsem0 = self.ray_dsem if (seml + self.ray_dsem < arc0) else (arc0 - seml)
                if seml >= arc0:
                    self.ray_lti = l_ray
                if l_ray >= self.ray_lti:
                    break
                seml += dsem0

            if l_ray >= self.ray_lti:
                break

    def compute_cathode_current_densities(self):
        if self.param.iter == 0:
            self._setup_cathode_discretization()
            self.cathode.ec0, self.cathode.vc0 = self._evaluate_cathode_fields(self.V0)
            self._compute_surface_currents(self.cathode.ec0, self.cathode.vc0, self.param.pedge)
            if self.param.lp == 'p':
                self.cathode.cj0 = self.cathode.cj.copy()
                self.cathode.err_cur0 = self.cathode.err_cur
            if self.param.sym == 1 and self.param.lp == 'p':
                self._reset_potentials_adjacent_to_cathode()
        else:
            ec_full, vc_full = self._evaluate_cathode_fields(self.V)
            dec = ec_full - self.cathode.ec0
            dvc = vc_full - self.cathode.vc0

            curp = self.cathode.curold
            factor0 = 0.0
            c0 = self._compute_surface_currents(self.cathode.ec0, self.cathode.vc0, 1.0)
            eps0 = c0 - factor0 * curp

            factor1 = 1.0
            for _ in range(20):
                c1 = self._compute_surface_currents(self.cathode.ec0 + factor1 * dec,
                                                    self.cathode.vc0 + factor1 * dvc, 1.0)
                eps1 = c1 - factor1 * curp
                if eps1 <= 0.0:
                    break
                factor1 *= 2.0

            factorx = 0.5 * (factor0 + factor1)
            for _ in range(35):
                factorx = 0.5 * (factor0 + factor1)
                cx = self._compute_surface_currents(self.cathode.ec0 + factorx * dec,
                                                    self.cathode.vc0 + factorx * dvc, 1.0)
                epsx = cx - factorx * curp
                if abs(epsx) < 0.5 * self.param.epsc * max(1e-20, curp):
                    break
                if epsx * eps0 < 0.0:
                    factor1 = factorx
                else:
                    factor0, eps0 = factorx, epsx

            self.cathode.factor = factorx
            self.V = self.V0 + factorx * self.Vsp
            self.cathode.ec = self.cathode.ec0 + factorx * dec
            self.cathode.vc = self.cathode.vc0 + factorx * dvc
            self._compute_surface_currents(self.cathode.ec, self.cathode.vc, self.param.pedge)

            # 직전 반복의 err_cur vs err_cur0 비교로 완화 계수 c 조정 (원본 C 동일 순서)
            if abs(self.cathode.err_cur) > 1.5 * abs(self.cathode.err_cur0):
                self.cathode.c *= 0.8
            elif self.param.iter >= 10 and abs(self.cathode.err_cur) > 1.25 * abs(self.cathode.err_cur0):
                self.cathode.c *= 0.8
            elif self.param.iter >= 20 and abs(self.cathode.err_cur) > abs(self.cathode.err_cur0):
                self.cathode.c *= 0.8

            ipk = (self.ip - 1) * self.cathode.kt
            c_rel = self.cathode.c
            idx_slice = slice(self.cathode.ic0, ipk + 1)
            self.cathode.cj[idx_slice] = c_rel * self.cathode.cj[idx_slice] + (1.0 - c_rel) * self.cathode.cj0[idx_slice]

            cur_acc = 0.0
            for idx in range(ipk, self.cathode.ic0 - 1, -1):
                cur_acc += self.cathode.cj[idx] * self.cathode.si[idx]
                self.cathode.ci[idx] = cur_acc
            if self.cathode.ic0 > 1:
                self.cathode.ci[1:self.cathode.ic0] = cur_acc

            self._set_emission_edge(1.0)
            self.cathode.cj0 = self.cathode.cj.copy()
            self.cathode.err_cur0 = self.cathode.err_cur
            # 주의: curold 갱신과 새 err_cur 계산은 원본 C와 동일하게 _check_converged()에서 수행!

            if self.param.sym == 1:
                self._reset_potentials_adjacent_to_cathode()

        if self.param.sc == 't':
            self._compute_current_density_for_ray_tubes()

    def _reset_potentials_adjacent_to_cathode(self):
        """Exact port of C reset_potentials_adjacent_to_cathode()."""
        kt = self.cathode.kt
        ip1 = self.ip - 1
        ic = ip1 * kt
        c_pow = 0.5 ** 1.3333333333
        # C 1-based i from ele.ip down to ray.ic0 + 1 -> 0-based i_node = i - 1
        for i_1b in range(self.ip, self.ray_ic0, -1):
            kst_flag = self.cathode.kst[ic] if i_1b == self.ip else self.cathode.kst[ic + 1]
            i_node = i_1b - 1
            if kst_flag == 1 and not self.fixed_mask[1, i_node]:
                self.V[1, i_node] = (self.V[2, i_node] - self.vcat) * c_pow + self.vcat
            ic -= kt
            if ic < self.cathode.ic0:
                break

    # -------------------------------------------------------------------------
    # STEP 3c: Exact Initial Trajectory Conditions, Thermal Ray & Flow-Tube SC
    # -------------------------------------------------------------------------
    def _set_initial_conditions_for_trajectories(self, kk: int):
        """Exact port of C set_initial_conditions_for_trajectories()."""
        ip1 = self.ip - 1
        h0 = self.Z[1, self.ip - 1] - self.Z[0, self.ip - 1]
        arc0 = self.cathode.arc[self.cathode.ic0]

        ic = ip1 * self.cathode.kt
        kkt = self.cathode.kt // max(1, self.kk_direct)

        self.ray_ci[0] = 0.0
        l_ray = 0
        seml = self.ray_dsem

        for i_semi in range(ip1, self.ray_ic0 - 1, -1):
            l0 = l_ray
            rc0 = self.cathode.rcc[i_semi]
            icat = 0
            for n in range(1, self.cathode.num + 1):
                if self.cathode.it[n][1] <= i_semi < self.cathode.it[n][2]:
                    icat = n
                    break

            if icat > 0:
                if self.param.lp == 'l':
                    uint = 0.1
                else:
                    if self.param.sc == 't':
                        if self.ray_kst[l_ray + 1]:
                            uint = 2.0
                        else:
                            uint = 1.0 if self.ray_temi[l_ray + 1] == 'R' else 0.1
                    else:
                        if self.cathode.kst[ic]:
                            uint = 2.0
                        else:
                            uint = 1.0 if self.cathode.etype[ic] == 'R' else 0.1

                if self.cathode.it[1][2] < self.ip:
                    uint = 0.1
                stc = uint * h0

                za0, ra0 = self.Z[0, i_semi], self.R[0, i_semi]
                zb0, rb0 = self.Z[0, i_semi - 1], self.R[0, i_semi - 1]

                if self.param.sc == 'm':
                    dfac = 1.0 / float(self.kk_direct)
                    fac = 0.5 * dfac
                    for _ in range(self.kk_direct):
                        l_ray += 1
                        self._place_ray_start(l_ray, za0, ra0, zb0, rb0, rc0, fac, stc)
                        fac += dfac
                else:
                    while True:
                        if seml > 1.0001 * self.ray_sem[i_semi]:
                            break
                        l_ray += 1
                        if l_ray > self.param.ltm:
                            l_ray = self.param.ltm
                            break
                        denom = self.ray_sem[i_semi] - self.ray_sem[i_semi + 1]
                        fac = (seml - self.ray_sem[i_semi + 1]) / denom if denom != 0.0 else 0.0
                        # Re-evaluate stc for exact l_ray index in Flow-Tube mode
                        if self.param.lp != 'l' and self.cathode.it[1][2] >= self.ip:
                            uint_l = 2.0 if self.ray_kst[l_ray] else (1.0 if self.ray_temi[l_ray] == 'R' else 0.1)
                            stc = uint_l * h0
                        self._place_ray_start(l_ray, za0, ra0, zb0, rb0, rc0, fac, stc)

                        dsem0 = self.ray_dsem if (seml + self.ray_dsem < arc0) else (arc0 - seml)
                        if seml < arc0 and l_ray < self.ray_lti:
                            seml += dsem0
                        else:
                            break

            if self.param.sc == 'm':
                l_ray = l0
                n1 = 0
                for k_sub in range(1, self.kk_direct + 1):
                    n0 = n1 + 1
                    n1 = self.cathode.kt if k_sub == self.kk_direct else k_sub * kkt
                    cur_acc = 0.0
                    for _ in range(n0, n1 + 1):
                        cur_acc += self.cathode.cj[ic] * self.cathode.si[ic]
                        ic -= 1
                    if icat > 0:
                        l_ray += 1
                        self.ray_ci[l_ray] = cur_acc

        if self.param.sc == 'm':
            self.ray_lti = l_ray
            if kk == 1:
                tot_c = float(np.sum(self.ray_ci[1:self.ray_lti + 1]))
                if tot_c != 0.0:
                    self.ray_ci[1:self.ray_lti + 1] *= (self.cathode.cur / tot_c)

    def _place_ray_start(self, l_idx: int, za0, ra0, zb0, rb0, rc0, factor, stc):
        if rc0 == 0.0:
            zba0 = za0 + factor * (zb0 - za0)
            rba0 = ra0 + factor * (rb0 - ra0)
            dz, dr = zb0 - za0, rb0 - ra0
            dl = max(1e-15, math.hypot(dz, dr))
            self.ray_zct[l_idx] = zba0
            self.ray_rct[l_idx] = rba0
            self.ray_zint[l_idx] = zba0 + stc * dr / dl
            self.ray_rint[l_idx] = rba0 - stc * dz / dl
            self.ray_sint[l_idx] = -dz / dl
        else:
            zm, rm = 0.5 * (za0 + zb0), 0.5 * (ra0 + rb0)
            dz, dr = zb0 - zm, rb0 - rm
            dl = math.hypot(dz, dr)
            d0 = math.sqrt(max(0.0, rc0 * rc0 - dl * dl))
            signrc = -1.0 if rc0 < 0.0 else 1.0
            z0 = zm - signrc * d0 * dr / dl
            r0 = rm + signrc * d0 * dz / dl
            alphaa = arctan2_safe(ra0 - r0, za0 - z0)
            alphab = arctan2_safe(rb0 - r0, zb0 - z0)
            if abs(alphab - alphaa) >= self.const.pi:
                if alphaa < alphab:
                    alphaa += 2.0 * self.const.pi
                else:
                    alphab += 2.0 * self.const.pi
            alpha = alphaa + factor * (alphab - alphaa)
            self.ray_zct[l_idx] = z0 + signrc * rc0 * math.cos(alpha)
            self.ray_rct[l_idx] = r0 + signrc * rc0 * math.sin(alpha)
            self.ray_zint[l_idx] = z0 + signrc * (rc0 + stc) * math.cos(alpha)
            self.ray_rint[l_idx] = r0 + signrc * (rc0 + stc) * math.sin(alpha)
            self.ray_sint[l_idx] = signrc * math.sin(alpha)

    def _locate_and_eval_efield_fast(self, zq: float, rq: float, hint_j: int, hint_i: int,
                                     u_prev: float, v_prev: float, Vrel_list):
        """Pure-scalar unrolled isoparametric inversion & relativistic potential field evaluation."""
        rq_abs = rq if rq >= 0.0 else -rq
        jl, il = self.jl, self.il
        amap_l = self._amap_list
        bmap_l = self._bmap_list
        zmin_l = self._el_bbox_zmin
        zmax_l = self._el_bbox_zmax
        rmin_l = self._el_bbox_rmin
        rmax_l = self._el_bbox_rmax

        def newton_uv(jj: int, ii: int, u0: float, v0: float):
            if zq < zmin_l[jj][ii] or zq > zmax_l[jj][ii] or rq_abs < rmin_l[jj][ii] or rq_abs > rmax_l[jj][ii]:
                return None
            a0, a1, a2, a3, a4, a5, a6, a7, a8 = amap_l[jj][ii]
            b0, b1, b2, b3, b4, b5, b6, b7, b8 = bmap_l[jj][ii]
            u, v = u0, v0
            for _ in range(16):
                u2, v2 = u * u, v * v
                uv = u * v
                zp = a0 + a1*u + a2*v + a3*uv + a4*u2 + a5*v2 + a6*u*v2 + a7*u2*v + a8*u2*v2
                rp = b0 + b1*u + b2*v + b3*uv + b4*u2 + b5*v2 + b6*u*v2 + b7*u2*v + b8*u2*v2
                dz = zq - zp
                dr = rq_abs - rp
                if (-1e-11 < dz < 1e-11) and (-1e-11 < dr < 1e-11):
                    break
                zu = a1 + a3*v + 2.0*a4*u + a6*v2 + 2.0*a7*uv + 2.0*a8*u*v2
                zv = a2 + a3*u + 2.0*a5*v + 2.0*a6*uv + a7*u2 + 2.0*a8*u2*v
                ru = b1 + b3*v + 2.0*b4*u + b6*v2 + 2.0*b7*uv + 2.0*b8*u*v2
                rv = b2 + b3*u + 2.0*b5*v + 2.0*b6*uv + b7*u2 + 2.0*b8*u2*v
                det = zu * rv - zv * ru
                if -1e-30 < det < 1e-30:
                    return None
                inv_det = 1.0 / det
                u += (rv * dz - zv * dr) * inv_det
                v += (-ru * dz + zu * dr) * inv_det
                if u < -2.2 or u > 2.2 or v < -2.2 or v > 2.2:
                    return None
            if -1.0005 <= u <= 1.0005 and -1.0005 <= v <= 1.0005:
                return (u, v)
            return None

        uv_hit = newton_uv(hint_j, hint_i, u_prev, v_prev)
        hit_j, hit_i = hint_j, hint_i

        if uv_hit is None:
            for dj in (0, 1, -1, 2, -2):
                jj = hint_j + dj
                if jj < 0 or jj >= jl:
                    continue
                for di in (0, -1, 1, -2, 2):
                    if dj == 0 and di == 0:
                        continue
                    ii = hint_i + di
                    if 0 <= ii < il:
                        res = newton_uv(jj, ii, 0.0, 0.0)
                        if res is not None:
                            uv_hit = res
                            hit_j, hit_i = jj, ii
                            break
                if uv_hit is not None:
                    break

        if uv_hit is None:
            mask = ((zq >= self._np_zmin) & (zq <= self._np_zmax) &
                    (rq_abs >= self._np_rmin) & (rq_abs <= self._np_rmax))
            for idx_pair in np.argwhere(mask):
                jj, ii = int(idx_pair[0]), int(idx_pair[1])
                res = newton_uv(jj, ii, 0.0, 0.0)
                if res is not None:
                    uv_hit = res
                    hit_j, hit_i = jj, ii
                    break

        if uv_hit is None:
            return (False, hit_j, hit_i, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

        u, v = uv_hit
        a0, a1, a2, a3, a4, a5, a6, a7, a8 = amap_l[hit_j][hit_i]
        b0, b1, b2, b3, b4, b5, b6, b7, b8 = bmap_l[hit_j][hit_i]
        sl = self._el_sl_list[hit_j][hit_i]

        j0, i0 = 2 * hit_j, 2 * hit_i
        rV0, rV1, rV2 = Vrel_list[j0], Vrel_list[j0 + 1], Vrel_list[j0 + 2]
        v00, v01, v02 = rV0[i0], rV0[i0 + 1], rV0[i0 + 2]
        v10, v11, v12 = rV1[i0], rV1[i0 + 1], rV1[i0 + 2]
        v20, v21, v22 = rV2[i0], rV2[i0 + 1], rV2[i0 + 2]

        nu0, nu1, nu2 = 0.5 * u * (u - 1.0), 1.0 - u * u, 0.5 * u * (u + 1.0)
        dnu0, dnu1, dnu2 = u - 0.5, -2.0 * u, u + 0.5
        nv0, nv1, nv2 = 0.5 * v * (v + 1.0), 1.0 - v * v, 0.5 * v * (v - 1.0)
        dnv0, dnv1, dnv2 = v + 0.5, -2.0 * v, v - 0.5

        f0 = v00 * nv0 + v01 * nv1 + v02 * nv2
        f1 = v10 * nv0 + v11 * nv1 + v12 * nv2
        f2 = v20 * nv0 + v21 * nv1 + v22 * nv2

        df0 = v00 * dnv0 + v01 * dnv1 + v02 * dnv2
        df1 = v10 * dnv0 + v11 * dnv1 + v12 * dnv2
        df2 = v20 * dnv0 + v21 * dnv1 + v22 * dnv2

        d2f0 = v00 - 2.0 * v01 + v02
        d2f1 = v10 - 2.0 * v11 + v12
        d2f2 = v20 - 2.0 * v21 + v22

        V_pt = nu0 * f0 + nu1 * f1 + nu2 * f2
        Vu = dnu0 * f0 + dnu1 * f1 + dnu2 * f2
        Vv = nu0 * df0 + nu1 * df1 + nu2 * df2
        Vuu = f0 - 2.0 * f1 + f2
        Vvv = nu0 * d2f0 + nu1 * d2f1 + nu2 * d2f2
        Vuv = dnu0 * df0 + dnu1 * df1 + dnu2 * df2

        u2, v2 = u * u, v * v
        uv = u * v
        zu = a1 + a3*v + 2.0*a4*u + a6*v2 + 2.0*a7*uv + 2.0*a8*u*v2
        zv = a2 + a3*u + 2.0*a5*v + 2.0*a6*uv + a7*u2 + 2.0*a8*u2*v
        ru = b1 + b3*v + 2.0*b4*u + b6*v2 + 2.0*b7*uv + 2.0*b8*u*v2
        rv = b2 + b3*u + 2.0*b5*v + 2.0*b6*uv + b7*u2 + 2.0*b8*u2*v

        inv_det = 1.0 / (zu * rv - zv * ru)
        uz, ur = rv * inv_det, -zv * inv_det
        vz, vr = -ru * inv_det, zu * inv_det

        Vz = uz * Vu + vz * Vv
        Vr = ur * Vu + vr * Vv
        Vzz = Vuu * uz * uz + 2.0 * Vuv * uz * vz + Vvv * vz * vz
        Vrr = Vuu * ur * ur + 2.0 * Vuv * ur * vr + Vvv * vr * vr
        Vzr = Vuu * uz * ur + Vuv * (uz * vr + ur * vz) + Vvv * vz * vr

        eta = self.param.eta
        sgn_r = 1.0 if rq >= 0.0 else -1.0
        return (
            True, hit_j, hit_i, u, v, V_pt,
            eta * Vz, eta * Vr * sgn_r,
            eta * Vzz, eta * Vrr, eta * Vzr * sgn_r, sl
        )

    def _eval_bfield(self, zq: float, rq: float):
        if self.param.m == 0 or self.mag.iaxb == 0 or self.mag.spline is None:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        if zq < self.mag.z0[0] or zq > self.mag.z0[-1]:
            return 0.0, 0.0, 0.0, 0.0, 0.0

        sp = self.mag.spline
        bax = float(sp(zq))
        bax1 = float(sp(zq, 1))
        bax2 = float(sp(zq, 2))
        bax3 = float(sp(zq, 3))
        r2 = rq * rq
        eta = self.param.eta

        bz = eta * (bax - 0.25 * bax2 * r2)
        br = eta * (-0.5 * bax1 + 0.0625 * bax3 * r2) * rq
        bzz = eta * (bax1 - 0.25 * bax3 * r2 * rq)
        brr = eta * (-0.5 * bax1 + 3.0 * bax3 * r2 / 16.0)
        bzr = -eta * 0.5 * bax2 * rq
        return bz, br, bzz, brr, bzr

    def _trace_single_ray_ps(self, zq, xq, yq, zdot, xdot, ydot, zq0, rq0, hint_j, hint_i,
                             veli: float, env_arr, Vrel_list, save_path: bool, ray_cur: float, rho_acc):
        """
        Exact port of C compute_one_trajectory_by_ps_method() including:
        - Mid-plane crossing detection (u crossing 0) -> zcr, rcr, scr, icr (1-based j = 1..jl, i = 1..il)
        - First-column velocity energy rescaling when veli == 0 and jq == 1
        """
        elec_list = self._elem_elec_list
        has_mag = (self.param.m == 1 and self.mag.iaxb == 1 and self.mag.spline is not None)
        is_direct_mesh = (self.param.lp == 'p' and self.param.sc == 'm' and rho_acc is not None)
        dt_fac = self.param.dt
        zexit = self.zexit
        z_min_bound = float(self.Z.min()) - 1e-5

        # 1-based crossing arrays for Flow-Tube space charge
        zcr = [0.0] * (self.jl + 2)
        rcr = [0.0] * (self.jl + 2)
        scr = [0.0] * (self.jl + 2)
        icr = [self.il] * (self.jl + 2)
        zcr[1] = zq
        rcr[1] = math.hypot(xq, yq)

        uq0 = -1.0
        jq0_1b = 1
        jqmax_1b = self.jl
        u_prev, v_prev = -0.5, 0.0
        path = [(zq0, rq0)] if save_path else []
        reached_exit = False
        exit_state = (0.0, 0.0, 0.0, 0.0)

        for _step in range(8000):
            rq = math.hypot(xq, yq)
            # Signed radial position for crossing calculations (y=0 in non-magnetic plane, sign of xq)
            rq_signed = xq if not has_mag else rq

            ok, hit_j, hit_i, u_cur, v_cur, vi_pt, ez, er, ezz, err, ezr, sl = self._locate_and_eval_efield_fast(
                zq, rq, hint_j, hint_i, u_prev, v_prev, Vrel_list
            )
            if not ok or zq < z_min_bound:
                jqmax_1b = hit_j + 1
                break
            if elec_list[hit_j][hit_i] or vi_pt <= 0.0:
                jqmax_1b = hit_j
                break

            hint_j, hint_i = hit_j, hit_i
            u_prev, v_prev = u_cur, v_cur
            jq_1b = hit_j + 1
            iq_1b = hit_i + 1

            # Record element mid-plane (u = 0) crossing identically to C set_crossing_point()
            if u_cur >= 0.0 and uq0 <= 0.0:
                jm_node = 2 * hit_j + 1
                iu_node = 2 * hit_i
                xcr, ycr = set_intersection_between_two_lines(
                    zq0, rq0, zq, rq_signed,
                    self.Z[jm_node, iu_node], self.R[jm_node, iu_node],
                    self.Z[jm_node, iu_node + 2], self.R[jm_node, iu_node + 2]
                )
                zcr[jq_1b] = xcr
                rcr[jq_1b] = ycr
                scr[jq_1b] = arctan2_safe(rq_signed - rq0, zq - zq0)
                icr[jq_1b] = iq_1b
                if ycr > env_arr[jq_1b]:
                    env_arr[jq_1b] = ycr

                if jq_1b > jq0_1b + 1:
                    for j_mid in range(jq0_1b + 1, jq_1b):
                        jm_m = 2 * (j_mid - 1) + 1
                        i_search = hit_i
                        for _ in range(self.il + 2):
                            i_search = max(0, min(self.il - 1, i_search))
                            iu_m = 2 * i_search
                            xcr_m, ycr_m = set_intersection_between_two_lines(
                                zq, rq_signed, zcr[jq0_1b], rcr[jq0_1b],
                                self.Z[jm_m, iu_m], self.R[jm_m, iu_m],
                                self.Z[jm_m, iu_m + 2], self.R[jm_m, iu_m + 2]
                            )
                            r_low = self.R[jm_m, iu_m + 2]
                            r_high = self.R[jm_m, iu_m]
                            if r_low - 1e-12 <= abs(ycr_m) <= r_high + 1e-12:
                                break
                            if abs(ycr_m) < r_low:
                                i_search += 1
                            elif abs(ycr_m) > r_high:
                                i_search -= 1
                            if i_search < 0 or i_search >= self.il:
                                i_search = max(0, min(self.il - 1, i_search))
                                break
                        zcr[j_mid] = xcr_m
                        rcr[j_mid] = ycr_m
                        scr[j_mid] = arctan2_safe(rq_signed - rcr[jq0_1b], zq - zcr[jq0_1b])
                        icr[j_mid] = i_search + 1
                        if ycr_m > env_arr[j_mid]:
                            env_arr[j_mid] = ycr_m

                jq0_1b = jq_1b

            # Velocity energy rescaling in first column (jq == 1) when veli == 0.0
            if veli == 0.0 and jq_1b == 1:
                veng1 = 2.0 * self.param.eta * vi_pt
                veng2 = zdot*zdot + xdot*xdot + ydot*ydot
                if veng2 > 0.0:
                    scale_v = math.sqrt(veng1 / veng2)
                    zdot *= scale_v
                    xdot *= scale_v
                    ydot *= scale_v

            uq0 = u_cur
            zq0 = zq
            rq0 = rq_signed

            if rq > 0.0:
                inv_rq = 1.0 / rq
                cth, sth = xq * inv_rq, yq * inv_rq
            else:
                cth, sth = 1.0, 0.0

            veq2 = xdot*xdot + ydot*ydot + zdot*zdot
            aeq = math.hypot(ez, er)
            ds = max(1e-12, sl * dt_fac)
            if aeq * ds > 1.0e-5 * veq2 and aeq > 0.0:
                dt = (-math.sqrt(veq2) + math.sqrt(veq2 + 2.0 * aeq * ds)) / aeq
            else:
                veq = math.sqrt(veq2)
                if veq < 1e-6:
                    break
                dt = ds / veq

            if has_mag:
                bz, br, bzz, brr, bzr = self._eval_bfield(zq, rq)
                bx, by = br * cth, br * sth
                x2 = by * zdot - bz * ydot
                y2 = bz * xdot - bx * zdot
                z2 = bx * ydot - by * xdot

                bxx, byy, bxy = brr * cth * cth, brr * sth * sth, brr * sth * cth
                bxz, byz = bzr * cth, bzr * sth
                bxt = bxx * xdot + bxy * ydot + bxz * zdot
                byt = bxy * xdot + byy * ydot + byz * zdot
                bzt = bxz * xdot + byz * ydot + bzz * zdot

                x3 = by * z2 + byt * zdot - bz * y2 - bzt * ydot
                y3 = bz * x2 + bzt * xdot - bx * z2 - bxt * zdot
                z3 = bx * y2 + bxt * ydot - by * x2 - byt * xdot
            else:
                x2 = y2 = z2 = 0.0
                x3 = y3 = z3 = 0.0

            ex, ey = er * cth, er * sth
            cth2, sth2, csth = cth * cth, sth * sth, sth * cth
            exx, eyy, exy = err * cth2, err * sth2, err * csth
            exz, eyz = ezr * cth, ezr * sth

            x2 += ex
            y2 += ey
            z2 += ez
            x3 += exx * xdot + exy * ydot + exz * zdot
            y3 += exy * xdot + eyy * ydot + eyz * zdot
            z3 += exz * xdot + eyz * ydot + ezz * zdot

            zq_next = zq + (zdot + (0.5 * z2 + z3 * dt / 6.0) * dt) * dt
            if zq_next >= zexit and zq <= zexit and zq_next > zq:
                dt *= (zexit - zq) / (zq_next - zq)
                reached_exit = True

            xq += (xdot + (0.5 * x2 + x3 * dt / 6.0) * dt) * dt
            yq += (ydot + (0.5 * y2 + y3 * dt / 6.0) * dt) * dt
            zq += (zdot + (0.5 * z2 + z3 * dt / 6.0) * dt) * dt

            xdot += (x2 + 0.5 * x3 * dt) * dt
            ydot += (y2 + 0.5 * y3 * dt) * dt
            zdot += (z2 + 0.5 * z3 * dt) * dt

            if save_path:
                path.append((zq, math.hypot(xq, yq)))

            if is_direct_mesh:
                rho_acc[hit_j][hit_i] += ray_cur * dt

            if reached_exit:
                vz_safe = zdot if abs(zdot) > 1e-12 else 1e-12
                exit_state = (xq, yq, xdot / vz_safe, ydot / vz_safe)
                break

        return reached_exit, exit_state, path, jqmax_1b, zcr, rcr, scr, icr

    def _compute_thermal_trajectory(self, Vrel_list):
        """Exact port of C compute_thermal_trajectory() & set_initial_thermal_ray()."""
        self.ray_sigma.fill(0.0)
        h = self.Z[1, self.ip - 1] - self.Z[0, self.ip - 1]
        ss = 0.5 * h
        va2 = self.V[2, self.ip - 1] - self.vcat
        va1 = self.V[1, self.ip - 1] - self.vcat
        vas = va2 * (0.5 ** 1.333333333)
        vat = 0.5 * va2

        if va2 <= 0.0 or va1 <= 0.0 or self.param.sktm <= 0.0:
            return

        if abs(va1 - vas) < abs(va1 - vat):
            vi = va1 * (0.5 ** 1.333333333)
            vi *= (1.0 + self.param.eps0 * vi)
            t_tr = 3.0 * ss / math.sqrt(2.0 * self.param.eta * vi)
        else:
            vi = 0.5 * self.Vrel[1, self.ip - 1]
            t_tr = 2.0 * ss / math.sqrt(2.0 * self.param.eta * vi)

        rq_th = self.param.sktm * t_tr
        zq_th = self.Z[0, self.ip - 1] + ss
        iq_0b = self.il - 1

        # Find exact zq on j=0..1 mid-surface at r = rq_th
        found = False
        for i_el in range(self.il - 1, -1, -1):
            for k_off in (1, 0):
                ib_node = 2 * i_el + 1 + k_off
                ia_node = ib_node - 1
                ra = 0.5 * (self.R[0, ia_node] + self.R[1, ia_node])
                rb = 0.5 * (self.R[0, ib_node] + self.R[1, ib_node])
                za = 0.5 * (self.Z[0, ia_node] + self.Z[1, ia_node])
                zb = 0.5 * (self.Z[0, ib_node] + self.Z[1, ib_node])
                if rb <= rq_th <= ra and ra > rb:
                    zq_th = zb + (za - zb) * (rq_th - rb) / (ra - rb)
                    iq_0b = i_el
                    found = True
                    break
            if found:
                break

        vdot = math.sqrt(2.0 * self.param.eta * vi + self.param.sktm ** 2)
        sina = self.param.sktm / vdot
        zdot_th = vdot * math.sqrt(max(0.0, 1.0 - sina * sina))
        xdot_th = vdot * sina

        reached, ex_st, _, _, _, _, _, _ = self._trace_single_ray_ps(
            zq_th, rq_th, 0.0, zdot_th, xdot_th, 0.0, zq_th, rq_th,
            0, iq_0b, self.param.sktm, self.ray_sigma, Vrel_list, False, 0.0, None
        )
        if reached:
            self.thermal_sig = list(ex_st)

    # -------------------------------------------------------------------------
    # Exact Flow-Tube I/v & Space-Charge Deposition Functions
    # -------------------------------------------------------------------------
    def _cross_section_area_of_ray_tube(self, zu, ru, zl, rl) -> float:
        if ru * rl >= 0.0:
            r0 = 0.5 * abs(ru + rl) if self.param.sym == 1 else 1.0
            return r0 * math.hypot(zu - zl, ru - rl)
        else:
            zc, _ = set_intersection_between_two_lines(zu, ru, zl, rl, zu, 0.0, zl, 0.0)
            if self.param.sym == 1:
                return 0.5 * abs(ru) * math.hypot(zu - zc, ru) + 0.5 * abs(rl) * math.hypot(zl - zc, rl)
            return math.hypot(zu - zc, ru) + math.hypot(zl - zc, rl)

    def _set_i_over_v_in_one_element(self, tarea, cit, zu, ru, su, zl, rl, sl, j_1b: int, i_1b: int, rho_ft):
        j_0b = j_1b - 1
        i_0b = i_1b - 1
        jm_node = 2 * j_0b + 1
        iu_node = 2 * i_0b
        il_node = iu_node + 2

        zmu, rmu = self.Z[jm_node, iu_node], self.R[jm_node, iu_node]
        vmu = self.V[jm_node, iu_node] - self.vcat
        zml, rml = self.Z[jm_node, il_node], self.R[jm_node, il_node]
        vml = self.V[jm_node, il_node] - self.vcat

        dumu = math.hypot(zu - zmu, ru - rmu)
        duml = math.hypot(zu - zml, ru - rml)
        dlmu = math.hypot(zl - zmu, rl - rmu)
        dlml = math.hypot(zl - zml, rl - rml)
        dmul = math.hypot(zmu - zml, rmu - rml)
        if dmul <= 1e-20:
            return

        if ((dumu <= dmul and duml <= dmul)
                or (dlmu <= dmul and dlml <= dmul)
                or (duml > dmul and dlmu > dmul and duml > dumu and dlmu > dlml)):
            if dumu <= dmul and duml <= dmul:
                zu0, ru0 = zu, ru
                vu = vmu + (vml - vmu) * dumu / dmul
            else:
                zu0, ru0, vu = zmu, rmu, vmu

            if dlmu <= dmul and dlml <= dmul:
                zl0, rl0 = zl, rl
                vl = vmu + (vml - vmu) * dlmu / dmul
            else:
                zl0, rl0, vl = zml, rml, vml

            seg_len = math.hypot(zu0 - zl0, ru0 - rl0)
            carea = (0.5 * (ru0 + rl0) * seg_len) if self.param.sym == 1 else seg_len
            v0 = 0.5 * (vu + vl)
            if v0 <= 0.0:
                return

            sul = 0.5 * (su + sl)
            szr = arctan2_safe(zmu - zml, rmu - rml)
            vel = math.sqrt(2.0 * self.param.eta * v0) * math.cos(sul + szr)
            if vel > 0.0:
                if tarea > 0.0:
                    rho_ft[j_0b, i_0b] += cit * carea / (vel * tarea)
                else:
                    rho_ft[j_0b, i_0b] += cit / vel

    def _set_i_over_v_in_relevant_elements(self, tarea, cit, zu, ru, su, iu_1b, zl, rl, sl, il_1b, j_1b, rho_ft):
        if ru >= 0.0 and rl >= 0.0:
            il0 = min(self.il, il_1b + 1)
            iu0 = max(1, iu_1b - 1)
            for i_1b in range(il0, iu0 - 1, -1):
                self._set_i_over_v_in_one_element(tarea, cit, zu, ru, su, zl, rl, sl, j_1b, i_1b, rho_ft)
        elif ru <= 0.0 and rl <= 0.0:
            iu0 = min(self.il, iu_1b + 1)
            il0 = max(1, il_1b - 1)
            for i_1b in range(iu0, il0 - 1, -1):
                self._set_i_over_v_in_one_element(tarea, cit, zl, -rl, -sl, zu, -ru, -su, j_1b, i_1b, rho_ft)
        else:
            zc, _ = set_intersection_between_two_lines(zu, ru, zl, rl, zu, 0.0, zl, 0.0)
            iu0 = max(1, iu_1b - 1)
            for i_1b in range(self.il, iu0 - 1, -1):
                self._set_i_over_v_in_one_element(tarea, cit, zu, ru, su, zc, 0.0, 0.0, j_1b, i_1b, rho_ft)
            il0 = max(1, il_1b - 1) if il_1b > 1 else il_1b
            for i_1b in range(self.il, il0 - 1, -1):
                self._set_i_over_v_in_one_element(tarea, cit, zl, -rl, -sl, zc, 0.0, 0.0, j_1b, i_1b, rho_ft)

    def _calc_subtube_intersection(self, zc, rc, alpha, r_off, j_1b: int, asign: float):
        jm_node = 2 * (j_1b - 1) + 1
        z0 = zc - asign * r_off * math.sin(alpha)
        r0 = rc + asign * r_off * math.cos(alpha)
        zx = z0 + 0.001 * math.cos(alpha)
        rx = r0 + 0.001 * math.sin(alpha)

        flag = False
        x_out = self.Z[jm_node, 0]
        y_out = r0
        i_out = 1

        for i_1b in range(self.il, 0, -1):
            iu_node = 2 * (i_1b - 1)
            z1, r1 = self.Z[jm_node, iu_node], self.R[jm_node, iu_node]
            z2, r2 = self.Z[jm_node, iu_node + 2], self.R[jm_node, iu_node + 2]
            xc, yc = set_intersection_between_two_lines(z0, r0, zx, rx, z1, r1, z2, r2)
            if yc < 0.0:
                xc, yc = set_intersection_between_two_lines(z0, r0, zx, rx, z1, -r1, z2, -r2)
            sc1 = math.hypot(xc - z1, abs(yc) - r1)
            sc2 = math.hypot(xc - z2, abs(yc) - r2)
            s12 = math.hypot(z1 - z2, r1 - r2)
            if sc1 <= s12 + 1e-14 and sc2 <= s12 + 1e-14:
                x_out, y_out, i_out = xc, yc, i_1b
                flag = True

        if not flag:
            for i_1b in range(self.il, 0, -1):
                iu_node = 2 * (i_1b - 1)
                z1, r1 = self.Z[jm_node, iu_node], self.R[jm_node, iu_node]
                z2, r2 = self.Z[jm_node, iu_node + 2], self.R[jm_node, iu_node + 2]
                if r2 <= r0 <= r1:
                    x_out = 0.5 * (z1 + z2) if r2 == r1 else z1 + (z2 - z1) * (r0 - r1) / (r2 - r1)
                    y_out, i_out = r0, i_1b
        return x_out, y_out, i_out

    def _deposit_flow_tube_for_ray(self, itraj: int, jqmax_1b: int, zcr, rcr, scr, icr,
                                   jqmax0_1b: int, zcr0, rcr0, scr0, icr0, rho_ft):
        """Exact port of C compute_current_over_velocity_for_ray_tube()."""
        cit = self.ray_ci[itraj]
        jtmax = min(jqmax_1b, jqmax0_1b)

        for j_1b in range(2, jtmax + 1):
            sig = self.ray_sigma[j_1b]
            if rcr[j_1b] >= rcr0[j_1b]:
                zu, ru, su, iu = zcr[j_1b], rcr[j_1b], scr[j_1b], icr[j_1b]
                zl, rl, sl, il = zcr0[j_1b], rcr0[j_1b], scr0[j_1b], icr0[j_1b]
            else:
                zu, ru, su, iu = zcr0[j_1b], rcr0[j_1b], scr0[j_1b], icr0[j_1b]
                zl, rl, sl, il = zcr[j_1b], rcr[j_1b], scr[j_1b], icr[j_1b]

            if itraj == 1:
                zc, rc = zcr0[j_1b], 0.0
                su, sl = scr[j_1b], 0.0
                alpha = 0.0
                re = rcr[j_1b]
            else:
                zc, rc = 0.5 * (zu + zl), 0.5 * (ru + rl)
                alpha = 0.5 * (su + sl)
                beta = arctan2_safe(zu - zl, ru - rl)
                re = (ru - rc) * math.cos(alpha + beta)

            res = 10.0 if abs(sig) <= 0.1 * abs(re) else abs(re / sig)
            if res >= 10.0:
                tarea = self._cross_section_area_of_ray_tube(zu, ru, zl, rl)
                self._set_i_over_v_in_relevant_elements(tarea, cit, zu, ru, su, iu, zl, rl, sl, il, j_1b, rho_ft)
            else:
                rsig = calculate_ratio_of_r_and_sigma(res)
                zx = [0.0] * 9
                rx = [0.0] * 9
                sx = [0.0] * 9
                ix = [1] * 9
                for k_r in range(1, 5):
                    rex = rsig[k_r] * sig
                    x0, y0, i0 = self._calc_subtube_intersection(zc, rc, alpha, rex, j_1b, 1.0)
                    zx[k_r + 4], rx[k_r + 4], sx[k_r + 4], ix[k_r + 4] = x0, y0, su, i0
                    if itraj == 1:
                        zx[5 - k_r], rx[5 - k_r], sx[5 - k_r], ix[5 - k_r] = zc, 0.0, 0.0, self.il
                    else:
                        x0, y0, i0 = self._calc_subtube_intersection(zc, rc, alpha, rex, j_1b, -1.0)
                        zx[5 - k_r], rx[5 - k_r], sx[5 - k_r], ix[5 - k_r] = x0, y0, sl, i0

                weights = [0.0, 0.25, 0.5, 0.75, 1.0, 0.75, 0.5, 0.25]
                cur_sub = [0.0] * 8
                csum = 0.0
                for k_s in range(1, 8):
                    area_s = self._cross_section_area_of_ray_tube(zx[k_s + 1], rx[k_s + 1], zx[k_s], rx[k_s])
                    cur_sub[k_s] = weights[k_s] * area_s
                    csum += cur_sub[k_s]

                if csum > 0.0:
                    for k_s in range(1, 8):
                        cix_k = cit * cur_sub[k_s] / csum
                        tarea_s = self._cross_section_area_of_ray_tube(zx[k_s + 1], rx[k_s + 1], zx[k_s], rx[k_s])
                        self._set_i_over_v_in_relevant_elements(
                            tarea_s, cix_k, zx[k_s + 1], rx[k_s + 1], sx[k_s + 1], ix[k_s + 1],
                            zx[k_s], rx[k_s], sx[k_s], ix[k_s], j_1b, rho_ft
                        )

    def _set_space_charge_densities_adjacent_to_cathode(self):
        """Exact port of C set_space_charge_densities_adjacent_to_cathode() for column j=0."""
        if self.param.sc == 't':
            ip1 = self.ip - 1
            semm = np.zeros(self.ip + 2, dtype=float)
            seml = np.zeros(self.ray_lti + 2, dtype=float)
            cj0 = np.zeros(self.ip + 2, dtype=float)

            semm[self.ip] = 0.0
            for i_1b in range(ip1, self.ray_ic0 - 1, -1):
                # 1-based ip + i corresponds to j_node = 1, i_node = i_1b - 1
                dx = self.Z[1, i_1b - 1] - self.Z[1, i_1b]
                dy = self.R[1, i_1b - 1] - self.R[1, i_1b]
                semm[i_1b] = semm[i_1b + 1] + math.hypot(dx, dy)

            z0 = self.Z[1, self.ip - 1]
            r0 = 0.0
            ds = 0.0
            for l_ray in range(1, self.ray_lti + 1):
                x1, y1 = self.ray_zct[l_ray], self.ray_rct[l_ray]
                x2, y2 = self.ray_zint[l_ray], self.ray_rint[l_ray]
                for i_1b in range(1, ip1 + 1):
                    x3, y3 = self.Z[1, i_1b - 1], self.R[1, i_1b - 1]
                    x4, y4 = self.Z[1, i_1b], self.R[1, i_1b]
                    x0, y0 = set_intersection_between_two_lines(x1, y1, x2, y2, x3, y3, x4, y4)
                    if (x3 - x0) * (x4 - x0) <= 1e-20 and (y3 - y0) * (y4 - y0) <= 1e-20:
                        ds = math.hypot(x0 - z0, y0 - r0)
                        z0, r0 = x0, y0
                        break
                seml[l_ray] = ds if l_ray == 1 else (seml[l_ray - 1] + ds)

            for i_1b in range(self.ip, self.ray_ic0, -1):
                cjsum = 0.0
                if i_1b == self.ip:
                    for l_ray in range(1, self.ray_lti + 1):
                        if seml[l_ray] <= semm[i_1b - 1]:
                            sem0 = seml[l_ray] if l_ray == 1 else (seml[l_ray] - seml[l_ray - 1])
                            cjsum += self.ray_cj[l_ray] * sem0
                        else:
                            sem0 = semm[i_1b - 1] if l_ray == 1 else (semm[i_1b - 1] - seml[l_ray - 1])
                            cjsum += self.ray_cj[l_ray] * sem0
                            break
                else:
                    for l_ray in range(1, self.ray_lti + 1):
                        if seml[l_ray] > semm[i_1b]:
                            sem0 = semm[i_1b] if l_ray == 1 else max(seml[l_ray - 1], semm[i_1b])
                            if seml[l_ray] <= semm[i_1b - 1]:
                                cjsum += self.ray_cj[l_ray] * (seml[l_ray] - sem0)
                            else:
                                cjsum += self.ray_cj[l_ray] * (semm[i_1b - 1] - sem0)
                                break
                denom = semm[i_1b - 1] - semm[i_1b]
                cj0[i_1b] = cjsum / denom if denom > 0.0 else 0.0

            icl = (self.ray_ic0 + 1) // 2
            ia_node = self.ip - 1
            for i_el_1b in range(self.il, icl - 1, -1):
                ii = 2 * i_el_1b + 1
                ib_node = ia_node - 1
                v0_a = 0.5 * (self.V[1, ia_node] + self.V[1, ib_node]) - self.vcat
                rhoa = 0.0 if v0_a <= 0.0 else cj0[ii] / math.sqrt(2.0 * self.param.eta * v0_a)
                ic_node = ib_node - 1
                v0_b = 0.5 * (self.V[1, ib_node] + self.V[1, ic_node]) - self.vcat
                rhob = 0.0 if v0_b <= 0.0 else cj0[ii - 1] / math.sqrt(2.0 * self.param.eta * v0_b)
                self.rho[0, i_el_1b - 1] = 0.5 * (rhoa + rhob)
                ia_node = ic_node
        else:
            # Direct mesh ('m') analytical first column
            ip1 = self.ip - 1
            l_ray = 0
            ic = ip1 * self.cathode.kt
            for i_1b in range(self.ip - 2, self.ray_ic0 - 1, -2):
                area1 = sum(self.cathode.si[ic - k] for k in range(self.cathode.kt))
                ic -= self.cathode.kt
                area2 = sum(self.cathode.si[ic - k] for k in range(self.cathode.kt))
                ic -= self.cathode.kt
                icat = any(self.cathode.it[n][1] <= i_1b < self.cathode.it[n][2] for n in range(1, self.cathode.num + 1))
                if icat:
                    c1 = sum(self.ray_ci[l_ray + k] for k in range(1, self.kk_direct + 1))
                    l_ray += self.kk_direct
                    cj1 = c1 / area1 if area1 > 0 else 0.0
                    v0_1 = 0.5 * (self.V[1, i_1b] + self.V[1, i_1b + 1]) - self.vcat
                    rho1 = 0.0 if v0_1 <= 0.0 else cj1 / math.sqrt(2.0 * self.param.eta * v0_1)

                    c2 = sum(self.ray_ci[l_ray + k] for k in range(1, self.kk_direct + 1))
                    l_ray += self.kk_direct
                    cj2 = c2 / area2 if area2 > 0 else 0.0
                    v0_2 = 0.5 * (self.V[1, i_1b - 1] + self.V[1, i_1b]) - self.vcat
                    rho2 = 0.0 if v0_2 <= 0.0 else cj2 / math.sqrt(2.0 * self.param.eta * v0_2)

                    self.rho[0, (i_1b + 1) // 2 - 1] = 0.5 * (rho1 + rho2)

    def compute_trajectories_and_space_charge(self, kk: int = 0):
        save_binary = (kk == 1)
        self.rho.fill(0.0)
        self.trajectories = []
        self.ren.fill(0.0)

        if self.icutoff == 1:
            return

        if self.param.el == 0:
            self._set_initial_conditions_for_trajectories(kk)

        dv_cat = self.V - self.vcat
        self.Vrel = dv_cat * (1.0 + self.param.eps0 * dv_cat)
        Vrel_list = self.Vrel.tolist()

        if kk == 0 and self.param.sc == 't':
            self._compute_thermal_trajectory(Vrel_list)

        zcr0 = [0.0] * (self.jl + 2)
        rcr0 = [0.0] * (self.jl + 2)
        scr0 = [0.0] * (self.jl + 2)
        icr0 = [self.il] * (self.jl + 2)
        for j_1b in range(1, self.jl + 1):
            zcr0[j_1b] = self.Z[2 * j_1b - 1, self.ip - 1]
        jqmax0_1b = self.jl

        rho_ft = np.zeros((self.jl, self.il), dtype=float)
        rho_dm = [[0.0] * self.il for _ in range(self.jl)] if self.param.sc == 'm' else None

        for itraj in range(1, self.ray_lti + 1):
            print(f"\r     Computing rays  :   Ray {itraj:2d}", end="", flush=True)
            zq = self.ray_zint[itraj]
            rq = self.ray_rint[itraj]
            sint = self.ray_sint[itraj]

            # Find starting element in j=0..1 (1-based j=1..2)
            found_init = False
            start_j, start_i, vi_init = 0, self.il - 1, 0.0
            for j_try in (0, 1):
                for i_try in range(self.il - 1, -1, -1):
                    ok, hj, hi, _, _, vi_pt, _, _, _, _, _, _ = self._locate_and_eval_efield_fast(
                        zq, rq, j_try, i_try, 0.0, 0.0, Vrel_list
                    )
                    if ok:
                        start_j, start_i, vi_init = hj, hi, vi_pt
                        found_init = True
                        break
                if found_init:
                    break

            if not found_init or vi_init < 0.0:
                continue

            # Note: vi_init is already from Vrel! In C, ele.vi from vrel has (1+eps0*v) once, and C sets:
            # vdot = sqrt(2 * eta * ele.vi * (1 + eps0 * ele.vi))
            vdot = math.sqrt(2.0 * self.param.eta * vi_init * (1.0 + self.param.eps0 * vi_init))
            zdot = vdot * math.sqrt(max(0.0, 1.0 - sint * sint))
            xdot = vdot * sint

            reached_exit, exit_state, path, jqmax_1b, zcr, rcr, scr, icr = self._trace_single_ray_ps(
                zq, rq, 0.0, zdot, xdot, 0.0,
                self.ray_zct[itraj], self.ray_rct[itraj],
                start_j, start_i, 0.0, self.ren, Vrel_list,
                save_binary, self.ray_ci[itraj], rho_dm
            )

            self.trajectories.append({
                "current": self.ray_ci[itraj],
                "path": path,
                "reached_exit": reached_exit,
                "exit": exit_state
            })

            if self.param.sc == 't' and not save_binary:
                self._deposit_flow_tube_for_ray(
                    itraj, jqmax_1b, zcr, rcr, scr, icr,
                    jqmax0_1b, zcr0, rcr0, scr0, icr0, rho_ft
                )
                jqmax0_1b = jqmax_1b
                for j_c in range(1, jqmax_1b + 1):
                    zcr0[j_c] = zcr[j_c]
                    rcr0[j_c] = rcr[j_c]
                    scr0[j_c] = scr[j_c]
                    icr0[j_c] = icr[j_c]
        print()

        if not save_binary and self.param.lp == 'p':
            if self.param.sc == 't':
                denom = (2.0 * self.const.pi * self.elem_area) if self.param.sym == 1 else self.elem_area
                with np.errstate(divide='ignore', invalid='ignore'):
                    self.rho[1:, :] = np.where(denom[1:, :] > 0.0, rho_ft[1:, :] / denom[1:, :], 0.0)
            else:
                rho_raw = np.array(rho_dm, dtype=float)
                vol_true = (2.0 * self.const.pi * self.elem_vol_no2pi) if self.param.sym == 1 else self.elem_vol_no2pi
                with np.errstate(divide='ignore', invalid='ignore'):
                    self.rho[1:, :] = np.where(vol_true[1:, :] > 0.0, rho_raw[1:, :] / vol_true[1:, :], 0.0)

            if self.param.el == 0:
                self._set_space_charge_densities_adjacent_to_cathode()

        if save_binary:
            self._write_binary_ray_file()

    def _assemble_space_charge_rhs(self):
        sgn_q = -1.0 if self.param.electron == 'y' else 1.0
        rho_flat = np.where(self.elem_is_electrode, 0.0, self.rho).ravel()
        qe_all = (sgn_q * rho_flat[:, None] * self._elem_gauss_rJ_w) @ self._gp_N
        q_flat = np.zeros(self.jp * self.ip, dtype=float)
        np.add.at(q_flat, self._elem_dofs.ravel(), qe_all.ravel())
        return q_flat.reshape((self.jp, self.ip))

    def _check_converged(self) -> bool:
        # 1) 전류 수렴 오차: 하향이완(c=0.5)이 적용된 최종 cur와 직전 curold 비교
        if self.param.el == 0:
            if self.param.iter <= 1:
                self.cathode.err_cur = 1.0
            else:
                self.cathode.err_cur = abs(self.cathode.cur - self.cathode.curold) / max(1e-30, abs(self.cathode.cur))

        # 2) 포락선(Envelope) 수렴 오차: sum(|ren - renold|) / sum(|ren|)
        ren_slice = self.ren[1:self.jl + 1]
        renold_slice = self.renold[1:self.jl + 1]
        rsum = float(np.sum(np.abs(ren_slice)))
        errr = float(np.sum(np.abs(ren_slice - renold_slice)))
        self.err_ren = (errr / rsum) if rsum > 0.0 else 0.0

        print(f"     Computing errors:   Current  {self.cathode.err_cur:.4f}   Envelope  {self.err_ren:.4f}\n")
        print(f"     Current = {self.cathode.cur * 1e6:12.5f} uA")

        iconv = (self.cathode.err_cur <= self.param.epsc) and (self.err_ren <= self.param.epst)

        # 다음 반복을 위해 curold 및 renold 갱신
        if self.param.el == 0:
            self.cathode.curold = self.cathode.cur
        self.renold = self.ren.copy()

        return bool(iconv)

    def compute_potentials_and_space_charge(self):
        t_start = time.perf_counter()
        print("\nStep 3 - Computing Potentials and Space Charge\n")
        self.compute_potential_distribution(q_nodal=None)

        if self.param.el == 0:
            self.compute_cathode_current_densities()
            if self.icutoff == 1:
                print("     Warning: Gun is cut off (zero emission current).")
                return

        if self.param.lp == 'p':
            while self.param.iter < self.param.iterm:
                self.param.iter += 1
                print(f"\nIteration {self.param.iter}:")
                self.compute_trajectories_and_space_charge(kk=0)
                q_nodal = self._assemble_space_charge_rhs()
                self.compute_potential_distribution(q_nodal=q_nodal)
                if self.param.el == 0:
                    self.compute_cathode_current_densities()
                    if self.icutoff == 1:
                        break
                if self._check_converged():
                    break

            if self.param.st == 1 and self.icutoff != 1:
                print("\nSave trajectories on the following binary file\n")
                print(f"     {self.param.root}.ray    (output)")
                self.compute_trajectories_and_space_charge(kk=1)

        elapsed = time.perf_counter() - t_start
        print(f"\n     [Elapsed Solver Time: {elapsed:.3f} sec]")

    # -------------------------------------------------------------------------
    # STEP 4: Write Out Standard MEBS Result Files (.par, .pot, .fcs, .ray)
    # -------------------------------------------------------------------------
    # 2. SOURCEV.py 내부 _write_binary_ray_file 확인 (현재 2*len(pts)+2로 이미 맞춰져 있음!)
    def _write_binary_ray_file(self):
        ray_path = f"{self.param.root}.ray"
        with open(ray_path, "wb") as fp:
            for tr in self.trajectories:
                pts = tr["path"]
                fp.write(struct.pack("dd", float(2 * len(pts) + 2), 0.0))
                for z_p, r_p in pts:
                    fp.write(struct.pack("dd", float(z_p), float(r_p)))
            fp.write(struct.pack("dd", -1.0e8, -1.0e8))

    def write_out_results(self):
        print("\nStep 4 - Writing Out Results\n")
        self._write_par_file()
        if self.param.lp == 'p':
            self._write_fcs_file()
        self._write_pot_file()

    # -------------------------------------------------------------------------
    # Exact port of C write_out_source_parameters()  (SOURCEV.cpp)
    # -------------------------------------------------------------------------

    def _write_par_file(self):
        p = self.param
        par_path = f"{p.root}.par"
        is_um = (p.units == 'u')
        us = 1.0e6 if is_um else 1.0e3

        with open(par_path, "w", encoding="utf-8") as f:

            # ---------- titles and axial potential distribution ----------
            f.write(f"{p.titlee}\n")
            if p.m == 1:
                f.write(f"{p.titlem}\n\n")
            else:
                f.write("\n\n")

            f.write("Axial potential distribution in electron source\n\n")
            if is_um:
                f.write("      Z(microns)            V(Volts)\n\n")
            else:
                f.write("  Z(millimetres)            V(Volts)\n\n")

            ip1 = self.ip - 1
            for j in range(self.jp):
                z_ax = self.Z[j, ip1]
                v_ax = self.V[j, ip1]
                if is_um:
                    f.write(f" {z_ax * 1.0e6:15.6f}{v_ax:20.11e}\n")
                else:
                    f.write(f" {z_ax * 1.0e3:15.9f}{v_ax:20.11e}\n")

            # C: fputs("                     ...(50 spaces)...") then the marker
            f.write(" " * 50)
            f.write(" " * 26 + "1\n\n\n 1111\n\n")

            # ---------- main source / lens parameters ----------
            if p.el == 1:
                f.write("Main Electrostatic Lens Parameters :\n\n")
            else:
                f.write("Main Source Parameters :\n\n")

            f.write("\nInput Data:\n-----------\n\n")

            if p.sym == 1:
                f.write("Rotational Symmetry Lens\n\n" if p.el else "Rotational Symmetry Source\n\n")
            else:
                f.write("Planar Symmetry Lens\n\n" if p.el else "Planar Symmetry Source\n\n")

            if p.units == 'm':
                f.write("Units          millimetres\n\n")
            else:
                f.write("Units          microns\n\n")

            # cathode / emission data
            if p.el == 0:
                if p.icat == 'y':
                    for n in range(1, self.cathode.num + 1):
                        i1 = (self.cathode.it[n][1] + 1) // 2
                        i2 = (self.cathode.it[n][2] + 1) // 2
                        f.write("\n   Cathode Region (Mesh Line Number)    = "
                                f"{i1:6d}{i2:6d}\n\n")
                        if self.cathode.cjab[n] > 0.0:
                            f.write("   Emission Ability           (A/cm**2) = "
                                    f"{self.cathode.cjab[n] * 1.0e-4:12.3f}\n")
                        else:
                            f.write("   Temperature                      (K) = "
                                    f"{self.cathode.tc[n]:12.3f}\n")
                            f.write("   Work Function                   (eV) = "
                                    f"{self.cathode.w[n]:12.3f}\n")
                            if p.electron == 'y':
                                f.write("   Richardson Constant   (A/cm**2/K**2) = "
                                        f"{self.cathode.a[n] * 1.0e-4:12.3f}\n")

                    if p.gion == 'y':
                        f.write("\nGas Ion Emission:\n")
                        f.write(f"\n   Ion Charge                           = {p.eion:9.3f} of proton")
                        f.write(f"\n   Ion Mass                             = {p.mion:9.3f} of proton")
                        f.write(f"\n   Ionisation Potential             (V) = {p.vion:9.3f}")
                        f.write(f"\n   Emission Constant          (A/cm**2) = {p.aion:11.3e}\n\n")
                else:
                    lm = self.lmis
                    f.write("Liquid Metal Ion Emission:\n")
                    f.write(f"\n   Ion Charge                           = {p.eion:9.3f} of proton")
                    f.write(f"\n   Ion Mass                             = {p.mion:9.3f} of proton")
                    f.write(f"\n   Temperature              (degrees K) = {lm.t:9.3f}")
                    f.write(f"\n   Ionisation Potential             (V) = {lm.vi:9.3f}")
                    f.write(f"\n   Work Function                   (eV) = {lm.w:9.3f}")
                    f.write(f"\n   Heat of Evaporation             (eV) = {lm.h:9.3f}")
                    if lm.cur > 0.0:
                        f.write(f"\n   Emission Current (Required)     (uA) = {lm.cur * 1.0e6:9.3f}")
                    f.write(f"\n   LMIS Coefficient           (A/cm**2) = {lm.coef * 1.0e-4:11.3e}\n\n")

                f.write(f"\nEmission_edge_definition                = {p.pedge:12.3f}\n\n")

            f.write(f"Energy Spread                      (eV) = {p.dv:13.4f}\n\n")

            if p.eps0 == 0.0:
                f.write("Relativistic Effect                     =       OFF\n\n")
            else:
                f.write("Relativistic Effect                     =       ON\n\n")

            if p.lp == 'l':
                f.write("Space Charge Effect                     =       OFF\n\n")
            else:
                f.write("Space Charge Effect                     =       ON\n")
                f.write(f"   Number of Rays (Used)                = {self.ray_lti:8d}\n")
                f.write(f"   Time Step Factor                     = {p.dt:12.3f}\n\n")

            if p.el == 1:
                if p.units == 'm':
                    f.write(f"Entrance Plane                     (mm) = {self.zenread * 1.0e3:12.3f}\n\n")
                else:
                    f.write(f"Entrance Plane                     (um) = {self.zenread * 1.0e6:12.3f}\n\n")

            if p.units == 'm':
                f.write(f"Exit Plane                         (mm) = {self.zexit * 1.0e3:12.3f}\n\n")
            else:
                f.write(f"Exit Plane                         (um) = {self.zexit * 1.0e6:12.3f}\n\n")

            if p.m:
                f.write("Magnetic Lens\n\n")
                if p.units == 'm':
                    f.write(f"   Position                        (mm) = {self.mag.zml * 1.0e3:12.3f}\n")
                else:
                    f.write(f"   Position                        (um) = {self.mag.zml * 1.0e6:12.3f}\n")
                f.write(f"   Excitation                      (AT) = {self.mag.at:12.3f}\n\n")

            # ---------- computed results ----------
            arc_length_min = None
            arc_length_max = None

            if p.el == 0:
                f.write("\nComputed Results:\n-----------------\n\n")
                f.write("\n")
                if self.icutoff == 1:
                    f.write("Emission current = 0\n")
                else:
                    cur = self.cathode.cur
                    if p.sym:
                        if cur < 1.0e-8:
                            f.write(f"Total Emission Current             (pA) = {cur * 1.0e12:15.6f}\n\n")
                        elif cur > 1.0e-2:
                            f.write(f"Total Emission Current              (A) = {cur:15.6f}\n\n")
                        else:
                            f.write(f"Total Emission Current             (uA) = {cur * 1.0e6:15.6f}\n\n")
                    else:
                        if cur < 1.0e-8:
                            f.write(f"Total Emission Current           (pA/M) = {cur * 2.0e12:15.6f}\n\n")
                        elif cur > 1.0e-2:
                            f.write(f"Total Emission Current            (A/M) = {cur * 2.0:15.6f}\n\n")
                        else:
                            f.write(f"Total Emission Current           (uA/M) = {cur * 2.0e6:15.6f}\n\n")

                    self._set_emission_edge(p.pedge)
                    arc_length_min = self.cathode.arc[self.cathode.icd]
                    arc_length_max = self.cathode.arc[self.cathode.ic0]

                    f.write(self._arc_length_line("Minimum Emission arc length", arc_length_min, "mm"))
                    f.write(self._coord_line("              Z-Coordinates", self.cathode.zedge_min, "mm", False))
                    f.write(self._coord_line("              R-Coordinates", self.cathode.redge_min, "mm", True))
                    f.write(self._arc_length_line("Maximum Emission arc length", arc_length_max, "mm"))
                    f.write(self._coord_line("              Z-Coordinates", self.cathode.zedge, "mm", False))
                    f.write(self._coord_line("              R-Coordinates", self.cathode.redge, "mm", True))

                    if p.lp != 'l':
                        f.write("\nConvergence Errors:\n\n")
                        f.write(f"Error of Current                        = {self.cathode.err_cur * 100.0:9.3f} %\n")
                        f.write(f"Error of Envelope                       = {self.err_ren * 100.0:9.3f} %\n")
            else:
                if p.lp != 'l':
                    f.write("\nConvergence Errors:\n\n")
                    f.write(f"Error of Envelope                       = {self.err_ren * 100.0:9.3f} %\n")

            # ---------- cathode emission current density distribution ----------
            if p.joutput:
                f.write("\n\nCathode Current Density Distribution:\n\n")
                f.write("  Arc Length      Radius   J_cathode  Radial   R-Portion\n")

                if arc_length_max is None:
                    arc_length_max = 0.0
                if arc_length_max > 1.0e-3:
                    f.write("        (mm)        (mm)   (A/cm**2)    Mesh     in Mesh\n\n")
                    sc = 1.0e3
                elif arc_length_max < 1.0e-6:
                    f.write("        (nm)        (nm)   (A/cm**2)    Mesh     in Mesh\n\n")
                    sc = 1.0e9
                else:
                    f.write("        (um)        (um)   (A/cm**2)    Mesh     in Mesh\n\n")
                    sc = 1.0e6

                ic0 = self.cathode.ic0
                icd = self.cathode.icd
                self.cathode.cj[icd] = self.cathode.cj[icd - 1]

                for i in range(icd, ic0 - 1, -1):
                    cj0 = float(self.cathode.cj[i])
                    if cj0 < 0.0:
                        cj0 = 0.0
                    arc0 = float(self.cathode.arc[i])
                    rc0 = float(self.cathode.rc[i])
                    # C reads cathode.iqc[i] / cathode.vqc[i] directly for
                    # every row; the array already holds the radial mesh
                    # number and the R-portion factor for all i >= ic0.
                    i0 = int(self.cathode.iqc[i])
                    v0 = float(self.cathode.vqc[i])
                    if cj0 < 1.0e6:
                        f.write(f" {arc0 * sc:11.6f} {rc0 * sc:11.6f} {cj0 * 1.0e-4:11.6f}"
                                f"  {i0:6d}  {v0:10.6f}\n")
                    else:
                        f.write(f" {arc0 * sc:11.6f} {rc0 * sc:11.6f} {cj0 * 1.0e-4:11.3f}"
                                f"  {i0:6d}  {v0:10.6f}\n")

    # -------------------------------------------------------------------------

    @staticmethod
    def _arc_length_line(label, value, default_unit):
        """C: (>1e-3 -> mm) / (<1e-6 -> nm) / else um, single trailing newline."""
        if value > 1.0e-3:
            return f"{label}        (mm) = {value * 1.0e3:15.6f}\n"
        if value < 1.0e-6:
            return f"{label}        (nm) = {value * 1.0e9:15.6f}\n"
        return f"{label}        (um) = {value * 1.0e6:15.6f}\n"

    @staticmethod
    def _coord_line(label, value, default_unit, double_nl):
        """C: uses fabs() for the coordinate lines; optional extra newline."""
        av = abs(value)
        if av > 1.0e-3:
            head, num = "        (mm) = ", value * 1.0e3
        elif av < 1.0e-6:
            head, num = "        (nm) = ", value * 1.0e9
        else:
            head, num = "        (um) = ", value * 1.0e6
        return f"{label}{head}{num:15.6f}\n" + ("\n" if double_nl else "")

    def _cathode_vqc(self, ic):
        """Exact port of C's R-Portion-in-mesh factor (cathode.vqc[ic])."""
        kt = self.cathode.kt
        n = ic - 1
        i_semi = n // kt + 1
        k = kt - (n % kt)
        if i_semi % 2 == 0:
            return -(float(kt - k) / float(kt))
        return float(k) / float(kt)

    def _write_pot_file(self):
        pot_path = f"{self.param.root}.pot"
        with open(pot_path, "w", encoding="utf-8") as f:
            f.write(f" {self.param.titlee}\n\n")
            f.write(" Computed potentials at each mesh point\n\n")

            for j_start in range(0, self.jp, 5):
                j_end = min(self.jp, j_start + 5)
                header = "     " + "".join(f"{(j + 1):20d}" for j in range(j_start, j_end))
                f.write(header + "\n")
                for i in range(self.ip):
                    row_str = f"{(i + 1):5d}" + "".join(
                        f"{self.V[j, i]:20.11e}" for j in range(j_start, j_end)
                    )
                    f.write(row_str + "\n")
                f.write("\n")

    def _write_fcs_file(self):
        fcs_path = f"{self.param.root}.fcs"
        is_um = (self.param.units == 'u')
        u_scale = 1.0e6 if is_um else 1.0e3
        u_str = "um" if is_um else "mm"
        beam_ev = self.V[self.jp - 1, self.ip - 1] - self.vcat

        with open(fcs_path, "w", encoding="utf-8") as f:
            f.write(f" {self.param.titlee}\n")
            f.write(f" {self.param.titlem}\n\n" if self.param.m == 1 else "\n\n")
            f.write(f" Exit Plane                ({u_str}) = {self.zexit * u_scale:16.6f}\n")
            f.write(f" Beam Energy at Exit Plane (eV) = {beam_ev:16.6f}\n")
            f.write(f" Energy Spread             (eV) = {self.param.dv:16.6f}\n\n")
            f.write(" Computed Trajectory Data at exit plane :\n\n")
            f.write(f"  Current (A)      Xexit ({u_str})      Yexit ({u_str})          Xslope          Yslope\n\n")
            f.write(f"  Thermal Ray{self.thermal_sig[0]*u_scale:16.8e}{self.thermal_sig[1]*u_scale:16.8e}"
                    f"{self.thermal_sig[2]:16.8e}{self.thermal_sig[3]:16.8e}\n")
            for tr in self.trajectories:
                if tr["reached_exit"]:
                    xe, ye, xs, ys = tr["exit"]
                    if self.param.m == 0:
                        ye, ys = 0.0, 0.0
                    f.write(f"{tr['current']:13.5e}{xe*u_scale:16.8e}{ye*u_scale:16.8e}{xs:16.8e}{ys:16.8e}\n")
            f.write("\n")


# =============================================================================
# Entry Point
# =============================================================================

def print_banner():
    print("\n")
    print("     ******************************************************************")
    print("     *                                                                *")
    print("     *                          SOURCE V2.0                           *")
    print("     *                                                                *")
    print("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    print("     *         (Exact Flow-Tube Physics & Fast Vectorized Port)       *")
    print("     *                                                                *")
    print("     ******************************************************************\n")
    print("         Program SOURCEV   For Computing Potential Distributions")
    print("         ---------------   -------------------------------------")
    print("                           of Electron or Ion Sources")
    print("                           --------------------------\n")


def main():
    print_banner()
    if len(sys.argv) > 1:
        root = sys.argv[1].strip()
    else:
        root = input("\nEnter Electron Source (or Lens) Root Filename:   ").strip()

    if root.lower().endswith(".dat"):
        root = root[:-4]

    solver = SourceVSolver(root)
    solver.read_data()
    solver.set_fe_coefficients()
    solver.compute_potentials_and_space_charge()
    solver.write_out_results()


def _pause_before_exit():
    """Only wait for Enter when attached to a real terminal (GUI/subprocess safe)."""
    try:
        interactive = sys.stdin is not None and sys.stdin.isatty()
    except Exception:
        interactive = False
    if not interactive:
        return
    try:
        input("\n프로그램이 종료되었습니다. 창을 닫으려면 Enter 키를 누르세요...")
    except (EOFError, KeyboardInterrupt):
        pass


def _run_cli():
    try:
        main()
        code = 0
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else (0 if exc.code is None else 1)
    except Exception:
        print("\n" + "=" * 65)
        print("[실행 중 오류 발생 - 아래 메시지를 확인해 주세요]")
        traceback.print_exc()
        print("=" * 65)
        code = 1
    _pause_before_exit()
    return code


if __name__ == "__main__":
    sys.exit(_run_cli())
