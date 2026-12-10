#!/usr/bin/env python3
"""
======================================================================
                    SOURCE V2.0 - SOURCET (Fast Edition)
   Exact & High-Speed Python 3 Port of Program SOURCET:
   For computing trajectories in electron or ion sources (with optional
   magnetic lens or electrostatic lens chaining) by 4th-Order Runge-Kutta.

   100% File-Compatible with MEBS SOURCEV (.dat, .pot, .ics) and
   downstream SOURCEP / Lens modules (.ray binary & .res formatted text).
======================================================================
"""

import sys
import os
import math
import time
import struct
import traceback
import numpy as np
from scipy.interpolate import CubicSpline


# =============================================================================
# Global Constants & Data Structures
# =============================================================================

NPTS = 9
NCAT = 20
NT = 10

KEYWORDS_DAT = [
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

KEYWORDS_ICS = [
    "", "minimum arc length", "maximum arc length", "number of points",
    "energies", "polar angles", "azimuth angles", "time step factor",
    "output energy plane"
]


def error_message(msg: str):
    print(f"\nError - {msg}\n")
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
        error_message("Radius of curvature too small")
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


def set_curvature_centre(z2, r2, z1, r1, rc):
    """Exact port of SOURCET set_curvature_centre()."""
    z0 = 0.5 * (z1 + z2)
    z21 = z2 - z1
    r21 = r2 - r1
    h = 0.5 * math.hypot(z21, r21)
    b = math.sqrt(rc * rc - h * h) if abs(rc) >= h else 0.0
    al = abs(math.atan2(z21, r21))
    return z0 - b * math.cos(al)


# =============================================================================
# Core Trajectory Solver Class: SOURCET
# =============================================================================

class SourceTSolver:
    def __init__(self, root_name: str):
        # Physical constants
        self.e = 1.6021892e-19
        self.m_mass = 9.109534e-31
        self.pi = 4.0 * math.atan(1.0)
        self.mu0 = 4.0e-7 * self.pi
        self.c_light = 2.99792458e8

        # Parameters
        self.root = root_name
        self.titlee = root_name + "\n"
        self.titlem = ""
        self.roote = ""
        self.rootm = ""

        self.eta = self.e / self.m_mass
        self.eps0 = self.eta / (2.0 * self.c_light ** 2)
        self.el = 0
        self.m_lens = 0
        self.ion = 'n'
        self.lmis = 'n'
        self.units = 'm'
        self.eion = 1.0
        self.mion = 56.0
        self.dt = 0.33
        self.kt = 40

        # Cathode regions (principal mesh line numbers, 1-based)
        self.num_cat = 1
        self.it_cat = [[0, 0, 0] for _ in range(NCAT + 1)]
        self.it_cat[1] = [0, 1, 1000]

        # Magnetic lens
        self.zml = 0.0
        self.at = 0.0
        self.iaxb = 0
        self.mag_z0 = None
        self.mag_b0 = None
        self.mag_spline = None

        # Mesh dimensions & arrays
        self.imax = 0
        self.jmax = 0
        self.il = 0
        self.jl = 0
        self.ip = 0
        self.jp = 0
        self.jelax = 0
        self.rshift = 0.0

        self.Z = None          # (jp, ip)
        self.R = None          # (jp, ip)
        self.V = None          # (jp, ip) read from .pot
        self.Vrel = None       # (jp, ip)
        self.vcat = 0.0
        self.rcc = None        # 1-based cathode surface curvature array [1..ip]
        self.iflag_el = None   # (jl, il) >= 10 inside electrode
        self.elem_is_electrode = None

        # Mapping & fast lookup structures
        self.amap = None
        self.bmap = None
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

        # .ics Initial Trajectory Parameters
        self.nt = 0
        self.lti = [0] * (NT + 1)
        self.lti[1] = 1
        self.arcmin = [0.0] * (NT + 1)
        self.arcmax = [0.0] * (NT + 1)
        self.dsem = [0.0] * (NT + 1)
        self.eitmin = 0.0
        self.eitmax = 0.0
        self.de = 0.0
        self.alitmin = 0.0
        self.alitmax = 0.0
        self.dal = 0.0
        self.phitmin = 0.0
        self.phitmax = 0.0
        self.dph = 0.0
        self.ne = 1
        self.nal = 1
        self.nph = 1

        self.zexread = 1.0e8
        self.zenread = -1.0e8
        self.zent = 0.0
        self.zexit = 0.0
        self.ienergy = 0
        self.zenergy = 0.0

        self.arc_arr = None
        self.sem_arr = None

        # Per-ray arrays (1-based index 1..nti)
        self.nti = 0
        self.nq0 = []
        self.uq0 = []
        self.vq0 = []
        self.sint = []
        self.energy = []
        self.anglex = []
        self.angley = []

        self.dv = []
        self.zqi = []
        self.xqi = []
        self.yqi = []
        self.zdi = []
        self.xdi = []
        self.ydi = []
        self.zct = []
        self.rct = []
        self.el_iqi = []
        self.el_jqi = []

        self.zqf = []
        self.xqf = []
        self.yqf = []
        self.zdf = []
        self.xdf = []
        self.ydf = []

        self.xet = []
        self.yet = []
        self.xef = []
        self.yef = []
        self.zef = []
        self.energyt = []

        self._ics_lines = []
        self._gres_lines = []

    # -------------------------------------------------------------------------
    # STEP 1: Open & Parse .dat, .pot, and .ics (or previous .res)
    # -------------------------------------------------------------------------
    def read_data(self):
        dat_path = f"{self.root}.dat"
        pot_path = f"{self.root}.pot"
        res_path = f"{self.root}.res"
        ray_path = f"{self.root}.ray"

        print("\nOpening files:")
        if not os.path.exists(dat_path):
            error_message(f"can't open  input file:  {dat_path}")
        print(f"     {dat_path}    ( input) ")

        if not os.path.exists(pot_path):
            error_message(f"can't open  input file:  {pot_path}")
        print(f"     {pot_path}    ( input) ")
        print(f"     {res_path}    (output) ")
        print(f"     {ray_path}    (output) ")

        with open(dat_path, "r", encoding="utf-8", errors="ignore") as f:
            dat_lines = f.readlines()

        mesh_idx = self._check_dat_keywords(dat_lines)
        header_lines = dat_lines[:mesh_idx]
        body_lines = dat_lines[mesh_idx + 1:]

        self._check_electrostatic_lens_or_ics(header_lines)
        self._parse_dat_header(header_lines)
        if self.el == 0:
            self._parse_ics_parameters()

        print("\nAllocating memory for arrays")
        print("\nReading Data")

        self._read_mesh_and_electrodes(body_lines)
        self._read_source_potentials(pot_path)

        if self.m_lens == 1:
            self._read_magnetic_lens()

        self._compute_mapping_coefficients()
        self._initialise_variables()

        if self.el == 1:
            self._read_initial_conditions_for_el()

        self._set_potential_vrel()

    def _check_dat_keywords(self, lines):
        for idx, raw in enumerate(lines):
            clean = strip_comment(raw).strip().lower()
            if not clean:
                continue
            matched = 0
            for kw_i in range(1, len(KEYWORDS_DAT)):
                if clean.startswith(KEYWORDS_DAT[kw_i]):
                    matched = kw_i
                    break
            if matched == 0:
                print(f"\nWrong spelling of Keyword at Line {idx + 1} in .dat file")
                sys.exit(1)
            if KEYWORDS_DAT[matched] == "mesh":
                return idx
        error_message("Keyword MESH has not been specified in .dat file")

    def _check_electrostatic_lens_or_ics(self, header_lines):
        for raw in header_lines:
            clean = strip_comment(raw).strip()
            low = clean.lower()
            if low.startswith("electrostatic lens"):
                self.el = 1
                parts = clean[18:].strip().split()
                if parts:
                    self.roote = parts[-1]
                else:
                    self.roote = input("\nEnter Root Filename of Previous Source or Lens:   ").strip()
                gres_path = f"{self.roote}.res"
                print("\nOpening files:\n")
                if not os.path.exists(gres_path):
                    error_message(f"can't open  input file:  {gres_path}")
                print(f"     {gres_path}    ( input) ")
                with open(gres_path, "r", encoding="utf-8", errors="ignore") as gf:
                    self._gres_lines = gf.readlines()
                return

        # Source mode: open .ics file
        ics_path = f"{self.root}.ics"
        print("")
        if not os.path.exists(ics_path):
            error_message(f"can't open  input file:  {ics_path}")
        print(f"     {ics_path}    ( input) ")
        with open(ics_path, "r", encoding="utf-8", errors="ignore") as icf:
            self._ics_lines = icf.readlines()

        for idx, raw in enumerate(self._ics_lines):
            clean = strip_comment(raw).strip().lower()
            if not clean:
                continue
            matched = any(clean.startswith(KEYWORDS_ICS[k]) for k in range(1, len(KEYWORDS_ICS)))
            if not matched:
                print(f"\nWrong spelling of Keyword at Line {idx + 1} in .ics file")
                sys.exit(1)

    def _parse_dat_header(self, header_lines):
        for raw in header_lines:
            clean = strip_comment(raw).strip()
            low = clean.lower()
            if not low:
                continue
            if low.startswith("title"):
                rest = raw[raw.lower().find("title") + 5:].lstrip()
                self.titlee = rest if rest.endswith("\n") else (rest + "\n")
            elif low.startswith("units") or low.startswith("unit"):
                kw_len = 5 if low.startswith("units") else 4
                u = low[kw_len:].strip()
                if u.startswith("mm"):
                    self.units = 'm'
                elif u.startswith("micron"):
                    self.units = 'u'
                else:
                    error_message("UNITS can only be specifies as mm or microns")
            elif low.startswith("relativity"):
                arg = low[10:].strip()
                if arg.startswith("off"):
                    self.eps0 = 0.0

        unit_scale = 1.0e-6 if self.units == 'u' else 1.0e-3

        i = 0
        n_lines = len(header_lines)
        cat_regs = []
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
            elif low.startswith("region"):
                vals = parse_floats_from_line(clean[6:])
                ic1 = int(vals[0]) if len(vals) >= 2 else 1
                ic2 = int(vals[1]) if len(vals) >= 2 else 1000
                cat_regs.append((ic1, ic2))
            elif low.startswith("gas ion emission") or low.startswith("ion emission"):
                kw_len = 16 if low.startswith("gas ion emission") else 12
                vals = parse_floats_from_line(clean[kw_len:])
                if len(vals) < 4:
                    error_message("GAS ION EMISSION should be specified by 4 parameters")
                self.ion = 'y'
                self.e *= vals[0]
                self.m_mass *= 1836.0 * vals[1]
                self.eta = self.e / self.m_mass
                self.eps0 = self.eta / (2.0 * self.c_light ** 2)
            elif low.startswith("liquid metal ion emission"):
                self.lmis = 'y'
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sl = sub.lower()
                    if sl.startswith("mass"):
                        self.mion = parse_floats_from_line(sub[4:])[0]
                    elif sl.startswith("charge"):
                        self.eion = parse_floats_from_line(sub[6:])[0]
                    elif sl and any(sl.startswith(k) for k in ["space charge", "magnetic lens", "energy spread", "exit plane"]):
                        break
                    j += 1
                self.e *= self.eion
                self.m_mass *= 1836.0 * self.mion
                self.eta = self.e / self.m_mass
                self.eps0 = self.eta / (2.0 * self.c_light ** 2)
                i = j - 1
            elif low.startswith("magnetic lens"):
                self.m_lens = 1
                parts = clean[13:].strip().split()
                if parts:
                    self.rootm = parts[-1]
                j = i + 1
                while j < n_lines:
                    sub = strip_comment(header_lines[j]).strip()
                    sl = sub.lower()
                    if sl.startswith("position"):
                        v = parse_floats_from_line(sub[8:])
                        if v:
                            self.zml = v[0] * unit_scale
                    elif sl.startswith("excitation"):
                        v = parse_floats_from_line(sub[10:])
                        if v:
                            self.at = v[0]
                    elif sl.startswith("axial flux densities"):
                        self.iaxb = 1
                    elif sl and not any(sl.startswith(k) for k in ["position", "excitation", "axial flux"]):
                        break
                    j += 1
                i = j - 1
            i += 1

        if cat_regs:
            cat_regs.sort(key=lambda pair: pair[1], reverse=True)
            self.num_cat = len(cat_regs)
            for idx_c, (c1, c2) in enumerate(cat_regs, start=1):
                self.it_cat[idx_c][1] = c1
                self.it_cat[idx_c][2] = c2

    def _parse_ics_parameters(self):
        unit_scale = 1.0e-6 if self.units == 'u' else 1.0e-3
        self.nt = 0
        n_min = 0
        n_max = 0

        for raw in self._ics_lines:
            clean = strip_comment(raw).strip()
            low = clean.lower()
            if not low:
                continue
            if low.startswith("number of points"):
                vals = parse_floats_from_line(clean[16:])
                if len(vals) != 1:
                    error_message("NUMBER OF POINTS should be specified by one value")
                self.nt += 1
                if self.nt > NT:
                    error_message("Number of ray starting regions too large")
                self.lti[self.nt] = int(vals[0])
            elif low.startswith("minimum arc length"):
                vals = parse_floats_from_line(clean[18:])
                if len(vals) != 1:
                    error_message("MINIMUM ARC LENGTH should be specified by one value")
                n_min += 1
                self.arcmin[n_min] = vals[0] * unit_scale
            elif low.startswith("maximum arc length"):
                vals = parse_floats_from_line(clean[18:])
                if len(vals) != 1:
                    error_message("MAXIMUM ARC LENGTH should be specified by one value")
                n_max += 1
                self.arcmax[n_max] = vals[0] * unit_scale
            elif low.startswith("energies"):
                vals = parse_floats_from_line(clean[8:])
                if len(vals) < 3:
                    error_message("ENERGIES should be specified by three parameters")
                self.eitmin, self.eitmax, self.de = vals[0], vals[1], vals[2]
            elif low.startswith("polar angles"):
                vals = parse_floats_from_line(clean[12:])
                if len(vals) < 3:
                    error_message("POLAR ANGLES should be specified by three parameters")
                self.alitmin, self.alitmax, self.dal = vals[0], vals[1], vals[2]
            elif low.startswith("azimuth angles"):
                vals = parse_floats_from_line(clean[14:])
                if len(vals) < 3:
                    error_message("AZIMUTH ANGLES should be specified by three parameters")
                self.phitmin, self.phitmax, self.dph = vals[0], vals[1], vals[2]
            elif low.startswith("time step factor"):
                vals = parse_floats_from_line(clean[16:])
                if len(vals) < 1:
                    error_message("TIME STEP FACTOR should be specified by one parameter")
                self.dt = vals[0]
            elif low.startswith("output energy plane"):
                vals = parse_floats_from_line(clean[19:])
                if len(vals) < 1:
                    error_message("OUTPUT ENERGY PLANE should be specified by one parameter")
                self.zenergy = vals[0] * unit_scale
                self.ienergy = 1

        if self.nt == 0:
            self.nt = 1
        if n_min > 1 and n_min != self.nt:
            error_message("Number of ARCMIN not equal to number of ray starting regions")
        if n_max > 1 and n_max != self.nt:
            error_message("Number of ARCMAX not equal to number of ray starting regions")

        self.ne = 1 if self.de == 0.0 else (1 + int((self.eitmax - self.eitmin) / self.de + 1e-9))
        self.nal = 1 if self.dal == 0.0 else (1 + int((self.alitmax - self.alitmin) / self.dal + 1e-9))
        self.nph = 1 if self.dph == 0.0 else (1 + int((self.phitmax - self.phitmin) / self.dph + 1e-9))

    # -------------------------------------------------------------------------
    # Read Mesh, Electrodes, and SOURCEV .pot File
    # -------------------------------------------------------------------------
    def _read_mesh_and_electrodes(self, body_lines):
        ptr = 0
        total_lines = len(body_lines)
        unit_scale = 1.0e-6 if self.units == 'u' else 1.0e-3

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

        for k in range(1, self.num_cat + 1):
            if self.it_cat[k][2] > self.imax:
                self.it_cat[k][2] = self.imax

        mz = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_z[1:]], dtype=float)
        mr = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_r[1:]], dtype=float)
        mrcz = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_rcz[1:]], dtype=float)
        mrcr = np.array([[row[c + 1] * unit_scale for c in range(ncolumn)] for row in t_rcr[1:]], dtype=float)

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

        # Determine ncur (1-based row index inside emission area for concentric check)
        ncur_1b = nrow
        if self.lmis == 'n':
            zcat = -1.0e6
            for k in range(1, self.num_cat + 1):
                for i_r in range(1, nrow + 1):
                    if self.it_cat[k][1] <= n_rows[i_r - 1] <= self.it_cat[k][2]:
                        if mrcz[i_r - 1, 0] > 0.0 and zcat < mz[i_r - 1, 0]:
                            zcat = mz[i_r - 1, 0]
                            ncur_1b = min(nrow, i_r + 1)

        self.Z = np.zeros((self.jp, self.ip), dtype=float)
        self.R = np.zeros((self.jp, self.ip), dtype=float)

        for j in range(1, ncolumn):
            ja = 2 * (m_cols[j - 1] - 1)
            jb = 2 * (m_cols[j] - 1)
            fjba = float(jb - ja)

            row_ax = ncur_1b - 2  # 0-based index for (iaxis - 1)
            rc1 = mrcz[row_ax, j - 1]
            rc2 = mrcz[row_ax, j]
            ax_exp = 0.0
            if rc1 > 0.0 and rc2 > 0.0:
                z10 = set_curvature_centre(mz[row_ax, j - 1], mr[row_ax, j - 1],
                                           mz[row_ax + 1, j - 1], mr[row_ax + 1, j - 1], rc1)
                z20 = set_curvature_centre(mz[row_ax, j], mr[row_ax, j],
                                           mz[row_ax + 1, j], mr[row_ax + 1, j], rc2)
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

        # Shift r if planar without axis has negative r, and zero axis r
        r_min = float(self.R.min())
        if r_min < -1e-12:
            self.rshift = -r_min
            self.R += self.rshift
        else:
            self.R[:, self.ip - 1] = 0.0

        # Set 1-based cathode surface curvature rcc[1..ip]
        self.rcc = np.zeros(self.ip + 2, dtype=float)
        for i_blk in range(1, nrow):
            i1 = 2 * n_rows[i_blk - 1] - 1
            i2 = 2 * n_rows[i_blk] - 1
            for ii in range(i1, i2):
                self.rcc[ii] = mrcz[i_blk - 1, 0]
        self.rcc[self.ip] = mrcz[nrow - 2, 0]

        self.zent = self.Z[0, self.ip - 1] if self.zenread < -1.0e7 else self.zenread

        # Read Electrodes block
        self.elem_is_electrode = np.zeros((self.jl, self.il), dtype=bool)
        self.iflag_el = np.zeros((self.jl + 2, self.il + 2), dtype=int)
        self.jelax = 0

        elec_block = next_table_block()
        for row in elec_block:
            if len(row) >= 4:
                ja, jb, ia, ib = int(row[0]), int(row[1]), int(row[2]), int(row[3])
                if ib == self.il + 1 and ja < jb and ja > self.jelax:
                    self.jelax = ja
                if jb > ja and ib > ia:
                    self.elem_is_electrode[ja - 1:jb - 1, ia - 1:ib - 1] = True
                    self.iflag_el[ja:jb, ia:ib] = 10

    def _read_source_potentials(self, pot_path: str):
        """
        Reads standard 5-column MEBS .pot file produced by SOURCEV (C or Python).
        Robust against blank lines while strictly matching (jp, ip) grid layout.
        """
        self.V = np.zeros((self.jp, self.ip), dtype=float)
        with open(pot_path, "r", encoding="utf-8", errors="ignore") as pf:
            lines = pf.readlines()

        # Skip 4 header lines just like C read_source_potentials()
        ptr = 4
        n_lines = len(lines)
        j5 = ((self.jp + 4) // 5) * 5

        for jc in range(5, j5 + 1, 5):
            ja = jc - 5          # 0-based start column
            jb = min(self.jp, jc)  # 0-based exclusive end column
            ncols_expected = jb - ja

            # Advance to column-index header line
            while ptr < n_lines and len(parse_floats_from_line(lines[ptr])) == 0:
                ptr += 1
            ptr += 1  # skip column header line (e.g. "1   2   3   4   5")

            for i_node in range(self.ip):
                while ptr < n_lines and len(parse_floats_from_line(lines[ptr])) == 0:
                    ptr += 1
                if ptr >= n_lines:
                    error_message(f"Unexpected end of .pot file at i={i_node+1}, j={ja+1}..{jb}")
                vals = parse_floats_from_line(lines[ptr])
                ptr += 1
                if len(vals) < ncols_expected + 1:
                    error_message("Malformed row in .pot file")
                for k_col in range(ncols_expected):
                    self.V[ja + k_col, i_node] = vals[k_col + 1]

    def _read_magnetic_lens(self):
        if self.iaxb == 1:
            axb_path = f"{self.rootm}.axb"
            if not os.path.exists(axb_path):
                error_message(f"can't open  input file:  {axb_path}")
            print(f"     {axb_path}    ( input) ")
            unit_scale = 1.0e-6 if self.units == 'u' else 1.0e-3
            with open(axb_path, "r", encoding="utf-8", errors="ignore") as f:
                lines = f.readlines()
            self.titlem = lines[0] if lines else "\n"
            if not self.titlem.endswith("\n"):
                self.titlem += "\n"
            z_list, b_list = [], []
            for raw in lines[7:]:
                vals = parse_floats_from_line(raw)
                if len(vals) != 2:
                    break
                z_list.append(vals[0] * unit_scale + self.zml)
                b_list.append(vals[1] * self.at if self.at != 0.0 else vals[1])
            self.mag_z0 = np.array(z_list, dtype=float)
            self.mag_b0 = np.array(b_list, dtype=float)
            if len(self.mag_z0) >= 4:
                self.mag_spline = CubicSpline(self.mag_z0, self.mag_b0, bc_type="natural")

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

        self._np_zmin = z_min_raw - tol_z
        self._np_zmax = z_max_raw + tol_z
        self._np_rmin = r_min_raw - tol_r
        self._np_rmax = r_max_raw + tol_r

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

    def _initialise_variables(self):
        # Note: in SOURCET, param.it[1][2] stores principal mesh line index (imax = il + 1)
        if self.jelax > 0 and (2 * self.it_cat[1][2] - 1) == self.ip:
            self.zexit = self.Z[2 * (self.jelax - 1), self.ip - 1]
        else:
            self.zexit = self.Z[self.jp - 1, self.ip - 1]

        if self.zexit > self.zexread:
            self.zexit = self.zexread

    def _read_initial_conditions_for_el(self):
        """Exact port of C read_initial_conditions_for_el() chaining from previous .res."""
        lines = self._gres_lines
        delta = 1.0e-3 * abs(self.Z[1, self.ip - 1] - self.Z[0, self.ip - 1])
        unit_scale = 1.0e-6 if self.units == 'u' else 1.0e-3

        zi = float(lines[3][33:].strip().split()[0])
        vi = float(lines[5][33:].strip().split()[0])
        self.dt = float(lines[7][33:].strip().split()[0])

        # Skip initial trajectory table to reach exit trajectory table
        ptr = 15
        while ptr < len(lines) and len(parse_floats_from_line(lines[ptr])) > 0:
            ptr += 1
        while ptr < len(lines) and len(parse_floats_from_line(lines[ptr])) == 0:
            ptr += 1
        # Skip "Computed Trajectory Data..." heading & column header
        while ptr < len(lines) and len(parse_floats_from_line(lines[ptr])) == 0:
            ptr += 1

        # Allocate 1-based lists (index 0 dummy)
        self.dv = [0.0]
        self.zqi, self.xqi, self.yqi = [0.0], [0.0], [0.0]
        self.zdi, self.xdi, self.ydi = [0.0], [0.0], [0.0]
        self.zct, self.rct = [0.0], [0.0]
        self.el_iqi, self.el_jqi = [0], [0]
        self.energy = [0.0]
        self.nti = 0

        while ptr < len(lines):
            vals = parse_floats_from_line(lines[ptr])
            ptr += 1
            if not vals:
                break
            if len(vals) >= 6 and abs(vals[1] - zi) <= max(delta * (1e6 if self.units == 'u' else 1e3), 1e-4):
                self.nti += 1
                dv_n = vals[0]
                ve = vi + dv_n
                xi = vals[2] * unit_scale
                yi = vals[3] * unit_scale
                xdi_s = vals[4]
                ydi_s = vals[5]
                ei = ve * (1.0 + self.eps0 * ve)

                alpha = math.atan(xdi_s)
                phi = math.atan(ydi_s)
                vdot = math.sqrt(max(0.0, 2.0 * self.eta * ei))
                sina = math.sin(alpha)
                cosa = math.sqrt(max(0.0, 1.0 - sina * sina))
                sinp = math.sin(phi)
                cosp = math.sqrt(max(0.0, 1.0 - sinp * sinp))

                zq_start = self.zent
                self.dv.append(dv_n)
                self.energy.append(dv_n)
                self.zqi.append(zq_start)
                self.xqi.append(xi)
                self.yqi.append(yi)
                self.xdi.append(vdot * sina * cosp)
                self.ydi.append(vdot * sina * sinp)
                self.zdi.append(vdot * cosa)
                self.zct.append(zq_start)
                self.rct.append(math.hypot(xi, yi))
                self.el_iqi.append(self.il)
                self.el_jqi.append(1)

        self.vcat = self.V[0, self.ip - 1] - vi

    def _set_potential_vrel(self):
        if self.el == 0:
            # 1-based node index (2*param.it[1][1] - 1) -> 0-based (2*it_cat[1][1] - 2)
            cat_node = 2 * self.it_cat[1][1] - 2
            self.vcat = self.V[0, cat_node]
        dv_arr = self.V - self.vcat
        self.Vrel = dv_arr * (1.0 + self.eps0 * dv_arr)

    # -------------------------------------------------------------------------
    # STEP 2: Cathode Arc-Length Mapping & Initial Trajectory Conditions
    # -------------------------------------------------------------------------
    def _set_initial_trajectory_conditions(self):
        """Exact port of SOURCET set_initial_trajectory_conditions()."""
        ip1 = self.ip - 1
        ic0 = ip1 * self.kt
        self.arc_arr = np.zeros(ic0 + 2, dtype=float)

        ic = ic0
        warc = 0.0
        for i_1b in range(ip1, 0, -1):
            # 1-based node ia = i_1b + 1, ib = i_1b -> 0-based i_1b and i_1b - 1
            wid = math.hypot(self.Z[0, i_1b] - self.Z[0, i_1b - 1],
                             self.R[0, i_1b] - self.R[0, i_1b - 1]) / float(self.kt)
            for _ in range(1, self.kt + 1):
                warc += wid
                self.arc_arr[ic] = warc
                ic -= 1

        lti_work = list(self.lti)
        for lt in range(1, self.nt + 1):
            if self.arcmin[lt] > 0.0:
                if lt == 1:
                    lti_work[lt] += 1
                elif self.arcmin[lt] > self.arcmax[lt - 1]:
                    lti_work[lt] += 1

        self.sem_arr = np.zeros(self.ip + 2, dtype=float)
        self.sem_arr[self.ip] = 0.0
        for i_1b in range(ip1, 0, -1):
            k = i_1b * self.kt
            darc = self.kt * (self.arc_arr[k - 1] - self.arc_arr[k]) if k > 1 else self.arc_arr[1]
            self.sem_arr[i_1b] = self.sem_arr[i_1b + 1] + darc

        for n_reg in range(1, self.nt + 1):
            if self.arcmin[n_reg] > 0.0:
                if n_reg == 1 or self.arcmin[n_reg] > self.arcmax[n_reg - 1]:
                    nlti = lti_work[n_reg] - 1
                else:
                    nlti = lti_work[n_reg]
            else:
                nlti = lti_work[n_reg]
            self.dsem[n_reg] = (self.arcmax[n_reg] - self.arcmin[n_reg]) / float(max(1, nlti))

        # Build 1-based ray parameter lists
        self.nq0 = [0]
        self.uq0 = [0.0]
        self.vq0 = [0.0]
        self.sint = [0.0]
        self.energy = [0.0]
        self.anglex = [0.0]
        self.angley = [0.0]

        for lt in range(1, self.nt + 1):
            nq_l, uq_l, vq_l, sint_l = [0], [0.0], [0.0], [0.0]
            l_cnt = 0

            if self.arcmin[lt] == 0.0:
                seml = self.dsem[lt]
            else:
                if lt == 1 or self.arcmin[lt] > self.arcmax[lt - 1]:
                    seml = self.arcmin[lt]
                else:
                    seml = self.arcmin[lt] + self.dsem[lt]

            for i_1b in range(ip1, 0, -1):
                k_el_1b = (i_1b + 1) // 2
                while seml >= self.sem_arr[i_1b + 1] and seml <= 1.0001 * self.sem_arr[i_1b]:
                    denom = self.sem_arr[i_1b] - self.sem_arr[i_1b + 1]
                    ff = (seml - self.sem_arr[i_1b + 1]) / denom if denom > 0.0 else 0.0
                    vq_val = (-1.0 + ff) if (i_1b == 2 * k_el_1b) else ff
                    if vq_val > 1.0001:
                        break

                    l_cnt += 1
                    uq_l.append(-0.9)
                    vq_l.append(vq_val)
                    nq_l.append(k_el_1b)

                    # C: dz = ele.z[i] - ele.z[i+1] -> 0-based: Z[0, i_1b - 1] - Z[0, i_1b]
                    dz = self.Z[0, i_1b - 1] - self.Z[0, i_1b]
                    dr = self.R[0, i_1b - 1] - self.R[0, i_1b]
                    dl = math.hypot(dz, dr)

                    rc_i = self.rcc[i_1b]
                    if rc_i == 0.0:
                        sint_val = -dz / max(1e-15, dl)
                    else:
                        theta = -math.atan2(dz, dr)
                        dlc = rc_i * rc_i - 0.25 * dl * dl
                        if dlc < 0.0:
                            error_message("Cathode radius of curvature too small")
                        dlc = math.sqrt(dlc)
                        phi = math.atan2(0.5 * dl, dlc)
                        st1 = math.sin(theta - phi)
                        st2 = math.sin(theta + phi)
                        sint_val = (1.0 - ff) * st1 + ff * st2
                    sint_l.append(sint_val)

                    if l_cnt >= lti_work[lt]:
                        break
                    seml += self.dsem[lt]
                if l_cnt >= lti_work[lt]:
                    break

            for l_idx in range(1, l_cnt + 1):
                for i_e in range(1, self.ne + 1):
                    energym = self.eitmin + float(i_e - 1) * self.de
                    if energym == 0.0:
                        self.nq0.append(nq_l[l_idx])
                        self.uq0.append(uq_l[l_idx])
                        self.vq0.append(vq_l[l_idx])
                        self.sint.append(sint_l[l_idx])
                        self.energy.append(0.0)
                        self.anglex.append(0.0)
                        self.angley.append(0.0)
                    else:
                        for j_a in range(1, self.nal + 1):
                            for m_p in range(1, self.nph + 1):
                                self.nq0.append(nq_l[l_idx])
                                self.uq0.append(uq_l[l_idx])
                                self.vq0.append(vq_l[l_idx])
                                self.sint.append(sint_l[l_idx])
                                self.energy.append(energym)
                                self.anglex.append(self.alitmin + float(j_a - 1) * self.dal)
                                self.angley.append(self.phitmin + float(m_p - 1) * self.dph)

        self.nti = len(self.energy) - 1
        n_alloc = self.nti + 2
        self.dv = [0.0] * n_alloc
        self.zqi = [0.0] * n_alloc
        self.xqi = [0.0] * n_alloc
        self.yqi = [0.0] * n_alloc
        self.zdi = [0.0] * n_alloc
        self.xdi = [0.0] * n_alloc
        self.ydi = [0.0] * n_alloc

    # -------------------------------------------------------------------------
    # Fast Scalar Field Evaluator & 4th-Order Runge-Kutta Integrator
    # -------------------------------------------------------------------------
    def _eval_efield_fast(self, zq: float, rq: float, hint_j: int, hint_i: int,
                          u_prev: float, v_prev: float, Vrel_list):
        """Zero-NumPy-overhead isoparametric inversion & relativistic electric field evaluation."""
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
            return (False, hit_j, hit_i, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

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

        V_pt = nu0 * f0 + nu1 * f1 + nu2 * f2
        Vu = dnu0 * f0 + dnu1 * f1 + dnu2 * f2
        Vv = nu0 * df0 + nu1 * df1 + nu2 * df2

        u2, v2 = u * u, v * v
        uv = u * v
        zu = a1 + a3*v + 2.0*a4*u + a6*v2 + 2.0*a7*uv + 2.0*a8*u*v2
        zv = a2 + a3*u + 2.0*a5*v + 2.0*a6*uv + a7*u2 + 2.0*a8*u2*v
        ru = b1 + b3*v + 2.0*b4*u + b6*v2 + 2.0*b7*uv + 2.0*b8*u*v2
        rv = b2 + b3*u + 2.0*b5*v + 2.0*b6*uv + b7*u2 + 2.0*b8*u2*v

        inv_det = 1.0 / (zu * rv - zv * ru)
        Vz = (rv * Vu - ru * Vv) * inv_det
        Vr = (-zv * Vu + zu * Vv) * inv_det

        sgn_r = 1.0 if rq >= 0.0 else -1.0
        return (True, hit_j, hit_i, u, v, V_pt, self.eta * Vz, self.eta * Vr * sgn_r, sl)

    def _eval_bfield(self, zq: float, rq: float):
        if self.m_lens == 0 or self.iaxb == 0 or self.mag_spline is None:
            return 0.0, 0.0
        if zq < self.mag_z0[0] or zq > self.mag_z0[-1]:
            return 0.0, 0.0
        sp = self.mag_spline
        bax = float(sp(zq))
        bax1 = float(sp(zq, 1))
        bax2 = float(sp(zq, 2))
        bax3 = float(sp(zq, 3))
        r2 = rq * rq
        bz = self.eta * (bax - 0.25 * bax2 * r2)
        br = self.eta * (-0.5 * bax1 + 0.0625 * bax3 * r2) * rq
        return bz, br

    def _accel_xyz(self, xq: float, yq: float, zdot: float, xdot: float, ydot: float,
                   ez: float, er: float, bz: float, br: float, has_mag: bool):
        rq = math.hypot(xq, yq)
        if rq > 0.0:
            cth, sth = xq / rq, yq / rq
        else:
            cth, sth = 1.0, 0.0
        ax = er * cth
        ay = er * sth
        az = ez
        if has_mag:
            bx, by = br * cth, br * sth
            ax += by * zdot - bz * ydot
            ay += bz * xdot - bx * zdot
            az += bx * ydot - by * xdot
        return az, ax, ay

    def _init_one_trajectory(self, n: int, Vrel_list):
        """Exact port of SOURCET set_initial_conditions_of_one_trajectory(n)."""
        if self.el == 0:
            el_i_1b = self.nq0[n]
            el_i_0b = el_i_1b - 1
            a0, a1, a2, a3, a4, a5, a6, a7, a8 = self._amap_list[0][el_i_0b]
            b0, b1, b2, b3, b4, b5, b6, b7, b8 = self._bmap_list[0][el_i_0b]

            # Point on cathode surface (uq = -1.0)
            uq_c = -1.0
            vq = self.vq0[n]
            zrint1 = (a0 + (a1 + a3*vq + (a4 + a6*vq)*uq_c)*uq_c
                      + (a2 + (a5 + (a7 + a8*uq_c)*uq_c)*vq)*vq)
            zrint2 = (b0 + (b1 + b3*vq + (b4 + b6*vq)*uq_c)*uq_c
                      + (b2 + (b5 + (b7 + b8*uq_c)*uq_c)*vq)*vq)

            # Offset point at uq = -0.9
            uq = self.uq0[n]
            zq = (a0 + (a1 + a3*vq + (a4 + a6*vq)*uq)*uq
                  + (a2 + (a5 + (a7 + a8*uq)*uq)*vq)*vq)
            rq = (b0 + (b1 + b3*vq + (b4 + b6*vq)*uq)*uq
                  + (b2 + (b5 + (b7 + b8*uq)*uq)*vq)*vq)
            xq, yq = rq, 0.0

            sthl = self.sint[n]
            cthl = math.sqrt(max(0.0, 1.0 - sthl * sthl))
            al0 = self.anglex[n] * self.pi / 180.0
            sal0, cal0 = math.sin(al0), math.cos(al0)
            ph0 = self.angley[n] * self.pi / 180.0
            sph0, cph0 = math.sin(ph0), math.cos(ph0)

            v_n = cal0
            v_t = sal0 * cph0
            v_c = sal0 * sph0
            self.zdi[n] = v_n * cthl - v_t * sthl
            self.xdi[n] = v_n * sthl + v_t * cthl
            self.ydi[n] = v_c

            self.dv[n] = self.energy[n]
            self.zqi[n] = zrint1
            self.xqi[n] = zrint2
            self.yqi[n] = 0.0

            if self.iflag_el[1, el_i_1b] >= 10:
                return False, 0, 0, 0, 0, 0, 0, zrint1, zrint2, 0, 0

            if self.lmis == 'y':
                in_emit = True
            else:
                in_emit = False
                for k in range(1, self.num_cat + 1):
                    # Note: SOURCET compares element number nq0 with principal mesh lines it[k][1]..it[k][2]-1
                    if self.it_cat[k][1] <= el_i_1b <= self.it_cat[k][2]:
                        in_emit = True
                        break
                    if el_i_1b == self.it_cat[k][1] - 1 and vq < -0.995:
                        in_emit = True
                        break

            if not in_emit:
                return False, 0, 0, 0, 0, 0, 0, zrint1, zrint2, 0, 0

            ok, hj, hi, _, _, vi_el, _, _, _ = self._eval_efield_fast(
                zq, rq, 0, el_i_0b, uq, vq, Vrel_list
            )
            if not ok or (vi_el + self.energy[n] * cal0) < 0.0:
                return False, 0, 0, 0, 0, 0, 0, zrint1, zrint2, 0, 0

            if self.energy[n] == 0.0:
                vdot = math.sqrt(max(0.0, 2.0 * self.eta * vi_el))
                zdotq = vdot * cthl
                xdotq = vdot * sthl
                ydotq = 0.0
                self.zdi[n] = zdotq
                self.xdi[n] = xdotq
                self.ydi[n] = ydotq
            else:
                vedot = math.sqrt(2.0 * self.eta * self.energy[n])
                vedot_n = vedot * cal0
                vedot_t = vedot * sal0 * cph0
                vedot_c = vedot * sal0 * sph0

                # k_1b = 2 * nq0[n] -> 0-based i_node = 2 * el_i_1b - 1
                i_surf = 2 * el_i_1b - 1
                dz_m = self.Z[1, i_surf] - self.Z[0, i_surf]
                dr_m = self.R[1, i_surf] - self.R[0, i_surf]
                h_m = math.hypot(dz_m, dr_m)
                d_m = 0.1 * h_m

                if vi_el == 0.0:
                    t_fl = d_m / max(1e-15, vedot_n)
                elif vi_el > 0.0:
                    t_fl = d_m * (-vedot_n + math.sqrt(max(0.0, vedot_n * vedot_n + 2.0 * self.eta * vi_el))) / (self.eta * vi_el)
                else:
                    t_fl = d_m * (-vedot_n - math.sqrt(max(0.0, vedot_n * vedot_n + 2.0 * self.eta * vi_el))) / (self.eta * vi_el)

                vedot_n += t_fl * self.eta * vi_el / max(1e-15, d_m)
                zdotq = vedot_n * cthl - vedot_t * sthl
                xdotq = vedot_n * sthl + vedot_t * cthl
                ydotq = vedot_c

                d_t = vedot_t * t_fl
                d_c = vedot_c * t_fl
                zq -= d_t * sthl
                xq += d_t * cthl
                yq = d_c

            return True, zq, xq, yq, zdotq, xdotq, ydotq, zrint1, zrint2, hj, hi

        else:
            # Electrostatic lens mode
            zrint1 = self.zct[n]
            zrint2 = self.rct[n]
            return (True, self.zqi[n], self.xqi[n], self.yqi[n],
                    self.zdi[n], self.xdi[n], self.ydi[n],
                    zrint1, zrint2, 0, max(0, self.el_iqi[n] - 1))

    # -------------------------------------------------------------------------
    # Compute All Trajectories by 4th-Order Runge-Kutta & Write .ray + .res
    # -------------------------------------------------------------------------
    def compute_trajectories(self):
        t_start = time.perf_counter()
        print("\nComputing Trajectories")
        if self.el == 0:
            self._set_initial_trajectory_conditions()

        n_alloc = self.nti + 2
        self.zqf = [0.0] * n_alloc
        self.xqf = [0.0] * n_alloc
        self.yqf = [0.0] * n_alloc
        self.zdf = [0.0] * n_alloc
        self.xdf = [0.0] * n_alloc
        self.ydf = [0.0] * n_alloc

        self.xet = [0.0] * n_alloc
        self.yet = [0.0] * n_alloc
        self.xef = [0.0] * n_alloc
        self.yef = [0.0] * n_alloc
        self.zef = [0.0] * n_alloc
        self.energyt = [-1.0] * n_alloc

        Vrel_list = self.Vrel.tolist()
        elec_list = self._elem_elec_list
        has_mag = (self.m_lens == 1 and self.iaxb == 1 and self.mag_spline is not None)
        ray_path = f"{self.root}.ray"
        z_min_bound = float(self.Z.min()) - 1e-5

        print("")
        with open(ray_path, "wb") as ray_fp:
            t0_last = 0.0
            for n in range(1, self.nti + 1):
                init_ok, zq, xq, yq, zdotq, xdotq, ydotq, zrint1, zrint2, hj, hi = self._init_one_trajectory(n, Vrel_list)
                if not init_ok:
                    continue

                print(f"Computing trajectories by Runge-Kutta method (No. {n:3d})\r", end="", flush=True)

                # In SOURCET C: zrx[1]=(double)istep, zrx[2]=0.0, zrx[3]=zrint[1], zrx[4]=zrint[2],
                # zrx[5]=zqi[n], zrx[6]=xqi[n], then pairs (zq, rq)...
                coords_zr = [(zrint1, zrint2), (self.zqi[n], self.xqi[n])]

                u_prev, v_prev = -0.9, 0.0
                iexit = 0

                for _step in range(12000):
                    zp, xp, yp = zq, xq, yq
                    rp = math.hypot(xp, yp)
                    zdotp, xdotp, ydotp = zdotq, xdotq, ydotq

                    ok1, hj, hi, u_prev, v_prev, vi1, ez1, er1, sl1 = self._eval_efield_fast(
                        zp, rp, hj, hi, u_prev, v_prev, Vrel_list
                    )
                    if not ok1 or elec_list[hj][hi] or zp < z_min_bound or (vi1 + self.energy[n]) < 0.0:
                        break

                    veq2 = xdotp*xdotp + ydotp*ydotp + zdotp*zdotp
                    aeq = math.hypot(ez1, er1)
                    ds = max(1e-12, sl1 * self.dt)
                    t = t0_last
                    if aeq * ds > 1.0e-5 * veq2 and aeq > 0.0:
                        t = (-math.sqrt(veq2) + math.sqrt(veq2 + 2.0 * aeq * ds)) / aeq
                    elif veq2 > 0.0:
                        t = ds / math.sqrt(veq2)
                    else:
                        break
                    t0_last = t

                    # RK4 step with exact SOURCET exit-plane time-step rescaling loop
                    aborted = False
                    while True:
                        if iexit != 0:
                            ok1, hj, hi, u_prev, v_prev, vi1, ez1, er1, sl1 = self._eval_efield_fast(
                                zp, rp, hj, hi, u_prev, v_prev, Vrel_list
                            )
                            if not ok1 or elec_list[hj][hi]:
                                aborted = True
                                break

                        bz1, br1 = self._eval_bfield(zp, rp) if has_mag else (0.0, 0.0)
                        az1, ax1, ay1 = self._accel_xyz(xp, yp, zdotp, xdotp, ydotp, ez1, er1, bz1, br1, has_mag)
                        cdz1, cdx1, cdy1 = az1 * t, ax1 * t, ay1 * t
                        cz1, cx1, cy1 = zdotp * t, xdotp * t, ydotp * t

                        # Stage 2
                        zp1 = zp + 0.5 * cz1
                        if zp1 > self.zexit and zp < self.zexit:
                            iexit = 1
                            t *= (self.zexit - zp) / (zp1 - zp)
                            continue
                        xq2, yq2 = xp + 0.5 * cx1, yp + 0.5 * cy1
                        rq2 = math.hypot(xq2, yq2)
                        ok2, hj2, hi2, u2, v2, vi2, ez2, er2, _ = self._eval_efield_fast(
                            zp1, rq2, hj, hi, u_prev, v_prev, Vrel_list
                        )
                        if not ok2 or elec_list[hj2][hi2]:
                            aborted = True
                            break
                        bz2, br2 = self._eval_bfield(zp1, rq2) if has_mag else (0.0, 0.0)
                        az2, ax2, ay2 = self._accel_xyz(
                            xq2, yq2, zdotp + 0.5*cdz1, xdotp + 0.5*cdx1, ydotp + 0.5*cdy1,
                            ez2, er2, bz2, br2, has_mag
                        )
                        cdz2, cdx2, cdy2 = az2 * t, ax2 * t, ay2 * t
                        cz2 = (zdotp + 0.5 * cdz1) * t
                        cx2 = (xdotp + 0.5 * cdx1) * t
                        cy2 = (ydotp + 0.5 * cdy1) * t

                        # Stage 3
                        zp1 = zp + 0.5 * cz2
                        if zp1 > self.zexit and zp < self.zexit:
                            iexit = 1
                            t *= (self.zexit - zp) / (zp1 - zp)
                            continue
                        xq3, yq3 = xp + 0.5 * cx2, yp + 0.5 * cy2
                        rq3 = math.hypot(xq3, yq3)
                        ok3, hj3, hi3, u3, v3, vi3, ez3, er3, _ = self._eval_efield_fast(
                            zp1, rq3, hj2, hi2, u2, v2, Vrel_list
                        )
                        if not ok3 or elec_list[hj3][hi3]:
                            aborted = True
                            break
                        bz3, br3 = self._eval_bfield(zp1, rq3) if has_mag else (0.0, 0.0)
                        az3, ax3, ay3 = self._accel_xyz(
                            xq3, yq3, zdotp + 0.5*cdz2, xdotp + 0.5*cdx2, ydotp + 0.5*cdy2,
                            ez3, er3, bz3, br3, has_mag
                        )
                        cdz3, cdx3, cdy3 = az3 * t, ax3 * t, ay3 * t
                        cz3 = (zdotp + 0.5 * cdz2) * t
                        cx3 = (xdotp + 0.5 * cdx2) * t
                        cy3 = (ydotp + 0.5 * cdy2) * t

                        # Stage 4
                        zp1 = zp + cz3
                        if zp1 > self.zexit and zp < self.zexit:
                            iexit = 1
                            t *= (self.zexit - zp) / (zp1 - zp)
                            continue
                        xq4, yq4 = xp + cx3, yp + cy3
                        rq4 = math.hypot(xq4, yq4)
                        ok4, hj4, hi4, u4, v4, vi4, ez4, er4, _ = self._eval_efield_fast(
                            zp1, rq4, hj3, hi3, u3, v3, Vrel_list
                        )
                        if not ok4 or elec_list[hj4][hi4]:
                            aborted = True
                            break
                        bz4, br4 = self._eval_bfield(zp1, rq4) if has_mag else (0.0, 0.0)
                        az4, ax4, ay4 = self._accel_xyz(
                            xq4, yq4, zdotp + cdz3, xdotp + cdx3, ydotp + cdy3,
                            ez4, er4, bz4, br4, has_mag
                        )
                        cdz4, cdx4, cdy4 = az4 * t, ax4 * t, ay4 * t
                        cz4 = (zdotp + cdz3) * t
                        cx4 = (xdotp + cdx3) * t
                        cy4 = (ydotp + cdx3 * 0.0 + cdy3) * t
                        hj, hi, u_prev, v_prev = hj4, hi4, u4, v4
                        break

                    if aborted:
                        break

                    dz_rk = (cz1 + 2.0 * cz2 + 2.0 * cz3 + cz4) / 6.0
                    dx_rk = (cx1 + 2.0 * cx2 + 2.0 * cx3 + cx4) / 6.0
                    dy_rk = (cy1 + 2.0 * cy2 + 2.0 * cy3 + cy4) / 6.0
                    dvz_rk = (cdz1 + 2.0 * cdz2 + 2.0 * cdz3 + cdz4) / 6.0
                    dvx_rk = (cdx1 + 2.0 * cdx2 + 2.0 * cdx3 + cdx4) / 6.0
                    dvy_rk = (cdy1 + 2.0 * cdy2 + 2.0 * cdy3 + cdy4) / 6.0

                    zp_new = zp + dz_rk
                    if zp_new >= self.zexit and zp < self.zexit and dz_rk > 0.0:
                        tf = (self.zexit - zp) / dz_rk
                        iexit = 1
                    else:
                        tf = 1.0

                    zq = zp + tf * dz_rk
                    xq = xp + tf * dx_rk
                    yq = yp + tf * dy_rk
                    zdotq = zdotp + tf * dvz_rk
                    xdotq = xdotp + tf * dvx_rk
                    ydotq = ydotp + tf * dvy_rk
                    rq_cur = math.hypot(xq, yq)

                    # Check optional output energy plane crossing
                    if self.ienergy == 1 and zp <= self.zenergy <= zq:
                        zqp_span = zq - zp
                        frac_e = (self.zenergy - zp) / zqp_span if zqp_span > 0.0 else 0.0
                        vx_e = xdotp + (xdotq - xdotp) * frac_e
                        vy_e = ydotp + (ydotq - ydotp) * frac_e
                        vz_e = zdotp + (zdotq - zdotp) * frac_e
                        self.xet[n] = xp + (xq - xp) * frac_e
                        self.yet[n] = yp + (yq - yp) * frac_e
                        self.xef[n], self.yef[n], self.zef[n] = vx_e, vy_e, vz_e
                        vdot2 = vx_e*vx_e + vy_e*vy_e + vz_e*vz_e
                        if self.eps0 == 0.0:
                            self.energyt[n] = vdot2 / (2.0 * self.eta)
                        else:
                            self.energyt[n] = (-1.0 + math.sqrt(1.0 + 2.0 * vdot2 * self.eps0 / self.eta)) / (2.0 * self.eps0)

                    coords_zr.append((zq, rq_cur - self.rshift))

                    if iexit == 1:
                        # Exact SOURCET behavior: appends final exit pair once more when iexit == 1
                        coords_zr.append((zq, rq_cur - self.rshift))
                        break

                # Write binary .ray record matching exact C direct_access_write layout:
                # zrx[1] = (double)istep where total doubles in record = istep = 2 + 2 * len(coords_zr)
                istep = 2 + 2 * len(coords_zr)
                buf = [float(istep), 0.0]
                for z_pt, r_pt in coords_zr:
                    buf.append(float(z_pt))
                    buf.append(float(r_pt))
                ray_fp.write(struct.pack(f"{len(buf)}d", *buf))

                self.xqf[n] = xq - self.rshift
                self.yqf[n] = yq
                self.zqf[n] = zq if iexit == 0 else self.zexit
                self.xdf[n] = xdotq
                self.ydf[n] = ydotq
                self.zdf[n] = zdotq

            # End-of-file sentinel record (-1.e8, -1.e8)
            ray_fp.write(struct.pack("2d", -1.0e8, -1.0e8))

        print("")
        self._write_out_computed_trajectories()
        elapsed = time.perf_counter() - t_start
        print(f"\n     [Elapsed Trajectory Time: {elapsed:.3f} sec]")

    def _write_out_computed_trajectories(self):
        """Exact line-for-line & column-for-column port of SOURCET write_out_computed_trajectories()."""
        res_path = f"{self.root}.res"
        is_mm = (self.units == 'm')
        u_scale = 1.0e3 if is_mm else 1.0e6
        u_str = "mm" if is_mm else "um"

        with open(res_path, "w", encoding="utf-8") as f:
            f.write(self.titlee if self.titlee.endswith("\n") else self.titlee + "\n")
            if self.m_lens == 1:
                f.write(self.titlem if self.titlem.endswith("\n") else self.titlem + "\n")
            else:
                f.write("\n")
            f.write(" \n")

            f.write(f"Exit Plane                ({u_str}) = {u_scale * self.zexit:15.6g}\n\n")
            f.write(f"Beam Energy at Exit Plane (eV) = {self.V[self.jp - 1, self.ip - 1] - self.vcat:15.6f}\n\n")
            f.write(f"Time Step Factor               = {self.dt:15.6f}\n\n")

            f.write("\nInitial Trajectory Data :\n\n")
            if is_mm:
                f.write("\ndE (eV)     Zinit (mm)     Xinit (mm)     Yinit (mm)    Xslope_init    Yslope_init\n\n")
            else:
                f.write("\ndE (eV)     Zinit (mm)     Xinit (um)     Yinit (um)    Xslope_init    Yslope_init\n\n")

            for n in range(1, self.nti + 1):
                dv = self.dv[n]
                zq = self.zqi[n]
                xq = self.xqi[n] - self.rshift
                yq = self.yqi[n]
                if self.zdi[n] == 0.0:
                    xp = yp = 0.0
                else:
                    xp = self.xdi[n] / self.zdi[n]
                    yp = self.ydi[n] / self.zdi[n]
                f.write(f"{dv:7.3f}{u_scale*zq:15.7e}{u_scale*xq:15.7e}{u_scale*yq:15.7e}{xp:15.7e}{yp:15.7e}\n")

            f.write("\n\nComputed Trajectory Data at exit plane :\n\n")
            f.write(f"\ndE (eV)     Zexit ({u_str})     Xexit ({u_str})     Yexit ({u_str})         Xslope         Yslope\n\n")

            for n in range(1, self.nti + 1):
                dv = self.dv[n]
                xq = self.xqf[n]
                yq = self.yqf[n]
                zq = self.zqf[n]
                if self.zdf[n] == 0.0:
                    xp = yp = 0.0
                else:
                    xp = self.xdf[n] / self.zdf[n]
                    yp = self.ydf[n] / self.zdf[n]
                if self.m_lens == 0 and self.ydi[n] == 0.0:
                    yq = yp = 0.0
                f.write(f"{dv:7.3f}{u_scale*zq:15.6g}{u_scale*xq:15.7e}{u_scale*yq:15.7e}{xp:15.7e}{yp:15.7e}\n")

            f.write("\n")

            if self.ienergy == 1:
                f.write(f"\nComputed Trajectories and Energies at plane Z = {u_scale*self.zenergy:12.5f} {u_str}:\n\n")
                f.write(f"\n         X ({u_str})         Y ({u_str})         Xslope         Yslope    Energy (eV)\n\n")
                for n in range(1, self.nti + 1):
                    if self.energyt[n] > 0.0:
                        if self.zef[n] == 0.0:
                            xp = yp = 0.0
                        else:
                            xp = self.xef[n] / self.zef[n]
                            yp = self.yef[n] / self.zef[n]
                        f.write(f"{u_scale*(self.xet[n]-self.rshift):15.7e}{u_scale*self.yet[n]:15.7e}"
                                f"{xp:15.7e}{yp:15.7e}{self.energyt[n]:15.5f}\n")
                    else:
                        f.write(f"  (Trajectory No. {n} does not pass this plane)\n")


# =============================================================================
# Entry Point
# =============================================================================

def write_heading():
    print("\n")
    print("     ******************************************************************")
    print("     *                                                                *")
    print("     *                          SOURCE V2.0                           *")
    print("     *                                                                *")
    print("     * Electron and Ion Source Design Software Using Second-Order FEM *")
    print("     *             (Python 3 Fast Port of Program SOURCET)            *")
    print("     *                                                                *")
    print("     ******************************************************************\n")
    print("  Program SOURCET   For Computing Trajectories")
    print("  ---------------   --------------------------")
    print("                    in Electron or Ion Sources")
    print("                    --------------------------\n")


def main():
    write_heading()
    if len(sys.argv) > 1:
        root = sys.argv[1].strip()
    else:
        root = input("\nEnter Electron Source (or Lens) Root Filename:   ").strip()

    if root.lower().endswith(".dat"):
        root = root[:-4]

    solver = SourceTSolver(root)
    solver.read_data()
    solver.compute_trajectories()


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
