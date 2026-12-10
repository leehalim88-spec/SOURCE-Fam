"""MEBS OPTICS GUI v2 - paraxial ray tracing, Python port of AberCOM.cpp.

Everything below is a line-by-line port of the focusing / ray-tracing part of
``AberCOM.cpp``.  The C++ uses 1-based array indices everywhere, so the Python
lists here also carry a dummy slot 0 and index arithmetic transfers verbatim.

Ported:
  Divide_Column_Into_Field_Regions, Check_If_Lens_Fields_Outsiade_Zoi,
  Set_Field_Regions, Za_or_Zb_Max, Reset_Number_Of_Intervals,
  Set_Initial_NJ_For_Field_Regions, Check_If_Zap_In_Drift_Region,
  Check_If_Zcr_In_Rrift_Region, Set_Z_For_Drift_Regions,
  Set_Z_For_Field_Regions, Adjust_Integration_Intervals,
  Check_Field_For_Each_Element, Set_RK_Interval_Length,
  Set_Mag_and_Elec_Lens_Fields, Set_Mag_Lens_Field, Set_Ele_Lens_Field,
  Get_Ref_Number_Of_Field_Range, Quintic_Interpolate, New_Spline_Fit,
  Compute_Rays_Ra_and_Rb, Compute_Lens_Paraxial_Rays,
  Compute_Focusing_Functions, Convert_Reduced_Rays_To_Real_Rays,
  Compute_Rai_Ra1i_and_Rbi, Set_Ray_Values_At_A_Given_Plane,
  Compute_M_and_Theta, Integrate_A_Function, Compute_Complex_Rays_Wa_and_Wb,
  Find_Z_Positions_Of_Ray_Ra_Crossing_Axis, Set_Z_Where_Ra_Equal_To_Zero,
  Find_Image_Planes, Locate_A_Possible_Real_Image_Plane,
  Locate_Intermediate_And_Final_Image_Planes, Finalise_Chosen_Image_Plane,
  Do_Autofocus_Cycles, Copy_Focusing_Variables_Into_Temp_Data, Auto_Focus,
  Set_Master_Array_For_Autofocus, Set_Adjustable_Array_For_Autofocus,
  Ray_Solution, Set_Focus_Merit_Function,
  Calculate_Ra_Derivatives_To_Variable, Set_Damping_Factor,
  Calculate_Focus_Matrix, Set_Focus_Matrix, Solve_Refine_Matrix_Equation,
  Check_If_Specified_Focus, Find_If_This_Section_Is_Over_Focused,
  Reset_Strengths_Of_Lenses, Reset_Variable_Focusing_Parameters,
  Restore_Master_Array, Restore_Focus_Variables_From_Master_Array,
  Modify_Paraxial_Rays_for_Aperture_Case, Modify_Rb_Ray_for_Aperture_Case,
  Set_Ra_Rb_Values_at_a_Given_Plane
"""
from __future__ import annotations

import cmath
import math

from optics_com import (AberInput, cdiv, read_aber_input_data, to_double)

ETA = 1.7589e11
AK = math.sqrt(ETA / 2.0)


def _resize(lst, n, fill=0.0):
    """Grow ``lst`` so that ``lst[n]`` is valid (1-based arrays)."""
    while len(lst) <= n:
        lst.append(fill)
    return lst


# --------------------------------------------------------------------------
# Field / ray containers (AberCOM.h structures)
# --------------------------------------------------------------------------
class Rays:
    def __init__(self):
        self.z = []
        self.zm = []
        self.h = []
        self.h_min = 0.0
        self.ra = []
        self.ra1 = []
        self.rb = []
        self.rb1 = []
        self.rb_display = []
        self.rb1_display = []
        self.ra_ini = []
        self.ra1_ini = []
        self.rai = []
        self.ra1i = []
        self.rbi = []
        self.rai_ini = []
        self.wa = []
        self.wb = []
        self.wbc = []


class LField:
    def __init__(self):
        self.b = []
        self.b1 = []
        self.b2 = []
        self.b3 = []
        self.bm = []
        self.va = []
        self.va1 = []
        self.va2 = []
        self.va3 = []
        self.va4 = []
        self.vm = []
        self.vm1 = []


class Aux:
    def __init__(self):
        self.bb = []
        self.bb1 = []
        self.bb2 = []
        self.bb3 = []
        self.bb4 = []
        self.bm = []
        self.bm1 = []
        self.bm2 = []
        self.bm3 = []
        self.bm4 = []
        self.theta1 = []


class ParPro:
    def __init__(self):
        self.mag = 0.0
        self.mag_section = [0.0] * 52
        self.theta = []
        self.thi = 0.0


class ImagePlane:
    def __init__(self):
        self.wai = 0.0
        self.wa1i = 0.0
        self.wbi = 0.0


class AF:
    """Autofocus working storage (``AutofocusVariables af``)."""

    def __init__(self):
        self.status = [0] * 60
        self.link = [[0] * 60 for _ in range(60)]
        self.wg = []
        self.eps = []
        self.par = [0.0] * 60
        self.vpar = [0.0] * 60
        self.ratio = [1.0] * 60
        self.vname = [""] * 60
        self.n_par = 0
        self.n_vpar = 0


class OneDArray:
    def __init__(self):
        self.ntype = 0
        self.zc = 0.0
        self.sf = 0.0
        self.rs = 0.0
        self.status = {1: "F", 2: "F", 3: "F"}  # ZC, SF, EX


EL = 1
ML = 2
ZC = 1
SF = 2
EX = 3


# --------------------------------------------------------------------------
# Quintic spline (AberCOM.cpp)
# --------------------------------------------------------------------------
def new_spline_fit(x, y, n, y2, y4):
    """``New_Spline_Fit`` - zero 2nd/4th derivative end conditions."""
    h = [0.0] * (n + 2)
    b = [0.0] * (2 * n + 2)
    a1 = [0.0] * (2 * n + 2)
    a2 = [0.0] * (2 * n + 2)
    a3 = [0.0] * (2 * n + 2)
    a4 = [0.0] * (2 * n + 2)

    for i in range(1, n):
        h[i] = x[i + 1] - x[i]

    k = 2
    for i in range(2, n):
        hm = h[i - 1]
        hi = h[i]
        hm3 = hm * hm * hm
        hi3 = hi * hi * hi

        k += 1
        a1[k] = (hm3 + hi3) / 45.0
        a2[k] = -(hm + hi) / 3.0
        a3[k] = hi3 * 7.0 / 360.0
        a4[k] = -hi / 6.0
        b[k] = ((-y[i + 1] + y[i]) / hi + (y[i] - y[i - 1]) / hm)

        k += 1
        a1[k] = -(1.0 / hm + 1.0 / hi)
        a2[k] = -hi / 6.0
        a3[k] = 1.0 / hi
        a4[k] = 0.0
        b[k] = 0.0

    ka = 2 * n - 5

    # step 1 - gaussian elimination
    for k in range(3, ka + 1):
        kp = k + 1
        p = cdiv(a2[k], a1[k])
        a1[kp] -= p * a2[k]
        a2[kp] -= p * a3[k]
        a3[kp] -= p * a4[k]
        b[kp] -= p * b[k]

        kp = k + 2
        p = cdiv(a3[k], a1[k])
        a1[kp] -= p * a3[k]
        a2[kp] -= p * a4[k]
        b[kp] -= p * b[k]

        kp = k + 3
        p = cdiv(a4[k], a1[k])
        a1[kp] -= p * a4[k]
        b[kp] -= p * b[k]

    k = ka + 1
    kp = k + 1
    p = cdiv(a2[k], a1[k])
    a1[kp] -= p * a2[k]
    a2[kp] -= p * a3[k]
    b[kp] -= p * b[k]

    kp = k + 2
    p = cdiv(a3[k], a1[k])
    a1[kp] -= p * a3[k]
    b[kp] -= p * b[k]

    k = ka + 2
    kp = k + 1
    p = cdiv(a2[k], a1[k])
    a1[kp] -= p * a2[k]
    b[kp] -= p * b[k]

    # step 2 - backward substitution
    k = ka + 3
    b[k] = cdiv(b[k], a1[k])

    k = ka + 2
    b[k] = cdiv(b[k] - a2[k] * b[k + 1], a1[k])

    k = ka + 1
    b[k] = cdiv(b[k] - a2[k] * b[k + 1] - a3[k] * b[k + 2], a1[k])

    for k in range(ka, 2, -1):
        b[k] = cdiv(b[k] - a2[k] * b[k + 1] - a3[k] * b[k + 2]
                    - a4[k] * b[k + 3], a1[k])

    b[1] = b[2] = b[2 * n - 1] = b[2 * n] = 0.0

    k = 0
    for i in range(1, n + 1):
        k += 1
        y4[i] = b[k]
        k += 1
        y2[i] = b[k]
    return y2, y4


def quintic_interpolate(x, y, n, xi, nia, nib, flag, h_min):
    """``Quintic_Interpolate`` - returns (yi, yi1, yi2, yi3, yi4) arrays."""
    y2 = [0.0] * (n + 2)
    y4 = [0.0] * (n + 2)
    new_spline_fit(x, y, n, y2, y4)

    size = max(nib, len(xi) - 1) + 2
    yi = [0.0] * size
    yi1 = [0.0] * size
    yi2 = [0.0] * size
    yi3 = [0.0] * size
    yi4 = [0.0] * size

    j = 0
    for i in range(nia, nib + 1):
        xp = xi[i]

        if xp < x[1]:
            j = 0
        elif abs(xp - x[n]) <= 1.0e-4 * h_min:
            j = n - 1
        elif xp > x[n]:
            j = n
        else:
            if j < 1:
                j = 1
            if j >= n:
                j = n - 1
            while j + 1 <= n and xp >= x[j + 1]:
                j += 1
            while j >= 1 and xp < x[j]:
                j -= 1

        if j == 0:
            yi[i] = y[1] if flag else 0.0
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0
        elif j == n:
            yi[i] = y[n] if flag else 0.0
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0
        else:
            k = j + 1
            h = x[k] - x[j]
            h2 = h * h
            h4 = h2 * h2

            y2j, y2k = y2[j], y2[k]
            y4j, y4k = y4[j], y4[k]

            a = y2j - y4j * h2 / 6.0
            b = y2k - y4k * h2 / 6.0
            c = y[j] - y4j * h4 / 120.0 - a * h2 / 6.0
            d = y[k] - y4k * h4 / 120.0 - b * h2 / 6.0

            dx1 = x[j + 1] - xp
            dx2 = xp - x[j]

            yi[i] = (((y4j * dx1 * dx1 / 20.0 + a) * dx1 * dx1 / 6.0 + c) * dx1 / h
                     + ((y4k * dx2 * dx2 / 20.0 + b) * dx2 * dx2 / 6.0 + d) * dx2 / h)
            yi1[i] = (-((y4j * dx1 * dx1 / 12.0 + a) * dx1 * dx1 / 2.0 + c) / h
                      + ((y4k * dx2 * dx2 / 12.0 + b) * dx2 * dx2 / 2.0 + d) / h)
            yi2[i] = ((y4j * dx1 * dx1 / 6.0 + a) * dx1 / h
                      + (y4k * dx2 * dx2 / 6.0 + b) * dx2 / h)
            yi3[i] = (-(y4j * dx1 * dx1 / 2.0 + a) / h
                      + (y4k * dx2 * dx2 / 2.0 + b) / h)
            yi4[i] = y4j * dx1 / h + y4k * dx2 / h

    return yi, yi1, yi2, yi3, yi4


def integrate_a_function(x, f, n):
    """``Integrate_A_Function`` - composite Simpson with staggered end step."""
    g = [0.0] * (n + 2)
    g[1] = 0.0
    i = 1
    while i < n:
        h = x[i + 1] - x[i]
        g[i + 1] = g[i] + (5.0 * f[i] + 8.0 * f[i + 1] - f[i + 2]) * h / 12.0
        g[i + 2] = g[i] + (f[i] + 4.0 * f[i + 1] + f[i + 2]) * h / 3.0
        i += 2
    return g


# --------------------------------------------------------------------------
# The tracer: mirrors InputData[AI] for the focusing computation
# --------------------------------------------------------------------------
class Tracer:
    """Holds the AberCOM state and runs the whole focusing pipeline."""

    def __init__(self, ai: AberInput):
        self.ai = ai
        self.rays = Rays()
        self.lfield = LField()
        self.taux = Aux()
        self.parpro = ParPro()
        self.image = ImagePlane()
        self.af = AF()
        self.log = []
        self.mcr_new = 0
        self.focus_fail = None
        self._alloc(ai.column.nj)

    # ---------------------------------------------------------------- helpers
    @property
    def col(self):
        return self.ai.column

    @property
    def f(self):
        return self.ai.focus

    @property
    def region(self):
        return self.ai.region

    @property
    def zoi(self):
        return self.ai.zoi

    @property
    def aux(self):
        return self.ai.aux

    def say(self, s):
        self.log.append(s)

    def _alloc(self, nj):
        """``Allocate_Memory_of_AberCOM(1)`` plus the aux arrays."""
        r = self.rays
        a = self.taux
        lf = self.lfield
        m = nj + 2
        r.z = _resize(r.z, m)
        r.zm = _resize(r.zm, m)
        for name in ("h", "ra", "ra1", "rb", "rb1", "rb_display",
                     "rb1_display", "ra_ini", "ra1_ini"):
            setattr(r, name, _resize(getattr(r, name), m))
        m2 = 2 * nj + 2          # wa/wb hold 2*nj entries (ray + slope halves)
        for name in ("wa", "wb", "wbc"):
            lst = getattr(r, name)
            while len(lst) < m2:
                lst.append(0j)
        for name in ("bb", "bb1", "bb2", "bb3", "bb4",
                     "bm", "bm1", "bm2", "bm3", "bm4", "theta1"):
            setattr(a, name, _resize(getattr(a, name), m))
        for name in ("b", "b1", "b2", "b3", "bm",
                     "va", "va1", "va2", "va3", "va4", "vm", "vm1"):
            setattr(lf, name, _resize(getattr(lf, name), m))
        self.parpro.theta = _resize(self.parpro.theta, m)
        nzc = max(self.f.mcr, 1) + 2
        r.rai = _resize(r.rai, nzc)
        r.ra1i = _resize(r.ra1i, nzc)
        r.rbi = _resize(r.rbi, nzc)
        r.rai_ini = _resize(r.rai_ini, nzc)

    # ======================================================================
    # Divide_Column_Into_Field_Regions + Set_Field_Regions
    # ======================================================================
    def divide_column_into_field_regions(self):
        col = self.col
        f = self.f
        col.nj = col.nj_ini

        za = [0.0] * 22
        zb = [0.0] * 22
        ec = 0
        for n in range(1, col.nleb + 1):
            z1, z2 = self.ai.mlens[n].set_field_range()
            ec += 1
            za[ec], zb[ec] = z1, z2
        for n in range(1, col.nlev + 1):
            z1, z2 = self.ai.elens[n].set_field_range()
            ec += 1
            za[ec], zb[ec] = z1, z2
        for lst in (self.ai.maindef, self.ai.subdef, self.ai.tertdef):
            for d in lst[1:] if lst else []:
                z1, z2 = d.set_field_range()
                ec += 1
                za[ec], zb[ec] = z1, z2

        if self.ai.type.nasymp_ob == 0 and self.ai.type.nasymp_im:
            self.check_if_lens_fields_outside_zoi(ec, za, zb)

        self.set_field_regions(ec, za, zb)

        if f.mcr == 0:
            f.zia = self.zoi.zb

    def check_if_lens_fields_outside_zoi(self, ec, za, zb):
        f = self.f
        out = 1
        for n in range(1, ec + 1):
            if f.mcr == 0:
                if zb[n] >= f.zoa:
                    out = 0
                    break
            else:
                if za[n] < f.zia and zb[n] > f.zoa:
                    out = 0
                break
        if out:
            self.say("All the lenses are outside Zo ~ Zi region")
            from optics_fem import OpticsError
            raise OpticsError(": All the lenses are outside Zo ~ Zi region")

    @staticmethod
    def za_or_zb_max(a, istart, iend):
        za_max = -1.0e20
        mi = istart
        for i in range(istart, iend + 1):
            if a[i] > za_max:
                za_max = a[i]
                mi = i
        a[mi] = -1.0e20
        return za_max

    def set_field_regions(self, ec, za, zb):
        f = self.f
        reg = self.region
        za_sort = [-1.0e20] * 22
        zb_sort = [-1.0e20] * 22

        for n in range(ec, 0, -1):
            za_sort[n] = self.za_or_zb_max(za, 1, ec)
        for n in range(ec, 0, -1):
            zb_sort[n] = self.za_or_zb_max(zb, 1, ec)

        reg.num = 1
        nel_start = 0
        for n in range(1, ec + 1):
            if zb_sort[n] > f.zoa:
                nel_start = n
                reg.za[1] = za_sort[n]
                reg.zb[1] = zb_sort[n]
                break

        if f.mcr == 0:
            nel_end = ec
        else:
            nel_end = 0
            for n in range(1, ec + 1):
                if za_sort[n] < f.zia:
                    nel_end = n

        for n in range(nel_start + 1, nel_end + 1):
            if za_sort[n] <= zb_sort[n - 1]:
                reg.zb[reg.num] = zb_sort[n]
            else:
                reg.zb[reg.num] = zb_sort[n - 1]
                reg.num += 1
                reg.za[reg.num] = za_sort[n]
                reg.zb[reg.num] = zb_sort[n]

        for n in range(1, reg.num + 1):
            if self.ai.type.nasymp_ob == 0:
                reg.za[n] = reg.za[n] if reg.za[n] > f.zoa else f.zoa
            if f.mcr > 0 and self.ai.type.nasymp_im == 0:
                reg.zb[n] = reg.zb[n] if reg.zb[n] < f.zia else f.zia

        if self.ai.type.n_clens:
            reg.za[1] = f.zoa

        self.zoi.za = reg.za[1]
        self.zoi.zb = reg.zb[reg.num]

        if f.mcr == 0:
            if self.ai.type.nasymp_ob == 0:
                f.zmin = f.zoa
            elif self.zoi.za < f.zoa:
                f.zmin = self.zoi.za
            else:
                f.zmin = f.zoa
            f.zmax = self.zoi.zb
        else:
            if self.ai.type.nasymp_ob == 0:
                f.zmin = f.zoa
            elif self.zoi.za < f.zoa:
                f.zmin = self.zoi.za
            else:
                f.zmin = f.zoa
            if self.ai.type.nasymp_im == 0:
                f.zmax = f.zia
            elif self.zoi.zb > f.zia:
                f.zmax = self.zoi.zb
            else:
                f.zmax = f.zia

    # ======================================================================
    # Reset_Number_Of_Intervals and friends
    # ======================================================================
    def reset_number_of_intervals(self):
        aux = self.aux
        aux.j_ap = 0
        for n in range(0, self.f.mcr + 1):
            aux.j_zc[n] = 0
        for n in range(0, 21):
            aux.ap_test[n] = aux.zc_test[n] = 0

        self.set_initial_nj_for_field_regions()
        self.set_z_for_drift_regions()
        self.set_z_for_field_regions()

        col = self.col
        r = self.rays
        self._alloc(col.nj)
        for j in range(1, col.nj):
            r.zm[j] = 0.5 * (r.z[j] + r.z[j + 1])
        r.zm[col.nj] = r.z[col.nj]

    def set_initial_nj_for_field_regions(self):
        reg = self.region
        col = self.col
        f = self.f

        intervals_column = col.nj - 1
        ap_drift = zc_drift = 0

        if f.nap == 1:
            ap_drift = self.check_if_zap_in_drift_region()
        if f.mcr > 1:
            zc_drift = self.check_if_zcr_in_drift_region()

        intervals_field = intervals_column - 2 * (reg.num - 1 + ap_drift
                                                  + zc_drift)

        width_reg = [0.0] * 22
        width_total = 0.0
        for n in range(1, reg.num + 1):
            width_reg[n] = reg.zb[n] - reg.za[n]
            width_total += reg.zb[n] - reg.za[n]

        intervals_num_1 = 0
        for n in range(1, reg.num):
            reg.interval[n] = int(cdiv(width_reg[n], width_total)
                                  * intervals_field)
            if reg.interval[n] % 2:
                reg.interval[n] -= 1
            intervals_num_1 += reg.interval[n]

        reg.interval[reg.num] = intervals_field - intervals_num_1
        for n in range(1, reg.num + 1):
            reg.nj[n] = reg.interval[n] + 1

    def check_if_zap_in_drift_region(self):
        reg = self.region
        ap_drift = 0
        for n in range(1, reg.num):
            if reg.zb[n] < self.f.zap < reg.za[n + 1]:
                self.aux.ap_test[n] = 1
                ap_drift = 1
        return ap_drift

    def check_if_zcr_in_drift_region(self):
        reg = self.region
        f = self.f
        zc_drift = 0
        for n in range(1, reg.num):
            for m in range(1, f.mcr + 1):
                if reg.zb[n] < f.zcr[m] < reg.za[n + 1]:
                    self.aux.zc_test[n] = 1
                    self.aux.zcr[n] = f.zcr[m]
                    zc_drift += 1
        return zc_drift

    def set_z_for_drift_regions(self):
        reg = self.region
        aux = self.aux
        f = self.f
        r = self.rays
        col = self.col
        self._alloc(max(col.nj, sum(reg.nj[1:reg.num + 1]) + 16))

        n_drift = reg.nj[1]
        for n in range(1, reg.num):
            if aux.ap_test[n] == 1 and aux.zc_test[n] == 0:
                r.z[n_drift + 1] = (reg.zb[n]
                                    + (f.zap - reg.zb[n]) / 2.0)
                r.z[n_drift + 2] = f.zap
                r.z[n_drift + 3] = (f.zap
                                    + (reg.za[n + 1] - f.zap) / 2.0)
                aux.j_ap = n_drift + 2
                n_drift += reg.nj[n + 1] + 3
            elif aux.ap_test[n] == 0 and aux.zc_test[n] == 1:
                r.z[n_drift + 1] = (reg.zb[n]
                                    + (aux.zcr[n] - reg.zb[n]) / 2.0)
                r.z[n_drift + 2] = aux.zcr[n]
                r.z[n_drift + 3] = (aux.zcr[n]
                                    + (reg.za[n + 1] - aux.zcr[n]) / 2.0)
                for j in range(1, f.mcr + 1):
                    if aux.zcr[n] == f.zcr[j]:
                        aux.j_zc[j] = n_drift + 2
                n_drift += reg.nj[n + 1] + 3
            elif aux.ap_test[n] == 1 and aux.zc_test[n] == 1:
                if f.zap < aux.zcr[n]:
                    r.z[n_drift + 1] = reg.zb[n] + (f.zap - reg.zb[n]) / 2.0
                    r.z[n_drift + 2] = f.zap
                    r.z[n_drift + 3] = f.zap + (aux.zcr[n] - f.zap) / 2.0
                    r.z[n_drift + 4] = aux.zcr[n]
                    r.z[n_drift + 5] = (aux.zcr[n]
                                        + (reg.za[n + 1] - aux.zcr[n]) / 2.0)
                    aux.j_ap = n_drift + 2
                    for j in range(1, f.mcr + 1):
                        if aux.zcr[n] == f.zcr[j]:
                            aux.j_zc[j] = n_drift + 4
                elif f.zap > aux.zcr[n]:
                    r.z[n_drift + 1] = reg.zb[n] + (aux.zcr[n] - reg.zb[n]) / 2.0
                    r.z[n_drift + 2] = aux.zcr[n]
                    r.z[n_drift + 3] = aux.zcr[n] + (f.zap - aux.zcr[n]) / 2.0
                    r.z[n_drift + 4] = f.zap
                    r.z[n_drift + 5] = (f.zap
                                        + (reg.za[n + 1] - f.zap) / 2.0)
                    for j in range(1, f.mcr + 1):
                        if aux.zcr[n] == f.zcr[j]:
                            aux.j_zc[j] = n_drift + 2
                    aux.j_ap = n_drift + 4
                n_drift += reg.nj[n + 1] + 5
            else:
                h = (reg.za[n + 1] - reg.zb[n]) / 2.0
                r.z[n_drift + 1] = reg.zb[n] + h
                n_drift += reg.nj[n + 1] + 1

    def set_z_for_field_regions(self):
        reg = self.region
        aux = self.aux
        r = self.rays
        self._alloc(max(len(r.z), sum(reg.nj[1:reg.num + 1]) + 16))

        j1 = 0
        for n in range(1, reg.num + 1):
            s = aux.ap_test[n - 1] + aux.zc_test[n - 1]
            if s == 0:
                j_start = j1 + 1
            elif s == 1:
                j_start = j1 + 3
            else:
                j_start = j1 + 5

            j_end = j_start + reg.nj[n]
            h = cdiv(reg.zb[n] - reg.za[n], reg.interval[n])

            for j in range(j_start, j_end):
                if j == j_start:
                    r.z[j] = reg.za[n]
                elif j == j_end - 1:
                    r.z[j] = reg.zb[n]
                else:
                    r.z[j] = r.z[j - 1] + h
            j1 = j_end

    # ======================================================================
    # Adjust_Integration_Intervals / Check_Field_For_Each_Element
    # ======================================================================
    def set_rk_interval_length(self):
        r = self.rays
        nj = self.col.nj
        self._alloc(nj)
        for j in range(1, nj):
            r.h[j] = r.z[j + 1] - r.z[j]
        r.h[nj] = r.h[nj - 1]
        r.h_min = 1.0e10
        for j in range(1, nj + 1):
            if r.h[j] < r.h_min:
                r.h_min = r.h[j]

    def adjust_integration_intervals(self):
        reg = self.region
        col = self.col
        r = self.rays
        flag_adj = 0
        cycle = 0
        while True:
            cycle += 1
            if cycle > 50:
                break
            self.set_rk_interval_length()
            self.set_mag_lens_field()
            self.set_ele_lens_field()

            violation = 0
            if col.nleb > 0:
                violation = self.check_field_for_each_element(1, self.lfield.b,
                                                             violation)
            if col.nlev > 0:
                violation = self.check_field_for_each_element(2, self.lfield.va,
                                                             violation)
            if violation:
                self._alloc(col.nj)
                flag_adj = 1
            else:
                break
            if not violation:
                break

        for n in range(1, reg.num + 1):
            ja = jb = 0
            for j in range(1, col.nj + 1):
                if abs(r.z[j] - reg.za[n]) <= r.h_min * 1.0e-4:
                    ja = j
                elif abs(r.z[j] - reg.zb[n]) <= r.h_min * 1.0e-4:
                    jb = j
            if ja and jb:
                reg.interval[n] = jb - ja

        for j in range(1, self.f.mcr + 1):
            self.aux.j_zc[j] = 0
        self.aux.j_ap = 0
        return flag_adj

    def check_field_for_each_element(self, lens_type, f, violation):
        col = self.col
        r = self.rays
        nj = col.nj
        flag = [0] * (nj + 2)
        z0 = [0.0] * (nj + 2)

        f_mark = 0.0
        if lens_type == 1:
            f_mark = 0.0
            for j in range(1, nj + 1):
                if f_mark < abs(f[j]):
                    f_mark = abs(f[j])

        nj0 = 0
        j = 1
        while j < nj:
            if lens_type == 2:
                f1 = abs(f[j])
                f2 = abs(f[j + 2])
                f_mark = f1 if f1 < f2 else f2
            df = abs(f[j + 2] - f[j])
            if df > self.f.df * f_mark:
                violation = 1
                flag[j] = 1
                nj0 += 2
            j += 2

        if nj0 > 0:
            for j in range(1, nj + 1):
                z0[j] = r.z[j]
            new_nj = nj + nj0
            new_z = [0.0] * (new_nj + 2)
            new_zm = [0.0] * (new_nj + 2)

            k = 0
            j = 1
            while j < nj:
                if flag[j] > 0:
                    new_z[k + 1] = z0[j]
                    new_z[k + 2] = 0.5 * (z0[j] + z0[j + 1])
                    new_z[k + 3] = z0[j + 1]
                    new_z[k + 4] = 0.5 * (z0[j + 1] + z0[j + 2])
                    k += 4
                else:
                    new_z[k + 1] = z0[j]
                    new_z[k + 2] = z0[j + 1]
                    k += 2
                j += 2
            new_z[nj + nj0] = z0[nj]

            col.nj = new_nj
            col.nj3 = 3 * col.nj
            r.z = new_z
            r.zm = new_zm
            self._alloc(col.nj)

            for j in range(1, col.nj):
                r.zm[j] = 0.5 * (r.z[j] + r.z[j + 1])
            r.zm[col.nj] = r.z[col.nj]
        return violation

    # ======================================================================
    # Set_Mag_and_Elec_Lens_Fields / Set_Mag_Lens_Field / Set_Ele_Lens_Field
    # ======================================================================
    def set_mag_and_elec_lens_fields(self):
        self.set_mag_lens_field()
        self.set_ele_lens_field()

        if self.col.nlev > 0:
            cycle = 0
            while True:
                cycle += 1
                negative_va = 0
                j = 1
                for j in range(1, self.col.nj + 1):
                    if self.lfield.va[j] <= 0.0:
                        negative_va = 1
                        break
                if not negative_va:
                    break
                cycle += 1
                if cycle > 50 or (negative_va and
                                  self.ai.FocusStatus == "Manual"):
                    self.say(": The axial potential Va(z) becomes zero or "
                             "negative due to some NEGATIVE Electrode "
                             "Potentials.  The initial lens potentials need "
                             "to be changed")
                    break
                self.apply_electrode_potential_constraints(j)
                self.set_ele_lens_field()

            if negative_va:
                self.say("The axial potential Va(z) becomes zero or negative")
                from optics_fem import OpticsError
                raise OpticsError(": The axial potential Va(z) becomes zero "
                                  "or negative")

    def set_mag_lens_field(self):
        col = self.col
        r = self.rays
        a = self.taux
        lf = self.lfield
        nj = col.nj
        self._alloc(nj)

        for j in range(1, nj + 1):
            lf.b[j] = lf.b1[j] = lf.b2[j] = lf.b3[j] = 0.0
            lf.bm[j] = 0.0

        if col.nleb == 0:
            return

        for n in range(1, col.nleb + 1):
            z0, b0 = self.ai.mlens[n].set_b_to_position()
            nb = self.ai.mlens[n].nb

            # interpolation at the mesh points
            yi, yi1, yi2, yi3, yi4 = quintic_interpolate(
                z0, b0, nb, r.z, 1, nj, 0, r.h_min)
            bi, bi1, bi2, bi3, bi4 = yi, yi1, yi2, yi3, yi4

            # interpolation at the mid points
            mi, mi1, _, _, _ = quintic_interpolate(
                z0, b0, nb, r.zm, 1, nj, 0, r.h_min)

            for j in range(1, nj + 1):
                lf.b[j] += bi[j]
                lf.b1[j] += bi1[j]
                lf.b2[j] += bi2[j]
                lf.b3[j] += bi3[j]
                lf.bm[j] += mi[j]

    def get_ref_number_of_field_range(self, zs, ze):
        r = self.rays
        nj = self.col.nj
        if zs >= r.z[nj] or ze <= r.z[1]:
            return 0, 0
        j1 = 1
        j2 = nj
        if zs > r.z[1]:
            for j in range(1, nj + 1):
                if zs > r.z[j]:
                    continue
                elif abs(zs - r.z[j]) <= 1.0e-12:
                    j1 = j
                    break
                else:
                    j1 = j - 1
                    break
        if ze < r.z[nj]:
            for j in range(nj, 0, -1):
                if ze < r.z[j]:
                    continue
                elif abs(ze - r.z[j]) <= 1.0e-12:
                    j2 = j
                    break
                else:
                    j2 = j + 1
                    break
        return j1, j2

    def set_ele_lens_field(self):
        col = self.col
        r = self.rays
        a = self.taux
        lf = self.lfield
        nj = col.nj
        self._alloc(nj)

        region_overlap = 0
        j1 = [0] * 22
        j2 = [0] * 22
        j1_overlap = [0] * 22
        j2_overlap = [0] * 22
        va_off_set = [0.0] * 22
        z_start = [0.0] * 22
        z_end = [0.0] * 22

        for j in range(1, nj + 1):
            lf.va[j] = self.f.va0
            lf.va1[j] = lf.va2[j] = 0.0
            lf.va3[j] = lf.va4[j] = 0.0
            lf.vm[j] = self.f.va0
            lf.vm1[j] = 0.0

        if col.nlev == 0:
            self.aux.v_object = lf.va[1]
            self.aux.v_image = lf.va[nj]
            return

        if col.nlev > 1:
            for n in range(1, col.nlev + 1):
                self.ai.elens[n].check_real_v_at_ends(n, self.ai.elens)

        for j in range(1, nj + 1):
            lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
            lf.va3[j] = lf.va4[j] = 0.0
            lf.vm[j] = lf.vm1[j] = 0.0

        # unit potential interpolants per lens, computed once
        for n in range(1, col.nlev + 1):
            el = self.ai.elens[n]
            nv = el.nv
            nelec = el.nelec
            zs, ze = el.set_field_range()
            z_start[n] = zs
            z_end[n] = ze

            if n >= 2 and z_end[n - 1] > z_start[n]:
                overlap = (self.ai.elens[n - 1].check_ele_lenses_overlap(
                    z_start[n], 1)
                    + self.ai.elens[n].check_ele_lenses_overlap(
                        z_end[n - 1], 2))
                if overlap == 0:
                    region_overlap += 1
                    va_off_set[region_overlap] = 0.0
                else:
                    from optics_fem import OpticsError
                    raise OpticsError(": Electrostatic lenses %d and %d "
                                      "fields are overlapped" % (n - 1, n))

            j1[n], j2[n] = self.get_ref_number_of_field_range(zs, ze)
            if j1[n] + j2[n] == 0:
                continue

            v = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v1 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v2 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v3 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            v4 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            vm = [[0.0] * (nj + 2) for _ in range(nelec + 2)]
            vm1 = [[0.0] * (nj + 2) for _ in range(nelec + 2)]

            for k in range(1, nelec + 1):
                z0, v0 = el.set_unitv_to_position(k)
                bi, bi1, bi2, bi3, bi4 = quintic_interpolate(
                    z0, v0, nv, r.z, 1, nj, 1, r.h_min)
                mi, mi1, _, _, _ = quintic_interpolate(
                    z0, v0, nv, r.zm, 1, nj, 1, r.h_min)
                for j in range(1, nj + 1):
                    v[k][j] = bi[j]
                    v1[k][j] = bi1[j]
                    v2[k][j] = bi2[j]
                    v3[k][j] = bi3[j]
                    v4[k][j] = bi4[j]
                    vm[k][j] = mi[j]
                    vm1[k][j] = mi1[j]

            vele = [0.0] * (nelec + 2)
            for k in range(1, nelec + 1):
                vele[k] = el.vele[k]

            for j in range(j1[n], j2[n] + 1):
                if (n > 1 and j1[n] < j2[n - 1]
                        and va_off_set[region_overlap] == 0.0):
                    j1_overlap[region_overlap] = j1[n]
                    j2_overlap[region_overlap] = j2[n - 1]
                    va_off_set[region_overlap] = lf.va[j2[n - 1]]

                if n > 1 and j1[n] >= j2[n - 1]:
                    lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
                    lf.va3[j] = lf.va4[j] = 0.0
                    lf.vm[j] = lf.vm1[j] = 0.0

                if n > 1 and j1[n] < j2[n - 1] and j > j2[n - 1]:
                    lf.va[j] = lf.va1[j] = lf.va2[j] = 0.0
                    lf.va3[j] = lf.va4[j] = 0.0
                    lf.vm[j] = lf.vm1[j] = 0.0

                for k in range(1, nelec + 1):
                    lf.va[j] += vele[k] * v[k][j]
                    lf.va1[j] += vele[k] * v1[k][j]
                    lf.va2[j] += vele[k] * v2[k][j]
                    lf.va3[j] += vele[k] * v3[k][j]
                    lf.va4[j] += vele[k] * v4[k][j]
                    lf.vm[j] += vele[k] * vm[k][j]
                    lf.vm1[j] += vele[k] * vm1[k][j]

                lf.va1[j] = cdiv(lf.va1[j], lf.va[j])
                lf.va2[j] = cdiv(lf.va2[j], lf.va[j])
                lf.va3[j] = cdiv(lf.va3[j], lf.va[j])
                lf.va4[j] = cdiv(lf.va4[j], lf.va[j])
                lf.vm1[j] = cdiv(lf.vm1[j], lf.vm[j])

            for j in range(j2[n - 1] + 1, j1[n]):
                lf.va[j] = lf.va[j1[n]]
                lf.va1[j] = lf.va2[j] = lf.va3[j] = lf.va4[j] = 0.0
            for j in range(j2[n - 1], j1[n]):
                lf.vm[j] = lf.va[j1[n]]
                lf.vm1[j] = 0.0

            for j in range(j2[n] + 1, nj + 1):
                lf.va[j] = lf.va[j2[n]]
                lf.va1[j] = lf.va2[j] = lf.va3[j] = lf.va4[j] = 0.0
            for j in range(j2[n], nj + 1):
                lf.vm[j] = lf.va[j2[n]]
                lf.vm1[j] = 0.0

        if region_overlap > 0:
            for n in range(1, region_overlap + 1):
                for j in range(j1_overlap[n], j2_overlap[n] + 1):
                    lf.va[j] -= va_off_set[n]

        self.aux.v_object = lf.va[1]
        self.aux.v_image = lf.va[nj]

    def apply_electrode_potential_constraints(self, j_va):
        col = self.col
        n_va = 1
        for n in range(1, col.nlev + 1):
            z_start, z_end = self.ai.elens[n].set_field_range()
            if self.rays.z[j_va] < z_end:
                n_va = n
                break
        el = self.ai.elens[n_va]
        for k in range(1, el.nelec + 1):
            if el.elvar[k]:
                dv = el.vele[k] + abs(el.vele[k])
                el.vele[k] = dv

    # ======================================================================
    # Compute_Rays_Ra_and_Rb and friends
    # ======================================================================
    def compute_focusing_functions(self):
        nj = self.col.nj
        lf = self.lfield
        ff = [0.0] * (nj + 2)
        ffm = [0.0] * (nj + 2)
        a1 = -3.0 / 16.0
        a2 = -ETA / 8.0

        for j in range(1, nj + 1):
            ff[j] = (a1 * lf.va1[j] * lf.va1[j]
                     + a2 * lf.b[j] * lf.b[j] / lf.va[j])
        for j in range(1, nj):
            ffm[j] = (a1 * lf.vm1[j] * lf.vm1[j]
                      + a2 * lf.bm[j] * lf.bm[j] / lf.vm[j])
        return ff, ffm

    def compute_lens_paraxial_rays(self, r, r1):
        nj = self.col.nj
        h = self.rays.h
        ff, ffm = self.compute_focusing_functions()

        for j in range(1, nj):
            c11 = h[j] * r1[j]
            c21 = h[j] * r[j] * ff[j]
            c12 = h[j] * (r1[j] + 0.5 * c21)
            c22 = h[j] * (r[j] + 0.5 * c11) * ffm[j]
            c13 = h[j] * (r1[j] + 0.5 * c22)
            c23 = h[j] * (r[j] + 0.5 * c12) * ffm[j]
            c14 = h[j] * (r1[j] + c23)
            c24 = h[j] * (r[j] + c13) * ff[j + 1]

            r[j + 1] = r[j] + (c11 + c12 + c12 + c13 + c13 + c14) / 6.0
            r1[j + 1] = r1[j] + (c21 + c22 + c22 + c23 + c23 + c24) / 6.0

    def convert_reduced_rays_to_real_rays(self):
        r = self.rays
        lf = self.lfield
        for j in range(1, self.col.nj + 1):
            vm14 = 1.0 / math.sqrt(math.sqrt(lf.va[j]))
            r.ra1[j] = (r.ra1[j] - 0.25 * r.ra[j] * lf.va1[j]) * vm14
            r.ra[j] = r.ra[j] * vm14
            r.rb1[j] = (r.rb1[j] - 0.25 * r.rb[j] * lf.va1[j]) * vm14
            r.rb[j] = r.rb[j] * vm14

    def set_ray_values_at_a_given_plane(self, zp, rr):
        r = self.rays
        nj = self.col.nj
        j1, j2, j3, j4 = 1, 1, 1, 1
        found = False
        for j in range(2, nj + 1):
            if r.z[j] < zp:
                continue
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
            found = True
            break
        if not found:
            # zp is past the final node: extrapolate on the last interval
            j1, j2, j3, j4 = nj - 2, nj - 1, nj, nj
        j1 = max(j1, 1)
        j2 = max(j2, 1)
        j4 = min(j4, nj)

        h_21 = abs(r.z[j2] - r.z[j1])
        h_32 = abs(r.z[j3] - r.z[j2])
        h_43 = abs(r.z[j4] - r.z[j3])

        lf = self.lfield
        lens_field_free = (lf.va[j2] == lf.va[j3]
                           and (abs(h_32 - h_21) > r.h_min * 1.0e-3
                                or abs(h_32 - h_43) > r.h_min * 1.0e-3))
        if lens_field_free:
            if r.z[j3] == r.z[j2]:
                return rr[j2]
            return (rr[j2] + (rr[j3] - rr[j2]) / (r.z[j3] - r.z[j2])
                    * (zp - r.z[j2]))

        if r.h[j3] == 0.0:
            return rr[j3]
        x = 2.0 * (zp - r.z[j3] + 0.5 * r.h[j3]) / r.h[j3]
        r0 = (-rr[j1] + 9.0 * (rr[j2] + rr[j3]) - rr[j4]) / 16.0
        r1 = (rr[j1] - 27.0 * (rr[j2] - rr[j3]) - rr[j4]) / 48.0
        r2 = (rr[j1] - rr[j2] - rr[j3] + rr[j4]) / 16.0
        r3 = (-rr[j1] + 3.0 * (rr[j2] - rr[j3]) + rr[j4]) / 48.0
        return r0 + (r1 + (r2 + r3 * x) * x) * x

    def compute_rai_ra1i_and_rbi(self):
        r = self.rays
        f = self.f
        aux = self.aux
        nj = self.col.nj
        self._alloc(nj)
        for j in range(1, f.mcr):
            if aux.j_zc[j] > 0:
                r.rai[j] = r.ra[aux.j_zc[j]]
                r.ra1i[j] = r.ra1[aux.j_zc[j]]
                r.rbi[j] = r.rb[aux.j_zc[j]]
            else:
                r.rai[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.ra)
                r.ra1i[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.ra1)
                r.rbi[j] = self.set_ray_values_at_a_given_plane(f.zcr[j], r.rb)

        r.rai[f.mcr] = (r.ra[nj] + r.ra1[nj] * (f.zia - self.zoi.zb))
        r.ra1i[f.mcr] = r.ra1[nj]
        r.rbi[f.mcr] = (r.rb[nj] + r.rb1[nj] * (f.zia - self.zoi.zb))

    def compute_rays_ra_and_rb(self):
        r = self.rays
        lf = self.lfield
        nj = self.col.nj
        self._alloc(nj)

        v14 = math.sqrt(math.sqrt(lf.va[1]))
        if self.ai.type.nasymp_ob == 0:
            va10 = 0.0 if self.f.zoa < self.zoi.za else lf.va1[1]
        else:
            va10 = 0.0

        r.ra[1] = abs(self.zoi.za - self.f.zoa) * v14
        r.ra1[1] = (v14 + 0.25 * abs(self.zoi.za - self.f.zoa) * v14 * va10)
        r.rb[1] = v14
        r.rb1[1] = 0.25 * v14 * va10

        self.compute_lens_paraxial_rays(r.ra, r.ra1)
        self.compute_lens_paraxial_rays(r.rb, r.rb1)
        self.convert_reduced_rays_to_real_rays()

        if self.f.mcr > 0:
            self.compute_rai_ra1i_and_rbi()

        for j in range(1, nj + 1):
            r.rb_display[j] = r.rb[j]
            r.rb1_display[j] = r.rb1[j]

    # ======================================================================
    # Compute_M_and_Theta / Compute_Complex_Rays_Wa_and_Wb
    # ======================================================================
    def compute_m_and_theta(self):
        r = self.rays
        lf = self.lfield
        f = self.f
        nj = self.col.nj
        self._alloc(nj)

        if f.mcr > 1:
            rb_zo = 1.0
            for i in range(1, f.mcr + 1):
                self.parpro.mag_section[i] = cdiv(r.rbi[i], rb_zo)
                rb_zo = r.rbi[i]
        self.parpro.mag = r.rbi[f.mcr]

        th = self.taux.theta1
        for j in range(1, nj + 1):
            th[j] = 0.5 * AK * lf.b[j] / math.sqrt(lf.va[j])

        g = integrate_a_function(r.z, th, nj)
        self.parpro.theta = _resize(g, nj + 1)
        self.parpro.thi = self.parpro.theta[nj]

    def compute_complex_rays_wa_and_wb(self):
        r = self.rays
        lf = self.lfield
        f = self.f
        nj = self.col.nj
        self._alloc(nj)

        for j in range(1, nj + 1):
            s = math.sqrt(lf.va[j])
            lf.b1[j] /= s
            lf.b2[j] /= s
            lf.b3[j] /= s

        th = self.taux.theta1
        for j in range(1, nj + 1):
            j1 = nj + j
            wexp = cmath.exp(1j * self.parpro.theta[j])
            r.wa[j] = r.ra[j] * wexp
            r.wb[j] = r.rb[j] * wexp
            r.wa[j1] = (r.ra1[j] + 1j * (r.ra[j] * th[j])) * wexp
            r.wb[j1] = (r.rb1[j] + 1j * (r.rb[j] * th[j])) * wexp

        if self.ai.type.n_clens:
            wp1 = r.wb[nj + 1]
            for j in range(1, 2 * nj + 1):
                r.wb[j] -= wp1 * r.wa[j]
            for j in range(1, nj + 1):
                r.wbc[j] = r.wb[j].conjugate()
        else:
            if f.slope_br != 0.0 or f.slope_bc != 0.0:
                wp1 = complex(f.slope_br, f.slope_bc) - r.wb[nj + 1]
                for j in range(1, 2 * nj + 1):
                    r.wb[j] = wp1 * r.wa[j] + r.wb[j]
                for j in range(1, nj + 1):
                    r.wbc[j] = r.wb[j].conjugate()
            elif f.bc != 0.0 and f.rco != 0.0:
                wp1 = 1j * 0.5 * AK * f.bc * f.rco * f.rco / math.sqrt(lf.va[1])
                for j in range(1, 2 * nj + 1):
                    r.wb[j] -= wp1 * r.wa[j]
                for j in range(1, nj + 1):
                    r.wbc[j] = r.wb[j].conjugate()

        self.image.wai = r.wa[nj] + r.wa[2 * nj] * (f.zia - self.zoi.zb)
        self.image.wa1i = r.wa[2 * nj]
        self.image.wbi = r.wb[nj] + r.wb[2 * nj] * (f.zia - self.zoi.zb)

    # ======================================================================
    # Image-plane searching
    # ======================================================================
    def find_z_positions_of_ray_ra_crossing_axis(self):
        r = self.rays
        f = self.f
        nj = self.col.nj
        f.mcr = 0
        for j in range(2, nj + 1):
            if abs(r.ra[j]) <= 1.0e-4 * r.h_min:
                f.mcr += 1
                f.zcr[f.mcr] = r.z[j]
                continue
            elif j < nj and abs(r.ra[j + 1]) > 1.0e-4 * r.h_min:
                if r.ra[j] * r.ra[j + 1] > 0.0:
                    continue
                if r.ra[j] * r.ra[j + 1] < 0.0:
                    f.mcr += 1
                    f.zcr[f.mcr] = self.set_z_where_ra_equal_to_zero(j, r.ra)

        if self.ai.type.nasymp_ob and self.region.za[1] < f.zoa:
            f.mcr -= 1
            for m in range(1, f.mcr + 1):
                f.zcr[m] = f.zcr[m + 1]

    def set_z_where_ra_equal_to_zero(self, j, ra):
        r = self.rays
        nj = self.col.nj
        if j + 2 <= nj:
            j1, j2, j3, j4 = j - 1, j, j + 1, j + 2
        else:
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
        j1 = max(j1, 1)
        j4 = min(j4, nj)

        ra1, ra2, ra3, ra4 = ra[j1], ra[j2], ra[j3], ra[j4]
        z1, z2, z3, z4 = r.z[j1], r.z[j2], r.z[j3], r.z[j4]

        eps = 1.0e-4 * r.h_min
        ray_on_axis = (abs(ra1 - ra2) <= eps or abs(ra2 - ra3) <= eps
                       or abs(ra3 - ra4) <= eps)
        if ray_on_axis:
            return z1

        f12_1 = cdiv(z1 - z2, ra1 - ra2)
        f23_1 = cdiv(z2 - z3, ra2 - ra3)
        f34_1 = cdiv(z3 - z4, ra3 - ra4)
        f123_2 = cdiv(f12_1 - f23_1, ra1 - ra3)
        f234_2 = cdiv(f23_1 - f34_1, ra2 - ra4)
        f1234_3 = cdiv(f123_2 - f234_2, ra1 - ra4)

        return (z1 + (0.0 - ra1) * f12_1
                + (0.0 - ra1) * (0.0 - ra2) * f123_2
                + (0.0 - ra1) * (0.0 - ra2) * (0.0 - ra3) * f1234_3)

    def locate_a_possible_real_image_plane(self, zb_ini, kd):
        """Returns True when the image plane has converged."""
        r = self.rays
        f = self.f
        nj = self.col.nj
        rai = r.ra[nj]
        ra1i = r.ra1[nj]
        focus_after_zb = 1 if (abs(rai) > 1.0e-4 * r.h_min
                               and rai * ra1i < 0.0) else 0

        if not focus_after_zb:
            f.zia = self.zoi.zb
            if kd == 1:
                from optics_fem import OpticsError
                self.say("The given Lens Strengths are too week, no real "
                         "image can be obtained")
                raise OpticsError(": The given Lens Strengths are too week, "
                                  "no real image can be obtained")
            return False

        zi_final = self.zoi.zb - cdiv(r.ra[nj], r.ra1[nj])
        f.mcr += 1
        f.zcr[f.mcr] = zi_final

        if abs(zi_final - f.zia) <= 1.0e-4 * r.h_min:
            if kd == 1:
                self.say("The final image plane is found to be at:  zi (mm) = "
                         + "%.6f" % (f.zia * 1.0e3))
            return True

        self.zoi.zb = zi_final if zb_ini > zi_final else zb_ini
        f.zia = zi_final
        return False

    def locate_intermediate_and_final_image_planes(self, zb_ini, kd):
        r = self.rays
        f = self.f
        nj = self.col.nj
        rai = r.ra[nj]
        ra1i = r.ra1[nj]
        focus_after_zb = 1 if (abs(rai) > 1.0e-4 * r.h_min
                               and rai * ra1i < 0.0) else 0

        if focus_after_zb:
            zi_final = self.zoi.zb - cdiv(r.ra[nj], r.ra1[nj])
            f.mcr += 1
            f.zcr[f.mcr] = zi_final
        else:
            zi_final = f.zcr[f.mcr]

        if abs(zi_final - f.zia) <= 1.0e-4 * r.h_min:
            if kd == 1:
                if focus_after_zb:
                    self.say("The final image plane is found to be at:  "
                             "zi (mm) = %.6f" % (f.zcr[f.mcr] * 1.0e3))
                else:
                    self.say("No real image beyond the field boundary:  "
                             "zb (mm) = %.6f" % (zb_ini * 1.0e3))
                    self.say("The final image plane is found to be at:  "
                             "zi (mm) = %.6f" % (f.zcr[f.mcr] * 1.0e3))
            return True

        self.zoi.zb = zi_final if zb_ini > zi_final else zb_ini
        f.zia = zi_final
        return False

    def _iterate_image_plane(self, kd):
        from optics_fem import OpticsError
        zb_ini = self.zoi.zb
        self.f.zia = zb_ini
        n_count = 0
        while True:
            n_count += 1
            if n_count == 100:
                self.say("IMAGE PLANE cannot be found")
                raise OpticsError(": IMAGE PLANE cannot be found")

            self.divide_column_into_field_regions()
            self.reset_number_of_intervals()

            if self.f.df > 0.0:
                self.adjust_integration_intervals()
            else:
                self.set_rk_interval_length()

            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            self.find_z_positions_of_ray_ra_crossing_axis()

            if self.f.mcr == 0:
                done = self.locate_a_possible_real_image_plane(zb_ini, kd)
            else:
                done = self.locate_intermediate_and_final_image_planes(
                    zb_ini, kd)
            if done:
                return

    def find_image_planes(self):
        self.say("Finding Image Plane(s)...")
        self._iterate_image_plane(1)
        self.compute_rays_ra_and_rb()
        self.compute_m_and_theta()
        self.compute_complex_rays_wa_and_wb()
        if self.f.mcr > 1:
            # the original pops up a dialog to pick which image planes to
            # keep; non-interactive runs keep them all
            self.mcr_new = self.f.mcr
        else:
            self.mcr_new = 1
        self.ai.FocusStatus = "OK"

    def finalise_chosen_image_plane(self):
        self.say("Fine tuning the position of chosen image plane ...")
        self._iterate_image_plane(0)
        self.say("The final image plane is located at:  zi (mm) = "
                 "%.6f" % (self.f.zia * 1.0e3))
        self.compute_rays_ra_and_rb()
        self.compute_m_and_theta()
        self.compute_complex_rays_wa_and_wb()

    # ======================================================================
    # Autofocus (Do_Autofocus_Cycles .. Restore_Focus_Variables_From_Master_Array)
    # ======================================================================
    def copy_focusing_variables_into_temp_data(self):
        col = self.col
        n = col.nlev + col.nleb
        data = [OneDArray() for _ in range(n + 2)]

        for i in range(1, col.nlev + 1):
            el = self.ai.elens[i]
            data[i].ntype = EL
            data[i].zc = el.zlv
            data[i].sf = el.scalv
            data[i].status[ZC] = "F"
            data[i].status[SF] = "F"
            data[i].status[EX] = "F"
            for k in range(1, el.nelec + 1):
                if el.elvar[k] == 1:
                    data[i].status[EX] = "V"

        for i in range(col.nlev + 1, n + 1):
            im = i - col.nlev
            ml = self.ai.mlens[im]
            data[i].ntype = ML
            data[i].zc = ml.zlb
            data[i].sf = ml.scalb
            data[i].rs = ml.amlb
            data[i].status[ZC] = "F"
            data[i].status[SF] = "F"
            data[i].status[EX] = "F"
            if ml.ntlb > 0:
                data[i].status[EX] = "V"
        return data

    def set_master_array_for_autofocus(self, data):
        col = self.col
        af = self.af
        nf = col.nlev + col.nleb
        af.n_par = 0

        for j in range(1, nf + 1):
            i = data[j].ntype
            af.n_par += 1
            af.par[af.n_par] = data[j].zc
            af.status[af.n_par] = 0 if data[j].status[ZC] == "F" else 1
            af.n_par += 1
            af.par[af.n_par] = data[j].sf
            af.status[af.n_par] = 0 if data[j].status[SF] == "F" else 1

            if i != EL:
                af.n_par += 1
                af.par[af.n_par] = data[j].rs
                if data[j].status[EX] == "F":
                    af.status[af.n_par] = 0
                else:
                    af.status[af.n_par] = 1
                    im = j - col.nlev
                    af.ratio[af.n_par] = self.ai.mlens[im].mratio
                    af.vname[af.n_par] = self.ai.mlens[im].mlink
            else:
                el = self.ai.elens[j]
                for k in range(1, el.nelec + 1):
                    af.n_par += 1
                    af.par[af.n_par] = el.vele[k]
                    if data[j].status[EX] == "F":
                        af.status[af.n_par] = 0
                    else:
                        af.status[af.n_par] = el.elvar[k]
                        af.ratio[af.n_par] = el.vratio[k]
                        af.vname[af.n_par] = el.vlink[k]

        for i in range(1, af.n_par + 1):
            for j in range(1, af.n_par + 1):
                af.link[i][j] = 0
        for i in range(1, af.n_par + 1):
            for j in range(1, af.n_par + 1):
                if i == j:
                    continue
                if (af.vname[i] == af.vname[j] and len(af.vname[i]) > 0
                        and i < j):
                    af.link[i][j] = 1

    def set_adjustable_array_for_autofocus(self):
        af = self.af
        af.n_vpar = 0
        for j in range(1, af.n_par + 1):
            if af.status[j] == 1:
                af.n_vpar += 1
                af.vpar[af.n_vpar] = af.par[j]
        if af.n_vpar == 0:
            from optics_fem import OpticsError
            self.say("No VARIABLE focusing parameter is specified")
            raise OpticsError(": No VARIABLE focusing parameter is specified")

    def restore_master_array(self, avar):
        af = self.af
        k = 0
        for i in range(1, af.n_par + 1):
            if af.status[i] == 1:
                k += 1
                af.par[i] = avar[k]
            for j in range(1, af.n_par + 1):
                if af.link[j][i] == 1:
                    af.par[i] = af.ratio[i] * af.par[j]
                    break

    def restore_focus_variables_from_master_array(self):
        col = self.col
        af = self.af
        k = 0
        if col.nlev > 0:
            for i in range(1, col.nlev + 1):
                el = self.ai.elens[i]
                k += 1
                el.zlv = af.par[k]
                k += 1
                el.scalv = af.par[k]
                for j in range(1, el.nelec + 1):
                    k += 1
                    el.vele[j] = af.par[k]
        if col.nleb > 0:
            for i in range(1, col.nleb + 1):
                ml = self.ai.mlens[i]
                k += 1
                ml.zlb = af.par[k]
                k += 1
                ml.scalb = af.par[k]
                k += 1
                ml.amlb = af.par[k]

    def reset_variable_focusing_parameters(self, avar):
        data = self.copy_focusing_variables_into_temp_data()
        self.set_master_array_for_autofocus(data)
        af = self.af
        n = 0
        for j in range(1, af.n_par + 1):
            if af.status[j] == 1:
                n += 1
                avar[n] = af.par[j]

    def set_focus_merit_function(self, nerr, ra_zcr):
        r = self.rays
        f = self.f
        af = self.af
        for k in range(1, nerr + 1):
            if k <= f.mcr:
                ra_zcr[k] = r.rai[k]
            else:
                ra_zcr[k] = r.rbi[f.mcr] - f.mag
        s2 = 0.0
        for k in range(1, nerr + 1):
            aw = ra_zcr[k] * af.wg[k]
            s2 += aw * aw
        return math.sqrt(s2)

    def calculate_ra_derivatives_to_variable(self, nerr, nvar, avar, ra0_zcr):
        delta = 0.002
        ra_der = [0.0] * (nvar * nerr + 2)
        ami = [0.0] * (nvar + 2)
        am = 0.0
        af = self.af

        for l in range(1, nvar + 1):
            avar[l] += delta
            self.restore_master_array(avar)
            self.restore_focus_variables_from_master_array()
            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            ra_zcr = [0.0] * (nerr + 2)
            self.set_focus_merit_function(nerr, ra_zcr)
            avar[l] -= delta

            for k in range(1, nerr + 1):
                i = (l - 1) * nerr + k
                ra_der[i] = (ra_zcr[k] - ra0_zcr[k]) / delta
                if ami[l] < abs(ra_der[i]):
                    ami[l] = abs(ra_der[i])
            if am < ami[l]:
                am = ami[l]

        for l in range(1, nvar + 1):
            if 0.0 < ami[l] < 1.0e-5 * am:
                for k in range(1, nerr + 1):
                    ra_der[(l - 1) * nerr + k] = 0.0
        return ra_der

    @staticmethod
    def set_damping_factor(damp1, damp2, numd):
        if numd == 1:
            return damp1, damp2
        if numd == 2:
            damp2 = damp1 + damp1
            return damp2, damp2
        return (0.5 * damp2 if damp1 > damp2 else None), damp2

    def calculate_focus_matrix(self, nerr, nvar, ra0_zcr, ra_der):
        size = nvar * (nvar + 1) // 2 + 2
        ar = [0.0] * size
        ad = [0.0] * (nvar + 2)
        n = 0
        for l in range(1, nvar + 1):
            for m in range(l, nvar + 1):
                n += 1
                for k in range(1, nerr + 1):
                    ar[n] += ra_der[(l - 1) * nerr + k] * ra_der[(m - 1) * nerr + k]
        for l in range(1, nvar + 1):
            for k in range(1, nerr + 1):
                ad[l] -= ra_der[(l - 1) * nerr + k] * ra0_zcr[k]
        return ar, ad

    @staticmethod
    def set_focus_matrix(nvar, ar, ad, ad0, damp):
        n = 1
        k = nvar
        for l in range(1, nvar + 1):
            ar[n] *= 1.0 + damp
            ad[l] = ad0[l]
            n += k
            k -= 1

    @staticmethod
    def solve_refine_matrix_equation(p, q, l1):
        l2 = l1 * (l1 + 1) // 2
        l0 = l1 - 1

        ia = 0
        l11 = l1
        for l in range(1, l0 + 1):
            i1 = ia + 1
            i2 = ia + l11
            pd = 1.0 if p[i1] == 0.0 else p[i1]
            for i in range(i1, i2 + 1):
                p[i] /= pd
            q[l] /= pd
            la = l + 1
            lb = l11
            ma = ia
            i0 = i1
            for k in range(la, l1 + 1):
                ma += lb
                i0 += 1
                pm = p[i0] * pd
                m = ma
                for n in range(i0, i2 + 1):
                    m += 1
                    p[m] -= pm * p[n]
                q[k] -= pm * q[l]
                lb -= 1
            ia += l11
            l11 -= 1

        pd = 1.0 if p[l2] == 0.0 else p[l2]
        q[l1] /= pd

        la = l1
        for l in range(1, l0 + 1):
            la -= 1
            i0 = ia - l + 1
            qx = q[la]
            i = la
            for k in range(i0, ia + 1):
                i += 1
                qx -= p[k] * q[i]
            q[la] = qx
            l11 += 1
            ia -= l11

    def find_if_this_section_is_over_focused(self, n):
        r = self.rays
        f = self.f
        mcr = 0
        zo_n = f.zoa if n == 1 else f.zcr[n - 1]
        zi_n = f.zcr[n]
        eps = 1.0e-4 * r.h_min
        for j in range(1, self.col.nj - 1):
            if abs(r.z[j] - zo_n) > eps and r.z[j] - zo_n < 0.0:
                continue
            if abs(r.z[j] - zi_n) > eps and r.z[j] - zi_n > 0.0:
                continue
            if r.ra[j] * r.ra[j + 1] < 0.0:
                mcr += 1
        return mcr

    def reset_strengths_of_lenses(self, n, afactor):
        col = self.col
        f = self.f
        zo_n = f.zoa if n == 1 else f.zcr[n - 1]
        zi_n = f.zcr[n]

        for nl in range(1, col.nleb + 1):
            ml = self.ai.mlens[nl]
            if ml.ntlb:
                za, zb = ml.set_field_range()
                if zb < zo_n or za > zi_n:
                    continue
                ml.amlb = afactor * ml.amlb

        for nl in range(1, col.nlev + 1):
            el = self.ai.elens[nl]
            num_ele = el.nelec
            for nele in range(1, num_ele + 1):
                if not el.elvar[nele]:
                    continue
                za, zb = el.set_field_range()
                if zb < zo_n or za > zi_n:
                    continue
                dv_left = dv_right = 0.0
                if nele > 1:
                    dv_left = el.vele[nele] - el.vele[nele - 1]
                if nele < num_ele:
                    dv_right = el.vele[nele] - el.vele[nele + 1]
                dv_max = max(abs(dv_left), abs(dv_right))
                if dv_left > 0.0 and dv_right > 0.0:
                    new_vele = el.vele[nele] - afactor * dv_max
                elif dv_left < 0.0 and dv_right < 0.0:
                    new_vele = el.vele[nele] + afactor * dv_max
                elif dv_left * dv_right < 0.0:
                    new_vele = 0.5 * (el.vele[nele - 1] + el.vele[nele + 1])
                else:
                    new_vele = el.vele[nele]
                el.vele[nele] = new_vele

    def check_if_specified_focus(self):
        r = self.rays
        f = self.f
        af = self.af
        nj = self.col.nj

        mcr = 0 if self.ai.type.nasymp_ob == 0 else -1
        if abs(r.ra[nj]) <= af.eps[f.mcr]:
            mcr += 1
        for j in range(2, nj - 1):
            if r.ra[j] * r.ra[j + 1] > 0.0:
                continue
            if r.ra[j] * r.ra[j + 1] < 0.0:
                mcr += 1
        zb = r.z[nj]
        if zb < f.zia:
            mcr += 1

        if f.mcr_req == 0:
            if mcr == f.mcr:
                return 1
            if mcr > f.mcr:
                for n in range(1, f.mcr + 1):
                    if self.find_if_this_section_is_over_focused(n):
                        self.reset_strengths_of_lenses(n, 0.25)
                return 0
            return 0

        self.find_z_positions_of_ray_ra_crossing_axis()
        if f.zcr[f.mcr] < f.zia:
            f.mcr += 1
            f.zcr[f.mcr] = f.zia

        if ((f.mcr_max == 0 and f.mcr == f.mcr_req)
                or (f.mcr_max == 1 and f.mcr <= f.mcr_req)):
            for j in range(1, f.mcr + 1):
                self.aux.j_zc[j] = 0
            self.compute_rai_ra1i_and_rbi()
            rb_zo = 1.0
            for j in range(1, f.mcr + 1):
                self.parpro.mag_section[j] = cdiv(r.rbi[j], rb_zo)
                rb_zo = r.rbi[j]
            return 1
        # the original opens a dialog here; non-interactive runs give up
        return 0

    def ray_solution(self, nerr, nvar, avar):
        from optics_fem import OpticsError
        r = self.rays
        f = self.f
        af = self.af
        eps = 5.0e-10
        eps_mag = 1.0e-4
        focused = 0

        ra_zcr = [0.0] * (nerr + 2)
        self.restore_master_array(avar)
        self.restore_focus_variables_from_master_array()
        self.set_mag_and_elec_lens_fields()
        self.compute_rays_ra_and_rb()
        mf0 = self.set_focus_merit_function(nerr, ra_zcr)
        ra0_zcr = ra_zcr[:]

        for j in range(1, self.col.nj + 1):
            r.ra_ini[j] = r.ra[j]
            r.ra1_ini[j] = r.ra1[j]
        for m in range(1, f.mcr + 1):
            r.rai_ini[m] = r.rai[m]

        for cycle in range(1, 51):
            avar0 = avar[:]
            damp1 = 0.02
            damp2 = 0.0
            numd = 0
            flagr = 0

            ra_der = self.calculate_ra_derivatives_to_variable(
                nerr, nvar, avar0, ra0_zcr)
            ar0, ad0 = self.calculate_focus_matrix(nerr, nvar, ra0_zcr,
                                                   ra_der)
            ar = ar0[:]
            ad = [0.0] * (nvar + 2)
            damp = damp1

            mf = mf0
            mf1 = mf2 = mf0

            # damping search, mirroring the goto-based original
            stage = "start1"
            seen = set()
            guard = 0
            while True:
                guard += 1
                if guard > 4000:
                    break
                if stage == "start1":
                    numd += 1
                    damp, damp2 = self._damp(damp1, damp2, numd)
                    stage = "start2"
                    continue
                if stage == "start2":
                    ar = ar0[:]
                    ad = ad0[:]
                    self.set_focus_matrix(nvar, ar, ad, ad0, damp)
                    self.solve_refine_matrix_equation(ar, ad, nvar)
                    for l in range(1, nvar + 1):
                        if abs(ad[l]) >= abs(avar0[l]):
                            ad[l] *= 0.5
                        avar[l] = avar0[l] + ad[l]
                        if avar0[l] * avar[l] < 0.0:
                            avar[l] *= -1.0
                    self.restore_master_array(avar)
                    self.restore_focus_variables_from_master_array()
                    self.set_mag_and_elec_lens_fields()
                    self.compute_rays_ra_and_rb()
                    ra_zcr = [0.0] * (nerr + 2)
                    mf = self.set_focus_merit_function(nerr, ra_zcr)

                    if numd < 0:
                        stage = "end2"
                    elif numd == 0:
                        stage = "end1"
                    elif numd == 1:
                        mf1 = mf
                        stage = "start1"
                    elif numd == 2:
                        if mf1 >= mf:
                            mf2 = mf
                        else:
                            mf2 = mf1
                            mf1 = mf
                            damp2 = damp1
                            damp1 = damp
                        stage = "start1"
                    elif mf >= mf2:
                        damp = damp2
                        numd = 0
                        stage = "start2"
                    elif damp < 1.0e-4 or damp > 1.0e3:
                        stage = "end2"
                    else:
                        mf1 = mf2
                        mf2 = mf
                        damp1 = damp2
                        damp2 = damp
                        stage = "start1"
                    continue
                if stage == "end1":
                    if mf > mf2:
                        damp = damp2
                        numd = -1
                        stage = "start2"
                        continue
                    stage = "end2"
                    continue
                if stage == "end2":
                    if mf > mf0:
                        if flagr == 0 and damp <= 20.0:
                            flagr = 1
                            damp1 = 20.0
                            numd = 0
                            stage = "start1"
                            continue
                        for l in range(1, nvar + 1):
                            avar[l] = avar0[l]
                    break

            self.restore_master_array(avar)
            self.restore_focus_variables_from_master_array()
            self.set_mag_and_elec_lens_fields()
            self.compute_rays_ra_and_rb()
            ra0_zcr = [0.0] * (nerr + 2)
            mf0 = self.set_focus_merit_function(nerr, ra0_zcr)

            flag_adj = 0
            if f.df > 0.0:
                flag_adj = self.adjust_integration_intervals()
            if flag_adj:
                continue

            self.say("Autofocusing:  Cycle %d     Focus Error (mm) = %.6f"
                     % (cycle, mf * 1.0e3))
            self.compute_m_and_theta()
            self.compute_complex_rays_wa_and_wb()

            err = [0.0] * (nerr + 2)
            for nzi in range(1, nerr + 1):
                if nzi <= f.mcr:
                    dr = r.rai[nzi]
                else:
                    dr = r.rbi[f.mcr] - f.mag
                err[nzi] = abs(dr * af.wg[nzi])

            err_test = 0
            if nerr == f.mcr:
                for nzi in range(1, nerr + 1):
                    if err[nzi] > eps:
                        err_test = 1
            else:
                for nzi in range(1, f.mcr + 1):
                    if err[nzi] > eps:
                        err_test = 1
                if err[f.mcr if f.mcr >= 1 else 1] > eps:
                    err_test = 1
                if err[nerr] > eps_mag:
                    err_test = 1

            if err_test == 0:
                cf = 1 if f.mcr_arb else self.check_if_specified_focus()
                if cf == 0:
                    if f.mcr_req == 0:
                        self.reset_variable_focusing_parameters(avar)
                    else:
                        focused = 0
                        break
                else:
                    focused = 1
                    break

        if not focused:
            self.say("Unable to achieve focus conditions specified by user")
        return focused

    @staticmethod
    def _damp(damp1, damp2, numd):
        if numd == 1:
            return damp1, damp2
        if numd == 2:
            d2 = damp1 + damp1
            return d2, d2
        return (0.5 * damp2 if damp1 > damp2 else damp1 + damp1), damp2

    def auto_focus(self):
        from optics_fem import OpticsError
        data = self.copy_focusing_variables_into_temp_data()
        self.set_master_array_for_autofocus(data)
        self.set_adjustable_array_for_autofocus()
        af = self.af
        nvar = af.n_vpar
        avar = [0.0] * (nvar + 2)
        for j in range(1, nvar + 1):
            avar[j] = af.vpar[j]
        nerr = self.f.mcr if self.f.mag == 0.0 else self.f.mcr + 1
        return self.ray_solution(nerr, nvar, avar)

    def do_autofocus_cycles(self):
        from optics_fem import OpticsError
        af = self.af
        af.wg = [0.0] * (self.f.mcr + 3)
        af.eps = [0.0] * (self.f.mcr + 3)
        for i in range(1, self.f.mcr + 2):
            af.wg[i] = 1.0
            af.eps[i] = 1.0e-9

        self.say("Starting AutoFocus Scheme...")
        self.say("")
        focused = self.auto_focus()
        if not focused:
            self.ai.FocusStatus = "FAIL"
            self.say("Unable to achieve focus conditions specified by user")
            raise OpticsError(": Unable to achieve focus conditions specified "
                              "by user. The initial lens potentials, "
                              "excitations or number of computation intervals "
                              "need to be changed")
        self.ai.FocusStatus = "OK"

    # ======================================================================
    # Aperture handling
    # ======================================================================
    def modify_paraxial_rays_for_aperture_case(self, wr):
        f = self.f
        r = self.rays
        nj = self.col.nj
        if f.nap == 0:
            return
        if f.nap == 2:
            wr_slope = abs(wr[1]) / (f.zoa - f.zap)
        else:
            if f.zap <= self.zoi.za:
                wa_zap = f.zap - f.zoa
                wr_zap = wr[1]
            elif f.zap >= self.zoi.zb:
                wa_zap = (r.wa[nj] + r.wa[2 * nj] * (f.zap - self.zoi.zb))
                wr_zap = wr[nj] + wr[2 * nj] * (f.zap - self.zoi.zb)
            else:
                if self.aux.j_ap > 0:
                    wa_zap = r.wa[self.aux.j_ap]
                    wr_zap = wr[self.aux.j_ap]
                else:
                    wa_zap = self._ray_at_plane(f.zap, r.wa)
                    wr_zap = self._ray_at_plane(f.zap, wr)
            if f.ap_dia > 0.0 and wa_zap != 0:
                f.alpha_o = math.atan(0.5 * f.ap_dia / abs(wa_zap))
            wr_slope = -wr_zap / wa_zap if wa_zap != 0 else 0.0
        for j in range(1, nj + 1):
            wr[j] = wr_slope * r.wa[j] + wr[j]

    def modify_rb_ray_for_aperture_case(self):
        f = self.f
        r = self.rays
        nj = self.col.nj
        if f.nap == 0:
            return
        if f.nap == 2:
            rb_slope = r.rb[1] / (f.zoa - f.zap)
        else:
            if f.zap <= self.zoi.za:
                ra_zap = f.zap - f.zoa
                rb_zap = r.rb[1]
            elif f.zap >= self.zoi.zb:
                ra_zap = r.ra[nj] + r.ra1[nj] * (f.zap - self.zoi.zb)
                rb_zap = r.rb[nj] + r.ra1[nj] * (f.zap - self.zoi.zb)
            else:
                if self.aux.j_ap > 0:
                    ra_zap = r.ra[self.aux.j_ap]
                    rb_zap = r.rb[self.aux.j_ap]
                else:
                    ra_zap = self._ray_at_plane(f.zap, r.ra)
                    rb_zap = self._ray_at_plane(f.zap, r.rb)
            rb_slope = -rb_zap / ra_zap if ra_zap != 0 else 0.0

        for j in range(1, nj + 1):
            r.rb_display[j] = rb_slope * r.ra[j] + r.rb[j]
            r.rb1_display[j] = rb_slope * r.ra1[j] + r.rb1[j]

    def _ray_at_plane(self, zp, rr):
        """``Set_Ra_Rb_Values_at_a_Given_Plane`` (same math)."""
        r = self.rays
        nj = self.col.nj
        j1, j2, j3, j4 = 1, 1, 1, 1
        found = False
        for j in range(2, nj + 1):
            if r.z[j] < zp:
                continue
            j1, j2, j3, j4 = j - 2, j - 1, j, j + 1
            found = True
            break
        if not found:
            # zp is past the final node: extrapolate on the last interval
            j1, j2, j3, j4 = nj - 2, nj - 1, nj, nj
        j1 = max(j1, 1)
        j2 = max(j2, 1)
        j4 = min(j4, nj)
        h_21 = abs(r.z[j2] - r.z[j1])
        h_32 = abs(r.z[j3] - r.z[j2])
        h_43 = abs(r.z[j4] - r.z[j3])
        lf = self.lfield
        lens_field_free = (lf.va[j2] == lf.va[j3]
                           and (abs(h_32 - h_21) > r.h_min * 1.0e-3
                                or abs(h_32 - h_43) > r.h_min * 1.0e-3))
        if lens_field_free:
            if r.z[j3] == r.z[j2]:
                return rr[j2]
            return (rr[j2] + (rr[j3] - rr[j2]) / (r.z[j3] - r.z[j2])
                    * (zp - r.z[j2]))
        if r.h[j3] == 0.0:
            return rr[j3]
        x = 2.0 * (zp - r.z[j3] + 0.5 * r.h[j3]) / r.h[j3]
        w0 = (-rr[j1] + 9.0 * (rr[j2] + rr[j3]) - rr[j4]) / 16.0
        w1 = (rr[j1] - 27.0 * (rr[j2] - rr[j3]) - rr[j4]) / 48.0
        w2 = (rr[j1] - rr[j2] - rr[j3] + rr[j4]) / 16.0
        w3 = (-rr[j1] + 3.0 * (rr[j2] - rr[j3]) + rr[j4]) / 48.0
        return w0 + (w1 + (w2 + w3 * x) * x) * x

    # ======================================================================
    # Top level (AberMain.cpp : RunClick / PreSetup)
    # ======================================================================
    def run(self, progress=None):
        """``PreSetup`` + ``RunClick`` for a non-interactive session."""
        self.ai.FocusStatus = "Auto"
        if self.f.mcr > 0:
            self.af.wg = [0.0] * (self.f.mcr + 3)
            self.af.eps = [0.0] * (self.f.mcr + 3)
            for i in range(1, self.f.mcr + 2):
                self.af.wg[i] = 1.0
                self.af.eps[i] = 1.0e-9

            self.divide_column_into_field_regions()
            self.reset_number_of_intervals()
            self.compute_mcr_from_keyword()
            self.do_autofocus_cycles()
            self.modify_paraxial_rays_for_aperture_case(self.rays.wb)
            self.modify_rb_ray_for_aperture_case()
        else:
            self.find_image_planes()
            self.modify_paraxial_rays_for_aperture_case(self.rays.wb)
            self.modify_rb_ray_for_aperture_case()
        return self

    def compute_mcr_from_keyword(self):
        """Keep the mcr the .dat asked for; the autofocus adjusts strengths."""
        return self.f.mcr


# ======================================================================
# AberIO.cpp : Write_Out_1st_Order_Properties  -- the .res report
# ======================================================================
def format_res(tr: "Tracer") -> str:
    """Render the first-order properties report exactly like Optics.exe."""
    ai = tr.ai
    f, col, pp = tr.f, tr.col, tr.parpro
    region, aux = tr.region, ai.aux
    out = []
    W = out.append
    EQ = "=" * 78
    PID = math.atan(1.0) / 45.0          # pi / 180, as in the original

    W("\n\n")
    W(EQ + "\n\n\n")
    W("%70s\n\n\n\n" %
      "FIELD AND DRIFT REGIONS AND NUMBER OF INTERVALS FOR COMPUTATION")
    W(" TOTAL NUMBER OF INTERVALS FOR COMPUTATION             = %11d\n\n"
      % (col.nj - 1))

    W("  FIELD REGIONS:\n")
    for n in range(1, region.num + 1):
        W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n"
          % (n, region.za[n] * 1.0e3, region.zb[n] * 1.0e3,
             region.interval[n]))

    if region.num > 1:
        W("\n  DRIFT REGIONS:\n")
    for n in range(1, region.num):
        t = aux.ap_test[n] + aux.zc_test[n]
        if t == 0:
            iv = 2
        elif t == 1:
            iv = 4
        elif aux.ap_test[n] * aux.zc_test[n] == 1:
            iv = 6
        else:
            continue
        W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n"
          % (n, region.zb[n] * 1.0e3, region.za[n + 1] * 1.0e3, iv))

    W("\n\n\n")
    W(EQ)
    W("\n\n\n%47s\n\n\n%21s\n\n"
      % ("FIRST-ORDER PROPERTIES", "FOCUSING PROPERTIES:"))

    if col.nleb > 0:
        for i in range(1, col.nleb + 1):
            ml = ai.mlens[i]
            W("%23s%2d%33s%12.4f\n"
              % ("MAGNETIC LENS No.", i, "EXCITATION  (Ampturns)   =",
                 ml.amlb * ml.ex))
        W("\n\n\n")

    if col.nlev > 0:
        for i in range(1, col.nlev + 1):
            el = ai.elens[i]
            W("%28s%2d%28s%12.4f\n"
              % ("ELECTROSTATIC LENS No.", i,
                 "ELECTRODE-1    (Volts)   =", el.vele[1]))
            if el.nelec > 1:
                for n in range(2, el.nelec + 1):
                    W("%42s%1d%15s%12.4f\n"
                      % ("ELECTRODE-", n, "(Volts)   =", el.vele[n]))
        W("\n\n\n")

    ang_mag = cdiv(math.sqrt(cdiv(aux.v_object, aux.v_image)), pp.mag)
    W("%58s%12.4f\n"
      % ("ANGULAR MAGNIFICATION ..........................   =", ang_mag))

    if f.mcr > 1:
        for i in range(1, f.mcr + 1):
            W("      SECTION %2d MAGNIFICATION .......................   =%12.4f\n"
              % (i, pp.mag_section[i]))

    W("%58s%12.4f\n%58s%12.4f\n"
      % ("MAGNIFICATION ..................................   =", pp.mag,
         "ROTATION ANGLE ....................    (degrees)   =",
         pp.thi / PID))
    W("\n\n\n")
    return "".join(s.replace("\r\n", "\n") for s in out).replace("\n", "\r\n")


def write_res(tr: "Tracer", path: str) -> str:
    """Write the .res report (CRLF, like the Windows original)."""
    text = format_res(tr)
    with open(path, "w", encoding="latin-1", newline="") as fp:
        fp.write(text)
    return path


def trace(path: str, progress=None) -> Tracer:
    ai = read_aber_input_data(path)
    tr = Tracer(ai)
    tr.run(progress=progress)
    return tr
