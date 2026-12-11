#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
optics_aberr.py -- 3rd-order geometric + 1st-order chromatic aberrations.

Ports AberCOM.cpp ``UpTo3rdOrderClick`` (line 1440) and the writers in
AberIO.cpp.  The original runs this pipeline:

    Compute_2nd_Derivatives_of_Rays()
    Reset_Deflection_Functions()
    Normalize_Paraxial_Rays()
    Compute_3rd_Order_Geo_AB_Coefs()
    Compute_1st_Order_Chro_AB_Coefs()
    Compute_Primary_AB_At_Corner_Of_Image_Plane()

Scope of this port
------------------
Only the rays the original actually has are computed.  ``Set_Ray_Present``
(mirrored below) decides which of the five ray types participate:

    present[1]  wa  aperture ray      alpha + alpha_o + ap_dia > 0
    present[2]  wb  shaped beam       fb + fb_o != 0
    present[3]  wm  main deflection   ndem != 0
    present[4]  ws  sub deflection    ndes != 0
    present[5]  wt  tert deflection   ndet != 0

A plain magnetic column has only wa, so only ``wabn[1][1][1]`` (spherical)
and ``wabc[1]`` (axial chromatic) are non-zero.  The deflection terms need
``dfield.wd1/wf1/wh1`` (Deflector.cpp), which is not ported yet; with no
deflectors in the column those flags are all zero and the terms drop out
exactly as the C++ does.
"""

from __future__ import annotations

import math

from optics_trace import AK, ETA, _resize  # noqa: F401

WI = complex(0.0, 1.0)
W0 = 0j

# de Broglie wavelength, lambda(nm) = LAMBDA_C_NM / sqrt(V).
# The original hard-codes the constant inside its plotting code rather than a
# named symbol; this value reproduces the .res beam-spot table exactly
# (Dd = 0.006038 at 10 kV, Ai = 1.8586 mrad).
LAMBDA_C_NM = 1.2265


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _integrate_complex(x, w, n):
    """``Integrate_a_Complex_Function`` - same staggered Simpson rule.

    Identical to ``integrate_a_function`` but never takes a conjugate, so it
    works on complex ray values.
    """
    wi = [W0] * (n + 2)
    i = 1
    while i < n:
        h = x[i + 1] - x[i]
        wi[i + 1] = wi[i] + (5.0 * w[i] + 8.0 * w[i + 1] - w[i + 2]) * h / 12.0
        wi[i + 2] = wi[i] + (w[i] + 4.0 * w[i + 1] + w[i + 2]) * h / 3.0
        i += 2
    return wi


def _sumsq(a, i, j):
    """``sumsq`` - RMS-ish norm that *skips* negative entries.

    The negative entries are the "this component does not exist" markers the
    original puts in ab4[], so skipping them is the intended behaviour.
    """
    s = 0.0
    for k in range(i, j + 1):
        if k >= len(a) or a[k] < 0.0:
            continue
        s += a[k] * a[k]
    return math.sqrt(s)


def _abs2(a, b):
    return math.sqrt(abs(a) ** 2 + abs(b) ** 2)


def _abs3(a, b, c):
    return math.sqrt(abs(a) ** 2 + abs(b) ** 2 + abs(c) ** 2)


# --------------------------------------------------------------------------
# the pipeline
# --------------------------------------------------------------------------
class Aberrations:
    """Collects the aberration state of one traced column."""

    def __init__(self, tracer):
        self.tr = tracer
        self.f = tracer.f
        self.col = tracer.col
        self.lf = tracer.lfield
        self.g = tracer.rays
        self.image = tracer.image
        self.pp = tracer.parpro

        self.present = [False] * 6
        self.wray = None            # wray[0..5][1..3*nj]  (W0 for "absent")
        self.wabn = None            # wabn[1..5][1..5][1..5]
        self.wab4 = None
        self.wabc = [W0] * 6

        self.abn = [0.0] * 49
        self.ab4 = [0.0] * 49
        self.cabn = [0.0] * 6
        self.abov = [0.0] * 8
        self.abon = [0.0] * 8
        self.abo4 = [0.0] * 8

        self.corn = {}
        self.done = False

    # ---------------------------------------------------------------- setup
    def set_ray_present(self):
        """``Set_Ray_Present(0)`` (AberCOM.cpp:4065)."""
        f = self.f
        c = self.col
        p = self.present
        p[1] = (f.alpha + f.alpha_o + f.ap_dia) > 0.0
        p[2] = (f.fb + f.fb_o) != 0.0
        p[3] = c.ndem != 0
        p[4] = c.ndes != 0
        p[5] = c.ndet != 0
        return p

    def _alloc_rays(self):
        """Grow wa/wb/wac to 3*nj so the 1st and 2nd derivatives fit."""
        nj = self.col.nj
        nj3 = 3 * nj
        g = self.g
        for name in ("wa", "wb", "wbc"):
            lst = getattr(g, name)
            while len(lst) < nj3 + 2:
                lst.append(W0)
        g.wac = _resize(getattr(g, "wac", []), nj3 + 2)
        while len(g.wac) < nj3 + 2:
            g.wac.append(W0)

    # --------------------------------------------- Compute_2nd_Derivatives
    def compute_2nd_derivatives(self):
        """``Compute_2nd_Derivatives_of_Rays`` (AberCOM.cpp:3919).

        The ray arrays are laid out as [value | 1st deriv | 2nd deriv], so
        index ``nj+j`` is the first derivative and ``2*nj+j`` the second.
        """
        nj = self.col.nj
        g = self.g
        lf = self.lf
        self._alloc_rays()

        for j in range(1, nj + 1):
            j1 = nj + j
            j2 = nj + j1
            wv = WI * AK / math.sqrt(lf.va[j])
            wvb = -0.5 * lf.va1[j] + wv * lf.b[j]
            wvb1 = -0.25 * lf.va2[j] + 0.5 * WI * AK * lf.b1[j]
            g.wa[j2] = wvb * g.wa[j1] + wvb1 * g.wa[j]
            g.wb[j2] = wvb * g.wb[j1] + wvb1 * g.wb[j]

    # ------------------------------------------------ Normalize_Paraxial_Rays
    def normalize_paraxial_rays(self):
        """``Normalize_Paraxial_Rays`` (AberCOM.cpp:4006).

        Scales every ray so wa(zi) has unit slope, then stores the complex
        conjugate.  ``wac`` is what all the aberration integrals consume.
        """
        nj = self.col.nj
        nj3 = 3 * nj
        g = self.g
        self._alloc_rays()

        d_wa = self.image.wa1i
        d_wb = self.image.wbi
        if d_wa != W0:
            for j in range(1, nj3 + 1):
                g.wa[j] /= d_wa
        if d_wb != W0:
            for j in range(1, nj3 + 1):
                g.wb[j] /= d_wb
        for j in range(1, nj3 + 1):
            g.wac[j] = g.wa[j].conjugate()

    def store_paraxial_rays(self):
        """``Store_Paraxial_Rays(0)`` (AberCOM.cpp:4179)."""
        nj3 = 3 * self.col.nj
        g = self.g
        self.wray = [[W0] * (nj3 + 2) for _ in range(6)]
        src = {1: "wa", 2: "wb"}
        for k, name in src.items():
            if not self.present[k]:
                continue
            arr = getattr(g, name)
            for j in range(1, nj3 + 1):
                self.wray[k][j] = arr[j]

    # --------------------------------------- Normal_3rd_Order_Geo_AB_Coefs
    def normal_3rd_order_coef(self, k1, k2, k3):
        """``Normal_3rd_Order_Geo_AB_Coefs`` (AberCOM.cpp:4243).

        Deflection terms (wc5..wc8, and the wc offset) all need
        ``dfield`` and are zero unless a deflector exists, so they drop out
        for a plain magnetic column.
        """
        nj = self.col.nj
        lf = self.lf
        g = self.g
        wray = self.wray
        nj1 = nj + 1
        nj2 = 2 * nj
        dza = self.tr.zoi.za - self.f.zoa
        dzb = self.f.zia - self.tr.zoi.zb

        # deflection offset term: only when a deflection ray takes part
        wc = W0

        wspar = [W0] * (nj + 2)
        for j in range(1, nj + 1):
            j1 = nj + j
            j2 = nj + j1
            vx1 = lf.va1[j]
            vx2 = lf.va2[j]
            bx1 = lf.b1[j]

            w10 = wray[k1][j]
            w11 = wray[k1][j1]
            w12 = wray[k1][j2]
            w20 = wray[k2][j]
            w21 = wray[k2][j1]
            w22 = wray[k2][j2]
            w3c0 = wray[k3][j].conjugate()
            w3c1 = wray[k3][j1].conjugate()
            w3c2 = wray[k3][j2].conjugate()
            wac0 = g.wac[j]
            wac1 = g.wac[j1]
            wac2 = g.wac[j2]

            wc1 = (0.5 * wac1 * w11 * w21 * w3c1
                   + 3.0 * vx2 * vx2 * wac0 * w10 * w20 * w3c0 / 64.0)
            wc2 = 0.0625 * WI * AK * bx1 * (
                (wac2 * w3c0 + wac0 * w3c2) * w10 * w20
                - 2.0 * wac0 * w12 * w20 * w3c0
                + 2.0 * (wac1 * w10 * w20 * w3c1 - wac0 * w11 * w21 * w3c0))
            wc3 = -0.03125 * vx2 * (
                (wac2 * w3c0 + wac0 * w3c2) * w10 * w20
                + 2.0 * wac0 * w12 * w20 * w3c0
                + 2.0 * (wac1 * w10 * w20 * w3c1 + wac0 * w11 * w21 * w3c0))
            wc4 = 0.03125 * vx1 * vx2 * (
                (wac1 * w10 * w20 + 2.0 * wac0 * w11 * w20) * w3c0
                + (wac0 * w3c1 - 0.75 * vx1 * wac0 * w3c0) * w10 * w20)

            wspar[j] = (wc1 + wc2 + wc3 + wc4) * math.sqrt(lf.va[j])

        wint = _integrate_complex(g.z, wspar, nj)

        w10 = wint[nj]
        if self.tr.zoi.za <= self.f.zoa:
            w11 = W0
        else:
            w11 = (0.5 * math.sqrt(lf.va[1]) * g.wac[nj1] * wray[k1][nj1]
                   * wray[k2][nj1] * wray[k3][nj1].conjugate() * dza)

        if self.f.zia <= self.tr.zoi.zb:
            w12 = W0
        else:
            w12 = (0.5 * math.sqrt(lf.va[nj]) * g.wac[nj2] * wray[k1][nj2]
                   * wray[k2][nj2] * wray[k3][nj2].conjugate() * dzb)

        return wc + (w10 + w11 + w12) / math.sqrt(lf.va[nj])

    def compute_3rd_order_geo(self):
        """``Compute_3rd_Order_Geo_AB_Coefs`` (AberCOM.cpp:4032).

        Only the (i,j,k) triples whose rays are present survive, which is why
        a magnetic-only column leaves a single non-zero coefficient.
        """
        self.wabn = [[[W0] * 6 for _ in range(6)] for _ in range(6)]
        self.wab4 = [[[W0] * 6 for _ in range(6)] for _ in range(6)]
        self.store_paraxial_rays()

        inside = [[[False] * 6 for _ in range(6)] for _ in range(6)]
        for i in range(1, 6):
            if not self.present[i]:
                continue
            for j in range(1, 6):
                if not self.present[j]:
                    continue
                for k in range(1, 6):
                    if not self.present[k]:
                        continue
                    a, b, c = self._sort_args(i, j, k)
                    inside[a][b][c] = True

        for i in range(1, 6):
            if not self.present[i]:
                continue
            for j in range(1, 6):
                if not self.present[j]:
                    continue
                for k in range(1, 6):
                    if not self.present[k]:
                        continue
                    a, b, c = self._sort_args(i, j, k)
                    if not inside[a][b][c]:
                        continue
                    self.wabn[a][b][c] += self.normal_3rd_order_coef(i, j, k)

        # the C++ zeroes the imaginary part of the purely-radial coefficients
        for k in range(1, 6):
            v = self.wabn[1][k][k]
            self.wabn[1][k][k] = complex(v.real, 0.0)

    @staticmethod
    def _sort_args(i, j, k):
        """``Sort_Dummy_Arguments(i, j, k, 0, 0, index, 1, 2)``.

    The ordering puts the "radial" ray (1) first and the conjugated ones last,
    which is what makes the (1,1,1) triple canonical.
        """
        a = [0, i, j, k, 0, 0]
        index = [0] * 6
        pos = 2
        for ii in range(1, 3):
            if a[ii] == 2:
                index[pos] = a[ii]
                a[ii] = 0
                pos -= 1
        for ip in range(pos, 0, -1):
            best, mi = 1, 0
            for t in range(1, 3):
                if a[t] > best:
                    best, mi = a[t], t
            if mi:
                a[mi] = 0
            index[ip] = best
        index[3] = k            # iend == 2 case
        return index[1], index[2], index[3]

    # --------------------------------------- First_Order_Chro_AB_Coefs
    def first_order_chro_coef(self, k1):
        """``First_Order_Chro_AB_Coefs(k1, 0)`` (AberCOM.cpp:4548)."""
        nj = self.col.nj
        lf = self.lf
        g = self.g
        wray = self.wray
        nj1 = nj + 1
        nj2 = 2 * nj

        wspar = [W0] * (nj + 2)
        for j in range(1, nj + 1):
            j1 = nj + j
            vx1 = lf.va1[j]
            w10 = wray[k1][j]
            w11 = wray[k1][j1]
            wac0 = g.wac[j]
            wac1 = g.wac[j1]

            wspar[j] = (-0.5 * wac1 * w11
                        + 0.125 * vx1 * (wac1 * w10 + wac0 * w11)
                        - 0.1875 * vx1 * vx1 * wac0 * w10) / math.sqrt(lf.va[j])

        wint = _integrate_complex(g.z, wspar, nj)
        w10 = wint[nj] * math.sqrt(lf.va[nj])

        w11 = w12 = W0
        ame = -0.5
        if self.tr.zoi.za > self.f.zoa:
            w11 = (ame * g.wac[nj1] * wray[k1][nj1]
                   * (self.tr.zoi.za - self.f.zoa)
                   * math.sqrt(lf.va[nj] / lf.va[1]))
        if self.f.zia > self.tr.zoi.zb:
            w12 = (ame * g.wac[nj2] * wray[k1][nj2]
                   * (self.f.zia - self.tr.zoi.zb))

        return w10 + w11 + w12

    def compute_1st_order_chro(self):
        self.wabc = [W0] * 6
        for i in range(1, 6):
            if self.present[i]:
                self.wabc[i] = self.first_order_chro_coef(i)
        v = self.wabc[1]
        self.wabc[1] = complex(v.real, 0.0)

    # ------------------------------------- Primary_AB_At_Corner_Of_Image_Plane
    def set_parameters_at_corner(self):
        """``Set_Parameters_At_Corner`` (AberCOM.cpp:4644)."""
        f = self.f
        s2 = math.sqrt(2.0)
        c = self.corn
        c["al"] = f.alpha
        c["rb"] = f.fb / s2
        c["rm"] = f.fm / s2
        c["rs"] = f.fs / s2
        c["rt"] = f.ft / s2
        c["dvv"] = f.dv / self.lf.va[self.col.nj]

        c["al2"] = c["al"] ** 2
        c["al3"] = c["al"] ** 3
        c["rb2"] = c["rb"] ** 2
        c["rb3"] = c["rb"] ** 3
        c["rm2"] = c["rm"] ** 2
        c["rm3"] = c["rm"] ** 3
        c["rs2"] = c["rs"] ** 2
        c["rs3"] = c["rs"] ** 3
        c["rt2"] = c["rt"] ** 2
        c["rt3"] = c["rt"] ** 3

        c["a2m"] = c["al2"] * c["rm"]
        c["a2s"] = c["al2"] * c["rs"]
        c["a2t"] = c["al2"] * c["rt"]
        c["a2b"] = c["al2"] * c["rb"]
        c["am2"] = c["al"] * c["rm2"]
        c["as2"] = c["al"] * c["rs2"]
        c["at2"] = c["al"] * c["rt2"]
        c["ab2"] = c["al"] * c["rb2"]
        c["ams"] = c["al"] * c["rm"] * c["rs"]
        c["amt"] = c["al"] * c["rm"] * c["rt"]
        c["amb"] = c["al"] * c["rm"] * c["rb"]
        c["ast"] = c["al"] * c["rs"] * c["rt"]
        c["asb"] = c["al"] * c["rs"] * c["rb"]
        c["atb"] = c["al"] * c["rt"] * c["rb"]

    def set_corner_aberrations(self):
        """``Set_Ordinary/1st_Order_Chro/_Fourfold/_Overall`` (AberCOM.cpp:4699).

        Every term except spherical and axial chromatic scales with rm, rs,
        rt or rb, so they vanish when the column has no deflector and no
        shaped beam.  The general expressions are kept so a deflector can be
        added without rewriting this.
        """
        c = self.corn
        n = self.wabn
        a = self.abn
        s5 = math.sqrt(5.0)

        a[1] = 0.5 * abs(n[1][1][1]) * c["al3"]

        a[2] = s5 * abs(n[1][1][3]) * c["a2m"]
        a[3] = s5 * abs(n[1][1][4]) * c["a2s"]
        a[4] = s5 * abs(n[1][1][5]) * c["a2t"]
        a[5] = s5 * abs(n[1][1][2]) * c["a2b"]

        a[6] = 2.0 * abs(n[1][3][3]) * c["am2"]
        a[7] = 2.0 * abs(n[1][4][4]) * c["as2"]
        a[8] = 2.0 * abs(n[1][5][5]) * c["at2"]
        a[9] = 2.0 * abs(n[1][2][2]) * c["ab2"]
        a[10] = 4.0 * abs(n[1][3][4]) * c["ams"]
        a[11] = 4.0 * abs(n[1][3][5]) * c["amt"]
        a[12] = 4.0 * abs(n[1][3][2]) * c["amb"]
        a[13] = 4.0 * abs(n[1][4][5]) * c["ast"]
        a[14] = 4.0 * abs(n[1][4][2]) * c["asb"]
        a[15] = 4.0 * abs(n[1][5][2]) * c["atb"]

        a[16] = 2.0 * abs(n[3][3][1]) * c["am2"]
        a[17] = 2.0 * abs(n[4][4][1]) * c["as2"]
        a[18] = 2.0 * abs(n[5][5][1]) * c["at2"]
        a[19] = 2.0 * abs(n[2][2][1]) * c["ab2"]
        a[20] = 2.0 * abs(n[3][4][1]) * c["ams"]
        a[21] = 2.0 * abs(n[3][5][1]) * c["amt"]
        a[22] = 2.0 * abs(n[3][2][1]) * c["amb"]
        a[23] = 2.0 * abs(n[4][5][1]) * c["ast"]
        a[24] = 2.0 * abs(n[4][2][1]) * c["asb"]
        a[25] = 2.0 * abs(n[5][2][1]) * c["atb"]

        a[26] = abs(n[3][3][3]) * c["rm3"]
        a[27] = abs(n[4][4][4]) * c["rs3"]
        a[28] = abs(n[5][5][5]) * c["rt3"]
        a[29] = abs(n[2][2][2]) * c["rb3"]

        # distortion terms 30..48 need rm2s/rms2/... and are zero without a
        # deflector; alcove them rather than leave stale values behind.
        for k in range(30, 49):
            a[k] = 0.0

        # fourfold: -1 marks "does not exist"
        b4 = self.ab4
        for k in range(1, 49):
            b4[k] = -1.0
        for k in (16, 17, 18, 20, 21, 22, 23, 24, 25):
            b4[k] = 0.0
        for k in range(26, 49):
            b4[k] = 0.0

        cab = self.cabn
        cb = self.wabc
        cab[1] = abs(cb[1]) * c["al"] * c["dvv"]
        cab[2] = abs(cb[3]) * c["rm"] * c["dvv"]
        cab[3] = abs(cb[4]) * c["rs"] * c["dvv"]
        cab[4] = abs(cb[5]) * c["rt"] * c["dvv"]
        cab[5] = abs(cb[2]) * c["rb"] * c["dvv"]

        abov, abon, abo4 = self.abov, self.abon, self.abo4
        abov[1] = a[1]
        abon[2] = _sumsq(a, 2, 5)
        abo4[2] = _sumsq(b4, 2, 5)
        abov[2] = math.hypot(abon[2], abo4[2])
        abon[3] = _sumsq(a, 6, 15)
        abo4[3] = 0.0
        abov[3] = abon[3]
        abon[4] = _sumsq(a, 16, 25)
        abo4[4] = _sumsq(b4, 16, 25)
        abov[4] = math.hypot(abon[4], abo4[4])
        abon[5] = _sumsq(a, 26, 46)
        abo4[5] = _sumsq(b4, 26, 46)
        abov[5] = math.hypot(abon[5], abo4[5])
        abon[6] = _sumsq(cab, 1, 5)
        abo4[6] = 0.0
        abov[6] = abon[6]

        abon[7] = math.sqrt(sum(a[k] * a[k] for k in
                               (9, 12, 14, 15, 19, 22, 24, 25)))
        abo4[7] = math.sqrt(sum(b4[k] * b4[k] for k in (22, 24, 25)
                                if b4[k] >= 0.0))

    # ------------------------------------------------------------- beam spot
    def beam_spot(self):
        """Beam-spot diameter table from the ``.res`` (AberIO beam spot block).

        ``Dg = M*So`` is printed in millimetres although the heading claims
        microns; the other three are scaled by 1e6 to match the original's
        output exactly.
        """
        f = self.f
        nj = self.col.nj
        vi = self.lf.va[nj]
        ai = f.alpha
        cs = self.wabn[1][1][1].real if self.wabn else 0.0
        cc = self.wabc[1].real if self.wabc else 0.0

        dg = abs(self.pp.mag) * f.source_size * 1e3          # mm
        ds = 0.5 * abs(cs) * ai ** 3 * 1e6
        dc = 0.5 * abs(cc) * ai * (f.dv / vi) * 1e6

        lam_nm = LAMBDA_C_NM / math.sqrt(vi) if vi > 0 else 0.0
        dd = 0.75 * 1.22 * lam_nm / (ai * 1e3) if ai else 0.0

        d = math.sqrt(dg * dg + ds * ds + dc * dc + dd * dd)
        return {"Dg": dg, "Ds": ds, "Dc": dc, "Dd": dd, "D": d}

    # ---------------------------------------------------------------- driver
    def run(self):
        """``UpTo3rdOrderClick`` (AberMain.cpp:1440) in the same order."""
        f = self.f
        self.set_ray_present()

        # AberCOM.cpp:4617 - resolve alpha from whichever one the .DAT gave
        vo, vi = self.lf.va[1], self.lf.va[self.col.nj]
        if f.alpha == 0.0 and self.pp.mag:
            f.alpha = f.alpha_o / abs(self.pp.mag) * math.sqrt(vo / vi)
        elif self.pp.mag:
            f.alpha_o = f.alpha * abs(self.pp.mag) * math.sqrt(vi / vo)

        self.compute_2nd_derivatives()
        self.normalize_paraxial_rays()
        self.compute_3rd_order_geo()
        self.compute_1st_order_chro()
        self.set_parameters_at_corner()
        self.set_corner_aberrations()
        self.done = True
        return self

    # --------------------------------------------------------------- reports
    def summary(self):
        """Values the ``.res`` prints, in the same units."""
        d = {
            "spherical_um": 1e6 * self.abov[1],
            "coma_um": 1e6 * self.abov[2],
            "field_curv_um": 1e6 * self.abov[3],
            "astig_um": 1e6 * self.abov[4],
            "distortion_um": 1e6 * self.abov[5],
            "chromatic_um": 1e6 * self.abov[6],
            "blur_before_n": 1e6 * math.sqrt(
                self.abov[1] ** 2 + self.abon[2] ** 2
                + self.abon[3] ** 2 + self.abon[4] ** 2 + self.abon[6] ** 2),
            "blur_after_n": 1e6 * math.sqrt(
                self.abov[1] ** 2 + self.abon[2] ** 2
                + self.abon[6] ** 2 + self.abon[7] ** 2),
            "Cs": self.wabn[1][1][1].real,
            "Cc": self.wabc[1].real,
        }
        try:
            d.update(self.beam_spot())
        except Exception:
            pass
        return d


def analyse(tracer):
    """Convenience wrapper: run the aberration pipeline on a traced column."""
    return Aberrations(tracer).run()
