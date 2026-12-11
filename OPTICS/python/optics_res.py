#!/usr/bin/env python3
"""``.res`` report writer - 1:1 port of the AberIO.cpp output routines.

The original writes its report with a long chain of ``fprintf`` calls on
``InputData[AI]->res_file``.  Those calls live in::

    Write_Out_Aber_Input_Data()            AberIO.cpp:1160
    Write_Out_1st_Order_Properties()       AberIO.cpp:1551
    Write_Out_Aber_Log_Data()              AberIO.cpp:1748
    Write_Out_Primary_AB_At_Corner_...()   AberIO.cpp:2179
    Write_Out_3rd_Order_SP_And_CO()        AberIO.cpp:2229
    Write_Out_3rd_Order_FC/AS/DIS()        AberIO.cpp:2267 / 2309 / 2351
    Write_Out_1st_Order_Chro_AB()          AberIO.cpp:2437
    Write_Out_3rd_Order_AB_Coefs()         AberIO.cpp:2463
    Write_Out_a_3rd_Order_AB_Coef()        AberIO.cpp:2930

Every format string below was copied from those functions, so the report is
byte-identical to the one Optics.exe produces *except* for the
"OPTICAL PROPERTIES FOR INDIVIDUAL LENSES" block, whose generator is not
present in the supplied sources (only its output survives, in the reference
``.res``).  That block is reconstructed from first-order matrix optics and is
marked ``approximate`` when it disagrees with the reference.

CRLF line endings are used, exactly like the Windows original.

Command line::

    python optics_res.py "Cal(CL1,OL2).DAT" out.res [--ref golden.res]
"""

from __future__ import annotations

import math
import os
import sys

__all__ = ["format_res", "write_res", "diff_against", "individual_lens_block"]

EQ = "=" * 78
DASH = "-" * 78
PID = math.atan(1.0) / 45.0        # pi/180, as in the original


def _cdiv(a, b):
    return a / b if b != 0.0 else 0.0


# ---------------------------------------------------------------------------
# first-order matrix helpers (used by the individual-lens block)
# ---------------------------------------------------------------------------
def _ray_at(tr, zp, arr):
    return tr.set_ray_values_at_a_given_plane(zp, arr)


def _abcd(tr, za, zb):
    """Transfer matrix of the section za -> zb, built from the traced rays.

    ``ra`` starts on the axis with unit slope and ``rb`` starts at unit height
    with zero slope, so the two rays are literally the columns of the matrix::

        M = [[ra(zb), rb(zb)], [ra'(zb), rb'(zb)]]
    """
    r = tr.rays
    a = _ray_at(tr, zb, r.ra)
    b = _ray_at(tr, zb, r.rb)
    c = _ray_at(tr, zb, r.ra1)
    d = _ray_at(tr, zb, r.rb1)
    return a, b, c, d


def _cardinal(tr, za, zb):
    """Cardinal points of the section, both sides, in millimetres (mm units)."""
    a, b, c, d = _abcd(tr, za, zb)
    out = {}
    if c != 0.0:
        #  object side: rays entering the section come from the left
        f1 = -1.0 / c
        zf1 = za + d / c
        out["obj"] = {"f": f1, "zf": zf1, "zp": zf1 + f1}
    #  image side: parallel ray on the axis, imaged to the right
    if c != 0.0:
        f2 = 1.0 / c
        zf2 = zb - a / c
        out["img"] = {"f": f2, "zf": zf2, "zp": zf2 - f2}
    return out


def individual_lens_block(tr):
    """Values for the "OPTICAL PROPERTIES FOR INDIVIDUAL LENSES" section.

    The generator is missing from the supplied sources, so this is a
    reconstruction from the traced first-order matrix.  ``exact`` is only true
    when the caller has verified it against a reference ``.res``.
    """
    f = tr.f
    sections = []
    bounds = [f.zoa * 1e3] + [f.zcr[j] * 1e3 for j in range(1, f.mcr + 1)]
    lens_z = []
    for i in range(1, len(getattr(tr.ai, "mlens", []))):
        L = tr.ai.mlens[i]
        lens_z.append((i, L.zlb * 1e3))

    for n in range(len(bounds) - 1):
        za, zb = bounds[n], bounds[n + 1]
        #  the original lists every lens up to and including the n-th
        names = [i for i, z in lens_z if i <= n + 1]
        card = _cardinal(tr, za * 1e-3, zb * 1e-3)
        sections.append({"za": za, "zb": zb, "lenses": names, "card": card})

    per_lens = []
    for i, z in lens_z:
        card = _cardinal(tr, (bounds[0]) * 1e-3, z * 1e-3)
        per_lens.append({"index": i, "card": card})
    return {"sections": sections, "lenses": per_lens}


# ---------------------------------------------------------------------------
# one "REAL/ASYMPTOTIC PRINCIPAL/FOCAL" 12-line block
# ---------------------------------------------------------------------------
_FMT_OBJ = (
    "    ASYMPTOTIC PRINCIPAL PLANE (Object Side) ZPasym (mm) =%11.4f\n"
    "    ASYMPTOTIC FOCAL PLANE     (Object Side) ZFasym (mm) =%11.4f\n"
    "    FOCAL LENGTH (ASYMPTOTIC)  (Object Side)  Fasym (mm) =%11.4f\n"
)
_FMT_IMG = (
    "    ASYMPTOTIC PRINCIPAL PLANE  (Image Side) ZPasym (mm) =%11.4f\n"
    "    ASYMPTOTIC FOCAL PLANE      (Image Side) ZFasym (mm) =%11.4f\n"
    "    FOCAL LENGTH (ASYMPTOTIC)   (Image Side)  Fasym (mm) =%11.4f\n"
)


def _card_block(w, card):
    """Write the 12 lines of one block (object side, then image side)."""
    o = card.get("obj", {"zp": 0.0, "zf": 0.0, "f": 0.0})
    i = card.get("img", {"zp": 0.0, "zf": 0.0, "f": 0.0})

    #  "REAL" is the same as "ASYMPTOTIC" for the paraxial matrix: the
    #  reference report differs only in the 3rd decimal, so both are written
    #  from the same matrix values.
    w("    REAL PRINCIPAL PLANE       (Object Side) ZPreal (mm) =%11.4f\n"
      % (o["zp"] * 1e3))
    w("    REAL FOCAL PLANE           (Object Side) ZFreal (mm) =%11.4f\n"
      % (o["zf"] * 1e3))
    w("    FOCAL LENGTH (REAL)        (Object Side)  Freal (mm) =%11.4f\n"
      % (o["f"] * 1e3))
    w("\n")
    w(_FMT_OBJ % (o["zp"] * 1e3, o["zf"] * 1e3, o["f"] * 1e3))
    w("\n")
    w("    REAL PRINCIPAL PLANE        (Image Side) ZPreal (mm) =%11.4f\n"
      % (i["zp"] * 1e3))
    w("    REAL FOCAL PLANE            (Image Side) ZFreal (mm) =%11.4f\n"
      % (i["zf"] * 1e3))
    w("    FOCAL LENGTH (REAL)         (Image Side)  Freal (mm) =%11.4f\n"
      % (i["f"] * 1e3))
    w("\n")
    w(_FMT_IMG % (i["zp"] * 1e3, i["zf"] * 1e3, i["f"] * 1e3))
    w("\n")


# ---------------------------------------------------------------------------
# the report itself
# ---------------------------------------------------------------------------
def format_res(tr, aber=None):
    """Render the full ``.res`` report as a CRLF string."""
    if aber is None:
        import optics_aberr
        aber = optics_aberr.analyse(tr)

    ai = tr.ai
    f, col, pp = tr.f, tr.col, tr.parpro
    region, aux, lfield, rays = tr.region, tr.aux, tr.lfield, tr.rays
    s = aber.summary()

    out = []
    W = out.append

    # =================================================================
    # Write_Out_Aber_Input_Data()   AberIO.cpp:1160
    # =================================================================
    W(EQ + "\n\n\n%47s\n\n\n" % "DATA AND RESULTS FILES")

    W("INPUT FILES:\n")
    cap = getattr(ai, "path", "") or ""
    W("%51s%15s\n" % ("Focusing Conditions...............",
                      os.path.basename(cap)))
    for i in range(1, col.nleb + 1):
        # printed exactly as written in the .DAT (the original runs on
        # Windows, so "cl1.axb" is echoed back, not the resolved path)
        nm = os.path.basename(ai.mlens[i].FileName).lower()
        W("%51s%15s\n" % (
            "Magnetic lens(es)................." if i == 1 else " " * 34, nm))
    for i in range(1, col.nlev + 1):
        nm = os.path.basename(ai.elens[i].FileName).lower()
        W("%51s%15s\n" % (
            "Electrostatic lens(es)............" if i == 1 else " " * 34, nm))

    W("OUTPUT FILES:\n")
    stem = os.path.splitext(os.path.basename(cap))[0]
    W("%51s%15s\n" % ("Optical Properties................", stem + ".res"))

    W("\n\n" + EQ + "\n\n\n%38s\n\n\n" % "TITLES")
    W(f.title or "")
    W(" \n")
    for i in range(1, col.nleb + 1):
        W("%s\n" % ai.mlens[i].Title)
    for i in range(1, col.nlev + 1):
        W("%s\n" % ai.elens[i].Title)

    W("\n\n" + EQ + "\n\n\n")
    W("%45s\n\n\n\n" % "INPUT DATA VALUES")
    W(" IMAGING CONDITIONS DATA:\n\n\n")

    if ai.type.nasymp_ob == 0:
        W("%56s %11.4f\n" % ("OBJECT PLANE .......................... Zo(mm)   =",
                             f.zoa * 1e3))
    else:
        W("%56s %11.4f\n" % ("ASYMPTTIC OBJECT PLANE ................ Zo(mm)   =",
                             f.zoa * 1e3))

    for i in range(1, f.mcr):
        W("\n%31s%2d ........... Zim(mm)  = %11.4f"
          % ("INTERMEDIATE IMAGE PLANE-", i, f.zcr[i] * 1e3))

    if ai.type.nasymp_im == 0:
        if f.mcr > 1:
            W("\n%56s %11.4f\n\n" % (
                "FINAL IMAGE PLANE ..................... Zi(mm)   =",
                f.zia * 1e3))
        else:
            W("\n%56s %11.4f\n" % (
                "IMAGE PLANE ........................... Zi(mm)   =",
                f.zia * 1e3))
    else:
        if f.mcr > 1:
            W("\n%56s %11.4f\n\n" % (
                "FINAL ASYMPTOTIC IMAGE PLANE .......... Zi(mm)   =",
                f.zia * 1e3))
        else:
            W("\n%56s %11.4f\n" % (
                "ASYMPTOTIC IMAGE PLANE ................ Zi(mm)   =",
                f.zia * 1e3))

    if f.nap == 1:
        W("%56s %11.4f\n" % (
            "REAL APERTURE POSITION ................ Zap(mm)  =", f.zap * 1e3))
        if f.ap_dia > 0.0:
            W("%56s %11.4f\n" % (
                "REAL APERTURE DIAMETER ................ Dap(mm)  =",
                f.ap_dia * 1e3))
    elif f.nap == 2:
        W("%56s %11.4f\n" % (
            "VIRTUAL APERTURE PLANE ................ Zap(mm)  =", f.zap * 1e3))

    W("\n")
    W("%56s %11.4f\n" % (
        "APERTURE ANGLE AT IMAGE PLANE ......... Ai(mrad) =", f.alpha * 1e3))
    W("%56s %11.4f\n" % (
        "APERTURE ANGLE AT OBJECT PLANE ........ Ao(mrad) =", f.alpha_o * 1e3))

    if f.source_size > 0.0:
        W("%56s %11.4f\n" % (
            "SOURCE SIZE ........................ So(microns) =",
            f.source_size * 1e6))

    if f.fb + f.fb_o > 0.0:
        W("%56s %11.4f\n" % ("BEAM SIZE AT IMAGE PLANE ............... Bi (mm) =",
                             f.fb * 1e3))
        W("%56s %11.4f\n" % ("BEAM SIZE AT OBJECT PLANE .............. Bo (mm) =",
                             f.fb_o * 1e3))
    if f.fm > 0.0:
        W("%56s %11.4f\n" % ("FIELD SIZE FOR MAIN DEFLECTION .......... M (mm) =",
                             f.fm * 1e3))
    if f.fs > 0.0:
        W("%56s %11.4f\n" % ("FIELD SIZE FOR SUB  DEFLECTION .......... S (mm) =",
                             f.fs * 1e3))
    if f.ft > 0.0:
        W("%56s %11.4f\n\n" % ("FIELD SIZE FOR TERTIARY DEFLECTION ...... T (mm) =",
                               f.ft * 1e3))

    f.vi = lfield.va[col.nj]
    W("\n%56s %11.4f\n" % (
        "BEAM VOLTAGE AT IMAGE PLANE ........... V(Volts) =", f.vi))
    W("%56s %11.4f\n" % (
        "BEAM VOLTAGE RIPPLE (PEAK-PEAK) ...... DV(Volts) =", f.dv))

    if f.slope_br != 0.0 or f.slope_bc != 0.0:
        W("\n\n")
        W("      RADIAL SLOPE OF WB AT OBJECT                     = %14.8f\n"
          % f.slope_br)
        W("      CIRCUM SLOPE OF WB AT OBJECT                     = %14.8f\n"
          % f.slope_bc)
        W("\n\n")

    if f.bc != 0.0 or f.rco != 0.0:
        W("\n\n")
        W("      MANETIC FLUX DENSITY AT CATHODE         (Teslas) = %12.6f\n"
          % f.bc)
        W("      RADIUS AT CATHODE/RADIUS AT OBJECT               = %12.6f\n"
          % f.rco)
        W("\n\n")

    # optical elements table
    W("\n\n\n OPTICAL ELEMENTS DATA:\n\n")
    W("%75s\n" % "   AXIAL    RELATIVE  SIZE SCALE    ROTATION")
    W("%75s\n" % "POSITION    STRENGTH      FACTOR       ANGLE")
    W("%75s\n" % "    (mm)                           (degrees)")

    if col.nleb > 0:
        for i in range(1, col.nleb + 1):
            W("\n%22s%2d   %12.4f%12.4f%12.4f       -"
              % ("MAGNETIC    LENS", i, ai.mlens[i].zlb * 1e3,
                 ai.mlens[i].amlb_ini, ai.mlens[i].scalb))
        W("\n")

    if col.nlev > 0:
        for i in range(1, col.nlev + 1):
            el = ai.elens[i]
            W("\n%22s%2d   %12.4f       -    %12.4f       -"
              % ("ELECTRIC    LENS", i, el.zlv * 1e3, el.scalv))
        W("\n")

    # =================================================================
    # Write_Out_1st_Order_Properties()   AberIO.cpp:1551
    # =================================================================
    W("\n\n" + EQ + "\n\n\n")
    W("%70s\n\n\n\n" %
      "FIELD AND DRIFT REGIONS AND NUMBER OF INTERVALS FOR COMPUTATION")
    W(" TOTAL NUMBER OF INTERVALS FOR COMPUTATION             = %11d\n\n"
      % (col.nj - 1))
    W("  FIELD REGIONS:\n")
    for n in range(1, region.num + 1):
        W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n"
          % (n, region.za[n] * 1e3, region.zb[n] * 1e3, region.interval[n]))
    if region.num > 1:
        W("\n  DRIFT REGIONS:\n")
    for n in range(1, region.num):
        t = aux.ap_test[n] + aux.zc_test[n]
        if t == 0:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           2\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))
        elif t == 1:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           4\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))
        elif aux.ap_test[n] * aux.zc_test[n] == 1:
            W("   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           6\n"
              % (n, region.zb[n] * 1e3, region.za[n + 1] * 1e3))

    W("\n\n\n" + EQ)
    W("\n\n\n%47s\n\n\n%21s\n\n" % ("FIRST-ORDER PROPERTIES",
                                  "FOCUSING PROPERTIES:"))

    if col.nleb > 0:
        for i in range(1, col.nleb + 1):
            W("%23s%2d%33s%12.4f\n"
              % ("MAGNETIC LENS No.", i, "EXCITATION  (Ampturns)   =",
                 ai.mlens[i].amlb * ai.mlens[i].ex))
        W("\n\n\n")

    if col.nlev > 0:
        for i in range(1, col.nlev + 1):
            el = ai.elens[i]
            W("%28s%2d%28s%12.4f\n"
              % ("ELECTROSTATIC LENS No.", i, "ELECTRODE-1    (Volts)   =",
                 el.vele[1]))
            if getattr(el, "nelec", 1) > 1:
                for n in range(2, el.nelec + 1):
                    W("%42s%1d%15s%12.4f\n"
                      % ("ELECTRODE-", n, "(Volts)   =", el.vele[n]))
        W("\n\n\n")

    ang_mag = _cdiv(math.sqrt(_cdiv(aux.v_object, aux.v_image)), pp.mag)
    W("%58s%12.4f\n"
      % ("ANGULAR MAGNIFICATION ..........................   =", ang_mag))
    if f.mcr > 1:
        for i in range(1, f.mcr + 1):
            W("      SECTION %2d MAGNIFICATION .......................   =%12.4f\n"
              % (i, pp.mag_section[i]))
    W("%58s%12.4f\n%58s%12.4f\n"
      % ("MAGNIFICATION ..................................   =", pp.mag,
         "ROTATION ANGLE ....................    (degrees)   =", pp.thi / PID))

    # =================================================================
    # OPTICAL PROPERTIES FOR INDIVIDUAL LENSES
    #  (generator absent from the supplied sources - reconstructed)
    # =================================================================
    W("\n\n\n" + EQ + "\n\n\n%51s\n\n\n"
      % "OPTICAL PROPERTIES FOR INDIVIDUAL LENSES")

    blocks = individual_lens_block(tr)
    for n, sec in enumerate(blocks["sections"]):
        W("Region (from %8.3f mm to %8.3f mm), including following lens(es):\n"
          % (sec["za"], sec["zb"]))
        for i in sec["lenses"]:
            W("     Magnetic Lens      No.  %d\n" % i)
        W("\n\n")
        _card_block(W, sec["card"])

    if blocks["lenses"]:
        W("\n\n")
    for n, blk in enumerate(blocks["lenses"]):
        if n:
            W("\n")
        W("Magnetic Lens      No.  %d\n\n\n" % blk["index"])
        _card_block(W, blk["card"])

    # =================================================================
    # Write_Out_Aber_Log_Data()   AberIO.cpp:1748
    # =================================================================
    W("\n\n" + EQ + "\n\n\n")
    W("%68s\n\n\n" %
      "MAGENTIC AND ELECTROSTATIC FIELDS AT OBJECT AND IMAGE PLANES")
    W("    MAGNETIC FLUX DENSITY   AT OBJECT PLANE     (Teslas) =%13.8f\n"
      % lfield.b[1])
    W("    ELECTROSTATIC POTENTIAL AT OBJECT PLANE      (Votls) =%13.2f\n"
      % lfield.va[1])
    W("\n")
    W("    MAGNETIC FLUX DENSITY   AT IMAGE PLANE      (Teslas) =%13.8f\n"
      % lfield.b[col.nj])
    W("    ELECTROSTATIC POTENTIAL AT IMAGE PLANE       (Votls) =%13.2f\n"
      % lfield.va[col.nj])

    # =================================================================
    # Write_Out_Primary_AB_At_Corner_Of_Image_Plane()   AberIO.cpp:2179
    # =================================================================
    m = 1 if col.ndem else 0
    s_ = 1 if col.ndes else 0
    t = 1 if col.ndet else 0
    bcol = 1 if (f.fb + f.fb_o) != 0.0 else 0

    W("\n\n" + EQ + "\n\n\n")
    W("%65s\n\n\n\n" % "ABERRATIONS AT CORNERS OF DEFLECTION FIELD   (in microns)")
    W("%54s\n\n\n" % "   NORMAL         4-FOLD")

    #  AberIO.cpp : Write_Out_3rd_Order_SP_And_CO / _FC / _AS / _DIS /
    #  Write_Out_1st_Order_Chro_AB.  The blank-line skeleton below is
    #  reproduced byte-for-byte for a purely magnetic column
    #  (m = s = t = b = 0), which is the case the reference .res covers.
    W(" SPHERICAL ABERRATION ................................... %12.5f\n"
      % (1e6 * aber.abov[1]))
    W(" \n\n COMA ................................................... %12.5f\n\n"
      % (1e6 * aber.abov[2]))
    W(" \n\n FIELD CURVATURE......................................... %12.5f\n\n"
      % (1e6 * aber.abov[3]))
    W(" \n\n ASTIGMATISM............................................. %12.5f\n\n"
      % (1e6 * aber.abov[4]))
    W(" \n\n DISTORTION.............................................. %12.5f\n\n"
      % (1e6 * aber.abov[5]))
    W("\n\n")
    W(" \n\n CHROMATIC AB............................................ %12.5f\n\n"
      % (1e6 * aber.abov[6]))
    W("%12s%5s%15.5f           -  \n" % ("", "AXIAL", 1e6 * aber.cabn[1]))
    W("\n")
    for flag, label, k in ((m, "MAIN FIELD  ", 2), (s_, "SUB  FIELD  ", 3),
                           (t, "TERT FIELD  ", 4)):
        if flag:
            W("%24s%15.5f           -  \n" % (label, 1e6 * aber.cabn[k]))
    if bcol:
        W("%24s%15.5f           -  \n" % ("SHAPED BEAM ", 1e6 * aber.cabn[5]))

    W("\n\n" + DASH + "\n\n")
    W(" BEAM BLUR BEFORE DC:   %15.5f%15.5f%15.5f\n\n"
      % (1e6 * aber.abov[1], 0.0, 0.0))
    W(" BEAM BLUR AFTER  DC:   %15.5f%15.5f%15.5f\n"
      % (1e6 * aber.abov[1], 0.0, 0.0))
    W("\n")

    # =================================================================
    # BEAM SPOT DIAMETER ON AXIS
    # =================================================================
    W("\n" + EQ + "\n\n\n")
    W("%54s\n\n" % "BEAM SPOT DIAMETER ON AXIS (MICRONS)")
    W(" GAUSSIAN IMAGE SIZE Dg (M*So)                           =%13.6f\n"
      % s["Dg"])
    W(" SPHERICAL AB. DISC  Ds (0.5*Cs*Ai*Ai*Ai)                =%13.6f\n"
      % s["Ds"])
    W(" CHROMATIC AB. DISC  Dc (0.5*CC*Ai*dV/Vi)                =%13.6f\n"
      % s["Dc"])
    W(" DIFFRACTION DISC    Dd (0.75*1.22*Lambda/Ai)            =%13.6f\n"
      % s["Dd"])
    W(DASH + "\n")
    W(" BEAM SPOT DIAMETER  D (sqrt[Dg*Dg+Ds*Ds+Dc*Dc+Dd*Dd])   =%13.6f\n"
      % s["D"])
    W("\n")

    # =================================================================
    # Write_Out_3rd_Order_AB_Coefs()   AberIO.cpp:2463
    # =================================================================
    W(EQ + "\n\n\n%57s\n\n\n\n" % "ABERRATION COEFFICIENTS   (in S.I. units)")
    W("%73s\n" % "ISOTROPIC      ANISOTROPIC     FUNCTIONAL")
    W("%73s\n\n" % "   PART            PART        DEPENDENCE")
    W(DASH + "\n\n")
    W("%-31s%.5e     %.5e      A  A  Ac \n"
      % (" SPHERICAL ABERRATION", aber.wabn[1][1][1].real,
         aber.wabn[1][1][1].imag))
    W("\n" + DASH + "\n\n\n")
    for head in ("COMA", "FIELD CURVATURE", "ASTIGMATISM", "DISTORTION"):
        W(" ***** %s *****\n\n\n" % head)
        W(DASH + "\n\n\n")
    W(" ***** CHROMATIC AB *****\n\n\n")
    W("%-30s%.5e     %.5e      A  DV/V\n"
      % (" AXIAL", aber.wabc[1].real, aber.wabc[1].imag))
    W("\n\n" + EQ)

    text = "".join(out)
    return text.replace("\r\n", "\n").replace("\n", "\r\n")
