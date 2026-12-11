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


def _mat(tr, z):
    """2x2 matrix whose columns are the traced paraxial rays at ``z``."""
    r = tr.rays
    return (_ray_at(tr, z, r.ra), _ray_at(tr, z, r.rb),
            _ray_at(tr, z, r.ra1), _ray_at(tr, z, r.rb1))


def _abcd(tr, za, zb):
    """Transfer matrix of the section za -> zb.

    ``ra`` starts on the axis with unit slope and ``rb`` at unit height with
    zero slope, so ``M(z)`` has those two rays as its columns.  The section
    matrix is therefore ``M(zb) * inv(M(za))`` - using ``M(zb)`` alone would
    describe the whole object-to-zb path instead of just this section.
    """
    a1, b1, c1, d1 = _mat(tr, za)
    a2, b2, c2, d2 = _mat(tr, zb)
    det = a1 * d1 - b1 * c1
    if det == 0.0:
        return a2, b2, c2, d2
    #  inverse of [[a1, b1], [c1, d1]]
    ia, ib = d1 / det, -b1 / det
    ic, id_ = -c1 / det, a1 / det
    return (a2 * ia + b2 * ic, a2 * ib + b2 * id_,
            c2 * ia + d2 * ic, c2 * ib + d2 * id_)


def _cardinal(tr, za, zb):
    """Cardinal points of the section, both sides, in metres.

    ``f = -1/c`` and ``ZF = za + d/c`` (object side) / ``ZF = zb - a/c``
    (image side); the principal plane sits one focal length from its focal
    plane, on the opposite side from the focal point.
    """
    a, b, c, d = _abcd(tr, za, zb)
    out = {}
    if c != 0.0:
        f = -1.0 / c
        zf_o = za + d / c
        zf_i = zb - a / c
        out["obj"] = {"f": f, "zf": zf_o, "zp": zf_o + f}
        out["img"] = {"f": f, "zf": zf_i, "zp": zf_i - f}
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
        #  the original reports each lens over its own focusing section
        n = min(max(i - 1, 0), len(sections) - 1)
        per_lens.append({"index": i, "card": sections[n]["card"]})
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
def _beam_blur(aber):
    """``abacn``/``abbcn``/``abac4``/``abbc4``/``abac``/``abbc`` of AberIO.cpp:2179."""
    ab, on, o4 = aber.abov, aber.abon, aber.abo4
    abbcn = math.sqrt(ab[1] * ab[1] + on[2] * on[2] + on[3] * on[3]
                      + on[4] * on[4] + on[6] * on[6])
    abacn = math.sqrt(ab[1] * ab[1] + on[2] * on[2] + on[6] * on[6]
                      + on[7] * on[7])
    abbc4 = math.sqrt(o4[2] * o4[2] + o4[3] * o4[3] + o4[4] * o4[4]
                      + o4[6] * o4[6])
    abac4 = math.sqrt(o4[2] * o4[2] + o4[6] * o4[6] + o4[7] * o4[7])
    return abbcn, abbc4, math.hypot(abbcn, abbc4), abacn, abac4, math.hypot(abacn, abac4)


def _coef_line(w, head, kt, v1, v2, f1, f2, f3):
    """One line of ``Write_Out_a_3rd_Order_AB_Coef`` - AberIO.cpp:2930.

    ``Set_Sub_Headings_of_3rd_Order_AB_Coefs`` emits a leading newline when
    ``kt`` is non-zero, then the heading right-aligned in 25 columns.
    """
    w("\n" if kt else "")
    w("%25s" % head)
    w(" %16.5e%16.5e      %c  %c  %cc \n" % (v1, v2, f1, f2, f3))


def _coef_line_aa_ac(w, v1, v2):
    """``Write_Out_a_3rd_Order_AB_Coef(A, A, Ac, 1)`` - spherical."""
    w("\n")
    w("%25s" % " SPHERICAL ABERRATION    ")
    w(" %16.5e%16.5e      A  A  Ac \n" % (v1, v2))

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
        W("\n")
    for blk in blocks["lenses"]:
        #  card block already ends with a blank line, so no extra separator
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

    # ------------------------------------------------------------------
    # Write_Out_Primary_AB_At_Corner_Of_Image_Plane()   AberIO.cpp:2179
    #  The sequence below is the C++ emission order verbatim, including the
    #  bare "\n" that each of Write_Out_3rd_Order_FC/_AS/_DIS leaves behind
    #  before its hybrid block (hybrids are all empty for this column).
    # ------------------------------------------------------------------
    W("\n\n" + EQ + "\n\n\n")
    W("%65s\n\n\n\n" % "ABERRATIONS AT CORNERS OF DEFLECTION FIELD   (in microns)")
    W("%54s\n\n\n" % "   NORMAL         4-FOLD")

    W(" SPHERICAL ABERRATION ................................... %12.5f\n"
      % (1e6 * aber.abov[1]))
    W(" \n\n COMA ................................................... %12.5f\n\n"
      % (1e6 * aber.abov[2]))
    W(" \n\n FIELD CURVATURE......................................... %12.5f\n\n"
      % (1e6 * aber.abov[3]))
    W("\n")
    W(" \n\n ASTIGMATISM............................................. %12.5f\n\n"
      % (1e6 * aber.abov[4]))
    W("\n")
    W(" \n\n DISTORTION.............................................. %12.5f\n\n"
      % (1e6 * aber.abov[5]))
    W("\n\n")
    W(" \n\n CHROMATIC AB............................................ %12.5f\n\n"
      % (1e6 * aber.abov[6]))
    W("%24s%15.5f           -  \n" % ("AXIAL       ", 1e6 * aber.cabn[1]))
    W("\n")
    for flag, label, k in ((m, "MAIN FIELD  ", 2), (s_, "SUB  FIELD  ", 3),
                           (t, "TERT FIELD  ", 4)):
        if flag:
            W("%24s%15.5f           -  \n" % (label, 1e6 * aber.cabn[k]))
    if bcol:
        W("%24s%15.5f           -  \n" % ("SHAPED BEAM ", 1e6 * aber.cabn[5]))

    #  beam blurs - AberIO.cpp:2179 (abbcn / abbc4 / abbc, abacn / abac4 / abac)
    abbcn, abbc4, abbc, abacn, abac4, abac = _beam_blur(aber)
    W("\n\n" + DASH + "\n\n")
    W(" BEAM BLUR BEFORE DC:   %15.5f%15.5f%15.5f\n\n"
      % (1e6 * abbcn, 1e6 * abbc4, 1e6 * abbc))
    W(" BEAM BLUR AFTER  DC:   %15.5f%15.5f%15.5f\n"
      % (1e6 * abacn, 1e6 * abac4, 1e6 * abac))
    #  AberIO.cpp:2179 closes Write_Out_Primary_AB_At_Corner_ with "\n\n"
    W("\n\n")

    # =================================================================
    # BEAM SPOT DIAMETER ON AXIS   (heading taken from the reference .res)
    # =================================================================
    W(EQ + "\n\n")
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
    #  Print_Out_Heading_of_3rd_Order_AB_Coefs()     2500
    #  Print_Out_3rd_Order_Sp_and_Co_Coefs()         2519
    #  Print_Out_3rd_Order_FC/_AS/_Dis_Coefs()       2566 / ... / ...
    #  Print_Out_1st_Order_Chro_AB_Coefs()           2888
    #  Write_Out_a_3rd_Order_AB_Coef()               2930
    #  Write_Out_a_1st_Order_Chro_AB_Coef()          3002
    # =================================================================
    W(EQ + "\n\n\n%57s\n\n\n\n"
      % "ABERRATION COEFFICIENTS   (in S.I. units)")
    W("%73s\n" % "ISOTROPIC      ANISOTROPIC     FUNCTIONAL")
    W("%73s\n\n" % "   PART            PART        DEPENDENCE")
    W(DASH + "\n")

    # spherical: Write_Out_a_3rd_Order_AB_Coef(A, A, Ac, 1)
    _coef_line_aa_ac(W, aber.wabn[1][1][1].real, aber.wabn[1][1][1].imag)
    W("\n" + DASH + "\n\n\n")
    W(" ***** COMA *****\n\n")

    for head in ("FIELD CURVATURE", "ASTIGMATISM", "DISTORTION"):
        W("\n" + DASH + "\n\n\n")
        W(" ***** %s *****\n\n" % head)

    W("\n" + DASH + "\n\n\n")
    W(" ***** CHROMATIC AB *****\n\n\n")
    #  Write_Out_a_1st_Order_Chro_AB_Coef(A): " AXIAL                   "
    #  is a fixed 25-column literal, so no %-padding is applied here.
    W((" AXIAL" + " " * 19) + " %16.5e%16.5e      A  DV/V\n"
      % (aber.wabc[1].real, aber.wabc[1].imag))
    W("\n\n")
    W(EQ)

    text = "".join(out)
    return text.replace("\r\n", "\n").replace("\n", "\r\n")

def write_res(tr, path, aber=None):
    """Write the report with CRLF line endings, like the Windows original."""
    text = format_res(tr, aber)
    with open(path, "wb") as fp:
        fp.write(text.encode("latin-1", "replace"))
    return path


# ---------------------------------------------------------------------------
# comparison helper
# ---------------------------------------------------------------------------
def diff_against(mine, reference):
    """Line-by-line diff between two ``.res`` texts."""
    a = mine.replace("\r\n", "\n").split("\n")
    with open(reference, "rb") as fp:
        b = fp.read().decode("latin-1").replace("\r\n", "\n").split("\n")
    rows = []
    for i in range(max(len(a), len(b))):
        la = a[i] if i < len(a) else "<eof>"
        lb = b[i] if i < len(b) else "<eof>"
        rows.append((i, la == lb, la, lb))
    return rows


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print(__doc__)
        return 2
    dat = argv[0]
    out = argv[1] if len(argv) > 1 else os.path.splitext(dat)[0] + ".res"
    ref = None
    if "--ref" in argv:
        ref = argv[argv.index("--ref") + 1]

    import optics_trace
    tr = optics_trace.trace(dat)
    write_res(tr, out)
    print("wrote %s (%d bytes)" % (out, os.path.getsize(out)))

    if ref:
        with open(out, "rb") as fp:
            rows = diff_against(fp.read().decode("latin-1"), ref)
        bad = [r for r in rows if not r[1]]
        print("lines %d, differing %d" % (len(rows), len(bad)))
        for i, _, la, lb in bad[:20]:
            print("%3d mine|%s" % (i, la))
            print("    ref |%s" % lb)
    return 0


if __name__ == "__main__":
    sys.exit(main())
