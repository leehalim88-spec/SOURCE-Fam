#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_res.py -- compare the Python port against an Optics.exe ``.res`` file.

The ``.res`` file is the text report the original 2005 program writes from
``Write_Out_Aber_Input_Data`` (AberIO.cpp:1160) and
``Write_Out_1st_Order_Properties`` (AberIO.cpp:1551).  It therefore doubles as
a golden reference: every number in it is a value the C++ code produced from
the same ``.DAT`` input.

Usage
-----
    python3 OPTICS/python/verify_res.py                      # built-in case
    python3 OPTICS/python/verify_res.py <input.dat> <ref.res>

The built-in case is ``OPTICS/samples/cal_cl1_ol2_rtf`` which reproduces the
report shipped as ``OPTICS/expected/cal_cl1_ol2_rtf.res``.

Notes on the input file
-----------------------
The reference ``.res`` was generated from a **WordPad RTF** saved ``.DAT``.
``optics_fem.decode_input_bytes`` strips the RTF the way ``TRichEdit`` does,
so the port reads the same numbers the original did.  This matters: the plain
ASCII variant of this job (``samples/cal_cl1_ol2``) specifies a *different*
image plane (-224.08 mm vs -213.22 mm) and legitimately yields
different magnification values.
"""

from __future__ import annotations

import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import optics_trace as ot  # noqa: E402

REPO = os.path.dirname(os.path.dirname(HERE))


def _find_data(dirs, name):
    """First existing path among ``dirs``, else None.

    Two layouts have to work:
      * inside the repository  -> OPTICS/samples/... + OPTICS/expected/...
      * the handed-out ZIP     -> sample/ + expected/ next to the .py files
    """
    for d in dirs:
        cand = os.path.join(d, name)
        if os.path.exists(cand):
            return cand
    return None


SAMPLE = _find_data([
    os.path.join(REPO, "OPTICS", "samples", "cal_cl1_ol2_rtf"),
    os.path.join(HERE, "sample"),
    os.path.join(HERE, "samples", "cal_cl1_ol2_rtf"),
], "Cal(CL1,OL2).DAT")

EXPECTED = _find_data([
    os.path.join(REPO, "OPTICS", "expected"),
    os.path.join(HERE, "expected"),
], "cal_cl1_ol2_rtf.res")

RAD = 180.0 / 3.141592653589793


def read_res(path):
    """Read a ``.res`` written by the original (CP949 on a Korean Windows)."""
    raw = open(path, "rb").read()
    for enc in ("utf-8", "cp949", "latin-1"):
        try:
            return raw.decode(enc).replace("\r\n", "\n")
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1").replace("\r\n", "\n")


def grab(text, pattern):
    m = re.search(pattern, text)
    return float(m.group(1)) if m else None


def parse_reference(text):
    """Pull the numerical first-order report out of a ``.res``."""
    g = lambda p: grab(text, p)  # noqa: E731
    ref = {}
    ref["intervals"] = g(r"TOTAL NUMBER OF INTERVALS FOR COMPUTATION\s*=\s*(\d+)")
    ref["zo"] = g(r"OBJECT PLANE \.{2,} Zo\(mm\)\s*=\s*(-?\d+\.\d+)")
    ref["zim"] = g(r"INTERMEDIATE IMAGE PLANE- 1 \.{2,} Zim\(mm\)\s*=\s*(-?\d+\.\d+)")
    ref["zi"] = g(r"FINAL IMAGE PLANE \.{2,} Zi\(mm\)\s*=\s*(-?\d+\.\d+)")
    ref["zap"] = g(r"REAL APERTURE POSITION \.{2,} Zap\(mm\)\s*=\s*(-?\d+\.\d+)")
    ref["dap"] = g(r"REAL APERTURE DIAMETER \.{2,} Dap\(mm\)\s*=\s*(-?\d+\.\d+)")
    ref["ai"] = g(r"AT IMAGE PLANE \.{2,} Ai\(mrad\)\s*=\s*(-?\d+\.\d+)")
    ref["ao"] = g(r"AT OBJECT PLANE \.{2,} Ao\(mrad\)\s*=\s*(-?\d+\.\d+)")
    ref["so"] = g(r"SOURCE SIZE \.{2,} So\(microns\)\s*=\s*(-?\d+\.\d+)")
    ref["vi"] = g(r"BEAM VOLTAGE AT IMAGE PLANE \.{2,} V\(Volts\)\s*=\s*(-?\d+\.\d+)")
    ref["dv"] = g(r"VOLTAGE RIPPLE \(PEAK-PEAK\) \.{2,} DV\(Volts\)\s*=\s*(-?\d+\.\d+)")
    ref["ml1"] = g(r"MAGNETIC LENS No\. 1\s+EXCITATION\s+\(Ampturns\)\s*=\s*(-?\d+\.\d+)")
    ref["ml2"] = g(r"MAGNETIC LENS No\. 2\s+EXCITATION\s+\(Ampturns\)\s*=\s*(-?\d+\.\d+)")
    ref["ang_mag"] = g(r"ANGULAR MAGNIFICATION\s*\.{2,}\s*=\s*(-?\d+\.\d+)")
    ref["sec1"] = g(r"SECTION\s+1 MAGNIFICATION\s*\.{2,}\s*=\s*(-?\d+\.\d+)")
    ref["sec2"] = g(r"SECTION\s+2 MAGNIFICATION\s*\.{2,}\s*=\s*(-?\d+\.\d+)")
    ref["mag"] = g(r"(?m)^\s*MAGNIFICATION\s*\.{2,}\s*=\s*(-?\d+\.\d+)")
    ref["rot"] = g(r"ROTATION ANGLE\s*\.{2,}\s*\(degrees\)\s*=\s*(-?\d+\.\d+)")
    ref["b_obj"] = g(r"FLUX DENSITY\s+AT OBJECT PLANE\s+\(Teslas\)\s*=\s*(-?\d+\.\d+)")
    ref["v_obj"] = g(r"POTENTIAL AT OBJECT PLANE\s+\(Votls\)\s*=\s*(-?\d+\.\d+)")
    ref["b_img"] = g(r"FLUX DENSITY\s+AT IMAGE PLANE\s+\(Teslas\)\s*=\s*(-?\d+\.\d+)")
    ref["v_img"] = g(r"POTENTIAL AT IMAGE PLANE\s+\(Votls\)\s*=\s*(-?\d+\.\d+)")

    m = re.search(r"FIELD REGIONS:\s*\n\s*1: \(\s*(-?\d+\.\d+) mm ~\s*(-?\d+\.\d+) mm\)"
                  r"\s*NO\. OF INTERVALS =\s*(\d+)", text)
    if m:
        ref["za1"] = float(m.group(1))
        ref["zb1"] = float(m.group(2))
        ref["int1"] = float(m.group(3))
    else:
        ref["za1"] = ref["zb1"] = ref["int1"] = None
    return ref


def compute_mine(path):
    """Run the port and tabulate the same quantities the report prints."""
    tr = ot.trace(path)
    f, col, pp, lf = tr.f, tr.col, tr.parpro, tr.lfield
    nj = col.nj
    vo, vi = lf.va[1], lf.va[nj]

    # AberCOM.cpp:3699 computes alpha_o from the aperture ray; AberCOM.cpp:4617
    # derives alpha from the angular-magnification relation.  Do the same rather
    # than reading the (unset) .DAT fields.
    wa_zap = abs(tr._ray_at_plane(f.zap, tr.rays.wa)) if f.nap else 0.0
    alpha_o = (f.alpha_o if f.alpha_o else
               (math.atan(0.5 * f.ap_dia / wa_zap) if wa_zap else 0.0))
    alpha = (f.alpha if f.alpha else
             (alpha_o / abs(pp.mag) * math.sqrt(vo / vi) if pp.mag else 0.0))

    return {
        "intervals": nj - 1,
        "zo": f.zoa * 1e3,
        "zim": f.zcr[1] * 1e3,
        "zi": f.zia * 1e3,
        "za1": tr.region.za[1] * 1e3,
        "zb1": tr.region.zb[1] * 1e3,
        "int1": float(tr.region.interval[1]),
        "zap": f.zap * 1e3,
        "dap": f.ap_dia * 1e3,
        "ai": alpha * 1e3,
        "ao": alpha_o * 1e3,
        "so": f.source_size * 1e6,
        "vi": vi,
        "dv": f.dv,
        "ml1": tr.ai.mlens[1].amlb * tr.ai.mlens[1].ex,
        "ml2": tr.ai.mlens[2].amlb * tr.ai.mlens[2].ex,
        "ang_mag": math.sqrt(vo / vi) / abs(pp.mag),
        "sec1": pp.mag_section[1],
        "sec2": pp.mag_section[2],
        "mag": pp.mag,
        "rot": pp.thi * RAD,
        "b_obj": lf.b[1],
        "v_obj": lf.va[1],
        "b_img": lf.b[nj],
        "v_img": lf.va[nj],
    }


LABEL = {
    "intervals": "TOTAL INTERVALS",
    "zo": "OBJECT PLANE  Zo(mm)",
    "zim": "INTERMED. IMAGE 1  Zim(mm)",
    "zi": "FINAL IMAGE  Zi(mm)",
    "za1": "FIELD REGION 1  za(mm)",
    "zb1": "FIELD REGION 1  zb(mm)",
    "int1": "FIELD REGION 1  intervals",
    "zap": "APERTURE POSITION  Zap(mm)",
    "dap": "APERTURE DIAMETER  Dap(mm)",
    "ai": "APERTURE ANGLE  Ai(mrad)",
    "ao": "APERTURE ANGLE  Ao(mrad)",
    "so": "SOURCE SIZE  So(um)",
    "vi": "BEAM VOLTAGE  V(Volts)",
    "dv": "VOLTAGE RIPPLE  DV(V)",
    "ml1": "MAGNETIC LENS 1  (A.t)",
    "ml2": "MAGNETIC LENS 2  (A.t)",
    "ang_mag": "ANGULAR MAGNIFICATION",
    "sec1": "SECTION 1 MAGNIFICATION",
    "sec2": "SECTION 2 MAGNIFICATION",
    "mag": "MAGNIFICATION",
    "rot": "ROTATION ANGLE (deg)",
    "b_obj": "Bz @ OBJECT PLANE (T)",
    "v_obj": "V @ OBJECT PLANE (V)",
    "b_img": "Bz @ IMAGE PLANE (T)",
    "v_img": "V @ IMAGE PLANE (V)",
}
ORDER = list(LABEL)
INTEGER_KEYS = ("intervals", "int1")


def compare(path, res_path, verbose=True):
    """Return (ok_count, total, rows) for one job."""
    ref = parse_reference(read_res(res_path))
    mine = compute_mine(path)

    rows = []
    ok = 0
    total = 0
    for key in ORDER:
        gv = ref.get(key)
        mv = mine.get(key)
        if gv is None or mv is None:
            continue
        total += 1
        # The original prints 4 decimals, so anything inside half a unit of the
        # last digit is an exact match.
        tol = 5e-5 * max(1.0, abs(gv))
        good = abs(mv - gv) <= tol
        ok += int(good)
        rows.append((key, mv, gv, good))

    if verbose:
        print()
        print("=" * 80)
        print("  Optics.exe (원본 .res)   vs   Python port")
        print("  input : %s" % os.path.basename(path))
        print("  golden: %s" % os.path.basename(res_path))
        print("=" * 80)
        print("%-30s %14s %14s  %s" % ("항목", "내 결과", "원본 .res", "판정"))
        print("-" * 80)
        for key, mv, gv, good in rows:
            verdict = "OK" if good else "<<< DIFF"
            if key in INTEGER_KEYS:
                print("%-30s %14d %14d  %s" % (LABEL[key], int(round(mv)),
                                               int(round(gv)), verdict))
            else:
                print("%-30s %14.4f %14.4f  %s" % (LABEL[key], mv, gv, verdict))
        print("-" * 80)
        print("  일치 %d / %d" % (ok, total))
        print("=" * 80)
    return ok, total, rows


def main(argv):
    if len(argv) >= 3:
        path, res_path = argv[1], argv[2]
    else:
        path, res_path = SAMPLE, EXPECTED
        if not os.path.exists(path):
            print("sample not found: %s" % path)
            return 2
    if not os.path.exists(res_path):
        print("reference not found: %s" % res_path)
        return 2

    ok, total, _ = compare(path, res_path)
    return 0 if ok == total else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
