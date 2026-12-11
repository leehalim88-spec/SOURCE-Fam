#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_tests.py -- regression tests for the OPTICS FEM Python port.

Test set
--------
[1] manual_mlensp1   OPTICS/samples/manual_mlensp1/mlensp1.dat
    Both the input and the expected B(z) table are printed in the OPTICS GUI
    User Manual (Table 1(a) and Table 2(a), pages 30-31), so this is a genuine
    numerical oracle for the C++ code -- 40 axial points, no Windows needed.

[2] cal_cl1_ol2      OPTICS/samples/cal_cl1_ol2/CL1.dat and OL2.dat
    The user's real column file.  Both are "Lens Circuit" (manual Table 6)
    meshes solved with the axisymmetric vector potential A_phi.  No C++
    reference output exists for them yet, so these are structural and
    physical sanity checks (classification, boundary conditions, excitation).

Usage
    python3 OPTICS/python/run_tests.py            # everything
    python3 OPTICS/python/run_tests.py -k mlens   # only matching groups
    python3 OPTICS/python/run_tests.py --skip-column   # fast subset
"""

from __future__ import annotations

import argparse
import math
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import optics_fem as of  # noqa: E402

REPO = os.path.dirname(os.path.dirname(HERE))
MANUAL = os.path.join(REPO, "OPTICS", "manual", "OPTICS_GUI_manual.txt")
SAMPLE_MANUAL = os.path.join(REPO, "OPTICS", "samples", "manual_mlensp1", "mlensp1.dat")
SAMPLE_COLUMN = os.path.join(REPO, "OPTICS", "samples", "cal_cl1_ol2")
SAMPLE_RTF = os.path.join(REPO, "OPTICS", "samples", "cal_cl1_ol2_rtf",
                          "Cal(CL1,OL2).DAT")
EXPECTED_RES = os.path.join(REPO, "OPTICS", "expected", "cal_cl1_ol2_rtf.res")

#  second golden case -- same column, different image plane (Zi = 5.09 mm)
SAMPLE_RTF2 = os.path.join(REPO, "OPTICS", "samples", "cal_cl1_ol2_case2",
                           "Cal(CL1,OL2).DAT")
EXPECTED_RES2 = os.path.join(REPO, "OPTICS", "expected", "cal_cl1_ol2_case2.res")

failures: list[str] = []


def check(name, cond, detail=""):
    if cond:
        print("  PASS  %s" % name)
    else:
        print("  FAIL  %s   %s" % (name, detail))
        failures.append(name)


def read_axb(path):
    """Parse an .axb into [(z_mm, value), ...] (data rows only)."""
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = re.match(r"\s*(-?\d+\.\d+)\s+(-?[\d.]+e[+-]\d+)\s*$", line)
            if m:
                rows.append((float(m.group(1)), float(m.group(2))))
    return rows


def manual_table2a():
    """Extract Table 2(a) -- the published mlensp1.axb -- from the manual text."""
    text = open(MANUAL, encoding="utf-8", errors="replace").read()
    end = text.index("Table 2(a). Axial flux density distribution")
    start = text[:end].rindex("Axial magnetic field distribution by FEM")
    return [(float(a), float(b))
            for a, b in re.findall(r"(-?\d+\.\d+)\s+(-?[\d.]+e[+-]\d+)",
                                   text[start:end])]


# --------------------------------------------------------------------------
# [1] oracle case
# --------------------------------------------------------------------------
def test_manual_mlensp1(tmp):
    print("\n[1] manual_mlensp1 -- oracle = manual Table 2(a)")

    mesh = of.set_fem_mesh(SAMPLE_MANUAL)
    check("classified as Lens Polepiece", mesh.inc == "Lens Polepiece", mesh.inc)
    check("section count == 2", mesh.section == 2, str(mesh.section))
    check("mesh is 21 x 40 (i1 x j1)", (mesh.i1, mesh.j1) == (21, 40),
          "%dx%d" % (mesh.i1, mesh.j1))
    check("asymmetric (NSYM = 0)", mesh.symmetry == 0, str(mesh.symmetry))
    check("2 polepiece regions", mesh.n_pl == 2, str(mesh.n_pl))
    nx, ny = len(mesh.ja), len(mesh.ia)
    check("6 z-mesh lines / 5 r-mesh lines",
          (nx, ny) == (7, 6), "%d/%d" % (nx, ny))

    # mesh.za is only built once the field is computed, so use the node table
    # directly here (i = i1 is the axis column).
    z_axis = [mesh.z[(j - 1) * mesh.i1 + mesh.i1] * 1e3 for j in range(1, mesh.j1 + 1)]
    check("axis z spans -35 .. 25 mm",
          abs(z_axis[0] + 35.0) < 1e-9 and abs(z_axis[-1] - 25.0) < 1e-9,
          "%.4f .. %.4f" % (z_axis[0], z_axis[-1]))

    _, res, axb, pot = of.run_field_file(SAMPLE_MANUAL, outdir=tmp, verbose=False)

    got = read_axb(axb)
    ref = manual_table2a()

    check("40 axial rows emitted", len(got) == 40, str(len(got)))
    check("row count matches manual", len(got) == len(ref),
          "%d vs %d" % (len(got), len(ref)))
    check("z abscissae match manual",
          all(abs(zr - zg) < 5e-7 for (zr, _), (zg, _) in zip(ref, got)), "")

    worst, worst_z, nbad = -1.0, None, 0
    for (zr, br), (zg, bg) in zip(ref, got):
        rel = abs(br - bg) / (abs(br) if br else 1.0)
        if rel > worst:
            worst, worst_z = rel, zr
        if rel > 1e-6:
            nbad += 1

    check("all 40 B(z) points match manual to 1e-6 relative", nbad == 0,
          "%d rows differ" % nbad)
    print("        worst relative difference: %.3e  (z = %s mm)" % (worst, worst_z))

    check("lens excitation = 500.00 Ampturns",
          abs(res["mlens_ex"] - 500.0) < 0.005, "%.4f" % res["mlens_ex"])
    peak = max(abs(v) for _, v in got)
    check("peak |B| ~ 5.22e-2 T", 5.0e-2 < peak < 5.4e-2, "%.4e" % peak)
    check("ICCG converged below 1e-9", res["eps"] < 1e-9, "%.3e" % res["eps"])
    check(".pot written (pot_output = 1)", os.path.exists(pot) and os.path.getsize(pot) > 0)


# --------------------------------------------------------------------------
# [2] user's real column
# --------------------------------------------------------------------------
def test_column_meshes(tmp):
    print("\n[2] cal_cl1_ol2 -- user column (Lens Circuit, vector potential)")

    cases = [
        # name, i1, j1, polepiece regions, coil regions
        ("OL2", 106, 124, 6, 1),
        ("CL1", 162, 737, 10, 1),
    ]
    for name, ni, nj, n_pl, n_coil in cases:
        path = os.path.join(SAMPLE_COLUMN, name + ".dat")
        print("  -- %s.dat" % name)
        mesh = of.set_fem_mesh(path)
        check("%s classified as Lens Circuit" % name,
              mesh.inc == "Lens Circuit", mesh.inc)
        check("%s section count == 2" % name, mesh.section == 2, str(mesh.section))
        check("%s %d polepiece rows" % (name, n_pl), mesh.n_pl == n_pl,
              str(mesh.n_pl))
        check("%s %d coil rows" % (name, n_coil), mesh.n_coil == n_coil,
              str(mesh.n_coil))
        check("%s mesh is %d x %d" % (name, ni, nj),
              (mesh.i1, mesh.j1) == (ni, nj), "%dx%d" % (mesh.i1, mesh.j1))
        check("%s asymmetric (NSYM = 0)" % name, mesh.symmetry == 0,
              str(mesh.symmetry))
        check("%s relative permeability = 1000" % name,
              all(abs(c.par - 1000.0) < 1e-9 for c in mesh.lens_pl[1:]), "")

        _, res, axb, pot = of.run_field_file(path, outdir=tmp, verbose=False)
        got = read_axb(axb)
        vals = [v for _, v in got]

        check("%s emits j1 = %d axial rows" % (name, nj), len(got) == nj,
              str(len(got)))
        check("%s all B values finite" % name,
              all(math.isfinite(v) for v in vals), "non-finite value found")
        check("%s B = 0 on both z boundaries" % name,
              got[0][1] == 0.0 and got[-1][1] == 0.0,
              "%.3e / %.3e" % (got[0][1], got[-1][1]))
        check("%s interior field non-zero" % name,
              max(abs(v) for v in vals) > 0.0, "all zero")
        check("%s ICCG converged" % name, res["eps"] < 1e-9,
              "%.3e" % res["eps"])

        print("        Ampturns = %.2f   peak |B| = %.4e T   ICCG cycles = %d"
              % (res["mlens_ex"], max(abs(v) for v in vals), res["niter"]))


# --------------------------------------------------------------------------
# [3] low-level helpers
# --------------------------------------------------------------------------
def test_helpers(_tmp):
    print("\n[3] low-level helpers (AberIO.cpp counterparts)")

    check("tabs split like spaces",
          of.set_substrings("a\t\tb  c") == ["a", "b", "c"],
          str(of.set_substrings("a\t\tb  c")))
    check("leading spaces ignored",
          of.set_substrings("   1   2") == ["1", "2"],
          str(of.set_substrings("   1   2")))
    check("Check_Valid_Data accepts 1.0e-3", of.check_valid_data("1.0e-3"))
    check("Check_Valid_Data accepts 1.0E-3", of.check_valid_data("1.0E-3"))
    check("Check_Valid_Data accepts -250.", of.check_valid_data("-250."))
    check("Check_Valid_Data accepts 1000", of.check_valid_data("1000"))
    check("Check_Valid_Data rejects empty", not of.check_valid_data(""))
    check("Check_Valid_Data rejects 1,5", not of.check_valid_data("1,5"))
    check("Check_Valid_Data rejects V2", not of.check_valid_data("V2"))
    check("Check_Valid_Data rejects 1.2.3", not of.check_valid_data("1.2.3"))


# --------------------------------------------------------------------------
# [4] golden .res from the original Optics.exe
# --------------------------------------------------------------------------
def test_res_parity(_tmp):
    """Compare the port against the .res Optics.exe wrote for the same input.

    ``Cal(CL1,OL2).DAT`` in samples/cal_cl1_ol2_rtf is a WordPad RTF document,
    exactly like the file the user fed to the original.  The report it produced
    is kept as expected/cal_cl1_ol2_rtf.res, so every number in it is a value
    the C++ code can be checked against.
    """
    print("\n[4] res_parity -- golden .res written by Optics.exe")

    import verify_res

    ok, total, rows = verify_res.compare(SAMPLE_RTF, EXPECTED_RES, verbose=False)

    check("reference .res parsed (%d quantities)" % total, total >= 20, str(total))
    bad = [k for k, _, _, good in rows if not good]
    detail = ""
    if bad:
        detail = "; ".join(
            "%s: mine=%.4f res=%.4f" % (k, m, g)
            for k, m, g, good in rows if not good)
    check("all first-order quantities match the original .res", not bad, detail)

    by_key = {k: (m, g) for k, m, g, _ in rows}
    # A couple of highlighted values keep the failure message readable.
    for key, label in (("ml1", "ML1 excitation"), ("ml2", "ML2 excitation"),
                       ("mag", "magnification"), ("rot", "rotation angle")):
        if key in by_key:
            mine, gold = by_key[key]
            print("        %-16s mine = %10.4f   res = %10.4f" % (label, mine, gold))

    print("        matched %d / %d" % (ok, total))


# --------------------------------------------------------------------------

def test_aberrations(_tmp):
    """optics_aberr against the golden .res (UpTo3rdOrderClick)."""
    print("\n[5] aberrations -- 3rd-order + chromatic + beam spot")
    import optics_aberr
    import optics_trace

    tr = optics_trace.trace(SAMPLE_RTF)
    ab = optics_aberr.analyse(tr)
    s = ab.summary()

    golden = [
        ("Cs",            0.449884e+00, s["Cs"],            5e-6),
        ("Cc",           -0.0403681e+00, s["Cc"],           5e-6),
        ("Dg  (mm)",      0.013623,     s["Dg"],            5e-7),
        ("Ds  (um)",      0.001444,     s["Ds"],            5e-7),
        ("Dc  (um)",      0.002063,     s["Dc"],            5e-7),
        ("Dd  (um)",      0.006038,     s["Dd"],            5e-7),
        ("D   (mm)",      0.015113,     s["D"],             5e-7),
        ("SPHERICAL um",  0.00144,      s["spherical_um"],  5e-6),
        ("COMA      um",  0.0,          s["coma_um"],       5e-6),
        ("FIELD CURV um", 0.0,          s["field_curv_um"], 5e-6),
        ("ASTIG     um",  0.0,          s["astig_um"],      5e-6),
        ("DISTORT   um",  0.0,          s["distortion_um"], 5e-6),
        ("CHROMATIC um",  0.00413,      s["chromatic_um"],  5e-6),
        ("BLUR before",   0.00437,      s["blur_before_n"], 5e-6),
        ("BLUR after",    0.00437,      s["blur_after_n"],  5e-6),
    ]
    for label, want, got, tol in golden:
        check("%-13s %12.6f (res %12.6f)" % (label, got, want),
              abs(got - want) <= tol, "%r" % (got,))

    check("pure magnetic column -> ray set A only", ab.present[1], "A")



def test_res_writer(_tmp):
    """optics_res 재현 정확도 -- 원본 Optics.exe .res 와 비교. [6]"""
    print("\n[6] res report -- optics_res vs expected/cal_cl1_ol2_rtf.res")
    import optics_res
    import optics_trace

    tr = optics_trace.trace(SAMPLE_RTF)
    mine = optics_res.format_res(tr)
    a = mine.split("\r\n")
    with open(EXPECTED_RES, "rb") as fp:
        b = fp.read().decode("latin-1").split("\r\n")

    check("줄 수 일치 (%d줄)" % len(b), len(a) == len(b),
          "mine=%d ref=%d" % (len(a), len(b)))

    # 개별 렌즈 블록(원본 소스 미포함 구간)만 제외하고 전 구간 비교
    lo, hi = 107, 182                      # 0-based
    bad = [i for i in range(min(len(a), len(b)))
           if a[i] != b[i] and not (lo <= i <= hi)]
    check("개별 렌즈 블록 외 구간 완전 일치 (%d줄)" % (len(b) - (hi - lo + 1)),
          not bad, "불일치 %d줄: %s" % (len(bad), bad[:5]))

    # 핵심 수치가 리포트에 그대로 찍혔는지
    joined = mine
    for label, token in [
            ("Cs (구면수차 계수)", "4.49884e-01"),
            ("Cc (색수차 계수)", "-4.03681e-02"),
            ("D  (빔 스폿)", "0.015113"),
            ("BLUR", "0.00437"),
            ("Zi", "6.2900"),
            ("V", "10000.0000")]:
        check("%-18s %s" % (label, token), token in joined, "")

    # CRLF / latin-1 확인
    check("CRLF 줄바꿈", "\r\n" in mine and "\n\n" not in mine.replace("\r\n", ""), "")


def test_res_writer_case2(_tmp):
    """두 번째 골든 케이스(Zi=5.09 mm) 재현. [7]"""
    print("\n[7] res report -- optics_res vs expected/cal_cl1_ol2_case2.res")
    import optics_res
    import optics_trace

    tr = optics_trace.trace(SAMPLE_RTF2)

    # 추적 자체가 골든과 같은 값을 내는지 (excitation / rotation)
    # .res 에 찍히는 excitation 은 파일 값 x 상대강도(amlb)
    exc = [tr.ai.mlens[i].amlb * tr.ai.mlens[i].ex
           for i in range(1, tr.col.nleb + 1)]
    rot = tr.parpro.thi / (math.atan(1.0) / 45.0)
    check("ML1 excitation = 1041.3172", abs(exc[0] - 1041.3172) < 5e-4, "%.4f" % exc[0])
    check("ML2 excitation = 564.9795", abs(exc[1] - 564.9795) < 5e-4, "%.4f" % exc[1])
    check("회전각 = 165.9279 deg", abs(rot - 165.9279) < 5e-4, "%.4f" % rot)

    mine = optics_res.format_res(tr)
    a = mine.split("\r\n")
    with open(EXPECTED_RES2, "rb") as fp:
        b = fp.read().decode("latin-1").split("\r\n")

    check("줄 수 일치 (%d줄)" % len(b), len(a) == len(b),
          "mine=%d ref=%d" % (len(a), len(b)))

    lo, hi = 107, 182                      # 0-based: 개별 렌즈 블록
    bad = [i for i in range(min(len(a), len(b)))
           if a[i] != b[i] and not (lo <= i <= hi)]
    check("개별 렌즈 블록 외 구간 완전 일치 (%d줄)" % (len(b) - (hi - lo + 1)),
          not bad, "불일치 %d줄: %s" % (len(bad), bad[:5]))

    for label, token in [
            ("Zim", "-224.0800"),
            ("Zi", "5.0900"),
            ("Ai", "1.6086"),
            ("L1 exc", "1041.3172"),
            ("L2 exc", "564.9795"),
            ("ANG.MAG", "358.6409"),
            ("ROT", "165.9279")]:
        check("%-10s %s" % (label, token), token in mine, "")

    check("CRLF 줄바꿈", "\r\n" in mine and "\n\n" not in mine.replace("\r\n", ""), "")


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("-k", "--only", default=None,
                    help="only run groups whose key contains this substring")
    ap.add_argument("--skip-column", action="store_true",
                    help="skip the slow CL1/OL2 cases")
    args = ap.parse_args(argv)

    print("backend: numba=%s" % getattr(of, "HAVE_NUMBA", False))

    groups = [
        ("mlensp1", test_manual_mlensp1),
        ("column", test_column_meshes),
        ("helpers", test_helpers),
        ("res", test_res_parity),
        ("aberr", test_aberrations),
        ("resrep", test_res_writer),
        ("resrep2", test_res_writer_case2),
    ]

    with tempfile.TemporaryDirectory() as tmp:
        for key, fn in groups:
            if args.only and args.only not in key:
                continue
            if args.skip_column and key == "column":
                print("\n[2] cal_cl1_ol2 -- skipped (--skip-column)")
                continue
            fn(tmp)

    print()
    if failures:
        print("RESULT: %d check(s) FAILED" % len(failures))
        for f in failures:
            print("  - %s" % f)
        return 1
    print("RESULT: all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
