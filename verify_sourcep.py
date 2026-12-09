#!/usr/bin/env python3
"""Regression check for the SOURCEP Python port.

SOURCEP.py replaces the MEBS ``plot.h`` graphics library with a recorder
that emits one text line per drawing primitive.  A C build of SOURCEP
linked to an equivalent recording stub therefore writes the same log, so
the port can be verified bit-for-bit rather than only by eye.

This script regenerates the log for every bundled example and, when a
reference log is available, compares the two files byte for byte.

Usage
-----
    python3 verify_sourcep.py

Reference logs are looked up in ``expected/plot_<root>.log``.  Examples
with no reference log are reported as SKIP, so the script still works as
a smoke test on a fresh checkout.
"""

import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SOUCEP = os.path.join(HERE, "SOURCEP.py")
EXAMPLES = os.path.join(HERE, "examples")
EXPECTED = os.path.join(HERE, "expected")

ROOTS = ["example1", "example2", "example3"]
# trajectory files are needed when a .ray is present; they are optional


def have(root, ext):
    return os.path.isfile(os.path.join(EXAMPLES, "%s.%s" % (root, ext)))


def main():
    if not os.path.isfile(SOUCEP):
        print("SOURCEP.py not found")
        return 2

    failures = 0
    skipped = 0
    checked = 0

    for root in ROOTS:
        if not (have(root, "dat") and have(root, "pot")):
            print("%-10s SKIP (missing .dat / .pot)" % root)
            skipped += 1
            continue

        work = tempfile.mkdtemp(prefix="sourcep_")
        try:
            for ext in ("dat", "pot", "eqp", "ray"):
                src = os.path.join(EXAMPLES, "%s.%s" % (root, ext))
                if os.path.isfile(src):
                    shutil.copy(src, work)

            log = os.path.join(work, "plot.log")
            proc = subprocess.run(
                [sys.executable, SOUCEP, root, "--log", log,
                 "--no-window"],
                cwd=work, stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if proc.returncode != 0:
                print("%-10s FAIL (exit %d)" % (root, proc.returncode))
                print(proc.stdout.decode("utf-8", "replace").strip()[-800:])
                failures += 1
                continue

            if not os.path.isfile(log):
                print("%-10s FAIL (no plot.log written)" % root)
                failures += 1
                continue

            ref = os.path.join(EXPECTED, "plot_%s.log" % root)
            if not os.path.isfile(ref):
                n = sum(1 for _ in open(log, "rb"))
                print("%-10s SKIP (no reference log; wrote %d lines)" % (root, n))
                skipped += 1
                continue

            with open(log, "rb") as fh:
                got = fh.read()
            with open(ref, "rb") as fh:
                want = fh.read()

            if got == want:
                print("%-10s OK (byte-identical, %d bytes)" % (root, len(got)))
                checked += 1
            else:
                gl = got.split(b"\n")
                wl = want.split(b"\n")
                first = None
                for i in range(min(len(gl), len(wl))):
                    if gl[i] != wl[i]:
                        first = i + 1
                        break
                print("%-10s FAIL (%d vs %d lines, first difference at line %s)"
                      % (root, len(gl), len(wl), first))
                failures += 1
        finally:
            shutil.rmtree(work, ignore_errors=True)

    print()
    if failures:
        print("%d failed, %d verified, %d skipped" % (failures, checked, skipped))
        return 1

    if checked:
        print("all checks passed (%d verified, %d skipped)" % (checked, skipped))
    else:
        print("smoke test passed (%d skipped, no reference logs present)" % skipped)
    return 0


if __name__ == "__main__":
    sys.exit(main())
