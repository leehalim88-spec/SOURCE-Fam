#!/usr/bin/env python3
"""Regression check for the SOURCEM Python port.

SOURCEM draws the finite element mesh; the C original does it through the
MEBS ``plot.h`` library.  SOURCEM.py replaces that library with a recorder
that emits one text line per drawing primitive, and a C build of SOURCEM
linked to an equivalent recording stub writes the same log.  The port can
therefore be verified bit-for-bit instead of only by eye.

SOURCEM reads only ``<root>.dat``, so the check is self-contained: it
copies that one file into a scratch directory, runs the port there, and
compares the drawing log with the reference.

Usage
-----
    python3 verify_sourcem.py

Reference files are looked up in::

    expected/plotm_example<N>.log   the drawing-primitive log

Examples with no reference file are reported as SKIP, so the script still
works as a smoke test on a fresh checkout.

How the references were made
----------------------------
The C reference was compiled with a recording stub::

    g++ -std=c++03 -O2 -w -fpermissive -o sourcem SOURCEM.cpp plot_stub.c
    PLOT_LOG=plotm_example1.log ./sourcem example1 < /dev/null

Each reference log below is that C output, so a match means the Python
port reproduces the reference drawing exactly, numeric formatting and all.
"""

import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCEM = os.path.join(HERE, "SOURCEM.py")
EXAMPLES = os.path.join(HERE, "examples")
EXPECTED = os.path.join(HERE, "expected")

ROOTS = ["example1", "example2", "example3"]

# SOURCEM opens the mesh data file and nothing else.
NEEDED = ("dat",)


def have(root, ext):
    return os.path.isfile(os.path.join(EXAMPLES, "%s.%s" % (root, ext)))


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def report(got, want, what):
    """Compare two files; return True when they are identical."""
    if got == want:
        print("  %-14s OK (byte-identical, %d bytes)" % (what, len(got)))
        return True

    gl = got.split(b"\n")
    wl = want.split(b"\n")
    first = None
    for i in range(min(len(gl), len(wl))):
        if gl[i] != wl[i]:
            first = i + 1
            break
    print("  %-14s FAIL (%d vs %d lines, first difference at line %s)"
          % (what, len(gl), len(wl), first))
    if first is not None:
        print("      got:  %r" % gl[first - 1][:110])
        print("      want: %r" % wl[first - 1][:110])
    return False


def check(root):
    """Run one example; return (failures, verified, skipped)."""
    missing = [e for e in NEEDED if not have(root, e)]
    if missing:
        print("%-10s SKIP (need %s)"
              % (root, ", ".join("%s.%s" % (root, e) for e in missing)))
        return 0, 0, 1

    log_ref = os.path.join(EXPECTED, "plotm_%s.log" % root)
    if not os.path.isfile(log_ref):
        print("%-10s SKIP (no reference log)" % root)
        return 0, 0, 1

    work = tempfile.mkdtemp(prefix="sourcem_")
    try:
        for ext in NEEDED:
            shutil.copy(os.path.join(EXAMPLES, "%s.%s" % (root, ext)), work)

        log = os.path.join(work, "plot.log")
        env = dict(os.environ)
        env.pop("DISPLAY", None)
        env["PLOT_LOG"] = log
        proc = subprocess.run(
            [sys.executable, SOURCEM, root],
            cwd=work, stdin=subprocess.DEVNULL, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode != 0:
            print("%-10s FAIL (exit %d)" % (root, proc.returncode))
            print(proc.stdout.decode("utf-8", "replace").strip()[-900:])
            return 1, 0, 0

        print("%-10s" % root)

        if not os.path.isfile(log):
            print("  %-14s FAIL (no plot.log written)" % "drawing")
            return 1, 0, 0

        if report(read_bytes(log), read_bytes(log_ref), "drawing"):
            return 0, 1, 0
        return 1, 0, 0
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    if not os.path.isfile(SOURCEM):
        print("SOURCEM.py not found")
        return 2

    failures = verified = skipped = 0
    for root in ROOTS:
        f, v, s = check(root)
        failures += f
        verified += v
        skipped += s

    print()
    if failures:
        print("%d failed, %d verified, %d skipped"
              % (failures, verified, skipped))
        return 1

    if verified:
        print("all checks passed (%d verified, %d skipped)"
              % (verified, skipped))
    else:
        print("smoke test passed (%d skipped, no reference files present)"
              % skipped)
    return 0


if __name__ == "__main__":
    sys.exit(main())
