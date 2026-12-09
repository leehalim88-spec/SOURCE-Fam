#!/usr/bin/env python3
"""Regression check for the SOURCEB Python port.

SOURCEB.py replaces the MEBS ``plot.h`` graphics library with a recorder
that emits one text line per drawing primitive.  A C build of SOURCEB
linked to an equivalent recording stub therefore writes the same log, so
the port can be verified bit-for-bit rather than only by eye.

The brightness table (``.bri``) is checked the same way: it is pure
calculation, so it must be byte-identical too.

Usage
-----
    python3 verify_sourceb.py

Reference files are looked up in::

    expected/example<N>.bri         the brightness table
    expected/plotb_example<N>.log   the drawing-primitive log

Examples with no reference file are reported as SKIP, so the script still
works as a smoke test on a fresh checkout.
"""

import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCEB = os.path.join(HERE, "SOURCEB.py")
EXAMPLES = os.path.join(HERE, "examples")
EXPECTED = os.path.join(HERE, "expected")

ROOTS = ["example1", "example2", "example3"]

# SOURCEB reads .dat, .par and .opt; the .opt is the golden output that
# verify_examples.py checks against SOURCEA.
NEEDED = ("dat", "par")
OPTIONAL = ("opt",)


def have(root, ext):
    return os.path.isfile(os.path.join(EXAMPLES, "%s.%s" % (root, ext)))


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def report(label, got, want, root, what):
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
        print("%-10s SKIP (need %s from SOURCEV)"
              % (root, ", ".join("%s.%s" % (root, e) for e in missing)))
        return 0, 0, 1

    bri_ref = os.path.join(EXPECTED, "%s.bri" % root)
    log_ref = os.path.join(EXPECTED, "plotb_%s.log" % root)
    if not os.path.isfile(bri_ref) and not os.path.isfile(log_ref):
        print("%-10s SKIP (no reference files)" % root)
        return 0, 0, 1

    work = tempfile.mkdtemp(prefix="sourceb_")
    try:
        for ext in NEEDED + OPTIONAL:
            src = os.path.join(EXAMPLES, "%s.%s" % (root, ext))
            if os.path.isfile(src):
                shutil.copy(src, work)
        # the .opt lives in expected/ when the examples folder has none
        if not os.path.isfile(os.path.join(work, root + ".opt")):
            src = os.path.join(EXPECTED, "%s.opt" % root)
            if os.path.isfile(src):
                shutil.copy(src, work)

        log = os.path.join(work, "plot.log")
        env = dict(os.environ)
        env.pop("DISPLAY", None)
        proc = subprocess.run(
            [sys.executable, SOURCEB, root, "--log", log, "--no-window"],
            cwd=work, stdin=subprocess.DEVNULL, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode != 0:
            print("%-10s FAIL (exit %d)" % (root, proc.returncode))
            print(proc.stdout.decode("utf-8", "replace").strip()[-900:])
            return 1, 0, 0

        failures = 0
        verified = 0
        skipped = 0
        print("%-10s" % root)

        if os.path.isfile(bri_ref):
            made = os.path.join(work, root + ".bri")
            if not os.path.isfile(made):
                print("  %-14s FAIL (no .bri written)" % "brightness")
                failures += 1
            elif report(root, read_bytes(made), read_bytes(bri_ref), root,
                        "brightness"):
                verified += 1
            else:
                failures += 1
        else:
            print("  %-14s SKIP (no expected/%s.bri)" % ("brightness", root))
            skipped += 1

        if os.path.isfile(log_ref):
            if not os.path.isfile(log):
                print("  %-14s FAIL (no plot.log written)" % "drawing")
                failures += 1
            elif report(root, read_bytes(log), read_bytes(log_ref), root,
                        "drawing"):
                verified += 1
            else:
                failures += 1
        else:
            n = sum(1 for _ in open(log, "rb")) if os.path.isfile(log) else 0
            print("  %-14s SKIP (no reference log; wrote %d lines)"
                  % ("drawing", n))
            skipped += 1

        return failures, verified, skipped
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    if not os.path.isfile(SOURCEB):
        print("SOURCEB.py not found")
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
