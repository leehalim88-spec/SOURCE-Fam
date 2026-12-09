#!/usr/bin/env python3
"""Regression check for SOURCEA.py against the original MEBS SOURCEA (C++).

For each root name in ``examples/`` this runs SOURCEA.py and compares the
generated ``<root>.opt`` with the reference output in ``expected/``.

The ``.par`` and ``.pot`` files that SOURCEA reads are produced by SOURCEV,
so they are not stored here. Generate them once with SOURCEV (or the Python
port of it) and drop them next to the matching ``.dat``/``.con`` before
running this script:

    python3 verify_examples.py examples/example1

Usage:
    python3 verify_examples.py                 # check all .dat files found
    python3 verify_examples.py examples/example1.dat
"""

import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def check(dat_path):
    root = os.path.splitext(os.path.basename(dat_path))[0]
    src_dir = os.path.dirname(os.path.abspath(dat_path))
    expected = os.path.join(HERE, "expected", root + ".opt")

    if not os.path.exists(expected):
        print("%-12s SKIP  (no expected/%s.opt)" % (root, root))
        return True

    missing = [e for e in ("par", "pot") if
               not os.path.exists(os.path.join(src_dir, "%s.%s" % (root, e)))]
    if missing:
        print("%-12s SKIP  (need %s from SOURCEV)"
              % (root, ", ".join("%s.%s" % (root, e) for e in missing)))
        return True

    work = tempfile.mkdtemp(prefix="sourcea_")
    try:
        for ext in ("dat", "con", "par", "pot"):
            src = os.path.join(src_dir, "%s.%s" % (root, ext))
            if os.path.exists(src):
                shutil.copy(src, work)

        proc = subprocess.run(
            [sys.executable, os.path.join(HERE, "SOURCEA.py"), root],
            cwd=work, stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

        produced = os.path.join(work, root + ".opt")
        if proc.returncode != 0 or not os.path.exists(produced):
            print("%-12s FAIL  (exit %d)" % (root, proc.returncode))
            print(proc.stdout.decode("utf-8", "replace")[-800:])
            return False

        with open(produced, "rb") as f:
            got = f.read()
        with open(expected, "rb") as f:
            want = f.read()

        if got == want:
            print("%-12s OK    (byte-identical to reference)" % root)
            return True

        print("%-12s FAIL  (output differs from reference)" % root)
        a = got.decode("utf-8", "replace").splitlines()
        b = want.decode("utf-8", "replace").splitlines()
        for i in range(max(len(a), len(b))):
            ga = a[i] if i < len(a) else "<missing>"
            wa = b[i] if i < len(b) else "<missing>"
            if ga != wa:
                print("  line %d\n    got : %s\n    want: %s" % (i + 1, ga, wa))
                break
        return False
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv):
    if len(argv) > 1:
        targets = argv[1:]
    else:
        d = os.path.join(HERE, "examples")
        targets = sorted(os.path.join(d, f) for f in os.listdir(d)
                         if f.endswith(".dat"))

    ok = all([check(t) for t in targets])
    print("\n%s" % ("all checks passed" if ok else "SOME CHECKS FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
