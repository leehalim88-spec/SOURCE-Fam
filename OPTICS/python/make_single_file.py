#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_single_file.py -- build OPTICS.py, the single-file distribution.

The port lives in seven modules (optics_fem, optics_com, optics_trace,
optics_aberr, optics_res, optics_layout, optics_gui).  Copying seven files
onto a Windows desktop is awkward, so this script concatenates them into one
self-contained script in dependency order, rewriting only the things that
existed because they used to be separate modules:

  * sibling imports (`from optics_fem import ...`, `import optics_trace`) --
    the names are already in the same namespace, so the lines are dropped
    (a ``pass`` is left behind when the line was the only body of a block)
  * module-qualified calls (`optics_fem.run(` -> `run(`)
  * the two unrelated `Aux` classes -- the tracer one becomes `TracerAux`
  * the three `main()` functions -> `main_res` / `main_layout` / `main_gui`
  * `__all__` lists and the three `if __name__ == "__main__"` blocks
  * the GUI section is wrapped in `if _QT_AVAILABLE:` so the console modes
    (--res / --png / --selftest) still work on a machine without PyQt6

All rewriting happens on *code only*: string literals and comments are left
untouched, so messages such as "optics_res.py is missing" stay readable.

Run it from anywhere:

    python3 OPTICS/python/make_single_file.py

It writes OPTICS/python/OPTICS.py and refuses to write anything that does not
parse.
"""

from __future__ import annotations

import ast
import bisect
import io
import os
import re
import sys
import tokenize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "OPTICS.py")

# dependency order: every module only refers to the ones before it
MODULES = [
    "optics_fem",
    "optics_com",
    "optics_trace",
    "optics_aberr",
    "optics_res",
    "optics_layout",
    "optics_gui",
    "optics_meshedit",
    "optics_coledit",
    "optics_studio",
]

SIBLING = r"optics_(?:fem|com|trace|aberr|res|layout|gui|meshedit|coledit|studio)"

MAIN_RENAME = {
    "optics_res": "main_res",
    "optics_layout": "main_layout",
    "optics_gui": "main_gui",
    "optics_meshedit": "main_meshedit",
    "optics_coledit": "main_coledit",
    "optics_studio": "main_studio",
}

# optics_meshedit.py and optics_studio.py each open their own
# ``try: from PyQt6 ... except:`` guard and set ``_QT_AVAILABLE``.  The merged
# file already has that flag from optics_gui, so the later modules get their own
# private names instead of silently overwriting one another.
MESHEDIT_QT_FLAG = ("_QT_AVAILABLE_EDIT", "_QT_IMPORT_ERROR_EDIT")
STUDIO_QT_FLAG = ("_QT_AVAILABLE_STUDIO", "_QT_IMPORT_ERROR_STUDIO")
COLEDIT_QT_FLAG = ("_QT_AVAILABLE_COLEDIT", "_QT_IMPORT_ERROR_COLEDIT")

# the guarded engine import in optics_gui.py; in the merged file the engine is
# this very module, so the guard turns into plain markers.
GUI_GUARD = '''ENGINE_IMPORT_ERROR = None
try:
    import optics_com
    import optics_fem
    import optics_trace
    import optics_aberr
    import optics_layout
    import optics_res
except Exception:                                   # pragma: no cover
    ENGINE_IMPORT_ERROR = traceback.format_exc()
    optics_fem = optics_com = optics_trace = None
    optics_aberr = optics_layout = optics_res = None
'''

GUI_GUARD_REPLACEMENT = '''# Single-file build: the engine code is part of this module already, so there
# is nothing left to import and nothing that can be missing.  The names below
# stay defined because the GUI tests them with ``is None`` before use.
ENGINE_IMPORT_ERROR = None


class _MergedEngine(object):
    """Stands in for an engine module that is merged into this file."""

    def __getattr__(self, name):
        raise AttributeError(
            "internal error: %r reached the merged module stub - the "
            "single-file builder missed a rewrite" % name)


_ENGINE = _MergedEngine()
optics_fem = optics_com = optics_trace = _ENGINE
optics_aberr = optics_layout = optics_res = _ENGINE
'''

BANNER = '''# -*- coding: utf-8 -*-
"""
MEBS OPTICS GUI v2 -- Python port, SINGLE FILE EDITION.

One self-contained script: run it and the window opens.  Nothing else has to
be installed except PyQt6 (and numpy for the field solver).

    python OPTICS.py                 start the GUI
    python OPTICS.py column.DAT      start the GUI and load a file
    python OPTICS.py --res DAT OUT   write the .res report, no GUI
    python OPTICS.py --png DAT OUT   write the column diagram, no GUI
    python OPTICS.py --selftest      run the built-in checks, no GUI

Inside is a line-by-line port of the 2005 C++Builder 6 program (`Optics.exe`),
in the same order as the original sources:

    [1] optics_fem      FieldFEM.cpp, AberIO.cpp helpers, ChildWin.cpp
    [2] optics_com      AberIO.cpp keywords, MagLens.cpp, EleLens.cpp
    [3] optics_trace    AberCOM.cpp (paraxial rays, focusing, autofocus)
    [4] optics_aberr    AberCOM.cpp 3rd-order + chromatic aberration terms
    [5] optics_res      AberIO.cpp Write_Out_* report writer
    [6] optics_layout   column cross-section drawing
    [7] optics_gui      the PyQt6 window

The C++ indexes arrays from 1, so the Python lists here also carry a dummy
slot 0 and the index arithmetic transfers verbatim.
"""

from __future__ import annotations

import cmath
import math
import os
import re
import sys
import traceback

'''

TAIL = '''

# ==========================================================================
# built-in check (no GUI, no sample files required)
# ==========================================================================
def _selftest():
    """Report what is installed and, when the golden samples sit next to this
    script, recompute them and compare the numbers."""
    print("MEBS OPTICS GUI v2 - single file self test")
    print("  script : %s" % os.path.abspath(__file__))
    print("  python : %s" % sys.version.split()[0])
    print()

    ok = True

    # --- numpy (only the FEM field solver needs it) -----------------------
    try:
        _ensure_numpy()
        import numpy
        print("  numpy  : %s   OK" % numpy.__version__)
    except Exception as exc:
        print("  numpy  : MISSING  (%s)" % exc)
        print("           field computation needs it:  pip install numpy")
        ok = False

    # --- PyQt6 (only the window needs it) --------------------------------
    if _QT_AVAILABLE:
        print("  PyQt6  : OK")
    else:
        print("  PyQt6  : MISSING  (%s)" % _QT_IMPORT_ERROR)
        print("           the window needs it:  pip install PyQt6")
        print("           --res / --png / --selftest work without it")

    print()

    # --- recompute a golden case when the samples are present -------------
    here = os.path.dirname(os.path.abspath(__file__))
    roots = [here,
             os.path.join(here, ".."),          # OPTICS/python -> OPTICS
             os.path.join(here, "samples"),     # samples/ next to the script
             os.getcwd()]
    cases = [
        ("case 1 (Zi = 6.29 mm)",
         ["samples/cal_cl1_ol2_rtf/Cal(CL1,OL2).DAT",
          "sample/Cal(CL1,OL2).DAT"],
         [("MAGNETIC LENS 1", 409.8972), ("MAGNETIC LENS 2", 559.0890),
          ("MAGNIFICATION", 0.0149), ("ROTATION ANGLE", 98.5787)]),
        ("case 2 (Zi = 5.09 mm)",
         ["samples/cal_cl1_ol2_case2/Cal(CL1,OL2).DAT",
          "sample_case2/Cal(CL1,OL2).DAT"],
         [("MAGNETIC LENS 1", 1041.3172), ("MAGNETIC LENS 2", 564.9795),
          ("MAGNIFICATION", 0.0028), ("ROTATION ANGLE", 165.9279)]),
    ]

    def find_dat(relatives):
        for rel in relatives:
            for root in roots:
                cand = os.path.normpath(os.path.join(root, rel))
                if os.path.isfile(cand):
                    return cand
        return None

    ran = False
    for label, relatives, expect in cases:
        dat = find_dat(relatives)
        if dat is None:
            continue
        ran = True
        print("  %s" % label)
        print("    %s/" % os.path.basename(os.path.dirname(dat)))
        try:
            tr = trace(dat)
        except Exception as exc:
            print("    FAIL  trace failed: %s" % exc)
            ok = False
            continue
        got = [
            ("MAGNETIC LENS 1", tr.ai.mlens[1].amlb * tr.ai.mlens[1].ex),
            ("MAGNETIC LENS 2", tr.ai.mlens[2].amlb * tr.ai.mlens[2].ex),
            ("MAGNIFICATION", tr.parpro.mag.real),
            ("ROTATION ANGLE", tr.parpro.thi / (math.atan(1.0) / 45.0)),
        ]
        for (name, want), (_, mine) in zip(expect, got):
            good = abs(mine - want) <= max(5e-4, abs(want) * 5e-5)
            print("    %s %-16s %13.4f   %s"
                  % ("PASS" if good else "FAIL", name, mine,
                     "OK" if good else "(expected %.4f)" % want))
            if not good:
                ok = False
        print()

    if not ran:
        print("  (golden samples not found next to this script - skipped)")
        print("  looks for: samples/cal_cl1_ol2_rtf/  and  samples/cal_cl1_ol2_case2/")
        print()

    print("RESULT: %s" % ("all checks passed" if ok else "some checks FAILED"))
    return 0 if ok else 1


# ==========================================================================
# entry point
# ==========================================================================
def main(argv=None):
    """Single entry point for the merged script.

    No arguments (or a ``.DAT`` path) starts the unified window: the
    calculation tab and the mesh editor tab, exactly like ``optics_studio.py``
    does when the modules are separate.  The other switches exist so the
    calculation can be driven from a console:

        --res DAT OUT      write the .res report
        --png DAT OUT      write the column diagram
        --check FILE.dat   inspect a mesh .dat
        --roundtrip FILE   verify a mesh .dat survives a load/save cycle
        --tables FILE      print both coordinate tables
        --selftest         run the built-in checks
    """
    argv = list(sys.argv[1:] if argv is None else argv)

    if argv and argv[0] == "--selftest":
        return _selftest()

    if argv and argv[0] == "--res":
        return main_res(argv[1:])

    if argv and argv[0] == "--png":
        return main_layout(argv[1:])

    if argv and argv[0] in ("--check", "--roundtrip", "--tables"):
        return main_meshedit(argv)

    if argv and argv[0] in ("-h", "--help"):
        print("MEBS OPTICS GUI v2 - Python port (single file)")
        print()
        print("  python OPTICS.py                 start the unified window")
        print("                                   (① calculation  ② mesh editor)")
        print("  python OPTICS.py column.DAT      start the window and load a file")
        print("  python OPTICS.py --res DAT OUT   write the .res report")
        print("  python OPTICS.py --png DAT OUT   write the column diagram")
        print("  python OPTICS.py --check FILE    inspect a mesh .dat")
        print("  python OPTICS.py --roundtrip FILE  check a mesh .dat round trip")
        print("  python OPTICS.py --tables FILE   print the mesh coordinate tables")
        print("  python OPTICS.py --selftest      run the built-in checks")
        return 0

    return main_studio(argv)


if __name__ == "__main__":
    sys.exit(main())
'''


# --------------------------------------------------------------------------
# code-only text surgery
# --------------------------------------------------------------------------
def _skip_spans(text):
    """Character spans occupied by string literals, comments and docstrings."""
    starts, spans = [], []
    try:
        for tok in tokenize.generate_tokens(io.StringIO(text).readline):
            if tok.type in (tokenize.STRING, tokenize.COMMENT):
                a = _offset(text, tok.start)
                b = _offset(text, tok.end)
                starts.append(a)
                spans.append((a, b))
    except (tokenize.TokenError, IndentationError):
        pass
    return starts, spans


_LINE_STARTS = {}


def _offset(text, pos):
    """(row, col) from tokenize -> absolute character index.

    The line table is rebuilt per call: caching it by ``id(text)`` is unsafe
    because CPython recycles ids, which silently corrupts the string spans.
    """
    key = id(text)
    entry = _LINE_STARTS.get(key)
    if entry is None or entry[0] is not text:
        starts = [0]
        for line in text.splitlines(keepends=True):
            starts.append(starts[-1] + len(line))
        entry = (text, starts)
        _LINE_STARTS[key] = entry
    row, col = pos
    return entry[1][row - 1] + col


def sub_code(pattern, repl, text):
    """``re.sub`` restricted to code, skipping strings and comments."""
    starts, spans = _skip_spans(text)

    def in_string(pos):
        i = bisect.bisect_right(starts, pos) - 1
        return i >= 0 and spans[i][0] <= pos < spans[i][1]

    out, last = [], 0
    for m in re.finditer(pattern, text, re.MULTILINE):
        if in_string(m.start()):
            continue
        out.append(text[last:m.start()])
        out.append(m.expand(repl))
        last = m.end()
    out.append(text[last:])
    return "".join(out)


def drop_sibling_import(match):
    """Turn a sibling import into ``pass``.

    Every name the import used to bring in is already defined earlier in the
    merged file, so ``pass`` is the correct replacement: it is valid at module
    level, in a function body, and as the sole statement of a ``try:`` block --
    which a plain deletion is not.
    """
    return match.group("ind") + "pass  # merged into this file"


def _indent(text, pad="    "):
    """Indent every non-empty line by ``pad``."""
    return "\n".join(pad + ln if ln.strip() else ln
                     for ln in text.split("\n"))


def strip_module(mname, text):
    """Prepare one module's source for inclusion in the merged file."""
    if mname == "optics_gui":
        if GUI_GUARD not in text:
            raise SystemExit("optics_gui.py: engine guard block not found "
                             "(was the file edited?)")
        text = text.replace(GUI_GUARD, GUI_GUARD_REPLACEMENT)

    # optics_meshedit.py and optics_studio.py each carry their own
    # ``try: from PyQt6 ... except:`` guard writing ``_QT_AVAILABLE``.  In one
    # namespace the later modules would silently overwrite the flag the GUI
    # depends on, so give each module a private copy before anything else.
    if mname == "optics_meshedit":
        text = sub_code(r"\b_QT_AVAILABLE\b", MESHEDIT_QT_FLAG[0], text)
        text = sub_code(r"\b_QT_IMPORT_ERROR\b", MESHEDIT_QT_FLAG[1], text)
    elif mname == "optics_studio":
        text = sub_code(r"\b_QT_AVAILABLE\b", STUDIO_QT_FLAG[0], text)
        text = sub_code(r"\b_QT_IMPORT_ERROR\b", STUDIO_QT_FLAG[1], text)
    elif mname == "optics_coledit":
        text = sub_code(r"\b_QT_AVAILABLE\b", COLEDIT_QT_FLAG[0], text)
        text = sub_code(r"\b_QT_IMPORT_ERROR\b", COLEDIT_QT_FLAG[1], text)

    # `from __future__` may only appear once, at the top of the merged file
    text = sub_code(r"^from __future__ import annotations[ \t]*\n", "", text)

    # sibling imports -> names already exist in this namespace
    text = sub_code(
        r"^(?P<ind>[ \t]*)(?:from[ \t]+" + SIBLING + r"\b[^\n]*"
        r"|import[ \t]+" + SIBLING + r"\b[^\n]*)$",
        r"\g<ind>", text)
    # (the empty replacement turns into `pass` where an indented body is needed)
    text = _fix_empty_indented(text)

    # `__all__` and the old `__main__` blocks
    text = sub_code(r"^__all__[ \t]*=[ \t]*\[[^\]]*\][ \t]*\n", "", text)
    text = sub_code(r"^if __name__ == [\"']__main__[\"']:\n(?:[ \t]+\S[^\n]*\n)+",
                    "", text)

    if mname in MAIN_RENAME:
        text = sub_code(r"^def main\(", "def %s(" % MAIN_RENAME[mname], text)

    # ``optics_meshedit.main(...)`` must not collapse to the merged ``main()``:
    # that would call itself forever.  Point it at the renamed entry point.
    text = sub_code(r"\boptics_(\w+)\.main\(", r"main_\1(", text)

    # cross-module Qt flag reads must follow the per-module rename
    text = sub_code(r"\boptics_meshedit\._QT_AVAILABLE\b",
                    MESHEDIT_QT_FLAG[0], text)
    text = sub_code(r"\boptics_meshedit\._QT_IMPORT_ERROR\b",
                    MESHEDIT_QT_FLAG[1], text)
    text = sub_code(r"\boptics_coledit\._QT_AVAILABLE\b",
                    COLEDIT_QT_FLAG[0], text)
    text = sub_code(r"\boptics_coledit\._QT_IMPORT_ERROR\b",
                    COLEDIT_QT_FLAG[1], text)

    # module-qualified calls -> bare names
    text = sub_code(r"\b" + SIBLING + r"\.(\w+)", r"\1", text)

    # the two Aux classes are unrelated; keep the tracer one apart
    if mname == "optics_trace":
        text = sub_code(r"^class Aux:", "class TracerAux:", text)
        text = sub_code(r"\bAux\(\)", "TracerAux()", text)

    text = re.sub(r"\n{4,}", "\n\n\n", text)
    return text.strip("\n")


_EMPTY_BLOCK = re.compile(
    r"^(?P<ind>[ \t]+)$\n(?P<next>(?![ \t]))", re.MULTILINE)


def _fix_empty_indented(text):
    """Replace indented lines left blank by an import removal with ``pass``.

    ``strip_module`` keeps the indentation when it deletes a sibling import, so
    an ``        `` line remains.  A block that ends up empty does not compile,
    hence the ``pass``.
    """
    out = []
    for line in text.split("\n"):
        out.append(line)
    res = []
    for i, line in enumerate(out):
        if line.strip() == "" and line != "":
            # an indented-but-empty line: was an import that got removed
            nxt = out[i + 1] if i + 1 < len(out) else ""
            prev = out[i - 1] if i else ""
            nxt_ind = len(nxt) - len(nxt.lstrip()) if nxt.strip() else 0
            cur_ind = len(line) - len(line.lstrip(" "))
            prev_ind = len(prev) - len(prev.lstrip()) if prev.strip() else -1
            # body continues only if the next statement is deeper than the header
            if nxt.strip() and nxt_ind > prev_ind:
                res.append(line + "pass  # merged into this file")
            else:
                res.append(line + "pass  # merged into this file")
            continue
        res.append(line)
    return "\n".join(res)


def split_gui_imports(text):
    """Split the GUI module into (Qt import block, the rest)."""
    start = text.index("from PyQt6.QtCore")
    end = text.index("# The three engine modules")
    return text[start:end].rstrip("\n"), text[end:]


def build():
    parts = []
    for idx, m in enumerate(MODULES, 1):
        with open(os.path.join(HERE, m + ".py"), encoding="utf-8") as fp:
            src = fp.read()
        body = strip_module(m, src)

        head = (
            "\n\n"
            "# ==========================================================================\n"
            "# [%d/%d] %s.py\n"
            "# ==========================================================================\n"
            "\n" % (idx, len(MODULES), m))

        if m != "optics_gui":
            parts.append(head + body + "\n")
            continue

        imports, rest = split_gui_imports(body)
        parts.append(
            head
            + "# Qt is optional: without PyQt6 the window cannot open, but the\n"
            + "# console modes (--res / --png / --selftest) still work.\n"
            + "_QT_AVAILABLE = True\n"
            + "_QT_IMPORT_ERROR = None\n"
            + "try:\n"
            + _indent(imports)
            + "\nexcept Exception as _exc:        # pragma: no cover - no PyQt6\n"
            + "    _QT_AVAILABLE = False\n"
            + "    _QT_IMPORT_ERROR = _exc\n"
            + "\n\n"
            + "if _QT_AVAILABLE:\n"
            + _indent(rest)
            + "\n\n\n"
            + "if not _QT_AVAILABLE:                  # pragma: no cover\n"
            + "    def main_gui(argv=None):\n"
            + "        \"\"\"Console fallback when PyQt6 is not installed.\"\"\"\n"
            + "        print(\"The window needs PyQt6, which is not installed.\")\n"
            + "        print(\"    pip install PyQt6\")\n"
            + "        print()\n"
            + "        print(\"The calculation modes work without it:\")\n"
            + "        print(\"    python OPTICS.py --selftest\")\n"
            + "        print(\"    python OPTICS.py --res DAT OUT\")\n"
            + "        print(\"    python OPTICS.py --png DAT OUT\")\n"
            + "        return 1\n")

    return BANNER + "".join(parts) + TAIL


def main():
    text = build()
    ast.parse(text)                     # never write a file that does not parse
    with open(OUT, "w", encoding="utf-8", newline="\n") as fp:
        fp.write(text)
    print("wrote %s  (%d lines, %d bytes)"
          % (os.path.basename(OUT), text.count("\n") + 1,
             len(text.encode("utf-8"))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
