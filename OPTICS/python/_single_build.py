#!/usr/bin/env python3
"""MEBS OPTICS (GUI v2) 통합 단일 파일 빌더.

optics_fem.py + optics_com.py + optics_trace.py 를 하나의 파일에 압축·내장하고
표준 라이브러리만 쓰는 GUI 본체(_single_body.py)를 붙여 OPTICS_App.py 를 만든다.

    python3 _single_build.py
"""

import base64
import json
import os
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "OPTICS_App.py")
MODULES = ["optics_fem", "optics_com", "optics_trace"]

HEADER = '''#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MEBS OPTICS (GUI v2) - Python 통합 실행본  (단일 파일, 추가 설치 불필요)

사용법
------
    python OPTICS_App.py

  브라우저가 자동으로 열립니다. (열리지 않으면 http://127.0.0.1:8777)

  * 왼쪽 "내 파일 올리기" 에 .DAT 를 끌어다 놓거나 선택하세요.
    .DAT 가 참조하는 .axb / .axv / .pot 도 함께 올리면 바로 계산됩니다.
  * 또는 .DAT 를 이 파일(OPTICS_App.py)과 같은 폴더에 두면 자동으로 목록에 뜹니다.
  * "컬럼 계산 실행" 을 누르면 1차 광학특성(배율, 회전각, 초점면 ...)이 나옵니다.

  필요 환경: Python 3.9 이상 표준 라이브러리만 사용. pip install 없음.

포함된 엔진 (원본 Borland C++Builder 6 소스 1:1 포팅)
  optics_fem   : FOFEM 1차 유한요소 필드계산 (.dat -> .axb/.pot)
  optics_com   : 컬럼 입력 파서 (AberIO / MagLens / EleLens / Deflector)
  optics_trace : RK4 근축 광선추적, 5차 스플라인, 감쇠 최소자승 자동초점
"""

import base64
import json
import os
import sys
import types
import zlib

_ENGINE_BLOB = "@@BLOB@@"


def _install_engines():
    """내장된 엔진 모듈 3개를 sys.modules 에 등록한다."""
    data = json.loads(zlib.decompress(base64.b64decode(_ENGINE_BLOB)).decode("utf-8"))
    order = ["optics_fem", "optics_com", "optics_trace"]
    for name in order:
        if name in sys.modules:
            continue
        mod = types.ModuleType(name)
        mod.__dict__["__name__"] = name
        mod.__dict__["__file__"] = "<builtin:%s>" % name
        sys.modules[name] = mod
    for name in order:
        if getattr(sys.modules[name], "__loaded__", False):
            continue
        code = compile(data[name], "<%s>" % name, "exec")
        exec(code, sys.modules[name].__dict__)
        sys.modules[name].__dict__["__loaded__"] = True


_install_engines()

'''

FOOTER_MARK = "\n# ---------------- GUI 본체 ----------------\n"


def main():
    parts = {}
    for name in MODULES:
        with open(os.path.join(HERE, name + ".py"), "r", encoding="utf-8") as fp:
            parts[name] = fp.read()

    blob = base64.b64encode(
        zlib.compress(json.dumps(parts).encode("utf-8"), 9)).decode("ascii")

    # 여러 줄 문자열로 안전하게 쪼개 넣는다
    chunks = [blob[i:i + 200] for i in range(0, len(blob), 200)]
    blob_lit = "\n".join('    "%s"' % c for c in chunks)

    # 내장 데모: Cal(CL1,OL2).DAT + CL1.axb + OL2.axb 를 함께 넣어
    # 처음 실행하자마자 "컬럼 계산 실행" 한 번으로 결과를 볼 수 있게 한다.
    demo = {}
    demo_dir = os.path.join(os.path.dirname(HERE), "samples", "cal_cl1_ol2")
    for name in ("Cal(CL1,OL2).DAT", "CL1.axb", "OL2.axb"):
        src = os.path.join(demo_dir, name)
        if os.path.isfile(src):
            with open(src, "rb") as fp:
                demo[name] = base64.b64encode(fp.read()).decode("ascii")
    if demo:
        dblob = base64.b64encode(
            zlib.compress(json.dumps(demo).encode("utf-8"), 9)).decode("ascii")
        dchunks = [dblob[i:i + 200] for i in range(0, len(dblob), 200)]
        demo_lit = "\n".join('    "%s"' % c for c in dchunks)
        demo_lit = "\n_DEMO_BLOB = (\n" + demo_lit + "\n)\n"
    else:
        demo_lit = "\n_DEMO_BLOB = ''\n"

    with open(os.path.join(HERE, "_single_body.py"), "r", encoding="utf-8") as fp:
        body = fp.read()

    out = HEADER.replace('"@@BLOB@@"', "(\n" + blob_lit + "\n)")
    out += demo_lit
    out += FOOTER_MARK + body
    with open(OUT, "w", encoding="utf-8", newline="\n") as fp:
        fp.write(out)

    size = os.path.getsize(OUT)
    print("built %s  (%.1f KB)" % (OUT, size / 1024.0))
    print("engine source: %d chars packed into %d chars" %
          (sum(len(v) for v in parts.values()), len(blob)))


if __name__ == "__main__":
    main()
