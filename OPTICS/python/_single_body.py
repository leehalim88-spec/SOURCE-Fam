#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""GUI body for the single-file build.  Standard library only."""

import html
import json
import math
import os
import socket
import sys
import threading
import traceback
import urllib.parse
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

# 내장 엔진을 전역 이름으로 바인딩 (sys.modules 에는 빌더가 이미 등록함)
import optics_fem
import optics_com
import optics_trace

APP_DIR = os.path.dirname(os.path.abspath(sys.argv[0]))
WORK = os.path.join(APP_DIR, "_work")
os.makedirs(WORK, exist_ok=True)


def _ensure_demo():
    """첫 실행 시 내장 샘플(.DAT + .axb)을 작업 폴더에 풀어 놓는다.

    빌더가 주입한 ``_DEMO_BLOB`` 이 없으면 조용히 넘어간다.
    """
    blob = globals().get("_DEMO_BLOB")
    if not blob:
        return
    try:
        if any(n.lower().endswith(".dat") for n in os.listdir(WORK)):
            return
        import base64 as _b64
        import zlib as _zlib
        files = json.loads(_zlib.decompress(_b64.b64decode(blob)).decode("utf-8"))
        for name, b64 in files.items():
            with open(os.path.join(WORK, name), "wb") as fp:
                fp.write(_b64.b64decode(b64))
    except Exception:
        pass


_ensure_demo()

RAD = 180.0 / math.pi


# --------------------------------------------------------------------- utils
def _fmt(v, nd=4):
    try:
        return ("%." + str(nd) + "f") % v
    except Exception:
        return str(v)


def _cls(path):
    try:
        with open(path, "r", errors="replace") as fp:
            head = fp.read(8192).upper()
    except OSError:
        return "unknown"
    if ("MAGNETIC LENS" in head or "ELECTROSTATIC LENS" in head
            or "OBJECT PLANE" in head or "BEAM VOLTAGE" in head
            or "COLUMN MAGNIFICATION" in head):
        return "column"
    return "mesh"


def _safe(path):
    ap = os.path.abspath(path)
    for d in (WORK, APP_DIR):
        try:
            if os.path.commonpath([ap, d]) == d:
                return ap
        except ValueError:
            pass
    raise ValueError("허용되지 않은 경로: %s" % path)


def _scan():
    out = []
    seen = set()
    for base in (WORK, APP_DIR):
        if not os.path.isdir(base):
            continue
        for fn in sorted(os.listdir(base)):
            if not fn.lower().endswith(".dat"):
                continue
            full = os.path.join(base, fn)
            if full in seen or not os.path.isfile(full):
                continue
            seen.add(full)
            out.append({"path": full,
                        "label": fn if base == WORK else "[앱폴더] " + fn,
                        "kind": _cls(full)})
    out.sort(key=lambda d: (d["kind"] != "column", d["label"]))
    return out


# ------------------------------------------------------------------ SVG charts
def _esc(s):
    return html.escape(str(s), quote=True)


def _nice(v):
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        return "%.2e" % v
    return ("%.4f" % v).rstrip("0").rstrip(".")


def svg_chart(series, title="", xlabel="", ylabel="",
              w=820, h=320, marks=None):
    """series: [(label, colour, xs, ys)]  ->  inline SVG string."""
    pts = []
    for label, colour, xs, ys in series:
        pairs = [(x, y) for x, y in zip(xs, ys)
                 if isinstance(x, (int, float)) and isinstance(y, (int, float))
                 and math.isfinite(x) and math.isfinite(y)]
        if pairs:
            pts.append((label, colour, pairs))
    if not pts:
        return ('<svg viewBox="0 0 %d %d" class="chart"></svg>' % (w, h))

    X = [p[0] for _, _, pp in pts for p in pp]
    Y = [p[1] for _, _, pp in pts for p in pp]
    xmin, xmax = min(X), max(X)
    ymin, ymax = min(Y), max(Y)
    if xmax == xmin:
        xmax = xmin + 1.0
    if ymax == ymin:
        ymax, ymin = ymin + 1.0, ymin - 1.0
    pad = (ymax - ymin) * 0.08
    ymin -= pad
    ymax += pad

    L, R, T, B = 68, w - 16, 28, h - 40
    def px(x):
        return L + (x - xmin) / (xmax - xmin) * (R - L)
    def py(y):
        return B - (y - ymin) / (ymax - ymin) * (B - T)

    g = ['<svg viewBox="0 0 %d %d" class="chart" preserveAspectRatio="none">' % (w, h)]
    g.append('<rect x="0" y="0" width="%d" height="%d" fill="#0f172a"/>' % (w, h))
    for k in range(6):
        yv = ymin + (ymax - ymin) * k / 5.0
        yy = py(yv)
        g.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#243049" stroke-width="1"/>'
                 % (L, yy, R, yy))
        g.append('<text x="%d" y="%.1f" fill="#7c8aa5" font-size="10" text-anchor="end">%s</text>'
                 % (L - 6, yy + 3, _esc(_nice(yv))))
    for k in range(6):
        xv = xmin + (xmax - xmin) * k / 5.0
        xx = px(xv)
        g.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#243049" stroke-width="1"/>'
                 % (xx, T, xx, B))
        g.append('<text x="%.1f" y="%d" fill="#7c8aa5" font-size="10" text-anchor="middle">%s</text>'
                 % (xx, B + 15, _esc(_nice(xv))))
    if ymin < 0 < ymax:
        g.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#3f4d6b" stroke-width="1.2"/>'
                 % (L, py(0), R, py(0)))

    for xv, lab in (marks or []):
        if xmin <= xv <= xmax:
            xx = px(xv)
            g.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#f59e0b" '
                     'stroke-width="1" stroke-dasharray="4 4"/>' % (xx, T, xx, B))
            if lab:
                g.append('<text x="%.1f" y="%d" fill="#f59e0b" font-size="10">%s</text>'
                         % (xx + 3, T + 12, _esc(lab)))

    for label, colour, pp in pts:
        d = " ".join("%.1f,%.1f" % (px(x), py(y)) for x, y in pp)
        g.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>'
                 % (d, colour))
    if title:
        g.append('<text x="%d" y="18" fill="#cbd5e1" font-size="12">%s</text>' % (L, _esc(title)))
    if xlabel:
        g.append('<text x="%d" y="%d" fill="#7c8aa5" font-size="10" text-anchor="end">%s</text>'
                 % (R, h - 6, _esc(xlabel)))
    if ylabel:
        g.append('<text x="6" y="%d" fill="#7c8aa5" font-size="10">%s</text>' % (T + 4, _esc(ylabel)))

    # legend
    lx = L + 8
    for label, colour, _pp in pts:
        g.append('<line x1="%d" y1="26" x2="%d" y2="26" stroke="%s" stroke-width="2.5"/>'
                 % (lx, lx + 16, colour))
        g.append('<text x="%d" y="30" fill="#cbd5e1" font-size="10">%s</text>' % (lx + 20, _esc(label)))
        lx += 34 + 6 * len(str(label))
    g.append("</svg>")
    return "".join(g)


def svg_column(tr):
    """Column configuration schematic: lens boxes, object / image planes."""
    f = tr.f
    lenses = []
    for i in range(1, tr.col.nleb + 1):
        ml = tr.ai.mlens[i]
        z0 = (ml.zlb + ml.zb[1] * ml.scalb) * 1e3
        z1 = (ml.zlb + ml.zb[ml.nb] * ml.scalb) * 1e3
        if z1 < z0:
            z0, z1 = z1, z0
        bmax = max(abs(v) for v in ml.b[1:ml.nb + 1]) if ml.nb else 0.0
        lenses.append(("MF.%d" % i, z0, z1, bmax))
    zs = [f.zoa * 1e3, f.zia * 1e3] + [l[1] for l in lenses] + [l[2] for l in lenses]
    zmin, zmax = min(zs), max(zs)
    if zmax == zmin:
        zmax += 1
    span = zmax - zmin
    zmin -= span * 0.04
    zmax += span * 0.04

    w, h = 820, 260
    L, R = 60, w - 20
    cy = h / 2.0
    def px(z):
        return L + (z - zmin) / (zmax - zmin) * (R - L)

    g = ['<svg viewBox="0 0 %d %d" class="chart">' % (w, h)]
    g.append('<rect width="%d" height="%d" fill="#0f172a"/>' % (w, h))
    g.append('<line x1="%d" y1="%.0f" x2="%d" y2="%.0f" stroke="#3f4d6b" stroke-width="1.2"/>'
             % (L, cy, R, cy))
    for name, z0, z1, bmax in lenses:
        x0, x1 = px(z0), px(z1)
        hh = 22 + (28 * (bmax / max(1e-9, max(l[3] for l in lenses))))
        g.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="4" '
                 'fill="rgba(96,165,250,0.16)" stroke="#60a5fa" stroke-width="1.4"/>'
                 % (x0, cy - hh, max(4.0, x1 - x0), hh * 2))
        g.append('<text x="%.1f" y="%.1f" fill="#93c5fd" font-size="10" text-anchor="middle">%s</text>'
                 % ((x0 + x1) / 2.0, cy - hh - 6, _esc(name)))
        g.append('<text x="%.1f" y="%.1f" fill="#64748b" font-size="9" text-anchor="middle">%.1f</text>'
                 % ((x0 + x1) / 2.0, cy + hh + 14, (z0 + z1) / 2.0))

    for label, zv, colour in (("물체면", f.zoa * 1e3, "#f59e0b"),
                              ("상면", f.zia * 1e3, "#34d399")):
        x = px(zv)
        g.append('<line x1="%.1f" y1="20" x2="%.1f" y2="%d" stroke="%s" stroke-width="1.2" '
                 'stroke-dasharray="5 4"/>' % (x, x, h - 24, colour))
        g.append('<text x="%.1f" y="16" fill="%s" font-size="10" text-anchor="middle">%s</text>'
                 % (x, colour, _esc(label)))
        g.append('<text x="%.1f" y="%d" fill="%s" font-size="9" text-anchor="middle">%.2f</text>'
                 % (x, h - 10, colour, zv))
    for j in range(1, f.mcr + 1):
        x = px(f.zcr[j] * 1e3)
        g.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#a78bfa" stroke-width="1" '
                 'stroke-dasharray="2 4"/>' % (x, cy - 60, x, cy + 60))
    g.append('<text x="%d" y="16" fill="#7c8aa5" font-size="10">z (mm)</text>' % L)
    g.append("</svg>")
    return "".join(g)


# ------------------------------------------------------------------- engine ops
def do_column(path):
    tr = optics_trace.trace(path)
    f, col, pp = tr.f, tr.col, tr.parpro
    rows = [["TITLE", tr.ai.focus.title or ""]]

    def add(k, v):
        rows.append([k, v])

    add("빔 전압 Va0 (V)", _fmt(f.va0, 1))
    add("물체면 zo (mm)", _fmt(tr.zoi.za * 1e3))
    add("상면 zb (mm)", _fmt(tr.zoi.zb * 1e3))
    add("최종 상면 zia (mm)", _fmt(f.zia * 1e3))
    add("MAGNIFICATION (배율)", _fmt(pp.mag, 5))
    add("ROTATION ANGLE (deg)", _fmt(pp.thi * RAD))
    try:
        add("ANGULAR MAGNIFICATION",
            _fmt(math.sqrt(tr.aux.v_object / tr.aux.v_image) / pp.mag, 5))
    except Exception:
        pass
    add("계산 구간 수", str(col.nj))
    add("정전 렌즈 수", str(col.nlev))
    add("자기 렌즈 수", str(col.nleb))
    for j in range(1, f.mcr + 1):
        add("초점면 %d (mm)" % j, _fmt(f.zcr[j] * 1e3))
        add("  구간 %d 배율" % j, _fmt(pp.mag_section[j], 5))
    for i in range(1, col.nleb + 1):
        ml = tr.ai.mlens[i]
        add("자기렌즈 %d 여기 (A·t)" % i, _fmt(ml.amlb * ml.ex))
    for i in range(1, col.nlev + 1):
        add("정전렌즈 %d 전극-1 (V)" % i, _fmt(tr.ai.elens[i].vele[1]))
    add("Wa (상면, 복소)", "%.6e %+.6e" % (tr.image.wai.real, tr.image.wai.imag))
    add("Wb (상면, 복소)", "%.6e %+.6e" % (tr.image.wbi.real, tr.image.wbi.imag))
    add("초점 상태", getattr(tr.ai, "FocusStatus", ""))

    r, lf, nj = tr.rays, tr.lfield, col.nj
    z = [r.z[j] * 1e3 for j in range(1, nj + 1)]
    marks = [(f.zcr[j] * 1e3, "") for j in range(1, f.mcr + 1)]

    charts = {
        "column": svg_column(tr),
        "bz": svg_chart([("Bz", "#60a5fa", z, [lf.b[j] for j in range(1, nj + 1)])],
                        "축상 자기장 Bz(z)", "z (mm)", "B (T)", marks=marks),
        "va": svg_chart([("Va", "#f87171", z, [lf.va[j] for j in range(1, nj + 1)])],
                        "축상 전위 Va(z)", "z (mm)", "Va (V)", marks=marks),
        "rays": svg_chart([("Ra", "#60a5fa", z, [r.ra[j] * 1e3 for j in range(1, nj + 1)]),
                           ("Rb", "#f87171", z, [r.rb[j] * 1e3 for j in range(1, nj + 1)])],
                          "근축 광선 Ra / Rb", "z (mm)", "r (mm)", marks=marks),
        "wa": svg_chart([("Wa", "#60a5fa",
                          [r.wa[j].real for j in range(1, nj + 1)],
                          [r.wa[j].imag for j in range(1, nj + 1)]),
                         ("Wb", "#f87171",
                          [r.wb[j].real for j in range(1, nj + 1)],
                          [r.wb[j].imag for j in range(1, nj + 1)])],
                        "복소 광선 Wa / Wb", "Re (mm)", "Im (mm)"),
    }

    # .res report next to the input, like the original
    res_path = ""
    try:
        base = os.path.splitext(path)[0]
        res_path = optics_trace.write_res(tr, base + ".res")
    except Exception:
        res_path = ""

    return {"ok": True, "rows": rows, "charts": charts,
            "log": tr.log or ["(자동초점 로그 없음)"], "res": res_path}


def do_field(path):
    try:
        import numpy  # noqa: F401
    except Exception:
        return {"ok": False, "error":
                "필드 계산은 numpy 가 필요합니다.\n"
                "  pip install numpy\n\n"
                "컬럼 계산(광선추적)은 numpy 없이도 동작합니다."}
    res = optics_fem.run(path, os.path.dirname(path), verbose=False)
    mesh = res.get("mesh")
    zs, bs = [], []
    with open(res["axb"], "r", errors="replace") as fp:
        for ln in fp:
            t = ln.split()
            if len(t) != 2:
                continue
            low = ln.lower()
            if "e+" not in low and "e-" not in low:
                continue
            try:
                zs.append(float(t[0]) * 1e3)
                bs.append(float(t[1]))
            except ValueError:
                pass
    log = ["메시: %s" % getattr(mesh, "title", ""),
           "형식: %s" % getattr(mesh, "inc", ""),
           "ICCG 반복: %d   최종 오차: %.3e" % (res.get("niter", 0), res.get("eps", 0.0)),
           "기자력: %.4f A·t" % res.get("mlens_ex", 0.0),
           "출력: %s" % res.get("axb")]
    if res.get("pot"):
        log.append("출력: %s" % res.get("pot"))
    files = [{"label": os.path.basename(res["axb"]), "path": res["axb"]}]
    if res.get("pot"):
        files.append({"label": os.path.basename(res["pot"]), "path": res["pot"]})
    charts = {"bz": svg_chart([("Bz", "#60a5fa", zs, bs)],
                              "축상 자기장 Bz(z)", "z (mm)", "B (T)")}
    return {"ok": True, "log": log, "charts": charts, "files": files}


# ----------------------------------------------------------------- http layer
class Handler(BaseHTTPRequestHandler):
    server_version = "MEBSOPTICS/1.0"

    def log_message(self, fmt, *a):
        pass

    def _send(self, code, body, ctype="application/json; charset=utf-8", extra=None):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        try:
            self.wfile.write(body)
        except Exception:
            pass

    def _json(self, obj, code=200):
        self._send(code, json.dumps(obj, ensure_ascii=False))

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(u.query)
        if u.path in ("/", "/index.html"):
            return self._send(200, HTML, "text/html; charset=utf-8")
        if u.path == "/healthz":
            return self._send(200, "ok", "text/plain; charset=utf-8")
        if u.path == "/favicon.ico":
            return self._send(204, b"", "image/x-icon")
        if u.path == "/api/workspace":
            return self._json({"files": _scan()})
        if u.path == "/api/download":
            try:
                p = _safe(q.get("path", [""])[0])
            except ValueError as exc:
                return self._json({"ok": False, "error": str(exc)}, 400)
            if not os.path.isfile(p):
                return self._json({"ok": False, "error": "파일 없음"}, 404)
            with open(p, "rb") as fp:
                data = fp.read()
            return self._send(200, data, "application/octet-stream",
                              {"Content-Disposition":
                               'attachment; filename="%s"' % os.path.basename(p)})
        return self._json({"ok": False, "error": "not found"}, 404)

    def do_POST(self):
        u = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(u.query)
        n = int(self.headers.get("Content-Length") or 0)
        raw = self.rfile.read(n) if n else b""

        if u.path == "/api/upload":
            name = os.path.basename(q.get("name", ["upload.bin"])[0]) or "upload.bin"
            if not raw:
                return self._json({"ok": False, "error": "빈 파일"}, 400)
            dst = os.path.join(WORK, name)
            with open(dst, "wb") as fp:
                fp.write(raw)
            return self._json({"ok": True, "saved": name, "files": _scan()})

        try:
            body = json.loads(raw.decode("utf-8")) if raw else {}
        except Exception:
            body = {}

        try:
            path = _safe(body.get("path", ""))
        except ValueError as exc:
            return self._json({"ok": False, "error": str(exc)}, 400)
        if not os.path.isfile(path):
            return self._json({"ok": False, "error": "파일이 없습니다: %s" % path}, 400)

        try:
            if u.path == "/api/column":
                return self._json(do_column(path))
            if u.path == "/api/field":
                return self._json(do_field(path))
        except Exception as exc:
            tb = traceback.format_exc()
            msg = str(exc) or exc.__class__.__name__
            return self._json({"ok": False, "error": msg + "\n\n" + tb}, 500)

        return self._json({"ok": False, "error": "not found"}, 404)


HTML = r"""<!DOCTYPE html>
<html lang="ko"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>MEBS OPTICS (GUI v2) - Python</title>
<style>
:root{--bg:#0b1020;--panel:#111827;--panel2:#171f33;--line:#2a3550;--tx:#e5e7eb;
      --dim:#94a3b8;--acc:#60a5fa;--ok:#34d399;--warn:#fbbf24;--err:#fca5a5}
*{box-sizing:border-box}
body{margin:0;font:14px/1.55 -apple-system,"Segoe UI",Roboto,"Malgun Gothic",sans-serif;
     background:var(--bg);color:var(--tx)}
header{padding:14px 22px;border-bottom:1px solid var(--line);
       background:linear-gradient(90deg,#101a33,#0b1020);display:flex;
       align-items:baseline;gap:14px;flex-wrap:wrap}
header h1{margin:0;font-size:16px;font-weight:650}
header .sub{font-size:12px;color:var(--dim)}
header .badge{margin-left:auto;font-size:11.5px;color:var(--ok);
              border:1px solid #1f4d3a;background:#0f2a22;border-radius:99px;padding:3px 10px}
.wrap{display:grid;grid-template-columns:350px 1fr;gap:16px;padding:16px;
      height:calc(100vh - 60px)}
.col{min-height:0;overflow:auto}
.card{background:var(--panel);border:1px solid var(--line);border-radius:11px;
      padding:15px;margin-bottom:14px}
.card h2{margin:0 0 11px;font-size:11.5px;color:var(--dim);letter-spacing:.6px;
         text-transform:uppercase;font-weight:650}
select{width:100%;background:var(--panel2);color:var(--tx);border:1px solid var(--line);
       border-radius:8px;padding:9px;font-size:13px;margin-bottom:9px}
button{background:var(--acc);color:#04101f;border:0;border-radius:8px;padding:10px 14px;
       font-size:13.5px;font-weight:650;cursor:pointer;width:100%}
button:hover{filter:brightness(1.08)}
button:disabled{opacity:.45;cursor:not-allowed}
button.ghost{background:transparent;color:var(--dim);border:1px solid var(--line);
             font-weight:500;margin-top:8px}
.drop{border:2px dashed #334155;border-radius:9px;padding:18px 12px;text-align:center;
      color:var(--dim);font-size:12.5px;cursor:pointer;transition:.15s}
.drop.hot{border-color:var(--acc);background:rgba(96,165,250,.08);color:var(--acc)}
.tabs{display:flex;gap:6px;flex-wrap:wrap;margin-bottom:12px}
.tab{padding:7px 13px;border-radius:8px;background:var(--panel2);border:1px solid var(--line);
     font-size:12.5px;cursor:pointer;color:var(--dim)}
.tab.on{background:#1d4ed8;border-color:#3b82f6;color:#fff}
.pane{display:none}.pane.on{display:block}
svg.chart{width:100%;height:auto;border:1px solid var(--line);border-radius:9px;
          display:block;margin-bottom:12px;background:#0f172a}
table{width:100%;border-collapse:collapse;font-size:13.2px}
th,td{padding:8px 12px;border-bottom:1px solid var(--line);text-align:left}
th{color:var(--dim);font-size:11px;letter-spacing:.5px;text-transform:uppercase}
td.v{text-align:right;font-family:ui-monospace,Consolas,monospace;color:#dbeafe}
tr:hover td{background:#16203a}
pre{background:#0a0f1d;border:1px solid var(--line);border-radius:9px;padding:13px;
    font-size:12px;line-height:1.5;overflow:auto;max-height:66vh;color:#c7d2fe;
    white-space:pre-wrap;margin:0}
.status{font-size:12.5px;margin-top:9px;min-height:19px;color:var(--dim)}
.status.ok{color:var(--ok)}.status.err{color:var(--err);white-space:pre-wrap}
.spin{display:inline-block;width:12px;height:12px;border:2px solid #334155;
      border-top-color:var(--acc);border-radius:50%;animation:sp .7s linear infinite;
      vertical-align:-2px;margin-right:7px}
@keyframes sp{to{transform:rotate(360deg)}}
.hint{font-size:11.5px;color:var(--dim);margin-top:7px;line-height:1.45}
.files{display:flex;flex-wrap:wrap;gap:6px;margin-top:9px}
.files a{font-size:11.5px;color:var(--acc);text-decoration:none;border:1px solid var(--line);
         border-radius:7px;padding:4px 9px}
</style></head><body>
<header>
  <h1>MEBS OPTICS <span style="color:#60a5fa">(GUI v2)</span> — Python</h1>
  <span class="sub">FOFEM 1차 유한요소 · RK4 근축 광선추적 · 5차 스플라인 · 감쇠 최소자승 자동초점</span>
  <span class="badge" id="badge">엔진 로드됨</span>
</header>
<div class="wrap">
  <div class="col">
    <div class="card">
      <h2>1. .DAT 파일 올리기</h2>
      <div class="drop" id="drop">여기로 파일을 끌어다 놓거나<br><b>클릭해서 선택</b>
        <div class="hint">.DAT 와, 그 .DAT 가 쓰는 .axb / .axv / .pot 을 <b>함께</b> 올리세요</div>
      </div>
      <input type="file" id="file" multiple style="display:none">
      <div class="status" id="stUp"></div>
    </div>

    <div class="card">
      <h2>2. 컬럼 계산</h2>
      <select id="colSel"></select>
      <button id="btnCol">컬럼 계산 실행</button>
      <div class="status" id="stCol"></div>
      <div class="hint">결과는 같은 폴더에 <b>.res</b> 로도 저장됩니다.</div>
    </div>

    <div class="card">
      <h2>3. 필드 계산 (선택)</h2>
      <select id="meshSel"></select>
      <button id="btnField">필드 계산 실행</button>
      <div class="status" id="stField"></div>
      <div class="hint">메시 .dat → .axb / .pot. <b>numpy</b> 필요 (컬럼 계산은 불필요)</div>
    </div>
  </div>

  <div class="col">
    <div class="tabs">
      <div class="tab on" data-p="p-table">1차 특성</div>
      <div class="tab" data-p="p-col">컬럼 구성</div>
      <div class="tab" data-p="p-bz">Bz(z)</div>
      <div class="tab" data-p="p-va">Va(z)</div>
      <div class="tab" data-p="p-rays">광선</div>
      <div class="tab" data-p="p-wa">Wa / Wb</div>
      <div class="tab" data-p="p-log">로그</div>
    </div>
    <div class="pane on" id="p-table">
      <div class="card" style="padding:0;overflow:hidden">
        <table><thead><tr><th style="padding:11px 13px">항목</th>
        <th style="padding:11px 13px;text-align:right">값</th></tr></thead>
        <tbody id="tbody"><tr><td colspan="2" class="hint" style="padding:14px">
        아직 결과가 없습니다. 왼쪽에서 .DAT 를 올리고 <b>컬럼 계산 실행</b> 을 누르세요.</td></tr></tbody></table>
      </div>
    </div>
    <div class="pane" id="p-col"><div id="cCol"></div></div>
    <div class="pane" id="p-bz"><div id="cBz"></div></div>
    <div class="pane" id="p-va"><div id="cVa"></div></div>
    <div class="pane" id="p-rays"><div id="cRays"></div></div>
    <div class="pane" id="p-wa"><div id="cWa"></div></div>
    <div class="pane" id="p-log"><pre id="logBox">로그가 없습니다.</pre></div>
  </div>
</div>
<script>
const $=s=>document.querySelector(s);
function st(el,msg,kind,busy){el.className='status'+(kind?' '+kind:'');
  el.innerHTML=(busy?'<span class="spin"></span>':'')+msg;}
document.querySelectorAll('.tab').forEach(t=>t.onclick=()=>{
  document.querySelectorAll('.tab').forEach(x=>x.classList.remove('on'));
  document.querySelectorAll('.pane').forEach(x=>x.classList.remove('on'));
  t.classList.add('on');document.getElementById(t.dataset.p).classList.add('on');});

async function refresh(){
  const r=await fetch('/api/workspace');const j=await r.json();
  const cols=(j.files||[]).filter(f=>f.kind==='column');
  const mesh=(j.files||[]).filter(f=>f.kind==='mesh');
  const fill=(sel,arr)=>{sel.innerHTML='';
    if(!arr.length){sel.innerHTML='<option value="">(없음 — 먼저 .DAT 를 올리세요)</option>';return;}
    arr.forEach(f=>{const o=document.createElement('option');
      o.value=f.path;o.textContent=f.label;sel.appendChild(o);});};
  fill($('#colSel'),cols);fill($('#meshSel'),mesh);
  $('#badge').textContent = cols.length ? ('파일 '+j.files.length+'개') : '파일 대기중';
}

$('#drop').onclick=()=>$('#file').click();
$('#drop').ondragover=e=>{e.preventDefault();$('#drop').classList.add('hot');};
$('#drop').ondragleave=()=>$('#drop').classList.remove('hot');
$('#drop').ondrop=e=>{e.preventDefault();$('#drop').classList.remove('hot');
  upload(e.dataTransfer.files);};
$('#file').onchange=e=>upload(e.target.files);

async function upload(list){
  if(!list||!list.length)return;
  const names=[];
  for(const f of list){
    st($('#stUp'),'올리는 중… '+f.name,'',true);
    const r=await fetch('/api/upload?name='+encodeURIComponent(f.name),
                        {method:'POST',body:f});
    const j=await r.json();
    if(!j.ok){st($('#stUp'),'실패: '+(j.error||''),'err');return;}
    names.push(f.name);
  }
  st($('#stUp'),'완료: '+names.join(', '),'ok');
  await refresh();
}

function charts(c){
  if(!c)return;
  if(c.column)$('#cCol').innerHTML=c.column;
  if(c.bz)$('#cBz').innerHTML=c.bz;
  if(c.va)$('#cVa').innerHTML=c.va;
  if(c.rays)$('#cRays').innerHTML=c.rays;
  if(c.wa)$('#cWa').innerHTML=c.wa;
}

$('#btnCol').onclick=async()=>{
  const p=$('#colSel').value;
  if(!p){st($('#stCol'),'먼저 .DAT 파일을 올리세요.','err');return;}
  $('#btnCol').disabled=true;st($('#stCol'),'광선추적 중…','',true);
  try{
    const r=await fetch('/api/column',{method:'POST',
      headers:{'Content-Type':'application/json'},body:JSON.stringify({path:p})});
    const j=await r.json();
    if(!j.ok){st($('#stCol'),'오류:\n'+(j.error||''),'err');
      $('#logBox').textContent=j.error||'';}
    else{
      st($('#stCol'),'완료'+(j.res?' · '+j.res.replace(/\\/g,'/').split('/').pop()+' 저장':''),'ok');
      $('#tbody').innerHTML=j.rows.map(([k,v])=>`<tr><td>${k}</td><td class="v">${v}</td></tr>`).join('');
      charts(j.charts);
      $('#logBox').textContent=(j.log||[]).join('\n');
      document.querySelector('.tab[data-p="p-col"]').click();
    }
  }catch(e){st($('#stCol'),'통신 오류: '+e,'err');}
  $('#btnCol').disabled=false;
};

$('#btnField').onclick=async()=>{
  const p=$('#meshSel').value;
  if(!p){st($('#stField'),'메시 .dat 를 올리세요.','err');return;}
  $('#btnField').disabled=true;st($('#stField'),'계산 중…','',true);
  try{
    const r=await fetch('/api/field',{method:'POST',
      headers:{'Content-Type':'application/json'},body:JSON.stringify({path:p})});
    const j=await r.json();
    if(!j.ok){st($('#stField'),'오류:\n'+(j.error||''),'err');}
    else{st($('#stField'),'완료','ok');charts(j.charts);
      $('#logBox').textContent=(j.log||[]).join('\n');
      document.querySelector('.tab[data-p="p-bz"]').click();}
  }catch(e){st($('#stField'),'통신 오류: '+e,'err');}
  $('#btnField').disabled=false;
};

refresh();
</script></body></html>
"""


def _free_port(start=8777):
    for p in range(start, start + 40):
        s = socket.socket()
        try:
            s.bind(("127.0.0.1", p))
            return p
        except OSError:
            continue
        finally:
            s.close()
    return start


def main():
    port = int(os.environ.get("OPTICS_PORT") or 0) or _free_port()
    # 기본은 로컬 전용(127.0.0.1). 샌드박스/원격 확인용으로만 0.0.0.0 사용.
    host = os.environ.get("OPTICS_HOST") or "127.0.0.1"
    url = "http://%s:%d" % ("127.0.0.1" if host == "0.0.0.0" else host, port)
    srv = ThreadingHTTPServer((host, port), Handler)
    srv.daemon_threads = True

    print("=" * 66)
    print(" MEBS OPTICS (GUI v2) - Python")
    print("=" * 66)
    print(" 브라우저 주소 : %s" % url)
    print(" 작업 폴더     : %s" % WORK)
    print("")
    print(" 브라우저가 자동으로 열립니다. 안 열리면 위 주소를 직접 입력하세요.")
    print(" 종료하려면 이 창에서 Ctrl+C 를 누르세요.")
    print("=" * 66)

    threading.Timer(1.2, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n종료합니다.")
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
