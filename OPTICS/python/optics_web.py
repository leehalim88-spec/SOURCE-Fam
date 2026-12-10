#!/usr/bin/env python3
"""MEBS OPTICS (GUI v2) - 브라우저용 웹 GUI.

데스크톱 PyQt GUI(optics_gui.py)와 완전히 같은 엔진을 쓰는 웹 프런트엔드.

    1단계 필드계산 : root.dat  -> root.axb (+ root.pot)   [optics_fem]
    2단계 컬럼계산 : Cal(...).DAT -> 1차 광학특성          [optics_com + optics_trace]

실행:
    python3 optics_web.py            # http://0.0.0.0:8000
"""

from __future__ import annotations

import base64
import io
import os
import shutil
import time
import traceback

import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure

from flask import Flask, abort, jsonify, request, send_file

import optics_com
import optics_fem
import optics_trace

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BASE)
SAMPLES = os.path.join(ROOT, "samples")
RUNS = os.path.join(BASE, "_runs")
os.makedirs(RUNS, exist_ok=True)

ALLOWED = [os.path.abspath(p) for p in (SAMPLES, RUNS, BASE)]
RAD = 180.0 / 3.141592653589793

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 256 * 1024 * 1024


# ---------------------------------------------------------------- 유틸리티
def safe_path(p):
    """샌드박스 안의 경로만 허용."""
    ap = os.path.abspath(p)
    for d in ALLOWED:
        try:
            if os.path.commonpath([ap, d]) == d:
                return ap
        except ValueError:
            pass
    raise ValueError("허용되지 않은 경로입니다: %s" % p)


def classify(path):
    """파일이 메시 입력인지 컬럼 입력인지 판별."""
    try:
        with open(path, "r", errors="replace") as fp:
            head = fp.read(8192).upper()
    except OSError:
        return "unknown"
    if ("MAGNETIC LENS" in head or "ELECTROSTATIC LENS" in head
            or "OBJECT PLANE" in head or "BEAM VOLTAGE" in head):
        return "column"
    return "mesh"


def fig_b64(fig, dark=True):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight",
                facecolor=fig.get_facecolor())
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("ascii")


def make_fig(title, xlabel, ylabel):
    fig = Figure(figsize=(7.2, 3.4), tight_layout=True)
    fig.patch.set_facecolor("#111827")
    ax = fig.add_subplot(111)
    ax.set_facecolor("#111827")
    ax.set_title(title, color="#e5e7eb", fontsize=11)
    ax.set_xlabel(xlabel, color="#9ca3af", fontsize=9)
    ax.set_ylabel(ylabel, color="#9ca3af", fontsize=9)
    ax.tick_params(colors="#9ca3af", labelsize=8)
    for s in ax.spines.values():
        s.set_color("#374151")
    ax.grid(True, color="#374151", alpha=0.35, lw=0.6)
    return fig, ax


def crepr(v):
    if isinstance(v, complex):
        return "%.6e %+.6e" % (v.real, v.imag)
    try:
        return "%.6e" % v
    except TypeError:
        return str(v)


def scan_workspace():
    """샘플 + 업로드된 작업 폴더 목록."""
    out = []
    for base, tag in ((SAMPLES, "sample"), (RUNS, "run")):
        if not os.path.isdir(base):
            continue
        for dirpath, _dirnames, filenames in os.walk(base):
            for fn in sorted(filenames):
                if not fn.lower().endswith((".dat",)):
                    continue
                full = os.path.join(dirpath, fn)
                rel = os.path.relpath(full, base)
                out.append({
                    "path": full,
                    "label": rel,
                    "group": tag,
                    "kind": classify(full),
                    "mtime": os.path.getmtime(full),
                })
    out.sort(key=lambda d: (d["group"] != "sample", d["label"]))
    return out


# ---------------------------------------------------------------- 라우트
@app.get("/")
def index():
    return HTML


@app.get("/api/workspace")
def api_workspace():
    return jsonify({"files": scan_workspace()})


@app.post("/api/upload")
def api_upload():
    files = request.files.getlist("files")
    if not files:
        return jsonify({"ok": False, "error": "파일이 없습니다."}), 400

    stamp = time.strftime("%Y%m%d-%H%M%S")
    dest = os.path.join(RUNS, stamp)
    n = 1
    while os.path.exists(dest):
        n += 1
        dest = os.path.join(RUNS, "%s-%d" % (stamp, n))
    os.makedirs(dest, exist_ok=True)

    saved = []
    for f in files:
        name = os.path.basename(f.filename or "")
        if not name:
            continue
        target = os.path.join(dest, name)
        f.save(target)
        saved.append(name)

    return jsonify({"ok": True, "dir": dest, "saved": saved,
                    "files": scan_workspace()})


@app.post("/api/field")
def api_field():
    data = request.get_json(force=True, silent=True) or {}
    try:
        path = safe_path(data.get("path", ""))
    except ValueError as exc:
        return jsonify({"ok": False, "error": str(exc)}), 400
    if not os.path.isfile(path):
        return jsonify({"ok": False, "error": "파일이 없습니다."}), 400

    outdir = os.path.dirname(path)
    t0 = time.time()
    try:
        res = optics_fem.run(path, outdir, verbose=False)
    except Exception:
        return jsonify({"ok": False, "error": str(traceback.format_exc())}), 500

    mesh = res.get("mesh")
    plots = {}
    zmm = bz = va = None

    # .axb 파일에서 축상 자기장(z, B)을 그대로 읽어 그래프로 사용
    try:
        axb = res["axb"]
        zs, bs = [], []
        with open(axb, "r", errors="replace") as fp:
            lines = fp.read().splitlines()
        for ln in lines:
            t = ln.split()
            if len(t) != 2:
                continue
            low = ln.lower()
            if "e+" not in low and "e-" not in low:
                continue
            try:
                zs.append(float(t[0]))
                bs.append(float(t[1]))
            except ValueError:
                continue
        if zs:
            zmm = [z * 1e3 for z in zs]
            bz = bs
    except Exception:
        pass

    if zmm:
        fig, ax = make_fig("축상 자기장 Bz(z)", "z (mm)", "B (T)")
        ax.plot(zmm, bz, color="#60a5fa", lw=1.4)
        ax.axhline(0, color="#6b7280", lw=0.8)
        plots["bz"] = fig_b64(fig)

    log = [
        "메시: %s" % (getattr(mesh, "title", "") if mesh else ""),
        "형식: %s" % (getattr(mesh, "inc", "") if mesh else ""),
        "대칭: %d   섹션: %d   노드: I=%d J=%d" % (
            getattr(mesh, "symmetry", 0), getattr(mesh, "section", 0),
            getattr(mesh, "i1", 0), getattr(mesh, "j1", 0)) if mesh else "",
        "ICCG 반복: %d   최종 오차: %.3e" % (res.get("niter", 0), res.get("eps", 0.0)),
        "기자력: %.4f A.t" % res.get("mlens_ex", 0.0),
        "계산 시간: %.1f 초" % (time.time() - t0),
        "출력: %s" % res.get("axb"),
    ]
    if res.get("pot"):
        log.append("출력: %s" % res.get("pot"))

    rel = []
    for key in ("axb", "pot"):
        if res.get(key):
            rel.append({"label": os.path.basename(res[key]),
                        "path": res[key]})

    return jsonify({"ok": True, "log": [s for s in log if s],
                    "plots": plots, "files": rel,
                    "curve": {"z": zmm, "b": bz}})


@app.post("/api/column")
def api_column():
    data = request.get_json(force=True, silent=True) or {}
    try:
        path = safe_path(data.get("path", ""))
    except ValueError as exc:
        return jsonify({"ok": False, "error": str(exc)}), 400
    if not os.path.isfile(path):
        return jsonify({"ok": False, "error": "파일이 없습니다."}), 400

    t0 = time.time()
    try:
        tr = optics_trace.trace(path)
    except Exception:
        return jsonify({"ok": False, "error": str(traceback.format_exc())}), 500

    f, col, pp = tr.f, tr.col, tr.parpro
    rows = []

    def add(k, v):
        rows.append([k, v])

    add("TITLE", tr.ai.focus.title or tr.ai.column.title or "")
    add("빔 전압 Va0 (V)", "%.1f" % f.va0)
    add("물체면 zo (mm)", "%.4f" % (tr.zoi.za * 1e3))
    add("상면 zb (mm)", "%.4f" % (tr.zoi.zb * 1e3))
    add("최종 상면 zia (mm)", "%.4f" % (f.zia * 1e3))
    add("MAGNIFICATION (배율)", "%.5f" % pp.mag)
    add("ROTATION ANGLE (회전각, deg)", "%.4f" % (pp.thi * RAD))
    try:
        add("ANGULAR MAGNIFICATION",
            "%.5f" % (pow(tr.aux.v_object / tr.aux.v_image, 0.5) / pp.mag))
    except Exception:
        pass
    add("계산 구간 수", "%d" % col.nj)
    add("정전 렌즈 수", "%d" % col.nlev)
    add("자기 렌즈 수", "%d" % col.nleb)
    for j in range(1, f.mcr + 1):
        add("초점면 %d (mm)" % j, "%.4f" % (f.zcr[j] * 1e3))
    for i in range(1, col.nleb + 1):
        ml = tr.ai.mlens[i]
        add("자기렌즈 %d 여기 (A.t)" % i, "%.4f" % (ml.amlb * ml.ex))
    for i in range(1, col.nlev + 1):
        el = tr.ai.elens[i]
        add("정전렌즈 %d 전극-1 (V)" % i, "%.4f" % el.vele[1])
    add("Wa (상면)", crepr(tr.image.wai))
    add("Wb (상면)", crepr(tr.image.wbi))
    add("dWa/dz (상면)", crepr(tr.image.wa1i))
    add("초점 상태", getattr(tr.ai, "FocusStatus", ""))
    add("계산 시간", "%.1f 초" % (time.time() - t0))

    # ---- 그래프
    plots = {}
    r, lf, nj = tr.rays, tr.lfield, col.nj
    z = [r.z[j] * 1e3 for j in range(1, nj + 1)]

    fig, ax = make_fig("축상 자기장 Bz(z)", "z (mm)", "B (T)")
    ax.plot(z, [lf.b[j] for j in range(1, nj + 1)], color="#60a5fa", lw=1.3)
    ax.axhline(0, color="#6b7280", lw=0.8)
    plots["bz"] = fig_b64(fig)

    fig, ax = make_fig("축상 전위 Va(z)", "z (mm)", "Va (V)")
    ax.plot(z, [lf.va[j] for j in range(1, nj + 1)], color="#f87171", lw=1.3)
    plots["va"] = fig_b64(fig)

    fig, ax = make_fig("근축 광선 Ra / Rb", "z (mm)", "r (mm)")
    ax.plot(z, [r.ra[j] * 1e3 for j in range(1, nj + 1)],
            color="#60a5fa", lw=1.3, label="Ra")
    ax.plot(z, [r.rb[j] * 1e3 for j in range(1, nj + 1)],
            color="#f87171", lw=1.3, label="Rb")
    ax.axhline(0, color="#6b7280", lw=0.8)
    leg = ax.legend(loc="best", fontsize=8)
    for t in leg.get_texts():
        t.set_color("#e5e7eb")
    plots["rays"] = fig_b64(fig)

    fig, ax = make_fig("복소 광선 Wa / Wb (상면)", "Re (mm)", "Im (mm)")
    ax.plot([r.wa[j].real for j in range(1, nj + 1)],
            [r.wa[j].imag for j in range(1, nj + 1)],
            color="#60a5fa", lw=1.2, label="Wa")
    ax.plot([r.wb[j].real for j in range(1, nj + 1)],
            [r.wb[j].imag for j in range(1, nj + 1)],
            color="#f87171", lw=1.2, label="Wb")
    leg = ax.legend(loc="best", fontsize=8)
    for t in leg.get_texts():
        t.set_color("#e5e7eb")
    plots["wa"] = fig_b64(fig)

    return jsonify({"ok": True, "rows": rows, "plots": plots,
                    "log": tr.log, "focus_status": getattr(tr.ai, "FocusStatus", "")})


@app.get("/api/download")
def api_download():
    try:
        path = safe_path(request.args.get("path", ""))
    except ValueError:
        abort(400)
    if not os.path.isfile(path):
        abort(404)
    return send_file(path, as_attachment=True,
                     download_name=os.path.basename(path))


@app.get("/healthz")
def healthz():
    return "ok"


@app.get("/favicon.ico")
def favicon():
    # 브라우저 콘솔 404 경고 제거용 빈 응답
    return app.response_class(b"", status=204)


HTML = r"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MEBS OPTICS (GUI v2) - Python</title>
<style>
  :root{
    --bg:#0b1020; --panel:#111827; --panel2:#171f33; --line:#2a3550;
    --tx:#e5e7eb; --dim:#9ca3af; --acc:#60a5fa; --ok:#34d399; --warn:#fbbf24;
  }
  *{box-sizing:border-box}
  body{margin:0;font:14px/1.5 -apple-system,"Segoe UI",Roboto,"Malgun Gothic",sans-serif;
       background:var(--bg);color:var(--tx)}
  header{display:flex;align-items:center;gap:14px;padding:14px 20px;
         border-bottom:1px solid var(--line);background:linear-gradient(90deg,#101a33,#0b1020)}
  header h1{font-size:15px;margin:0;font-weight:600;letter-spacing:.2px}
  header .sub{font-size:12px;color:var(--dim)}
  .wrap{display:grid;grid-template-columns:340px 1fr;gap:16px;padding:16px;
        height:calc(100vh - 56px)}
  .col{min-height:0;overflow:auto}
  .card{background:var(--panel);border:1px solid var(--line);border-radius:10px;
        padding:14px;margin-bottom:14px}
  .card h2{font-size:12px;margin:0 0 10px;color:var(--dim);font-weight:600;
           text-transform:uppercase;letter-spacing:.6px}
  select,input[type=file]{width:100%;background:var(--panel2);color:var(--tx);
    border:1px solid var(--line);border-radius:7px;padding:8px;font-size:13px;margin-bottom:8px}
  button{background:var(--acc);color:#04101f;border:0;border-radius:7px;
         padding:9px 14px;font-size:13px;font-weight:600;cursor:pointer;width:100%}
  button:hover{filter:brightness(1.08)}
  button:disabled{opacity:.45;cursor:not-allowed}
  button.ghost{background:transparent;color:var(--dim);border:1px solid var(--line);font-weight:500}
  .tabs{display:flex;gap:6px;flex-wrap:wrap;margin-bottom:10px}
  .tab{padding:6px 12px;border-radius:7px;background:var(--panel2);
       border:1px solid var(--line);font-size:12.5px;cursor:pointer;color:var(--dim)}
  .tab.on{background:#1d4ed8;border-color:#3b82f6;color:#fff}
  .pane{display:none}
  .pane.on{display:block}
  img.plot{width:100%;border-radius:8px;border:1px solid var(--line);background:#111827}
  table{width:100%;border-collapse:collapse;font-size:13px}
  th,td{padding:7px 10px;border-bottom:1px solid var(--line);text-align:left}
  th{color:var(--dim);font-size:11px;text-transform:uppercase;letter-spacing:.5px}
  td.v{text-align:right;font-family:ui-monospace,Menlo,Consolas,monospace;color:#dbeafe}
  tr:hover td{background:#16203a}
  pre.log{background:#0a0f1d;border:1px solid var(--line);border-radius:8px;
          padding:12px;font-size:12px;line-height:1.55;overflow:auto;max-height:64vh;
          color:#c7d2fe;white-space:pre-wrap;margin:0}
  .status{font-size:12px;color:var(--dim);margin-top:8px;min-height:18px}
  .status.err{color:#fca5a5}
  .status.ok{color:var(--ok)}
  .spin{display:inline-block;width:11px;height:11px;border:2px solid #334155;
        border-top-color:var(--acc);border-radius:50%;animation:sp .7s linear infinite;
        vertical-align:-1px;margin-right:6px}
  @keyframes sp{to{transform:rotate(360deg)}}
  .hint{font-size:11.5px;color:var(--dim);margin-top:6px}
  .files{display:flex;flex-wrap:wrap;gap:6px;margin-top:8px}
  .files a{font-size:11.5px;color:var(--acc);text-decoration:none;
           border:1px solid var(--line);border-radius:6px;padding:4px 8px}
</style>
</head>
<body>
<header>
  <h1>MEBS OPTICS <span style="color:#60a5fa">(GUI v2)</span> — Python</h1>
  <span class="sub">FOFEM 1차 유한요소 &middot; RK4 근축 광선추적 &middot; 5차 스플라인 &middot; 감쇠 최소자승 자동초점</span>
</header>

<div class="wrap">
  <!-- ============ 좌측 ============ -->
  <div class="col">
    <div class="card">
      <h2>1. 필드 계산 &nbsp;<span style="text-transform:none">root.dat → root.axb / .pot</span></h2>
      <select id="meshSel"></select>
      <button id="btnField">필드 계산 실행</button>
      <div class="status" id="stField"></div>
      <div class="files" id="filesField"></div>
      <div class="hint">메시 .dat 파일을 고르세요. .axb / .pot 이 같은 폴더에 생성됩니다.</div>
    </div>

    <div class="card">
      <h2>2. 컬럼 계산 &nbsp;<span style="text-transform:none">Cal(...).DAT → 1차 특성</span></h2>
      <select id="colSel"></select>
      <button id="btnCol">광선추적 실행</button>
      <div class="status" id="stCol"></div>
      <div class="hint">.DAT 옆에 참조하는 .axb / .axv / .pot 파일이 있어야 합니다.</div>
    </div>

    <div class="card">
      <h2>내 파일 업로드</h2>
      <input type="file" id="upload" multiple>
      <button class="ghost" id="btnUp">업로드</button>
      <div class="status" id="stUp"></div>
      <div class="hint">.DAT + .axb / .axv / .pot 을 <b>한꺼번에</b> 올리면 새 작업 폴더에 저장되고 위 목록에 나타납니다.</div>
    </div>

    <div class="card">
      <h2>실행 정보</h2>
      <div class="hint" id="buildInfo">불러오는 중…</div>
    </div>
  </div>

  <!-- ============ 우측 ============ -->
  <div class="col">
    <div class="tabs">
      <div class="tab on" data-p="p-table">1차 특성</div>
      <div class="tab" data-p="p-bz">Bz(z)</div>
      <div class="tab" data-p="p-va">Va(z)</div>
      <div class="tab" data-p="p-rays">광선</div>
      <div class="tab" data-p="p-wa">Wa / Wb</div>
      <div class="tab" data-p="p-log">로그</div>
    </div>

    <div class="pane on" id="p-table">
      <div class="card" style="padding:0">
        <table>
          <thead><tr><th style="padding:10px 12px">항목</th>
                     <th style="padding:10px 12px;text-align:right">값</th></tr></thead>
          <tbody id="tbody"><tr><td colspan="2" style="color:#6b7280">아직 계산 결과가 없습니다.</td></tr></tbody>
        </table>
      </div>
    </div>

    <div class="pane" id="p-bz"><img class="plot" id="imgBz" alt=""></div>
    <div class="pane" id="p-va"><img class="plot" id="imgVa" alt=""></div>
    <div class="pane" id="p-rays"><img class="plot" id="imgRays" alt=""></div>
    <div class="pane" id="p-wa"><img class="plot" id="imgWa" alt=""></div>
    <div class="pane" id="p-log"><pre class="log" id="logBox">로그가 없습니다.</pre></div>
  </div>
</div>

<script>
const $ = s => document.querySelector(s);
let FILES = [];

function setStatus(el, msg, kind, busy){
  el.className = 'status' + (kind ? ' ' + kind : '');
  el.innerHTML = (busy ? '<span class="spin"></span>' : '') + msg;
}

async function loadWorkspace(){
  const r = await fetch('/api/workspace');
  const j = await r.json();
  FILES = j.files || [];
  const meshes = FILES.filter(f => f.kind === 'mesh');
  const cols   = FILES.filter(f => f.kind === 'column');

  const fill = (sel, arr, pick) => {
    sel.innerHTML = '';
    if(!arr.length){ sel.innerHTML = '<option value="">(없음)</option>'; return; }
    arr.forEach(f => {
      const o = document.createElement('option');
      o.value = f.path; o.textContent = f.label;
      sel.appendChild(o);
    });
    const p = pick && arr.find(f => f.label.includes(pick));
    if(p) sel.value = p.path;
  };

  fill($('#meshSel'), meshes, 'CL1.dat');
  fill($('#colSel'), cols, 'Cal(CL1,OL2).DAT');
  $('#buildInfo').textContent =
     `샘플 ${FILES.filter(f=>f.group==='sample').length}개 · 업로드 ${FILES.filter(f=>f.group==='run').length}개`;
}

document.querySelectorAll('.tab').forEach(t => {
  t.onclick = () => {
    document.querySelectorAll('.tab').forEach(x => x.classList.remove('on'));
    document.querySelectorAll('.pane').forEach(x => x.classList.remove('on'));
    t.classList.add('on');
    document.getElementById(t.dataset.p).classList.add('on');
  };
});

function showPlots(plots){
  const map = {bz:'#imgBz', va:'#imgVa', rays:'#imgRays', wa:'#imgWa'};
  for(const k in map){
    if(plots && plots[k]) $(map[k]).src = 'data:image/png;base64,' + plots[k];
  }
}

$('#btnField').onclick = async () => {
  const path = $('#meshSel').value;
  if(!path){ setStatus($('#stField'), '메시 파일을 선택하세요.', 'err'); return; }
  $('#btnField').disabled = true;
  setStatus($('#stField'), '계산 중… (수 초 ~ 수십 초)', '', true);
  $('#filesField').innerHTML = '';
  try{
    const r = await fetch('/api/field', {
      method:'POST', headers:{'Content-Type':'application/json'},
      body: JSON.stringify({path})
    });
    const j = await r.json();
    if(!j.ok){ setStatus($('#stField'), '오류: ' + j.error.split('\n').slice(-3).join(' '), 'err'); }
    else{
      setStatus($('#stField'), '완료', 'ok');
      showPlots(j.plots);
      if(j.curve && j.curve.z){
        $('#tbody').innerHTML = j.log.map(l => {
          const i = l.indexOf(':'); const k = i>0 ? l.slice(0,i) : '정보';
          return `<tr><td>${k}</td><td class="v">${i>0 ? l.slice(i+1).trim() : l}</td></tr>`;
        }).join('');
        document.querySelector('.tab[data-p="p-bz"]').click();
      }
      $('#logBox').textContent = j.log.join('\n');
      $('#filesField').innerHTML = (j.files||[]).map(f =>
        `<a href="/api/download?path=${encodeURIComponent(f.path)}">⤓ ${f.label}</a>`).join('');
    }
  }catch(e){ setStatus($('#stField'), '통신 오류: ' + e, 'err'); }
  $('#btnField').disabled = false;
};

$('#btnCol').onclick = async () => {
  const path = $('#colSel').value;
  if(!path){ setStatus($('#stCol'), '컬럼 .DAT 를 선택하세요.', 'err'); return; }
  $('#btnCol').disabled = true;
  setStatus($('#stCol'), '광선추적 중… (수 초)', '', true);
  try{
    const r = await fetch('/api/column', {
      method:'POST', headers:{'Content-Type':'application/json'},
      body: JSON.stringify({path})
    });
    const j = await r.json();
    if(!j.ok){
      setStatus($('#stCol'), '오류: ' + j.error.split('\n').slice(-3).join(' '), 'err');
      $('#logBox').textContent = j.error;
    } else {
      setStatus($('#stCol'), '완료 · 초점 상태 ' + (j.focus_status || '-'), 'ok');
      $('#tbody').innerHTML = j.rows.map(([k,v]) =>
        `<tr><td>${k}</td><td class="v">${v}</td></tr>`).join('');
      showPlots(j.plots);
      $('#logBox').textContent = (j.log && j.log.length) ? j.log.join('\n') : '(자동초점 로그 없음)';
      document.querySelector('.tab[data-p="p-table"]').click();
    }
  }catch(e){ setStatus($('#stCol'), '통신 오류: ' + e, 'err'); }
  $('#btnCol').disabled = false;
};

$('#btnUp').onclick = async () => {
  const fs = $('#upload').files;
  if(!fs.length){ setStatus($('#stUp'), '파일을 선택하세요.', 'err'); return; }
  const fd = new FormData();
  for(const f of fs) fd.append('files', f);
  setStatus($('#stUp'), '업로드 중…', '', true);
  try{
    const r = await fetch('/api/upload', {method:'POST', body: fd});
    const j = await r.json();
    if(j.ok){
      setStatus($('#stUp'), `${j.saved.length}개 저장 → ${j.dir}`, 'ok');
      await loadWorkspace();
    } else setStatus($('#stUp'), '오류: ' + j.error, 'err');
  }catch(e){ setStatus($('#stUp'), '통신 오류: ' + e, 'err'); }
};

loadWorkspace();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    port = int(os.environ.get("PORT", "8000"))
    print("MEBS OPTICS web GUI  ->  http://0.0.0.0:%d" % port, flush=True)
    app.run(host="0.0.0.0", port=port, threaded=True, debug=False)
