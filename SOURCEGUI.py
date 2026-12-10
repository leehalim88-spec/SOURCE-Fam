import sys
import numpy as np
import math
import re
import copy
import subprocess
import os
import csv
import struct
import time
from itertools import zip_longest
# element_db 파일이 없어도 프로그램이 강제 종료되지 않도록 안전장치 추가
try:
    from element_db import ELEMENT_DATA
except ImportError:
    ELEMENT_DATA = {}

# [필수 라이브러리] pip install PyQt6 matplotlib numpy
from PyQt6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout, 
                             QHBoxLayout, QLabel, QLineEdit, QGroupBox, 
                             QTableWidget, QTableWidgetItem, QPushButton, QHeaderView, 
                             QMessageBox, QFileDialog, QSplitter, QTabWidget, QScrollArea, 
                             QAbstractItemView, QGridLayout, QCheckBox, QFrame, 
                             QMenu, QProgressBar, QSizePolicy, QComboBox, QTextBrowser, QSpinBox)

from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QAction, QColor, QFont, QKeyEvent, QDragEnterEvent, QDropEvent, QIcon, QPixmap

import matplotlib
matplotlib.use('QtAgg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
try:
    # matplotlib 3.5 and later
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar
except ImportError:
    # older matplotlib
    from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar


plt.rcParams['font.family'] = ['Malgun Gothic', 'AppleGothic', 'NanumGothic',
                               'Noto Sans CJK KR', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False     # 마이너스(-) 기호 깨짐 방지

# =============================================================================
# [Custom Toolbar]
# =============================================================================
class MyNavigationToolbar(NavigationToolbar):
    def __init__(self, canvas, parent, coordinates=True):
        super().__init__(canvas, parent, coordinates)
        self.custom_home_callback = None

    def home(self, *args, **kwargs):
        if self.custom_home_callback:
            self.custom_home_callback()
        else:
            super().home(*args, **kwargs)

# =============================================================================
# 0. Worker Threads  (run the Python engine programs, no .exe)
# =============================================================================
if getattr(sys, 'frozen', False):
    APP_DIR = os.path.dirname(os.path.abspath(sys.executable))
else:
    APP_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Numbered names of the engine programs, in the order they are used.
# These are the names shown in the tabs, buttons and messages.
# ---------------------------------------------------------------------------
PROGRAM_ORDER = [
    ('M', '1. SOURCEM.py'),
    ('V', '2. SOURCEV.py'),
    ('T', '3. SOURCET.py'),
    ('A', '4. SOURCEA.py'),
    ('P', '5. SOURCEP.py'),
    ('B', '6. SOURCEB.py'),
]

PROGRAM_NAMES = dict(PROGRAM_ORDER)

# File names to look for, in order.  The numbered name comes first, so the
# programs may be stored either as '2. SOURCEV.py' or as 'SOURCEV.py'.
PROGRAM_FILES = {
    key: [name, name.split('. ', 1)[1]] for key, name in PROGRAM_ORDER
}


def pname(key):
    # Display name of a program: pname('V') -> '2. SOURCEV.py'
    return PROGRAM_NAMES[key]


def engine_script(key):
    # Full path of one of the Python SOURCE programs, looked up by its short
    # key ('M', 'V', 'T', 'A', 'P', 'B').  Both the numbered file name and
    # the plain one are accepted, so the programs can be stored under either
    # name without touching the GUI again.
    candidates = PROGRAM_FILES.get(key)
    if not candidates:
        raise KeyError('unknown engine program: %r' % (key,))
    for name in candidates:
        path = os.path.join(APP_DIR, name)
        if os.path.exists(path):
            return path
    return os.path.join(APP_DIR, candidates[-1])


def run_python_engine(script_path, args, cwd):
    # Start a Python SOURCE program and wait for it.
    # Same subprocess architecture as before, but the program is Python:
    #     python "2. SOURCEV.py" <root>
    # Nothing is typed on stdin, so a program that asks for the root from
    # its command line never blocks waiting for a terminal.
    cmd = [sys.executable, script_path] + [str(a) for a in args]

    env = os.environ.copy()
    env.setdefault('PYTHONIOENCODING', 'utf-8')
    env.setdefault('PYTHONUNBUFFERED', '1')

    creation_flags = subprocess.CREATE_NEW_CONSOLE if sys.platform == 'win32' else 0

    p = subprocess.Popen(
        cmd,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding='utf-8',
        errors='replace',
        cwd=cwd,
        env=env,
        creationflags=creation_flags
    )
    out, err = p.communicate()
    return p.returncode, (out or ""), (err or "")


def engine_log(returncode, stdout_data, stderr_data):
    # A short, readable tail of the engine output for error dialogs.
    parts = ["return code: %s" % returncode]
    tail = (stdout_data or "").strip().splitlines()[-20:]
    if tail:
        parts.append("")
        parts.append("--- output ---")
        parts.extend(tail)
    err_tail = (stderr_data or "").strip().splitlines()[-20:]
    if err_tail:
        parts.append("")
        parts.append("--- errors ---")
        parts.extend(err_tail)
    return "\n".join(parts)


class RunWorker(QThread):
    finished_signal = pyqtSignal(object)
    error_signal = pyqtSignal(str)

    def __init__(self, exe_path, root_name, base_dir, engine):
        super().__init__()
        self.exe_path = exe_path
        self.root_name = root_name
        self.base_dir = base_dir
        self.engine = engine

    def run(self):
        try:
            if not os.path.exists(self.exe_path):
                self.error_signal.emit(pname('V') + " 를 찾을 수 없습니다 (데이터 폴더 확인):\n%s" % self.exe_path)
                return

            dat_file = os.path.join(self.base_dir, "%s.dat" % self.root_name)
            if not os.path.exists(dat_file):
                self.error_signal.emit("입력 파일(.dat)이 없습니다. 저장을 먼저 하세요.\n경로: %s" % dat_file)
                return

            rc, out, err = run_python_engine(self.exe_path, [self.root_name], self.base_dir)

            final_results = {}
            par_path = os.path.join(self.base_dir, "%s.par" % self.root_name)
            if os.path.exists(par_path):
                par_data = self.engine.parse_par_results(par_path)
                if par_data:
                    final_results.update(par_data)

            pot_path = os.path.join(self.base_dir, "%s.pot" % self.root_name)
            if os.path.exists(pot_path):
                pot_matrix = self.engine.parse_pot_results(pot_path)
                if pot_matrix is not None:
                    final_results['pot_matrix'] = pot_matrix

            if final_results:
                self.finished_signal.emit(final_results)
            else:
                self.error_signal.emit(pname('V') + " 실행은 되었으나 결과 파일이 없습니다.\n"
                                       + engine_log(rc, out, err))

        except Exception as e:
            self.error_signal.emit("실행 중 예외 발생:\n%s" % str(e))


class RunTrajectoryWorker(QThread):
    finished_signal = pyqtSignal(list, str)
    error_signal = pyqtSignal(str)

    def __init__(self, exe_path, root_name, base_dir, engine):
        super().__init__()
        self.exe_path = exe_path
        self.root_name = root_name
        self.base_dir = base_dir
        self.engine = engine

    def run(self):
        try:
            if not os.path.exists(self.exe_path):
                self.error_signal.emit(pname('T') + " 를 찾을 수 없습니다 (데이터 폴더 확인):\n%s" % self.exe_path)
                return

            rc, out, err = run_python_engine(self.exe_path, [self.root_name], self.base_dir)

            res_path = os.path.join(self.base_dir, "%s.res" % self.root_name)
            traj_data = []
            if os.path.exists(res_path):
                traj_data = self.engine.parse_traj_results(res_path)

            if not traj_data:
                self.error_signal.emit(pname('T') + " 실행 후 .res 결과를 읽지 못했습니다.\n"
                                       + engine_log(rc, out, err))
                return

            self.finished_signal.emit(traj_data, self.root_name)
        except Exception as e:
            self.error_signal.emit("Trajectory 실행 중 오류: %s" % str(e))


class RunSourceAWorker(QThread):
    finished_signal = pyqtSignal(str, str)
    error_signal = pyqtSignal(str)

    def __init__(self, exe_path, root_name, base_dir):
        super().__init__()
        self.exe_path = exe_path
        self.root_name = root_name
        self.base_dir = base_dir

    def run(self):
        try:
            if not os.path.exists(self.exe_path):
                self.error_signal.emit(pname('A') + " 를 찾을 수 없습니다 (데이터 폴더 확인).\n경로: %s" % self.exe_path)
                return

            rc, out, err = run_python_engine(self.exe_path, [self.root_name], self.base_dir)

            opt_path = os.path.join(self.base_dir, "%s.opt" % self.root_name)
            if not os.path.exists(opt_path):
                self.error_signal.emit(pname('A') + " 실행 후 .opt 결과가 없습니다.\n"
                                       + engine_log(rc, out, err))
                return

            self.finished_signal.emit(pname('A') + " 실행이 완료되었습니다.", self.root_name)
        except Exception as e:
            self.error_signal.emit(pname('A') + " 실행 중 오류: %s" % str(e))


class RunSourcePWorker(QThread):
    finished_signal = pyqtSignal(str)
    error_signal = pyqtSignal(str)

    def __init__(self, exe_path, root_name, base_dir):
        super().__init__()
        self.exe_path = exe_path
        self.root_name = root_name
        self.base_dir = base_dir

    def run(self):
        try:
            if not os.path.exists(self.exe_path):
                self.error_signal.emit(pname('P') + " 를 찾을 수 없습니다 (데이터 폴더 확인).\n경로: %s" % self.exe_path)
                return

            png_path = os.path.join(self.base_dir, "%s_plot.png" % self.root_name)
            rc, out, err = run_python_engine(
                self.exe_path,
                [self.root_name, "--no-window", "--png", png_path],
                self.base_dir
            )

            self.finished_signal.emit(pname('P') + " 실행 완료 (PNG: %s)" % os.path.basename(png_path))
        except Exception as e:
            self.error_signal.emit(pname('P') + " 실행 중 오류: %s" % str(e))


class RunSourceBWorker(QThread):
    finished_signal = pyqtSignal(dict)
    error_signal = pyqtSignal(str)

    def __init__(self, exe_path, root_name, base_dir, max_alpha, step_alpha):
        super().__init__()
        self.exe_path = exe_path
        self.root_name = root_name
        self.base_dir = base_dir
        self.max_alpha = str(max_alpha)
        self.step_alpha = str(step_alpha)

    def run(self):
        try:
            if not os.path.exists(self.exe_path):
                self.error_signal.emit(pname('B') + " 를 찾을 수 없습니다.\n경로: %s" % self.exe_path)
                return

            # The old .exe was driven by typing nine answers on stdin.
            # SOURCEB.py takes the same answers as command line options.
            png_path = os.path.join(self.base_dir, "%s_bright.png" % self.root_name)
            rc, out, err = run_python_engine(
                self.exe_path,
                [self.root_name,
                 "--no-window",
                 "--alref", self.max_alpha,
                 "--dalpha", self.step_alpha,
                 "--png", png_path],
                self.base_dir
            )

            bri_path = os.path.join(self.base_dir, "%s.bri" % self.root_name)
            if os.path.exists(bri_path):
                self.finished_signal.emit({'bri_path': bri_path, 'log': out})
            else:
                self.error_signal.emit(pname('B') + " 실행 완료되었으나 .bri 파일이 없습니다.\n"
                                       + engine_log(rc, out, err))

        except Exception as e:
            self.error_signal.emit(pname('B') + " 실행 중 예외 발생: %s" % str(e))


# =============================================================================
# 1. Physics Engine
# =============================================================================
class SourceMeshEngine:
    def __init__(self):
        self.params_phys = {}
        self.params_space = {}
        self.params_conf = {}
        self.electrodes = []
        self.boundaries = []
        self.mesh_tables = [{'rows': [], 'cols': [], 'data': {}} for _ in range(4)]
        self.grid_z = None
        self.grid_r = None
        self.coarse_rows_idx = [] 
        self.coarse_cols_idx = []
        self.max_aspect_ratio = 0.0
        self.inverted_elements = 0

    def save_ics(self, filepath, p):
        try:
            with open(filepath, 'w', encoding='latin1') as f:
                f.write(f"Maximum arc length         {p.get('max_arc', '0.00029')}\n\n")
                f.write(f"Number of points           {p.get('num_points', '20')}\n\n")
                e_str = f"{p.get('e_min', '0')} {p.get('e_max', '0')} {p.get('e_step', '0')}"
                f.write(f"Energies                   {e_str}\n\n")
                pa_str = f"{p.get('pa_min', '0')} {p.get('pa_max', '0')} {p.get('pa_step', '0')}"
                f.write(f"Polar angles               {pa_str}\n\n")
                aa_str = f"{p.get('aa_min', '0')} {p.get('aa_max', '0')} {p.get('aa_step', '0')}"
                f.write(f"Azimuth angles             {aa_str}\n\n")
                f.write(f"Time step factor           {p.get('time_step', '0.3')}\n\n")
                f.write(f"output energy plane        {p.get('out_plane', '5')}\n")
            return True
        except Exception as e:
            print(f"ICS Save Error: {e}")
            return False

    def save_con(self, filepath, rays, time_step):
        try:
            with open(filepath, 'w', encoding='latin1') as f:
                f.write(f"Rays                 {rays}\n\n")
                f.write(f"Time step factor     {time_step}\n")
            return True
        except Exception as e:
            print(f"CON Save Error: {e}")
            return False

    def parse_opt_results(self, filepath):
        properties, data = [], []
        try:
            with open(filepath, 'r', encoding='latin1') as f:
                lines = f.readlines()
            start_parsing = False
            for line in lines:
                line = line.strip()
                if not line: continue
                if not start_parsing:
                    if "Cathode Current Densities" in line:
                        start_parsing = True
                        continue
                    if "=" in line:
                        parts = line.split('=')
                        if len(parts) == 2:
                            properties.append((parts[0].strip(), parts[1].strip()))
                else:
                    parts = line.split()
                    if len(parts) >= 6:
                        try:
                            float(parts[0])
                            data.append({
                                'Zcathode': float(parts[0]), 'Rcathode': float(parts[1]),
                                'Jc': float(parts[2]), 'Zcross': float(parts[3]),
                                'Slope': float(parts[4]), 'Etype': parts[5]
                            })
                        except ValueError: continue
            return properties, data
        except Exception as e:
            print(f"OPT Parse Error: {e}")
            return [], []

    def parse_bri_results(self, filepath):
        header_info, data_table = {}, []
        try:
            with open(filepath, 'r', encoding='latin1') as f:
                content = f.read()

            def get_val(pattern):
                m = re.search(pattern, content)
                return m.group(1).strip() if m else "N/A"

            header_info['Tc'] = get_val(r"Cathode temperature\s+Tc \( K\) =\s+([\d\.]+)")
            header_info['dV'] = get_val(r"Energy spread\s+dV \(eV\) =\s+([\d\.]+)")
            header_info['Dcross'] = get_val(r"Diameter of crossover\s+Dcross \(um\) =\s+([\d\.]+)")
            header_info['Zcross'] = get_val(r"Position of crossover\s+Zcross \(.*?\) =\s+([-]?[\d\.]+)")
            header_info['Cs'] = get_val(r"Spherical ab coeficient\s+Cs \(mm\) =\s+([-]?[\d\.]+)")
            header_info['Cc'] = get_val(r"Chromatic ab coeficient Cc\(1/2\)\(mm\) =\s+([-]?[\d\.]+)")

            lines = content.splitlines()
            start_idx = -1
            for i, line in enumerate(lines):
                if "(mrad)" in line and "(microamp)" in line:
                    start_idx = i + 1
                    break
            
            if start_idx != -1:
                for line in lines[start_idx:]:
                    parts = line.split()
                    if len(parts) >= 6:
                        try:
                            float(parts[0])
                            data_table.append({
                                'alpha': float(parts[0]), 'current': float(parts[1]),
                                'd_sph': float(parts[2]), 'd_chr': float(parts[3]),
                                'd_eff': float(parts[4]), 'brightness': float(parts[5])
                            })
                        except ValueError: continue
            return header_info, data_table
        except Exception as e:
            print(f"BRI Parse Error: {e}")
            return {}, []

    def parse_traj_results(self, filepath):
        traj_data = []
        try:
            with open(filepath, 'r', encoding='latin1') as f:
                lines = f.readlines()
            is_target = False
            header_found = False
            for line in lines:
                line = line.strip()
                if not line: continue
                if "Computed Trajectory Data at exit plane" in line:
                    is_target = True
                    continue
                if not is_target: continue
                if "dE" in line and "Zexit" in line:
                    header_found = True
                    continue
                if header_found:
                    parts = line.split()
                    if len(parts) >= 6:
                        try:
                            float(parts[0]) 
                            traj_data.append({
                                'dE': float(parts[0]), 'Z': float(parts[1]), 'X': float(parts[2]),
                                'Y': float(parts[3]), 'XSlope': float(parts[4]), 'YSlope': float(parts[5])
                            })
                        except ValueError: break
            return traj_data
        except Exception as e:
            print(f"Res Parse Error: {e}")
            return []

    def parse_ray_file(self, filepath, scale=1000.0, keep_start=50, slope_tol=0.005, max_gap=5.0):
        trajectories = []
        try:
            if not os.path.exists(filepath): return []
            if os.path.getsize(filepath) < 16: return []

            # [수정] 바이너리 값(미터)을 DAT 단위에 맞춰 정확하게 변환합니다.
            dat_unit = self.params_conf.get('Units', 'mm').lower()
            if 'micron' in dat_unit:
                true_scale = 1000000.0  # 0.0058m * 1000000 = 5800um (렌즈 끝까지 정확히 도달!)
            else:
                true_scale = 1000.0     # 0.0058m * 1000 = 5.8mm

            with open(filepath, 'rb') as f:
                while True:
                    chunk = f.read(16)
                    if len(chunk) < 16: break
                    header = struct.unpack('dd', chunk)
                    if header[0] < -1.0e7: break 
                    
                    total_doubles = int(header[0])
                    points_count = total_doubles - 2
                    if points_count <= 0: continue

                    data_bytes = f.read(points_count * 8)
                    if len(data_bytes) < points_count * 8: break
                    
                    coords = struct.unpack(f'{points_count}d', data_bytes)
                    
                    # 콤보박스와 무관하게 실제 크기에 맞는 배율(true_scale)을 곱합니다.
                    raw_z = [val * true_scale for val in coords[0::2]]
                    raw_r = [val * true_scale for val in coords[1::2]]
                    if not raw_z: continue

                    simp_z, simp_r = [raw_z[0]], [raw_r[0]]
                    last_z, last_r = raw_z[0], raw_r[0]
                    last_slope = None
                    
                    for i in range(1, len(raw_z)):
                        curr_z, curr_r = raw_z[i], raw_r[i]
                        
                        if i < keep_start:
                            simp_z.append(curr_z); simp_r.append(curr_r)
                            if (curr_z - raw_z[i-1]) != 0:
                                last_slope = (curr_r - raw_r[i-1]) / (curr_z - raw_z[i-1]) 
                            last_z, last_r = curr_z, curr_r
                            continue

                        dz, dr = curr_z - last_z, curr_r - last_r
                        dist = math.sqrt(dz*dz + dr*dr)
                        
                        should_save = False
                        if i == len(raw_z) - 1: should_save = True
                        elif dist > max_gap: should_save = True
                        elif dz != 0:
                            curr_slope = dr / dz
                            if last_slope is not None:
                                if abs(curr_slope - last_slope) > slope_tol: should_save = True
                            else: should_save = True
                            if should_save: last_slope = curr_slope

                        if should_save:
                            simp_z.append(curr_z); simp_r.append(curr_r)
                            last_z, last_r = curr_z, curr_r
                    
                    trajectories.append((simp_z, simp_r))
            return trajectories
        except Exception as e:
            print(f"Ray File Parse Error: {e}")
            return []

    def parse_eqp_file(self, filepath):
        levels = []
        try:
            if not os.path.exists(filepath): return None
            with open(filepath, 'r', encoding='latin1') as f: lines = f.readlines()
            for line in lines:
                try: levels.append(float(line.strip()))
                except: continue
            if levels: return sorted(list(set(levels)))
            return None
        except: return None               

    def save(self, filepath):
        try:
            with open(filepath, 'w', encoding='latin1') as f:
                f.write(f"Title {self.params_phys.get('Title', '')}\n\n")
                f.write("Cathode\n")
                if self.params_phys.get('RegStart') and self.params_phys.get('RegEnd'):
                    f.write(f"    Region                  {self.params_phys['RegStart']}     {self.params_phys['RegEnd']}\n")
                if self.params_phys.get('Temperature'):
                    f.write(f"    Temperature             {self.params_phys['Temperature']}\n")
                if self.params_phys.get('Work Function'):
                    f.write(f"    Work Function           {self.params_phys['Work Function']}\n")
                if self.params_phys.get('Richardson'):
                    f.write(f"    Richardson constant  {self.params_phys['Richardson']}\n")
                if self.params_phys.get('Emission Edge'):
                    f.write(f"    Emission edge definition  {self.params_phys['Emission Edge']}\n")
                f.write("\n")
                f.write("Space charge\n")
                if self.params_space.get('Rays'): f.write(f"  Rays                          {self.params_space['Rays']}\n")
                if self.params_space.get('Cycles'): f.write(f"  Cycles                        {self.params_space['Cycles']}\n")
                if self.params_space.get('TimeStep'): f.write(f"  Time step factor              {self.params_space['TimeStep']}\n")
                if self.params_space.get('Convergence'): f.write(f"  Convergence                   {self.params_space['Convergence']}\n")
                f.write("\n")
                if self.params_conf.get('Relativity'): f.write(f"Relativity                    {self.params_conf['Relativity']}\n")
                f.write("\n")
                if self.params_conf.get('Units'): f.write(f"Units                         {self.params_conf['Units']}\n")
                f.write("\n")
                if self.params_conf.get('SaveTraj'): f.write(f"Save trajectories           {self.params_conf['SaveTraj']}\n")
                f.write("\n")
                f.write("Rotational Symmetry\n\n")
                f.write("Mesh\n")
                for t_idx, table in enumerate(self.mesh_tables):
                    if not table['rows'] or not table['cols']: continue
                    rows = sorted(list(set(table['rows'])))
                    cols = sorted(list(set(table['cols'])))
                    header = [""] + [str(c) for c in cols]
                    f.write("\t".join(header) + "\n")
                    for r in rows:
                        row_vals = [str(r)]
                        for c in cols:
                            val = table['data'].get((r, c), 0.0)
                            row_vals.append(f"{val:.6g}")
                        f.write("\t".join(row_vals) + "\n")
                    f.write("\n") 
                for e in self.electrodes:
                    f.write(f"   {int(e['Ja']):<4} {int(e['Jb']):<4} {int(e['Ia']):<4} {int(e['Ib']):<4} {float(e['V']):.2f}\n")
                f.write("\n\n")
                self._write_boundary_blocks(f)
            return True
        except Exception as e: print(f"Save Error: {e}"); return False

    # ------------------------------------------------------------------
    # Boundary potentials: SOURCEV reads them as three separate blocks
    # (left edge, axis edge, right edge), so they are written that way.
    # ------------------------------------------------------------------
    def _boundary_mesh_limits(self):
        try:
            t_z = self.mesh_tables[0]
            if not t_z['rows'] or not t_z['cols']:
                return None, None
            # last mesh row is il+1 (radial edge), last column is jl+1 (axial edge)
            return max(t_z['rows']), max(t_z['cols'])
        except Exception:
            return None, None

    def _write_boundary_blocks(self, f):
        rows_max, cols_max = self._boundary_mesh_limits()
        pts = [(int(b['Node']), float(b['V'])) for b in self.boundaries]

        blocks = []
        if rows_max and cols_max and pts:
            cur, stage = [], 0
            for node, v in pts:
                cur.append((node, v))
                if stage == 0 and node == rows_max:
                    blocks.append(cur); cur = []; stage = 1
                elif stage == 1 and node == cols_max:
                    blocks.append(cur); cur = []; stage = 2
            if cur:
                blocks.append(cur)

        if len(blocks) != 3:
            # The table does not carry the block structure (for example when
            # every value was typed by hand), so make one block per edge from
            # the first and last potential of the flat list.
            v_first = pts[0][1] if pts else 0.0
            v_last = pts[-1][1] if pts else 0.0
            rows_max = rows_max or 1
            cols_max = cols_max or 1
            blocks = [
                [(1, v_first), (rows_max, v_first)],
                [(1, v_first), (cols_max, v_last)],
                [(1, v_last), (rows_max, v_last)],
            ]

        for blk in blocks:
            for node, v in blk:
                f.write("     %-8d %.2f\n" % (node, v))

    def load(self, filepath):
        try:
            with open(filepath, 'r', encoding='latin1') as f: content = f.read()
            self._parse_all_params_from_text(content)
            lines = content.splitlines()
            self._parse_mesh_tables_smart(lines)
            self._parse_electrodes_and_boundaries_scan(lines)
            self.rebuild_physical_mesh()
            return True
        except Exception as e: print(f"Load Error: {e}"); return False

    def parse_par_results(self, filepath):
        results = {'potential_z': [], 'potential_v': [], 'cathode_arc': [], 'cathode_j': [], 'summary': []}
        try:
            with open(filepath, 'r', encoding='latin1') as f: content = f.read()
            pot_pattern = r"Z\(millimetres\)\s+V\(Volts\)\s+(.*?)(?=\n\s*[A-Za-z]|\n\n)"
            pot_match = re.search(pot_pattern, content, re.DOTALL)
            if pot_match:
                for line in pot_match.group(1).strip().split('\n'):
                    parts = line.split()
                    if len(parts) >= 2:
                        try:
                            results['potential_z'].append(float(parts[0]))
                            results['potential_v'].append(float(parts[1]))
                        except: continue
            def get_val_ext(keyword):
                pattern = re.escape(keyword) + r".*?=\s*([-]?[\d\.]+)"
                m = re.search(pattern, content, re.IGNORECASE | re.DOTALL)
                return m.group(1).strip() if m else "N/A"
            results['summary'] = [
                ("Total Emission Current (uA)", get_val_ext("Total Emission Current")),
                ("Min Emission Arc Length (nm)", get_val_ext("Minimum Emission arc length")),
                ("Max Emission Arc Length (um)", get_val_ext("Maximum Emission arc length")),
                ("Error of Current (%)", get_val_ext("Error of Current")),
                ("Energy Spread (eV)", get_val_ext("Energy Spread")),
            ]
            j_pattern = r"Cathode Current Density Distribution:.*?Arc Length.*?Mesh.*?\n(.*?)(?=\n\s*[A-Za-z]|\Z)"
            j_match = re.search(j_pattern, content, re.DOTALL)
            if j_match:
                for line in j_match.group(1).strip().split('\n'):
                    parts = line.split()
                    if len(parts) >= 3:
                        try:
                            results['cathode_arc'].append(float(parts[0]))
                            results['cathode_j'].append(float(parts[2]))
                        except: continue
            return results
        except: return None

    def parse_pot_results(self, filepath):
        try:
            with open(filepath, 'r', encoding='latin1') as f: lines = f.readlines()
            data_map = {}
            max_row, max_col = 0, 0
            current_cols = []
            for line in lines:
                line = line.strip()
                if not line: continue
                if re.match(r'^(\s*\d+)+$', line):
                    current_cols = [int(x) for x in line.split()]
                    if current_cols: max_col = max(max_col, max(current_cols))
                    continue
                parts = line.split()
                if len(parts) > 1 and parts[0].isdigit():
                    try:
                        row_idx = int(parts[0])
                        vals = [float(x) for x in parts[1:]]
                        for k, val in enumerate(vals):
                            if k < len(current_cols):
                                col_idx = current_cols[k]
                                data_map[(row_idx, col_idx)] = val
                                max_row = max(max_row, row_idx)
                    except: continue
            if not data_map: return None
            pot_matrix = np.full((max_row + 1, max_col + 1), np.nan)
            for (r, c), v in data_map.items():
                pot_matrix[r, c] = v
            return pot_matrix
        except: return None

    def _parse_all_params_from_text(self, text):
        def get_val(p): m = re.search(p, text, re.IGNORECASE); return m.group(1).strip() if m else ""
        self.params_phys = {
            'Title': get_val(r"Title\s+(.*)"), 
            'RegStart': "", 
            'RegEnd': "", 
            'Temperature': get_val(r"Temperature\s+([\d\.]+)"), 
            'Work Function': get_val(r"Work Function\s+([\d\.]+)"), 
            'Richardson': get_val(r"Richardson constant\s+([\d\.]+)"),
            'Emission Edge': get_val(r"Emission[\s_]*edge[\s_]*definition\s+([\d\.]+)")
        }
        reg = re.search(r"Region\s+(\d+)\s+(\d+)", text, re.IGNORECASE)
        if reg: self.params_phys['RegStart'], self.params_phys['RegEnd'] = reg.group(1), reg.group(2)
        
        # 레이 값이 비어있으면 "30"을 기본으로 넣도록 수정
        rays_val = get_val(r"Rays\s+(\d+)")
        self.params_space = {
            'Rays': rays_val if rays_val else "30", 
            'Cycles': get_val(r"Cycles\s+(\d+)"), 
            'TimeStep': get_val(r"Time step factor\s+([\d\.]+)"), 
            'Convergence': get_val(r"Convergence\s+([\d\.]+)")
        }
        self.params_conf = {'Relativity': get_val(r"Relativity\s+(on|off)"), 'Units': get_val(r"Units\s+(mm|micron)"), 'SaveTraj': get_val(r"Save trajectories\s+(on|off)")}


    def _parse_mesh_tables_smart(self, lines):
        self.mesh_tables = [{'rows': [], 'cols': [], 'data': {}} for _ in range(4)]
        start_idx = -1
        for i, line in enumerate(lines):
            if "Mesh" in line: start_idx = i + 1; break
        if start_idx == -1: return
        clean_lines = [l.strip() for l in lines[start_idx:] if l.strip()]
        table_idx, i = -1, 0
        current_cols = []
        while i < len(clean_lines):
            line = clean_lines[i]
            parts = line.split()
            is_header = False
            try:
                nums = [float(x) for x in parts]
                if int(nums[0]) == 1 and len(nums) >= 2 and all(x.is_integer() for x in nums):
                    if table_idx == -1 or len(self.mesh_tables[table_idx]['rows']) > 0: is_header = True
            except: pass
            if is_header:
                table_idx += 1; 
                if table_idx > 3: break
                raw_cols = [int(float(x)) for x in parts]
                current_cols = raw_cols[1:] if len(raw_cols) >= 2 and raw_cols[0] == 1 and raw_cols[1] == 1 else raw_cols
                self.mesh_tables[table_idx]['cols'] = current_cols
                i += 1; continue
            if table_idx >= 0:
                tokens, temp_i = [], i
                while temp_i < len(clean_lines):
                    sub_parts = clean_lines[temp_i].split()
                    try:
                        sp_nums = [float(x) for x in sub_parts]
                        if len(current_cols) > 6 and len(sp_nums) in [2, 5]: break
                    except: pass
                    tokens.extend(sub_parts)
                    if len(tokens) >= len(current_cols) + 1: break
                    temp_i += 1
                if len(tokens) >= len(current_cols) + 1:
                    try:
                        r_idx = int(float(tokens[0]))
                        vals = [float(x) for x in tokens[1 : len(current_cols)+1]]
                        if r_idx not in self.mesh_tables[table_idx]['rows']: self.mesh_tables[table_idx]['rows'].append(r_idx)
                        for c_i, val in enumerate(vals): self.mesh_tables[table_idx]['data'][(r_idx, current_cols[c_i])] = val
                        i = temp_i + 1; continue
                    except: i += 1
                else: i += 1
            else: i += 1

    def _parse_electrodes_and_boundaries_scan(self, lines):
        self.electrodes, self.boundaries, mesh_found = [], [], False
        for line in lines:
            if "Mesh" in line: mesh_found = True; continue
            if not mesh_found: continue
            try:
                parts = line.split()
                if not parts: continue
                nums = [float(x) for x in parts]
                if len(nums) == 5 and all(x.is_integer() for x in nums[:4]):
                    self.electrodes.append({'Ja': int(nums[0]), 'Jb': int(nums[1]), 'Ia': int(nums[2]), 'Ib': int(nums[3]), 'V': nums[4]})
                elif len(nums) == 2 and nums[0].is_integer():
                    if nums[0] == 1 and nums[1].is_integer() and nums[1] > 0: continue
                    self.boundaries.append({'Node': int(nums[0]), 'V': nums[1]})
            except: continue


    # =====================================================================
    # [수정된 핵심 로직: C코드 수학 모델 완벽 이식]
    # =====================================================================
    def rebuild_physical_mesh(self):
        t_z = self.mesh_tables[0]
        if not t_z['rows']: return
        rows, cols = sorted(t_z['rows']), sorted(t_z['cols'])
        try:
            max_r, max_c = rows[-1], cols[-1]
            self.grid_z, self.grid_r = np.full((max_r + 1, max_c + 1), np.nan), np.full((max_r + 1, max_c + 1), np.nan)
            self.coarse_rows_idx, self.coarse_cols_idx = rows, cols
        except: return

        # 1. 원본 Z, R 좌표 로드
        for r in rows:
            for c in cols:
                z_val, r_val = t_z['data'].get((r,c), np.nan), self.mesh_tables[1]['data'].get((r,c), np.nan)
                if not np.isnan(z_val): self.grid_z[r, c] = z_val
                if not np.isnan(r_val): self.grid_r[r, c] = r_val
                
        # 2. 중심축(Axis) 팁 곡률 표면 보정
        if len(rows) >= 2:
            axis_row = rows[-1]       # C코드 기준 : iaxis
            target_row = rows[-2]     # C코드 기준 : iaxis-1 (곡률 반영될 팁 표면)

            for c in cols:
                # 팁 표면 줄에서 rcz 값 가져오기
                rc = self.mesh_tables[2]['data'].get((target_row, c), 0.0)
                if rc != 0.0:
                    z_at_axis = self.grid_z[axis_row, c]
                    zc0 = z_at_axis - rc 
                    signrc = 1.0 if rc > 0.0 else -1.0
                    
                    z_target = self.grid_z[target_row, c]
                    r_target = self.grid_r[target_row, c]
                    
                    if not np.isnan(z_target) and not np.isnan(r_target):
                        if r_target > abs(rc):
                            self.grid_r[target_row, c] = abs(rc)
                            r_target = abs(rc)
                        try:
                            sag = math.sqrt(max(0.0, rc*rc - r_target*r_target))
                            self.grid_z[target_row, c] = zc0 + sag * signrc
                        except: pass
        
        # 3. 내부 메쉬(Coons Patch) 생성
        for i in range(len(rows) - 1):
            for j in range(len(cols) - 1):
                self._interpolate_patch(rows[i], rows[i+1], cols[j], cols[j+1])
        self.check_mesh_validity(silent=True)


    def _interpolate_patch(self, ia, ib, ja, jb):
        def get(t_idx, r, c): 
            if t_idx == 0: return self.grid_z[r, c]
            if t_idx == 1: return self.grid_r[r, c]
            return self.mesh_tables[t_idx]['data'].get((r,c), np.nan)
            
        # [수정 1] 원본 C코드의 방향성에 맞춘 완벽한 좌표 매핑
        # zaa(상단좌측), zab(상단우측), zba(하단좌측), zbb(하단우측)
        zaa, zab, zba, zbb = get(0, ia, ja), get(0, ia, jb), get(0, ib, ja), get(0, ib, jb)
        raa, rab, rba, rbb = get(1, ia, ja), get(1, ia, jb), get(1, ib, ja), get(1, ib, jb)
        if np.isnan([zaa, zab, zba, zbb, raa, rab, rba, rbb]).any(): return
        
        rcl, rcr = get(2, ia, ja), get(2, ia, jb)
        rct, rcb = get(3, ia, ja), get(3, ib, ja)
        rcl = rcl if not np.isnan(rcl) else 0.0; rcr = rcr if not np.isnan(rcr) else 0.0
        rct = rct if not np.isnan(rct) else 0.0; rcb = rcb if not np.isnan(rcb) else 0.0
        
        # [수정 2] ax 계산: 축(Axis) 곡률을 기반으로 지수 간격(Exponential spacing) 계산
        ax = 0.0
        rows = sorted(self.mesh_tables[0]['rows'])
        if len(rows) >= 2:
            axis_row = rows[-1]
            target_row = rows[-2]
            
            rc1 = get(2, target_row, ja)
            rc2 = get(2, target_row, jb)
            rc1 = rc1 if not np.isnan(rc1) else 0.0
            rc2 = rc2 if not np.isnan(rc2) else 0.0
            
            if rc1 > 0.0 and rc2 > 0.0:
                z10 = self.grid_z[axis_row, ja] - rc1
                z20 = self.grid_z[axis_row, jb] - rc2
                if abs(z10 - z20) < 0.001 * rc2:
                    denom_j = float(jb - ja)
                    if denom_j > 0:
                        ax = math.pow((rc2 / rc1), 1.0 / denom_j)

        # [수정 3] Coons Patch 보정점 계산: p1z0~p3z1
        p1z0, p1r0 = self._sl_or_ca(zaa, raa, zab, rab, rct, 0.0, -1.0)
        p1z1, p1r1 = self._sl_or_ca(zaa, raa, zab, rab, rct, 1.0, -1.0)
        p3z0, p3r0 = self._sl_or_ca(zba, rba, zbb, rbb, rcb, 0.0, -1.0)
        p3z1, p3r1 = self._sl_or_ca(zba, rba, zbb, rbb, rcb, 1.0, -1.0)

        denom_j, denom_i = float(jb - ja), float(ib - ia)
        for j in range(ja, jb + 1):
            if ax == 0.0: 
                u = float(j - ja) / denom_j if denom_j else 0
            else:
                dj = j - ja
                if dj % 2 == 0:  
                    rx = rc1 * math.pow(ax, float(dj))
                else:            
                    rx = 0.5 * rc1 * (math.pow(ax, float(dj - 1)) + math.pow(ax, float(dj + 1)))
                u = (rx - rc1) / (rc2 - rc1) if (rc2 - rc1) != 0 else 0

            # p1=윗변(rct), p3=아랫변(rcb)
            p1z, p1r = self._sl_or_ca(zaa, raa, zab, rab, rct, u, -1.0)
            p3z, p3r = self._sl_or_ca(zba, rba, zbb, rbb, rcb, u, -1.0)
            
            for i in range(ia, ib + 1):
                # [핵심] C코드의 파라미터 v는 1.0에서 0.0으로 감소하며 계산되어야 상하 반전이 풀림
                v = 1.0 - (float(i - ia) / denom_i) if denom_i else 1.0
                
                # p2=좌측변(rcl), p4=우측변(rcr)
                p2z, p2r = self._sl_or_ca(zba, rba, zaa, raa, rcl, v, 1.0)
                p4z, p4r = self._sl_or_ca(zbb, rbb, zab, rab, rcr, v, 1.0)
                
                # 정밀 뺄셈(보정점) 계산
                c_z = ((1.0 - v) * p3z0 + v * p1z0) * (1.0 - u) + ((1.0 - v) * p3z1 + v * p1z1) * u
                c_r = ((1.0 - v) * p3r0 + v * p1r0) * (1.0 - u) + ((1.0 - v) * p3r1 + v * p1r1) * u
                
                # 최종 좌표 대입 (v와 1-v의 위치가 꼬임 해제의 핵심)
                self.grid_z[i, j] = (1.0 - v) * p3z + v * p1z + (1.0 - u) * p2z + u * p4z - c_z
                self.grid_r[i, j] = (1.0 - v) * p3r + v * p1r + (1.0 - u) * p2r + u * p4r - c_r

    def _sl_or_ca(self, z1, r1, z2, r2, rc, t, slt):
        if abs(rc) < 1e-12: 
            return z1 + (z2-z1)*t, r1 + (r2-r1)*t
            
        dx, dy = z2-z1, r2-r1
        dist = math.sqrt(dx*dx + dy*dy)
        if dist == 0: 
            return z1, r1
            
        val = rc*rc - 0.25*dist*dist
        sag = math.sqrt(max(0.0, val))
        
        zm, rm = 0.5*(z1+z2), 0.5*(r1+r2)
        signrc = 1.0 if rc > 0.0 else -1.0
        
        cen_z = zm - signrc * slt * sag * (dy/dist)
        cen_r = rm + signrc * slt * sag * (dx/dist)
        
        ang1 = math.atan2(r1 - cen_r, z1 - cen_z)
        ang2 = math.atan2(r2 - cen_r, z2 - cen_z)
        
        # 180도 부근 역전(Inversion) 방지 완벽 대응 (C코드와 100% 일치)
        diff = abs(ang2 - ang1)
        if diff > 1.01 * math.pi:
            if ang1 < 0.0: ang1 += 2.0 * math.pi
            if ang2 < 0.0: ang2 += 2.0 * math.pi
        elif diff >= 0.99 * math.pi:
            if slt > 0.0:
                if rc > 0.0 and ang1 > 0.0: ang1 -= 2.0 * math.pi
                if rc < 0.0 and ang1 < 0.0: ang1 += 2.0 * math.pi
            elif slt < 0.0:
                if rc > 0.0 and ang1 < 0.0: ang1 += 2.0 * math.pi
                if rc < 0.0 and ang1 > 0.0: ang1 -= 2.0 * math.pi
                
        # [중요] C코드 원본에는 없으나 Python에서 atan2 특성상 필요한 꼬임 방지 안전장치
        if abs(ang2 - ang1) > math.pi:
            if ang2 > ang1: ang1 += 2.0 * math.pi
            else: ang2 += 2.0 * math.pi
                
        ang = ang1 + (ang2 - ang1) * t
        return cen_z + abs(rc)*math.cos(ang), cen_r + abs(rc)*math.sin(ang)


    def check_mesh_validity(self, silent=False):
        self.max_aspect_ratio = 0.0
        self.inverted_elements = 0
        self.worst_element_poly = None  

        if self.grid_z is None: return
        rows, cols = self.grid_z.shape
        for i in range(rows - 1):
            for j in range(cols - 1):
                z = [self.grid_z[i,j], self.grid_z[i,j+1], self.grid_z[i+1,j+1], self.grid_z[i+1,j]]
                r = [self.grid_r[i,j], self.grid_r[i,j+1], self.grid_r[i+1,j+1], self.grid_r[i+1,j]]
                
                if np.isnan(z).any(): continue
                
                cp = (z[1]-z[0])*(r[3]-r[0]) - (r[1]-r[0])*(z[3]-z[0])
                if cp < 0: self.inverted_elements += 1
                
                s1, s2 = math.hypot(z[1]-z[0], r[1]-r[0]), math.hypot(z[3]-z[0], r[3]-r[0])
                if s1 > 0 and s2 > 0:
                    ar = max(s1/s2, s2/s1)
                    if ar > self.max_aspect_ratio:
                        self.max_aspect_ratio = ar
                        self.worst_element_poly = (z, r) 

    def add_mesh_column_logic(self, c1, c2):
        new_c = (c1 + c2) // 2
        if new_c == c1 or new_c == c2: return False, "Index Error"
        if new_c in self.mesh_tables[0]['cols']: return False, "Exists"
        for t_idx in range(4):
            table = self.mesh_tables[t_idx]
            table['cols'].append(new_c); table['cols'].sort()
            for r in table['rows']:
                v1 = table['data'].get((r, c1)); v2 = table['data'].get((r, c2))
                if v1 is not None and v2 is not None: table['data'][(r, new_c)] = (v1 + v2) / 2.0
        self.rebuild_physical_mesh()
        return True, new_c

    def add_mesh_row_logic(self, r1, r2):
        new_r = (r1 + r2) // 2
        if new_r == r1 or new_r == r2: return False, "Index Error"
        if new_r in self.mesh_tables[0]['rows']: return False, "Exists"
        for t_idx in range(4):
            table = self.mesh_tables[t_idx]
            table['rows'].append(new_r); table['rows'].sort()
            for c in table['cols']:
                v1 = table['data'].get((r1, c)); v2 = table['data'].get((r2, c))
                if v1 is not None and v2 is not None: table['data'][(new_r, c)] = (v1 + v2) / 2.0
        self.rebuild_physical_mesh()
        return True, new_r

    def remove_mesh_column_logic(self, c_idx):
        if len(self.mesh_tables[0]['cols']) <= 2: return False
        if c_idx not in self.mesh_tables[0]['cols']: return False
        for t_idx in range(4):
            table = self.mesh_tables[t_idx]
            if c_idx in table['cols']:
                table['cols'].remove(c_idx)
                keys_to_del = [k for k in table['data'] if k[1] == c_idx]
                for k in keys_to_del: del table['data'][k]
        self.rebuild_physical_mesh()
        return True

    def remove_mesh_row_logic(self, r_idx):
        if len(self.mesh_tables[0]['rows']) <= 2: return False
        if r_idx not in self.mesh_tables[0]['rows']: return False
        for t_idx in range(4):
            table = self.mesh_tables[t_idx]
            if r_idx in table['rows']:
                table['rows'].remove(r_idx)
                keys_to_del = [k for k in table['data'] if k[0] == r_idx]
                for k in keys_to_del: del table['data'][k]
        self.rebuild_physical_mesh()
        return True

    def rename_mesh_col(self, old_c, new_c):
        if new_c in self.mesh_tables[0]['cols'] or old_c == new_c: return False
        for t in self.mesh_tables:
            if old_c in t['cols']:
                t['cols'].remove(old_c)
                t['cols'].append(new_c)
                t['cols'].sort()
                new_data = {}
                for (r, c), v in t['data'].items():
                    if c == old_c: new_data[(r, new_c)] = v
                    else: new_data[(r, c)] = v
                t['data'] = new_data
        self.rebuild_physical_mesh()
        return True

    def rename_mesh_row(self, old_r, new_r):
        if new_r in self.mesh_tables[0]['rows'] or old_r == new_r: return False
        for t in self.mesh_tables:
            if old_r in t['rows']:
                t['rows'].remove(old_r)
                t['rows'].append(new_r)
                t['rows'].sort()
                new_data = {}
                for (r, c), v in t['data'].items():
                    if r == old_r: new_data[(new_r, c)] = v
                    else: new_data[(r, c)] = v
                t['data'] = new_data
        self.rebuild_physical_mesh()
        return True
        
        
        
        
        

# =============================================================================
# 2. GUI
# =============================================================================
class SourceGUI_Final_v17_12(QMainWindow):
    def __init__(self):
        super().__init__()
        self.engine = SourceMeshEngine()
        self.selected_elec_idx = -1
        self.scale_bar_artists = []
        self.is_updating_table = False
        self.undo_stack = [] 
        self.drag_active = False
        self.drag_node = None
        self.pan_active = False
        self.pan_start_xy = None
        self.pan_start_xlim = None
        self.pan_start_ylim = None
        self.pan_ax = None
        self.selected_nodes = [] 
        self.current_filepath = None 
        self.last_results = None
        self.last_trajectories = [] 
        self.cached_ray_data = None
        
        self.pot_mode = 0 
        self.cbar = None  
        self.cax = None 
        self.ax_pot = None 
        self.ax_cat = None 
        self.opt_data_cache = None
        self.opt_axes = {}
        self.simulation_finished_flag = False
        self.is_direct_running = False
        self.measure_active = False
        self.measure_start = None
        self.measure_line = None
        self.measure_text = None
        
        self.init_ui()
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        
    def init_ui(self):
        self.setWindowTitle("SOURCE Familiy Editor v2.5 - Created by [HaRim Lee (KRISS)]")
        self.resize(1800, 1000)

        
        # ====== [여기에 상태 표시줄 및 로딩바 추가] ======
        self.status_label = QLabel("Ready")
        self.progress_bar = QProgressBar()
        self.progress_bar.setVisible(False)
        self.progress_bar.setMaximumWidth(200)
        self.statusBar().addWidget(self.status_label)
        self.statusBar().addPermanentWidget(self.progress_bar)

        
        # [수정] 아래 두 줄을 반드시 추가해야 합니다!
        self.main_tabs = QTabWidget()      # 1. 탭 위젯 생성
        self.setCentralWidget(self.main_tabs) # 2. 메인 윈도우의 중앙 위젯으로 설정
               
        # --- TAB 1: Mesh 구성 ---
        self.tab_mesh_config = QWidget()
        self.main_tabs.addTab(self.tab_mesh_config, pname('M'))
        mesh_layout = QHBoxLayout(self.tab_mesh_config)
        splitter_h = QSplitter(Qt.Orientation.Horizontal)
        mesh_layout.addWidget(splitter_h)

        left_scroll = QScrollArea()
        left_scroll.setWidgetResizable(True)
        left_scroll.setMinimumWidth(430); left_scroll.setMaximumWidth(480)
        left_widget = QWidget(); self.left_layout = QVBoxLayout(left_widget)
        
        self._create_cathode_group()
        self._add_param_group("Space Charge & Config", [('Rays','Rays'),('Cycles','Cycles'),('TimeStep','Step'),('Convergence','Conv'),('Relativity','Relativity'),('Units','Units'),('SaveTraj','SaveTraj')])
        self.table_elec = self._add_table_group("Electrodes", ["Ja","Jb","Ia","Ib","V"], stretch=1)
        self.table_elec.itemChanged.connect(self.on_elec_data_changed)
        self.table_elec.itemSelectionChanged.connect(self.on_electrode_select)
        self.table_bound = self._add_table_group("Boundaries", ["Node","V"], stretch=2)
        self.table_bound.itemChanged.connect(self.on_bound_data_changed)
        
        btn_layout = QHBoxLayout()
        btn_load = QPushButton("Load DAT"); btn_load.clicked.connect(self.load_file_dialog)
        btn_save = QPushButton("Save DAT"); btn_save.clicked.connect(self.save_file_dialog)
        self.btn_run = QPushButton("Run " + pname('V')); self.btn_run.setStyleSheet("background-color: #28a745; color: white; font-weight: bold; height: 35px;")
        self.btn_run.clicked.connect(self.run_simulation)
        self.btn_direct_run = QPushButton("Direct Run All"); self.btn_direct_run.setStyleSheet("background-color: #dc3545; color: white; font-weight: bold; height: 35px;")
        self.btn_direct_run.clicked.connect(self.start_direct_run)
        
        btn_layout.addWidget(btn_load); btn_layout.addWidget(btn_save); btn_layout.addWidget(self.btn_run); btn_layout.addWidget(self.btn_direct_run)
        self.left_layout.addLayout(btn_layout, 0)
        left_scroll.setWidget(left_widget); splitter_h.addWidget(left_scroll)
        
        right_panel = QWidget(); right_layout = QVBoxLayout(right_panel); right_layout.setContentsMargins(0,0,0,0)
        splitter_v = QSplitter(Qt.Orientation.Vertical)
        plot_widget = QWidget(); plot_vbox = QVBoxLayout(plot_widget); tb_layout = QHBoxLayout()
        
        self.fig = Figure(facecolor='white')
        self.canvas = FigureCanvas(self.fig); self.ax = self.fig.add_subplot(111)
        
        self.toolbar = MyNavigationToolbar(self.canvas, self)
        self.toolbar.custom_home_callback = self.reset_mesh_view

        self.cax = self.fig.add_axes([0.15, 0.08, 0.7, 0.03])
        self.cax.set_visible(False)
        self.cax.set_navigate(False) 

        self.annot = self.ax.annotate("", xy=(0,0), xytext=(15,15), textcoords="offset points",
                                      bbox=dict(boxstyle="round", fc="w", alpha=0.9),
                                      arrowprops=dict(arrowstyle="->"))
        self.annot.set_visible(False)

        # [NEW] 1:1 비율 고정 토글 버튼 추가
        self.chk_aspect = QCheckBox("1:1 Ratio")
        self.chk_aspect.setChecked(False) # 기본은 꽉 차게(Auto) 설정
        self.chk_aspect.setStyleSheet("font-weight: bold;")
        self.chk_aspect.toggled.connect(lambda: self.plot_mesh(preserve_view=False))

        self.chk_fine = QCheckBox("Show Fine Mesh"); self.chk_fine.setChecked(True)
        self.chk_fine.toggled.connect(lambda: self.plot_mesh(preserve_view=True))
        
        self.chk_show_pot = QCheckBox("Show Pot Map"); self.chk_show_pot.setStyleSheet("color: blue; font-weight: bold;")
        self.chk_show_pot.toggled.connect(lambda: self.plot_mesh(preserve_view=True))
        
        btn_undo = QPushButton("Undo"); btn_undo.clicked.connect(self.undo_last_action)
        btn_linear = QPushButton("Linear"); btn_linear.clicked.connect(self.make_linear_interp)
        btn_add_v_line = QPushButton("+V Line"); btn_add_v_line.clicked.connect(self.add_vertical_line)
        btn_add_h_line = QPushButton("+H Line"); btn_add_h_line.clicked.connect(self.add_horizontal_line)
        btn_del_v_line = QPushButton("-V Line"); btn_del_v_line.clicked.connect(self.delete_vertical_line)
        btn_del_h_line = QPushButton("-H Line"); btn_del_h_line.clicked.connect(self.delete_horizontal_line)

        # === 이 위치에 아래 코드를 삽입하세요 ===
        self.lbl_mesh_warn = QLabel("Aspect: OK")
        self.lbl_mesh_warn.setStyleSheet("color: green; font-weight: bold; padding: 0 10px;")
        btn_diagnose = QPushButton("🔍 진단"); btn_diagnose.clicked.connect(self.diagnose_mesh_safety)
        btn_smart_split = QPushButton("✨ Z축 스마트 분할")
        btn_smart_split.setStyleSheet("background-color: #ffc107; font-weight: bold;")
        btn_smart_split.clicked.connect(self.smart_z_split)
        # ==================================

        
        self.le_dz, self.le_dr = QLineEdit("0.0"), QLineEdit("0.0")
        self.le_dz.setFixedWidth(40); self.le_dr.setFixedWidth(40)
        btn_move_nodes = QPushButton("Move"); btn_move_nodes.clicked.connect(self.move_selected_nodes_batch)
        
        tb_layout.addWidget(self.toolbar)
        tb_layout.addWidget(self.chk_aspect)
        tb_layout.addWidget(self.chk_fine)
        tb_layout.addWidget(self.chk_show_pot) 
        tb_layout.addWidget(QLabel("|"))
        tb_layout.addWidget(btn_undo)
        tb_layout.addWidget(btn_linear)
        tb_layout.addWidget(btn_add_v_line)
        tb_layout.addWidget(btn_add_h_line)
        tb_layout.addWidget(btn_del_v_line)
        tb_layout.addWidget(btn_del_h_line)
        
        # === 이 위치에 아래 코드를 삽입하세요 ===
        tb_layout.addWidget(QLabel("|"))
        tb_layout.addWidget(self.lbl_mesh_warn)
        tb_layout.addWidget(btn_diagnose)
        tb_layout.addWidget(btn_smart_split)
        # ==================================
        
        tb_layout.addWidget(QLabel("dZ/dR:"))
        tb_layout.addWidget(self.le_dz)
        tb_layout.addWidget(self.le_dr)
        tb_layout.addWidget(btn_move_nodes)
        
        plot_vbox.addLayout(tb_layout); plot_vbox.addWidget(self.canvas); splitter_v.addWidget(plot_widget)
        self.mesh_tabs = QTabWidget()
        self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr = self._create_mesh_table(), self._create_mesh_table(), self._create_mesh_table(), self._create_mesh_table()
        for i, t in enumerate([self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr]): t.itemChanged.connect(lambda item, idx=i: self.on_mesh_cell_changed(item, idx))
        self.mesh_tabs.addTab(self.tab_z, "Z Coords"); self.mesh_tabs.addTab(self.tab_r, "R Coords"); self.mesh_tabs.addTab(self.tab_rcz, "Side Curv"); self.mesh_tabs.addTab(self.tab_rcr, "Top Curv")
        splitter_v.addWidget(self.mesh_tabs); splitter_v.setSizes([600, 400])
        right_layout.addWidget(splitter_v); splitter_h.addWidget(right_panel); splitter_h.setSizes([450, 1350])

        # --- TAB 2: 분석 & Trajectory Setup ---
        self.tab_sourcev_ana = QWidget()
        self.main_tabs.addTab(self.tab_sourcev_ana, pname('V'))
        ana_main_layout = QVBoxLayout(self.tab_sourcev_ana)
        self.ana_splitter = QSplitter(Qt.Orientation.Horizontal)
        ana_main_layout.addWidget(self.ana_splitter)
        left_res_widget = QWidget(); left_res_vbox = QVBoxLayout(left_res_widget)
        self.summary_table = QTableWidget(0, 2); self.summary_table.setHorizontalHeaderLabels(["항목", "계산 결과"])
        self.summary_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.summary_table.setAlternatingRowColors(True)
        left_res_vbox.addWidget(QLabel("<b>[" + pname('V') + "] Summary</b>")); left_res_vbox.addWidget(self.summary_table)
        self.traj_table = QTableWidget(0, 6); self.traj_table.setHorizontalHeaderLabels(["dE", "Exit Z", "Exit X", "Exit Y", "Slope X", "Slope Y"])
        self.traj_table.setAlternatingRowColors(True)
        left_res_vbox.addWidget(QLabel("<b>[" + pname('T') + "] Trajectory Results (Text)</b>")); left_res_vbox.addWidget(self.traj_table)
        self.ana_splitter.addWidget(left_res_widget)
        right_ana_widget = QWidget(); right_ana_vbox = QVBoxLayout(right_ana_widget)
        self.ana_plot_area = QWidget(); self.ana_plot_vbox = QVBoxLayout(self.ana_plot_area)
        self.btn_ana_layout = QHBoxLayout()
        self.btn_pot_orig = QPushButton("Original"); self.btn_pot_orig.clicked.connect(lambda: self.set_pot_mode(0))
        self.btn_pot_d1 = QPushButton("1st Deriv"); self.btn_pot_d1.clicked.connect(lambda: self.set_pot_mode(1))
        self.btn_pot_d2 = QPushButton("2nd Deriv"); self.btn_pot_d2.clicked.connect(lambda: self.set_pot_mode(2))
        self.btn_export = QPushButton("Export All CSV"); self.btn_export.clicked.connect(self.export_analysis_data)
        self.btn_ana_layout.addWidget(self.btn_pot_orig); self.btn_ana_layout.addWidget(self.btn_pot_d1); self.btn_ana_layout.addWidget(self.btn_pot_d2)
        self.btn_ana_layout.addStretch(); self.btn_ana_layout.addWidget(self.btn_export)
        self.ana_plot_vbox.addLayout(self.btn_ana_layout)
        self.ana_fig = Figure(facecolor='white', tight_layout=True); self.ana_canvas = FigureCanvas(self.ana_fig)
        self.ana_plot_vbox.addWidget(self.ana_canvas); right_ana_vbox.addWidget(self.ana_plot_area)
        self.traj_setup_frame = QFrame(); self.traj_setup_frame.setFrameShape(QFrame.Shape.StyledPanel); self.traj_setup_frame.setStyleSheet("background-color: #F0F0F0; border: 2px solid #888; border-radius: 5px; margin-top: 10px;")
        traj_setup_layout = QHBoxLayout(self.traj_setup_frame); input_grid = QGridLayout(); self.traj_inputs = {}
        def add_t_inp(row, col, label, key, default):
            l = QLabel(label); l.setStyleSheet("border: none;"); l.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            le = QLineEdit(default); le.setStyleSheet("background-color: white;")
            input_grid.addWidget(l, row, col); input_grid.addWidget(le, row, col+1); self.traj_inputs[key] = le
        add_t_inp(0, 0, "Max Arc Len:", "max_arc", "0.00029"); add_t_inp(0, 2, "Points:", "num_points", "20"); add_t_inp(0, 4, "Time Step:", "time_step", "0.3")
        add_t_inp(1, 0, "Energies (Min):", "e_min", "0"); add_t_inp(1, 2, "Max:", "e_max", "0"); add_t_inp(1, 4, "Step:", "e_step", "0")
        add_t_inp(2, 0, "Polar Ang (Min):", "pa_min", "0"); add_t_inp(2, 2, "Max:", "pa_max", "0"); add_t_inp(2, 4, "Step:", "pa_step", "0")
        add_t_inp(3, 0, "Azimuth (Min):", "aa_min", "0"); add_t_inp(3, 2, "Max:", "aa_max", "0"); add_t_inp(3, 4, "Step:", "aa_step", "0")
        add_t_inp(4, 0, "Out Energy Plane:", "out_plane", "5")
        traj_setup_layout.addLayout(input_grid)
        self.btn_run_traj = QPushButton("RUN\nTRAJECTORY"); self.btn_run_traj.setFixedSize(120, 100); self.btn_run_traj.setStyleSheet("background-color: #0066cc; color: white; font-weight: bold; font-size: 14px; border-radius: 10px;")
        self.btn_run_traj.clicked.connect(self.run_trajectory); traj_setup_layout.addWidget(self.btn_run_traj)
        right_ana_vbox.addWidget(self.traj_setup_frame); self.ana_splitter.addWidget(right_ana_widget); self.ana_splitter.setSizes([400, 1350])

        # --- TAB 3: SOURCET 궤적 시각화 ---
        self.tab_traj_vis = QWidget(); self.main_tabs.addTab(self.tab_traj_vis, pname('T'))
        vis_layout = QHBoxLayout(self.tab_traj_vis); vis_splitter = QSplitter(Qt.Orientation.Horizontal); vis_layout.addWidget(vis_splitter)
        left_vis_widget = QWidget(); left_vis_vbox = QVBoxLayout(left_vis_widget)
        self.vis_traj_table = QTableWidget(0, 6); self.vis_traj_table.setHorizontalHeaderLabels(["dE (eV)", "Zexit (mm)", "Xexit (mm)", "Yexit (mm)", "XSlope", "YSlope"]); self.vis_traj_table.setAlternatingRowColors(True); self.vis_traj_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        left_vis_vbox.addWidget(QLabel("<b>Trajectory Data (Exit Plane)</b>")); left_vis_vbox.addWidget(self.vis_traj_table)
        self.sourcea_group = QGroupBox(pname('A') + " Setup & .CON File"); self.sourcea_group.setStyleSheet("font-weight: bold; margin-top: 10px;")
        sa_layout = QGridLayout(); sa_layout.addWidget(QLabel("Rays:"), 0, 0); self.le_con_rays = QLineEdit("30"); self.le_con_rays.setStyleSheet("background-color: white; font-weight: normal;"); sa_layout.addWidget(self.le_con_rays, 0, 1)
        sa_layout.addWidget(QLabel("Time step factor:"), 1, 0); self.le_con_ts = QLineEdit("0.3"); self.le_con_ts.setStyleSheet("background-color: white; font-weight: normal;"); sa_layout.addWidget(self.le_con_ts, 1, 1)
        self.btn_run_sourcea_tab3 = QPushButton("Create .CON & Run " + pname('A')); self.btn_run_sourcea_tab3.setStyleSheet("background-color: #cc4400; color: white; font-weight: bold; padding: 5px;"); self.btn_run_sourcea_tab3.clicked.connect(self.run_sourcea_tab3)
        sa_layout.addWidget(self.btn_run_sourcea_tab3, 2, 0, 1, 2); self.sourcea_group.setLayout(sa_layout); left_vis_vbox.addWidget(self.sourcea_group); left_vis_vbox.addStretch(); vis_splitter.addWidget(left_vis_widget)
        right_vis_widget = QWidget(); right_vis_vbox = QVBoxLayout(right_vis_widget)
        self.traj_fig = Figure(facecolor='white'); self.traj_canvas = FigureCanvas(self.traj_fig); self.traj_ax = self.traj_fig.add_subplot(111); self.traj_toolbar = MyNavigationToolbar(self.traj_canvas, self.tab_traj_vis)
        right_vis_vbox.addWidget(self.traj_toolbar); right_vis_vbox.addWidget(self.traj_canvas); vis_splitter.addWidget(right_vis_widget); vis_splitter.setSizes([350, 1100])

        # --- TAB 4: SOURCEA 결과 분석 (.OPT) ---
        self.tab_opt_vis = QWidget(); self.main_tabs.addTab(self.tab_opt_vis, pname('A'))
        opt_layout = QHBoxLayout(self.tab_opt_vis); opt_splitter = QSplitter(Qt.Orientation.Horizontal); opt_layout.addWidget(opt_splitter)
        left_opt_widget = QWidget(); left_opt_vbox = QVBoxLayout(left_opt_widget)
        left_opt_vbox.addWidget(QLabel("<b>Optical Properties</b>")); self.opt_prop_table = QTableWidget(0, 2); self.opt_prop_table.setHorizontalHeaderLabels(["Property", "Value"]); self.opt_prop_table.setAlternatingRowColors(True); self.opt_prop_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch); self.opt_prop_table.verticalHeader().setVisible(False); left_opt_vbox.addWidget(self.opt_prop_table)
        left_opt_vbox.addWidget(QLabel("<b>Cathode Current Densities</b>")); self.opt_table = QTableWidget(0, 6); self.opt_table.setHorizontalHeaderLabels(["Zc (mm)", "Rc (mm)", "Jc (A/cm²)", "Zcross (mm)", "Slope", "E-type"]); self.opt_table.setAlternatingRowColors(True); self.opt_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents); left_opt_vbox.addWidget(self.opt_table)
        left_opt_vbox.addStretch(); self.sourcep_group = QGroupBox(pname('P') + " Visualization"); sourcep_layout = QHBoxLayout(); self.btn_run_sourcep = QPushButton("Run " + pname('P') + " (External Viewer)"); self.btn_run_sourcep.setStyleSheet("background-color: #6600cc; color: white; font-weight: bold; height: 40px;"); self.btn_run_sourcep.clicked.connect(self.run_sourcep); sourcep_layout.addWidget(self.btn_run_sourcep); self.sourcep_group.setLayout(sourcep_layout); left_opt_vbox.addWidget(self.sourcep_group); opt_splitter.addWidget(left_opt_widget)
        right_opt_widget = QWidget(); right_opt_vbox = QVBoxLayout(right_opt_widget); btn_load_opt_layout = QHBoxLayout(); self.btn_load_opt = QPushButton("Load .OPT Manually"); self.btn_load_opt.clicked.connect(self.load_opt_data_dialog); btn_load_opt_layout.addStretch(); btn_load_opt_layout.addWidget(self.btn_load_opt); right_opt_vbox.addLayout(btn_load_opt_layout)
        self.opt_fig = Figure(facecolor='white'); self.opt_canvas = FigureCanvas(self.opt_fig); self.opt_toolbar = MyNavigationToolbar(self.opt_canvas, self.tab_opt_vis); right_opt_vbox.addWidget(self.opt_toolbar); right_opt_vbox.addWidget(self.opt_canvas); opt_splitter.addWidget(right_opt_widget); opt_splitter.setSizes([500, 1000])

        # --- TAB 5: SOURCEP (구조 및 궤적 분석) ---
        self.tab_ray_analysis = QWidget()
        self.main_tabs.addTab(self.tab_ray_analysis, pname('P'))
        ray_layout = QVBoxLayout(self.tab_ray_analysis)
        
        top_controls_layout = QHBoxLayout()
        self.lbl_ray_status = QLabel("Ready")
        top_controls_layout.addWidget(self.lbl_ray_status)
        top_controls_layout.addStretch()
        
        top_controls_layout.addWidget(QLabel("Scale:"))
        self.cmb_ray_scale = QComboBox()
        self.cmb_ray_scale.addItems(["Meter -> mm (x1000)", "No Change (x1)", "Meter -> um (x1000000)"])
        self.cmb_ray_scale.setCurrentIndex(0) 
        top_controls_layout.addWidget(self.cmb_ray_scale)
        
        top_controls_layout.addWidget(QLabel("Slope Tol:"))
        self.le_ray_tol = QLineEdit("0.005")
        self.le_ray_tol.setFixedWidth(50)
        top_controls_layout.addWidget(self.le_ray_tol)

        # --- [NEW] 1:1 비율 고정 토글 버튼 추가 (Tab 5) ---
        self.chk_ray_aspect = QCheckBox("1:1 Ratio")
        self.chk_ray_aspect.setChecked(False) # 기본은 꽉 차게(Auto)
        self.chk_ray_aspect.setStyleSheet("font-weight: bold;")
        self.chk_ray_aspect.toggled.connect(lambda: self.draw_ray_scene(preserve_view=False))
        top_controls_layout.addWidget(self.chk_ray_aspect)
        
        self.chk_ray_core_mesh = QCheckBox("Show Core Mesh")
        self.chk_ray_core_mesh.setChecked(True) 
        self.chk_ray_core_mesh.toggled.connect(lambda: self.draw_ray_scene(preserve_view=True))
        top_controls_layout.addWidget(self.chk_ray_core_mesh)

        self.chk_ray_show_cathode = QCheckBox("Show Cathode")
        self.chk_ray_show_cathode.setChecked(True) 
        self.chk_ray_show_cathode.toggled.connect(lambda: self.draw_ray_scene(preserve_view=True))
        top_controls_layout.addWidget(self.chk_ray_show_cathode)
        self.chk_ray_show_beamsize = QCheckBox("Show Beam Size")
        self.chk_ray_show_beamsize.setChecked(True) # 기본적으로 켜짐 상태
        self.chk_ray_show_beamsize.setStyleSheet("color: blue; font-weight: bold;") # 파란색 글씨로 강조
        self.chk_ray_show_beamsize.toggled.connect(lambda: self.draw_ray_scene(preserve_view=True))
        top_controls_layout.addWidget(self.chk_ray_show_beamsize)
     
        top_controls_layout.addWidget(QLabel("| Zoom Z:"))
        self.le_zoom_zmin = QLineEdit(); self.le_zoom_zmin.setPlaceholderText("Min"); self.le_zoom_zmin.setFixedWidth(40)
        self.le_zoom_zmax = QLineEdit(); self.le_zoom_zmax.setPlaceholderText("Max"); self.le_zoom_zmax.setFixedWidth(40)
        top_controls_layout.addWidget(self.le_zoom_zmin); top_controls_layout.addWidget(self.le_zoom_zmax)
        
        top_controls_layout.addWidget(QLabel("R:"))
        self.le_zoom_rmin = QLineEdit(); self.le_zoom_rmin.setPlaceholderText("Min"); self.le_zoom_rmin.setFixedWidth(40)
        self.le_zoom_rmax = QLineEdit(); self.le_zoom_rmax.setPlaceholderText("Max"); self.le_zoom_rmax.setFixedWidth(40)
        top_controls_layout.addWidget(self.le_zoom_rmin); top_controls_layout.addWidget(self.le_zoom_rmax)
        
        self.le_zoom_zmin.returnPressed.connect(self.apply_custom_zoom)
        self.le_zoom_zmax.returnPressed.connect(self.apply_custom_zoom)
        self.le_zoom_rmin.returnPressed.connect(self.apply_custom_zoom)
        self.le_zoom_rmax.returnPressed.connect(self.apply_custom_zoom)
        
        btn_apply_zoom = QPushButton("Apply Zoom")
        btn_apply_zoom.clicked.connect(self.apply_custom_zoom)
        top_controls_layout.addWidget(btn_apply_zoom)

        top_controls_layout.addWidget(QLabel("| Hide Edge Rays:"))
        self.spin_hide_rays = QSpinBox()
        self.spin_hide_rays.setRange(0, 100)
        self.spin_hide_rays.setValue(00)
        self.spin_hide_rays.setFixedWidth(45)
        self.spin_hide_rays.valueChanged.connect(lambda: self.draw_ray_scene(preserve_view=True))
        top_controls_layout.addWidget(self.spin_hide_rays)

        # 현재 레이 수를 보여줄 라벨 추가 (눈에 잘 띄게 파란색 굵은 글씨)
        self.lbl_current_rays = QLabel("(현재 레이: 0 / 0)")
        self.lbl_current_rays.setStyleSheet("color: #0000FF; font-weight: bold; margin-right: 10px;")
        top_controls_layout.addWidget(self.lbl_current_rays)

        

        self.btn_load_ray_tab6 = QPushButton("Load .RAY & Optimize")
        self.btn_load_ray_tab6.setStyleSheet("background-color: #007bff; color: white; font-weight: bold;")
        self.btn_load_ray_tab6.clicked.connect(self.run_ray_analysis)
        top_controls_layout.addWidget(self.btn_load_ray_tab6)
        
        self.btn_save_ray_img = QPushButton("Save Image")
        self.btn_save_ray_img.clicked.connect(self.save_ray_image)
        top_controls_layout.addWidget(self.btn_save_ray_img)

        self.btn_export_ray_data = QPushButton("Export CSV")
        self.btn_export_ray_data.setStyleSheet("background-color: #20c997; color: white; font-weight: bold;")
        self.btn_export_ray_data.clicked.connect(self.export_ray_data_to_csv)
        top_controls_layout.addWidget(self.btn_export_ray_data)

        self.btn_measure = QPushButton("📏 Measure Tool")
        self.btn_measure.setCheckable(True) # 토글 가능하도록 설정
        self.btn_measure.setStyleSheet("background-color: #f8f9fa; font-weight: bold;")
        self.btn_measure.toggled.connect(self.toggle_measure_mode)
        top_controls_layout.addWidget(self.btn_measure)
        

        # [NEW] SOURCEB Button in Tab 5
        self.btn_run_sourceb_tab5 = QPushButton("Run " + pname('B'))
        self.btn_run_sourceb_tab5.setStyleSheet("background-color: #e67e22; color: white; font-weight: bold;")
        self.btn_run_sourceb_tab5.clicked.connect(self.run_sourceb_from_tab5)
        top_controls_layout.addWidget(self.btn_run_sourceb_tab5)
        
        ray_layout.addLayout(top_controls_layout)
        
        self.ray_fig = Figure(facecolor='white')
        self.ray_canvas = FigureCanvas(self.ray_fig)
        self.ray_ax = self.ray_fig.add_subplot(111)
        self.ray_toolbar = MyNavigationToolbar(self.ray_canvas, self.tab_ray_analysis)
        self.ray_toolbar.custom_home_callback = self.draw_ray_scene

        ray_layout.addWidget(self.ray_toolbar)
        ray_layout.addWidget(self.ray_canvas)

        # --- [NEW] TAB 6: SOURCEB (Brightness Analysis) ---
        self.tab_brightness = QWidget()
        self.main_tabs.addTab(self.tab_brightness, pname('B'))
        bri_layout = QHBoxLayout(self.tab_brightness)
        bri_splitter = QSplitter(Qt.Orientation.Horizontal)
        bri_layout.addWidget(bri_splitter)

        left_bri_widget = QWidget()
        left_bri_vbox = QVBoxLayout(left_bri_widget)

        bri_input_group = QGroupBox(pname('B') + " Parameters")
        bri_input_grid = QGridLayout()
        bri_input_grid.addWidget(QLabel("Max Alpha (mrad):"), 0, 0)
        self.le_bri_max_alpha = QLineEdit("20.0") 
        bri_input_grid.addWidget(self.le_bri_max_alpha, 0, 1)
        
        bri_input_grid.addWidget(QLabel("Increment (mrad):"), 1, 0)
        self.le_bri_step_alpha = QLineEdit("0.2") 
        bri_input_grid.addWidget(self.le_bri_step_alpha, 1, 1)

        self.btn_rerun_sourceb = QPushButton("Re-Run " + pname('B'))
        self.btn_rerun_sourceb.setStyleSheet("background-color: #28a745; color: white;")
        self.btn_rerun_sourceb.clicked.connect(self.run_sourceb_logic)
        bri_input_grid.addWidget(self.btn_rerun_sourceb, 2, 0, 1, 2)
        
        bri_input_group.setLayout(bri_input_grid)
        left_bri_vbox.addWidget(bri_input_group)

        left_bri_vbox.addWidget(QLabel("<b>Source Properties (.bri)</b>"))
        self.bri_prop_table = QTableWidget(0, 2)
        self.bri_prop_table.setHorizontalHeaderLabels(["Parameter", "Value"])
        self.bri_prop_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.bri_prop_table.setAlternatingRowColors(True)
        left_bri_vbox.addWidget(self.bri_prop_table)

        left_bri_vbox.addWidget(QLabel("<b>Brightness Data</b>"))
        self.bri_data_table = QTableWidget(0, 4)
        self.bri_data_table.setHorizontalHeaderLabels(["Alpha (mrad)", "Brightness", "Eff. D (um)", "Current (uA)"])
        self.bri_data_table.setAlternatingRowColors(True)
        left_bri_vbox.addWidget(self.bri_data_table)
        
        bri_splitter.addWidget(left_bri_widget)

        right_bri_widget = QWidget()
        right_bri_vbox = QVBoxLayout(right_bri_widget)
        
        self.bri_fig = Figure(facecolor='white')
        self.bri_canvas = FigureCanvas(self.bri_fig)
        self.bri_toolbar = MyNavigationToolbar(self.bri_canvas, self.tab_brightness)
        
        right_bri_vbox.addWidget(self.bri_toolbar)
        right_bri_vbox.addWidget(self.bri_canvas)
        bri_splitter.addWidget(right_bri_widget)
        bri_splitter.setSizes([400, 1100])

        # --- [NEW] TAB 7: X-ray Brightness ---
        self.tab_xray_bri = QWidget()
        self.main_tabs.addTab(self.tab_xray_bri, "7. X-ray Brightness")
        self._init_xray_bri_tab() # 이 함수를 호출합니다!

               

        # --- [NEW] TAB 8: Periodic Table (주기율표) ---
        self.tab_periodic = QWidget()
        self.main_tabs.addTab(self.tab_periodic, "8. Periodic Table")
        
        # 주기율표 레이아웃 인라인 구성 (오류 방지용)
        pt_layout = QHBoxLayout(self.tab_periodic)
        pt_splitter = QSplitter(Qt.Orientation.Horizontal)
        pt_layout.addWidget(pt_splitter)

        try:
            from PyQt6.QtWidgets import QTextBrowser
            # 데이터가 비어있으면 즉시 에러 발생시켜서 하단의 except 블록으로 넘김
            if not ELEMENT_DATA:
                raise ImportError("element_db.py 파일이 없습니다. 주기율표 기능을 제외하고 실행합니다.")
            
            # 1. 왼쪽 정보 패널
            pt_info_widget = QWidget()
            pt_info_layout = QVBoxLayout(pt_info_widget)
            pt_info_layout.addWidget(QLabel("<b>[원소 상세 정보]</b>"))
            
            self.element_info_display = QTextBrowser()
            self.element_info_display.setStyleSheet("background-color: #f8f9fa; font-size: 14px; padding: 10px; border: 1px solid #ced4da; border-radius: 5px;")
            self.element_info_display.setText("오른쪽에서 원소를 클릭하면 상세 정보가 여기에 표시됩니다.<br>드래그하여 자유롭게 복사(Ctrl+C)할 수 있습니다.")
            pt_info_layout.addWidget(self.element_info_display)
            pt_splitter.addWidget(pt_info_widget)

            # 2. 오른쪽 주기율표 그리드 패널
            pt_grid_widget = QWidget()
            self.pt_grid_layout = QGridLayout(pt_grid_widget)
            self.pt_grid_layout.setSpacing(2)

            TYPE_COLORS = {
                '알칼리 금속': '#ffb366', '알칼리 토금속': '#ffff99', '란타넘족': '#ffbfff',
                '악티늄족': '#ff99cc', '전이 금속': '#ffc0c0', '전이후 금속': '#cccccc',
                '준금속': '#cccc99', '반응성 비금속': '#a0e8af', '비활성 기체': '#e5b8e6', '미지': '#e8e8e8'
            }

            # 버튼 118개 렌더링 (element_db.을 빼고 바로 ELEMENT_DATA 사용)
            for atomic_number, data in ELEMENT_DATA.items():
                btn = QPushButton()
                btn.setText(f"{atomic_number}\n{data['symbol']}\n{data['name']}")
                btn.setFixedSize(60, 70)
                
                bg_color = TYPE_COLORS.get(data.get('type', ''), "#ffffff")
                btn.setStyleSheet(f"QPushButton {{ background-color: {bg_color}; border: 1px solid #888; border-radius: 3px; font-weight: bold; }} QPushButton:hover {{ border: 2px solid #000; background-color: #ffffff; }}")
                
                btn.clicked.connect(lambda checked=False, num=atomic_number: self.show_element_info(num))
                self.pt_grid_layout.addWidget(btn, data['row'], data['col'])
            
            self.pt_grid_layout.setRowStretch(10, 1)
            self.pt_grid_layout.setColumnStretch(18, 1)

            pt_scroll = QScrollArea()
            pt_scroll.setWidget(pt_grid_widget)
            pt_scroll.setWidgetResizable(True)
            pt_splitter.addWidget(pt_scroll)
            
            pt_splitter.setSizes([400, 1400])

        except Exception as e:
            # 만약 element_db.py가 없거나 다른 에러가 나면 튕기지 않고 화면에 에러를 띄워줍니다!
            error_widget = QWidget()
            error_layout = QVBoxLayout(error_widget)
            error_msg = QLabel(f"<h2>주기율표 로드 실패</h2><b style='color:red;'>{str(e)}</b><br><br> <b>element_db.py</b> 파일이 같은 폴더에 있는지 확인해주세요.")
            error_layout.addWidget(error_msg)
            pt_splitter.addWidget(error_widget)
    
        for c in [self.canvas, self.ray_canvas, self.xbri_canvas]: # <--- xbri_canvas 추가
            c.mpl_connect('button_press_event', self.on_click)
            c.mpl_connect('motion_notify_event', self.on_drag)
            c.mpl_connect('button_release_event', self.on_release)
            c.mpl_connect('scroll_event', self.on_scroll)

        self.canvas.mpl_connect('draw_event', self.draw_scale_bar)
        self.ana_canvas.mpl_connect('button_press_event', self.on_ana_click)
        self.opt_canvas.mpl_connect('button_press_event', self.on_opt_click)

    def _create_cathode_group(self):
        grp, grid = QGroupBox("Cathode Physics"), QGridLayout(); self.inputs = getattr(self, 'inputs', {})
        def add(k, l, r, c, cspan=1): lbl, le = QLabel(l), QLineEdit(); self.inputs[k] = le; grid.addWidget(lbl, r, c); grid.addWidget(le, r, c+1, 1, cspan)
        
        add('Title', "Title:", 0, 0, 3)
        add('RegStart', "Reg Start:", 1, 0)
        add('RegEnd', "Reg End:", 1, 2)
        add('Temperature', "Temp (K):", 2, 0)
        add('Work Function', "Work (eV):", 2, 2)
        add('Richardson', "Rich Const:", 3, 0)
        
        # === [수정/추가된 부분] Emission Edge 입력 필드를 추가합니다 ===
        add('Emission Edge', "Emis Edge:", 3, 2)
        
        grp.setLayout(grid); self.left_layout.addWidget(grp, 0)             
    
    def _add_param_group(self, t, f):
        grp, l, r, c = QGroupBox(t), QGridLayout(), 0, 0
        for k, lbl in f: l.addWidget(QLabel(lbl+":"), r, c); le=QLineEdit(); self.inputs[k]=le; l.addWidget(le, r, c+1); c+=2; (r, c) = (r+1, 0) if c>2 else (r, c)
        grp.setLayout(l); self.left_layout.addWidget(grp, 0)
    
    def _add_table_group(self, t, h, stretch=0):
        grp, v, tb = QGroupBox(t), QVBoxLayout(), QTableWidget(); tb.setColumnCount(len(h)); tb.setHorizontalHeaderLabels(h); tb.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch); tb.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows); tb.setAlternatingRowColors(True); v.addWidget(tb); h_l, ba, bd = QHBoxLayout(), QPushButton("+"), QPushButton("-"); ba.clicked.connect(lambda: tb.insertRow(tb.rowCount())); bd.clicked.connect(lambda: tb.removeRow(tb.currentRow())); h_l.addWidget(ba); h_l.addWidget(bd); v.addLayout(h_l); grp.setLayout(v); self.left_layout.addWidget(grp, stretch); return tb
    
    def _create_mesh_table(self): t=QTableWidget(); t.setAlternatingRowColors(True); return t
    
    def dragEnterEvent(self, event): event.accept() if event.mimeData().hasUrls() else event.ignore()
    
    def dropEvent(self, event):
        for u in event.mimeData().urls():
            if self.engine.load(u.toLocalFile()): self.current_filepath = u.toLocalFile(); self.populate_ui(); self.plot_mesh(preserve_view=False); self.reset_mesh_view(); break
    
    def validate_mesh(self): self.engine.check_mesh_validity(); msg = f"Inverted: {self.engine.inverted_elements}\nAspect: {self.engine.max_aspect_ratio:.2f}"; QMessageBox.information(self, "Validation", msg)
 
    def draw_scale_bar(self, e):
        if self.engine.grid_z is None: return
        for artist in self.scale_bar_artists: 
            try: artist.remove()
            except: pass
        self.scale_bar_artists = []
        xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        w = xlim[1] - xlim[0]
        h = ylim[1] - ylim[0]
        if w<=0 or h<=0: return

        # [핵심] 내부 변수 대신 왼쪽 입력창(Units)에 적힌 글자를 직접 읽어옴
        ui_unit = self.inputs['Units'].text().lower() if 'Units' in self.inputs else 'mm'
        disp_unit = "um" if "micron" in ui_unit else "mm"

        # 수평 스케일 바 (Z축)
        target_w = w * 0.15
        order_w = 10**np.floor(np.log10(target_w))
        length_w = (1 if target_w/order_w < 2 else 2 if target_w/order_w < 5 else 5) * order_w
        bx_w, by_w = xlim[1] - w * 0.02, ylim[0] + h * 0.05
        self.scale_bar_artists.append(self.ax.plot([bx_w - length_w, bx_w], [by_w, by_w], 'k-', lw=3, clip_on=False)[0])
        self.scale_bar_artists.append(self.ax.text(bx_w - length_w/2, by_w - h*0.015, f"{length_w:g} {disp_unit}", ha='center', va='top', fontweight='bold', bbox=dict(facecolor='white', edgecolor='none', pad=1), clip_on=False))

        # 수직 스케일 바 (R축)
        target_h = h * 0.15
        order_h = 10**np.floor(np.log10(target_h))
        length_h = (1 if target_h/order_h < 2 else 2 if target_h/order_h < 5 else 5) * order_h
        bx_h, by_h = xlim[1] + w * 0.01, ylim[0] + h * 0.1
        self.scale_bar_artists.append(self.ax.plot([bx_h, bx_h], [by_h, by_h + length_h], 'k-', lw=3, clip_on=False)[0])
        self.scale_bar_artists.append(self.ax.text(bx_h + w*0.012, by_h + length_h/2, f"{length_h:g} {disp_unit}", ha='center', va='center', fontweight='bold', rotation=90, bbox=dict(facecolor='white', edgecolor='none', pad=0), clip_on=False))
 
 
    def on_ana_click(self, event):
        if event.button == 3: 
            if event.inaxes == self.ax_pot: self.show_context_menu_export(event, "pot")
            elif event.inaxes == self.ax_cat: self.show_context_menu_export(event, "cat")
    
    def show_context_menu_export(self, event, g_type):
        menu = QMenu(self)
        if g_type == "pot": action = QAction("Export Potential/Field Data", self); action.triggered.connect(self.export_pot_data)
        else: action = QAction("Export Cathode Data", self); action.triggered.connect(self.export_cat_data)
        menu.addAction(action); menu.exec(self.cursor().pos())
    
    def export_pot_data(self):
        if not self.last_results: return
        f, _ = QFileDialog.getSaveFileName(self, "Export Potential Data", "", "CSV Files (*.csv)")
        if not f: return
        try:
            z = np.array(self.last_results.get('potential_z', [])); v = np.array(self.last_results.get('potential_v', [])); d1, d2 = [], []
            if len(z) > 1: d1 = np.gradient(v, z) * 1000; d2 = np.gradient(d1, z) * 1000
            with open(f, 'w', newline='', encoding='utf-8') as csvfile:
                writer = csv.writer(csvfile); writer.writerow(["Z (mm)", "Potential (V)", "Field (V/m)", "2nd Deriv"])
                for i in range(len(z)): writer.writerow([z[i], v[i], d1[i] if i < len(d1) else "", d2[i] if i < len(d2) else ""])
            QMessageBox.information(self, "Success", "Potential Data Exported!")
        except Exception as e: QMessageBox.critical(self, "Error", str(e))
    
    def export_cat_data(self):
        if not self.last_results: return
        f, _ = QFileDialog.getSaveFileName(self, "Export Cathode Data", "", "CSV Files (*.csv)")
        if not f: return
        try:
            j = self.last_results.get('cathode_j', []); arc = np.array(self.last_results.get('cathode_arc', [])) 
            with open(f, 'w', newline='', encoding='utf-8') as csvfile:
                writer = csv.writer(csvfile); writer.writerow(["Cathode Arc Length (um)", "Current Density (A/cm2)"])
                for i in range(len(j)): writer.writerow([arc[i], j[i]])
            QMessageBox.information(self, "Success", "Cathode Data Exported!")
        except Exception as e: QMessageBox.critical(self, "Error", str(e))
    
    def export_analysis_data(self):
        if not self.last_results: QMessageBox.warning(self, "Warning", "데이터가 없습니다."); return
        f, _ = QFileDialog.getSaveFileName(self, "Export All Analysis Data", "", "CSV Files (*.csv)")
        if not f: return
        try:
            z = np.array(self.last_results.get('potential_z', [])); v = np.array(self.last_results.get('potential_v', [])); d1, d2 = [], []
            if len(z) > 1: d1 = np.gradient(v, z) * 1000; d2 = np.gradient(d1, z) * 1000
            j = self.last_results.get('cathode_j', []); arc = np.array(self.last_results.get('cathode_arc', [])) 
            with open(f, 'w', newline='', encoding='utf-8') as csvfile:
                writer = csv.writer(csvfile); writer.writerow(["Z (mm)", "Potential (V)", "Field (V/m)", "2nd Deriv", "", "Cathode Arc (um)", "Cathode J (A/cm2)"])
                for z_val, v_val, d1_val, d2_val, arc_val, j_val in zip_longest(z, v, d1, d2, arc, j, fillvalue=""): writer.writerow([z_val, v_val, d1_val, d2_val, "", arc_val, j_val])
            QMessageBox.information(self, "Success", "데이터 내보내기 완료!")
        except Exception as e: QMessageBox.critical(self, "Error", f"내보내기 실패: {str(e)}")
    
    def run_simulation(self):
        if not self.current_filepath: self.save_file_dialog()
        if not self.current_filepath: return
        self.simulation_finished_flag = False
        
        self.btn_run.setEnabled(False); self.status_label.setText(pname('V') + " 실행 중..."); self.progress_bar.setVisible(True); self.progress_bar.setRange(0, 0); QApplication.processEvents() 
        self._sync_ui_to_engine(); self.engine.save(self.current_filepath)
        
        bd = os.path.dirname(self.current_filepath)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        ep = engine_script("V")
        
        self.worker = RunWorker(ep, rn, bd, self.engine); self.worker.finished_signal.connect(self.on_simulation_finished); self.worker.error_signal.connect(self.on_simulation_error); self.worker.start()
    
    def on_simulation_finished(self, results):
        self.last_results = results; self.update_analysis_ui(results)
        if 'pot_matrix' in results: self.chk_show_pot.setChecked(True); self.plot_mesh(preserve_view=True) 
        self.progress_bar.setVisible(False); self.btn_run.setEnabled(True); self.status_label.setText(pname('V') + " 완료")
        
        if not self.is_direct_running:
            QMessageBox.information(self, "Success", pname('V') + " 완료!")
        
        self.simulation_finished_flag = True

        if self.is_direct_running:
            self.main_tabs.setCurrentIndex(1) 
            self.run_trajectory() 
    
    def on_simulation_error(self, error_msg): 
        self.progress_bar.setVisible(False); self.btn_run.setEnabled(True); self.status_label.setText("오류 발생"); 
        self.is_direct_running = False 
        QMessageBox.critical(self, "Error", error_msg)
    
    def run_trajectory(self):
        if not self.current_filepath: QMessageBox.warning(self, "Warning", "저장 먼저 하세요."); return
        traj_params = {k: v.text() for k, v in self.traj_inputs.items()}
        
        bd = os.path.dirname(self.current_filepath)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        ics_path = os.path.join(bd, f"{rn}.ics")
        ep = engine_script("T")
        
        if not self.engine.save_ics(ics_path, traj_params): QMessageBox.critical(self, "Error", "ICS 생성 실패"); return
        self.btn_run_traj.setEnabled(False); self.status_label.setText(pname('T') + " 실행 중..."); self.progress_bar.setVisible(True); self.progress_bar.setRange(0, 0)
        
        self.traj_worker = RunTrajectoryWorker(ep, rn, bd, self.engine); self.traj_worker.finished_signal.connect(self.on_traj_finished); self.traj_worker.error_signal.connect(self.on_traj_error); self.traj_worker.start()
    
    def on_traj_finished(self, traj_data, root_name):
        self.progress_bar.setVisible(False); self.btn_run_traj.setEnabled(True); self.status_label.setText("Trajectory 완료")
        self.traj_table.setRowCount(len(traj_data)); self.vis_traj_table.setRowCount(len(traj_data))
        for i, row in enumerate(traj_data):
            for t_table in [self.traj_table, self.vis_traj_table]:
                t_table.setItem(i, 0, QTableWidgetItem(f"{row['dE']:.2f}")); t_table.setItem(i, 1, QTableWidgetItem(f"{row['Z']:.4f}")); t_table.setItem(i, 2, QTableWidgetItem(f"{row['X']:.4f}")); t_table.setItem(i, 3, QTableWidgetItem(f"{row['Y']:.4f}")); t_table.setItem(i, 4, QTableWidgetItem(f"{row['XSlope']:.4f}")); t_table.setItem(i, 5, QTableWidgetItem(f"{row['YSlope']:.4f}"))
        
        bd = os.path.dirname(self.current_filepath)
        ray_path = os.path.join(bd, f"{root_name}.ray")
        
        if os.path.exists(ray_path): 
            self.last_trajectories = self.engine.parse_ray_file(ray_path); self.plot_trajectories(); self.main_tabs.setCurrentIndex(2)
            if not self.is_direct_running:
                QMessageBox.information(self, "Success", pname('T') + " 완료!")
        else: 
            if not self.is_direct_running:
                QMessageBox.warning(self, "Warning", ".ray 파일 없음.")

        if self.is_direct_running:
            self.main_tabs.setCurrentIndex(2) 
            self.run_sourcea_tab3() 
    
    def on_traj_error(self, msg): 
        self.progress_bar.setVisible(False); self.btn_run_traj.setEnabled(True); self.status_label.setText("Trajectory 오류"); 
        self.is_direct_running = False 
        QMessageBox.critical(self, "Error", msg)
    
    def run_sourcea_tab3(self):
        if not self.current_filepath: QMessageBox.warning(self, "Warning", "저장 먼저 하세요."); return
        rays_val = self.le_con_rays.text(); ts_val = self.le_con_ts.text()
        
        bd = os.path.dirname(self.current_filepath)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        con_path = os.path.join(bd, f"{rn}.con")
        ep = engine_script("A")
        
        if not self.engine.save_con(con_path, rays_val, ts_val): QMessageBox.critical(self, "Error", ".CON 실패"); return
        self.btn_run_sourcea_tab3.setEnabled(False); self.status_label.setText(pname('A') + " 실행 중..."); 
        
        self.sourcea_worker = RunSourceAWorker(ep, rn, bd); self.sourcea_worker.finished_signal.connect(self.on_sourcea_finished); self.sourcea_worker.error_signal.connect(self.on_sourcea_error); self.sourcea_worker.start()
    
    def on_sourcea_finished(self, msg, root_name):
        self.btn_run_sourcea_tab3.setEnabled(True); self.status_label.setText(pname('A') + " 완료")
        if not self.is_direct_running:
            QMessageBox.information(self, "Success", msg)
        
        bd = os.path.dirname(self.current_filepath)
        opt_path = os.path.join(bd, f"{root_name}.opt")
        
        if os.path.exists(opt_path): self.load_and_plot_opt_data(opt_path); self.main_tabs.setCurrentIndex(3)

        if self.is_direct_running:
            self.main_tabs.setCurrentIndex(3) 
            self.run_sourcep() 
    
    def on_sourcea_error(self, msg): 
        self.btn_run_sourcea_tab3.setEnabled(True); self.status_label.setText(pname('A') + " 오류"); 
        self.is_direct_running = False
        QMessageBox.critical(self, "Error", msg)
    
    def run_sourcep(self):
        if not self.current_filepath: QMessageBox.warning(self, "Warning", "저장 먼저 하세요."); return
        
        bd = os.path.dirname(self.current_filepath)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        ep = engine_script("P")
        
        self.btn_run_sourcep.setEnabled(False); self.status_label.setText(pname('P') + " 실행 중..."); self.sourcep_worker = RunSourcePWorker(ep, rn, bd); self.sourcep_worker.finished_signal.connect(self.on_sourcep_finished); self.sourcep_worker.error_signal.connect(self.on_sourcep_error); self.sourcep_worker.start()
    
    def on_sourcep_finished(self, msg): 
        self.btn_run_sourcep.setEnabled(True); self.status_label.setText(pname('P') + " 완료")
        if not self.is_direct_running:
            QMessageBox.information(self, "Success", msg)
        
        self.main_tabs.setCurrentIndex(4)

        if self.is_direct_running:
            self.main_tabs.setCurrentIndex(4) 
            self.run_ray_analysis() 
            self.is_direct_running = False 
            QMessageBox.information(self, "Finished", "All Direct Run Steps Completed!")
    
    def on_sourcep_error(self, msg): 
        self.btn_run_sourcep.setEnabled(True); self.status_label.setText(pname('P') + " 오류"); 
        self.is_direct_running = False
        QMessageBox.critical(self, "Error", msg)

    def start_direct_run(self):
        if not self.current_filepath:
            self.save_file_dialog()
        if not self.current_filepath:
            return
            
        self.is_direct_running = True
        self.run_simulation() 
    
    def load_opt_data_dialog(self):
        f, _ = QFileDialog.getOpenFileName(self, "Open .OPT File", "", "OPT Files (*.opt)")
        if f: self.load_and_plot_opt_data(f)
    
    def load_and_plot_opt_data(self, filepath):
        properties, data = self.engine.parse_opt_results(filepath)
        if not data: QMessageBox.warning(self, "Warning", "데이터 파싱 실패"); return
        self.opt_prop_table.setRowCount(len(properties))
        for i, (k, v) in enumerate(properties): self.opt_prop_table.setItem(i, 0, QTableWidgetItem(k)); self.opt_prop_table.setItem(i, 1, QTableWidgetItem(v))
        self.opt_table.setRowCount(len(data))
        for i, row in enumerate(data):
            self.opt_table.setItem(i, 0, QTableWidgetItem(f"{row['Zcathode']:.8f}")); self.opt_table.setItem(i, 1, QTableWidgetItem(f"{row['Rcathode']:.8f}")); self.opt_table.setItem(i, 2, QTableWidgetItem(f"{row['Jc']:.5e}")); self.opt_table.setItem(i, 3, QTableWidgetItem(f"{row['Zcross']:.5e}")); self.opt_table.setItem(i, 4, QTableWidgetItem(f"{row['Slope']:.5e}")); self.opt_table.setItem(i, 5, QTableWidgetItem(str(row['Etype'])))
        rc = [d['Rcathode'] for d in data]; jc = [d['Jc'] for d in data]; zc = [d['Zcross'] for d in data]; sl = [d['Slope'] for d in data]
        self.opt_data_cache = {'rc': rc, 'jc': jc, 'zc': zc, 'sl': sl}
        self.opt_fig.clear()
        self.ax_opt_1 = self.opt_fig.add_subplot(311); self.ax_opt_1.plot(rc, jc, 'b.-'); self.ax_opt_1.set_ylabel('Jc'); self.ax_opt_1.grid(True)
        self.ax_opt_2 = self.opt_fig.add_subplot(312); self.ax_opt_2.plot(rc, zc, 'r.-'); self.ax_opt_2.set_ylabel('Zcross'); self.ax_opt_2.grid(True)
        self.ax_opt_3 = self.opt_fig.add_subplot(313); self.ax_opt_3.plot(rc, sl, 'g.-'); self.ax_opt_3.set_ylabel('Slope'); self.ax_opt_3.set_xlabel('Rcathode'); self.ax_opt_3.grid(True)
        self.opt_axes = {'jc': self.ax_opt_1, 'zc': self.ax_opt_2, 'sl': self.ax_opt_3}; self.opt_fig.tight_layout(); self.opt_canvas.draw()
    
    def on_opt_click(self, event):
        if event.button == 3 and event.inaxes:
            dt = 'jc' if event.inaxes==self.opt_axes.get('jc') else 'zc' if event.inaxes==self.opt_axes.get('zc') else 'sl' if event.inaxes==self.opt_axes.get('sl') else None
            if dt: 
                menu = QMenu(self); act = QAction("Export Graph Data", self); act.triggered.connect(lambda: self.export_opt_graph_data(dt)); menu.addAction(act); menu.exec(self.cursor().pos())
    
    def export_opt_graph_data(self, dt):
        if not self.opt_data_cache: return
        f, _ = QFileDialog.getSaveFileName(self, "Save Data", "", "CSV (*.csv)")
        if f:
            try:
                rc, y = self.opt_data_cache['rc'], self.opt_data_cache[dt]
                with open(f, 'w', newline='', encoding='utf-8') as c:
                    w = csv.writer(c); w.writerow(["Rcathode", dt]); 
                    for x, v in zip(rc, y): w.writerow([x, v])
                QMessageBox.information(self, "Success", "Saved")
            except Exception as e: QMessageBox.critical(self, "Error", str(e))
    
    def plot_trajectories(self):
        self.traj_ax.clear()
        if self.last_trajectories:
            for i, (z_vals, r_vals) in enumerate(self.last_trajectories):
                self.traj_ax.plot(z_vals, r_vals, 'b-', lw=1.0, alpha=0.8)

        self.traj_ax.set_xlabel("Z (mm)")
        self.traj_ax.set_ylabel("R (mm)")
        self.traj_ax.set_title(f"Beam Trajectories (Half-Section) - {len(self.last_trajectories)} rays")
        self.traj_ax.grid(True, which='both', linestyle='--', linewidth=0.5)
        self.traj_ax.set_aspect('auto') 
        self.traj_canvas.draw()
    
    def plot_mesh(self, preserve_view=False):
        xl, yl = (self.ax.get_xlim(), self.ax.get_ylim()) if preserve_view else (None, None)
        self.ax.clear()
        # top=1을 0.9로 줄이고 bottom을 조정하여 위아래 여유 공간을 확보합니다.
        self.fig.subplots_adjust(left=0.02, right=0.98, bottom=0.15, top=0.9)
        if self.cax: self.cax.clear(); self.cax.set_visible(False)
        Z, R = self.engine.grid_z, self.engine.grid_r
        if Z is not None:
            if self.chk_show_pot.isChecked() and self.last_results and 'pot_matrix' in self.last_results:
                try:
                    p = self.last_results['pot_matrix']; r, c = p.shape
                    rows = min(r, Z.shape[0])
                    cols = min(c, Z.shape[1])
                    z_v = Z[:rows, :cols]
                    r_v = R[:rows, :cols]
                    p_v = p[:rows, :cols]
                    
                    cf = self.ax.contourf(z_v, r_v, p_v, 60, cmap='jet', alpha=0.8)
                    self.ax.contour(z_v, r_v, p_v, 60, colors='k', linewidths=0.3, alpha=0.4)
                    
                    self.cax.set_visible(True)
                    self.cbar = self.fig.colorbar(cf, cax=self.cax, orientation='horizontal')
                    self.cbar.set_label('Potential (V)', fontsize=9)
                    self.cbar.ax.tick_params(labelsize=8)
                except Exception as e:
                    print(f"Plotting Error: {e}")

            ma = 0.3 if self.chk_show_pot.isChecked() else 0.7; mc = 'k' if not self.chk_show_pot.isChecked() else 'gray'
            for r in self.engine.coarse_rows_idx: self.ax.plot(Z[r,:], R[r,:], color=mc, lw=0.8, alpha=ma)
            for c in self.engine.coarse_cols_idx: self.ax.plot(Z[:,c], R[:,c], color=mc, lw=0.8, alpha=ma)
            if self.chk_fine.isChecked():
                fa = 0.2 if self.chk_show_pot.isChecked() else 0.6; fc = 'c' if not self.chk_show_pot.isChecked() else 'white'
                for r in range(Z.shape[0]): self.ax.plot(Z[r,:], R[r,:], color=fc, lw=0.3, alpha=fa)
                for c in range(Z.shape[1]): self.ax.plot(Z[:,c], R[:,c], color=fc, lw=0.3, alpha=fa)
            for i, e in enumerate(self.engine.electrodes):
                c = 'r' if i==self.selected_elec_idx else 'k'; w = 2.5 if i==self.selected_elec_idx else 1.8
                try:
                    ja, jb, ia, ib = e['Ja'], e['Jb'], e['Ia'], e['Ib']
                    if ib < Z.shape[0] and jb < Z.shape[1]:
                        l = [(Z[ia:ib+1,ja], R[ia:ib+1,ja]), (Z[ia:ib+1,jb], R[ia:ib+1,jb]), (Z[ia,ja:jb+1], R[ia,ja:jb+1]), (Z[ib,ja:jb+1], R[ib,ja:jb+1])]
                        for x,y in l: self.ax.plot(x,y,'w-',lw=w+1.5); self.ax.plot(x,y,color=c,lw=w)
                except: pass

        if self.drag_node: self.ax.plot(self.engine.mesh_tables[0]['data'][self.drag_node], self.engine.mesh_tables[1]['data'][self.drag_node], 'ro', markersize=8)
        for r,c in self.selected_nodes: self.ax.plot(self.engine.mesh_tables[0]['data'][(r,c)], self.engine.mesh_tables[1]['data'][(r,c)], 'ro', markerfacecolor='none', markeredgewidth=2)
        # [NEW] 체크박스 상태에 따라 비율 동적 변경
        if hasattr(self, 'chk_aspect') and self.chk_aspect.isChecked():
            self.ax.set_aspect('equal')
        else:
            self.ax.set_aspect('auto')
            
        self.ax.axis('off')

        if xl: self.ax.set_xlim(xl); self.ax.set_ylim(yl)
        self.draw_scale_bar(None); self.canvas.draw()
        # [NEW] 그리기 완료 후 실시간 경고등 업데이트 호출
        self.update_mesh_warning()
        
    # =========================================================================
    # [NEW] 메쉬 종횡비 실시간 업데이트 로직
    # =========================================================================
    def update_mesh_warning(self):
        self.engine.check_mesh_validity(silent=True)
        ar = self.engine.max_aspect_ratio
        
        if ar > 20.0:
            self.lbl_mesh_warn.setText(f"🚨 위험: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: white; background-color: red; font-weight: bold; padding: 2px 5px;")
        elif ar > 10.0:
            self.lbl_mesh_warn.setText(f"⚠️ 주의: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: black; background-color: yellow; font-weight: bold; padding: 2px 5px;")
        else:
            self.lbl_mesh_warn.setText(f"✅ 안전: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: white; background-color: green; font-weight: bold; padding: 2px 5px;")

    def reset_mesh_view(self):
        if self.engine.grid_z is not None:
            z, r = self.engine.grid_z, self.engine.grid_r
            
            # [NEW] 체크박스 상태에 따라 뷰 비율 변경
            if hasattr(self, 'chk_aspect') and self.chk_aspect.isChecked():
                self.ax.set_aspect('equal')
            else:
                self.ax.set_aspect('auto')
            
            z_min, z_max = np.nanmin(z), np.nanmax(z)
            r_min, r_max = np.nanmin(r), np.nanmax(r)
            
            z_margin = (z_max - z_min) * 0.05
            r_margin = (r_max - r_min) * 0.2 if (r_max - r_min) > 0 else 1.0
            
            self.ax.set_xlim(z_min - z_margin, z_max + z_margin)
            self.ax.set_ylim(r_min - r_margin, r_max + r_margin)
            self.canvas.draw()
            self.canvas.draw()
                 
    def draw_scale_bar(self, e):
        if self.engine.grid_z is None: return
        
        # 기존 스케일바 지우기
        for artist in self.scale_bar_artists: 
            try: artist.remove()
            except: pass
        self.scale_bar_artists = []
        
        xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        w = xlim[1] - xlim[0]
        h = ylim[1] - ylim[0]
        if w <= 0 or h <= 0: return

        # 1. 가로(Z) 스케일 계산
        target_w = w * 0.15
        order_w = 10**np.floor(np.log10(target_w))
        length_w = (1 if target_w/order_w < 2 else 2 if target_w/order_w < 5 else 5) * order_w

        # 2. 세로(R) 스케일 계산
        target_h = h * 0.15
        order_h = 10**np.floor(np.log10(target_h))
        length_h = (1 if target_h/order_h < 2 else 2 if target_h/order_h < 5 else 5) * order_h

        # 3. 위치 설정
        bx_w = xlim[1] - w * 0.08
        by_w = ylim[0] + h * 0.05

        # 세로선 위치 (오른쪽 바깥에 글자가 들어갈 공간을 확보하기 위해 위치를 살짝 당김)
        bx_h = xlim[1] - w * 0.04
        by_h = ylim[0] + h * 0.05

        # --- 가로 스케일바 ---
        line_w, = self.ax.plot([bx_w - length_w, bx_w], [by_w, by_w], 'k-', lw=3, clip_on=False)
        txt_w = self.ax.text(bx_w - length_w/2, by_w - h*0.015, f"{length_w:g} mm", 
                             ha='center', va='top', fontweight='bold', 
                             bbox=dict(facecolor='white', edgecolor='none', pad=1), clip_on=False)
        
        # --- 세로 스케일바 ---
        line_h, = self.ax.plot([bx_h, bx_h], [by_h, by_h + length_h], 'k-', lw=3, clip_on=False)
        
        # [핵심] 글자를 90도 회전(rotation=90)시켜서 선의 오른쪽 바깥에 세로로 나란히 배치
        txt_h = self.ax.text(bx_h + w*0.012, by_h + length_h/2, f"{length_h:g} mm", 
                             ha='center', va='center', fontweight='bold', rotation=90, 
                             bbox=dict(facecolor='white', edgecolor='none', pad=0), clip_on=False)

        self.scale_bar_artists.extend([line_w, txt_w, line_h, txt_h])

    def update_analysis_ui(self, res):
        if not res: return
        self.ana_fig.clear()
        if 'potential_z' in res:
            z, v = np.array(res['potential_z']), np.array(res['potential_v']); self.ax_pot = self.ana_fig.add_subplot(211)
            y_label = "Potential (V)"
            if self.pot_mode==0: 
                self.ax_pot.plot(z, v, 'b.-')
                y_label = "Potential (V)"
            elif self.pot_mode==1: 
                self.ax_pot.plot(z, np.gradient(v, z)*1000, 'g.-')
                y_label = "Electric Field (V/m)"
            else: 
                self.ax_pot.plot(z, np.gradient(np.gradient(v, z)*1000, z)*1000, 'm.-')
                y_label = "Second Derivative"
            
            self.ax_pot.set_xlabel("Z (mm)")
            self.ax_pot.set_ylabel(y_label)
            self.ax_pot.grid(True, alpha=0.3)
            
        if 'cathode_j' in res:
            self.ax_cat = self.ana_fig.add_subplot(212)
            self.ax_cat.plot(res['cathode_j'], res['cathode_arc'], 'r.-')
            self.ax_cat.set_xlabel("Current Density (A/cm²)")
            self.ax_cat.set_ylabel("Arc Length (µm)")
            self.ax_cat.grid(True, alpha=0.3)
            
        self.ana_canvas.draw()
        
        if 'summary' in res:
            self.summary_table.setRowCount(len(res['summary']))
            for i, (k,v) in enumerate(res['summary']): self.summary_table.setItem(i,0,QTableWidgetItem(k)); self.summary_table.setItem(i,1,QTableWidgetItem(str(v)))
    
    def set_pot_mode(self, m): 
        if self.last_results: self.pot_mode=m; self.update_analysis_ui(self.last_results)
    
    def populate_ui(self):
        for k, v in {**self.engine.params_phys, **self.engine.params_space, **self.engine.params_conf}.items():
            if k in self.inputs: self.inputs[k].setText(str(v))
        self.is_updating_table = True; self.table_elec.setRowCount(0); self.table_bound.setRowCount(0)
        for e in self.engine.electrodes:
            r = self.table_elec.rowCount(); self.table_elec.insertRow(r)
            for c, k in enumerate(['Ja','Jb','Ia','Ib','V']): self.table_elec.setItem(r,c,QTableWidgetItem(str(e[k])))
        for b in self.engine.boundaries:
            r = self.table_bound.rowCount(); self.table_bound.insertRow(r)
            for c, k in enumerate(['Node', 'V']): self.table_bound.setItem(r,c,QTableWidgetItem(str(b[k])))
        self.is_updating_table = False
        for i, t in enumerate([self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr]): self.fill_mesh_table(t, self.engine.mesh_tables[i])
    
    def on_elec_data_changed(self, item):
        if self.is_updating_table: return
        self.engine.electrodes = []
        try:
            for r in range(self.table_elec.rowCount()):
                v = [self.table_elec.item(r, c).text() for c in range(5)]
                self.engine.electrodes.append({'Ja':int(v[0]),'Jb':int(v[1]),'Ia':int(v[2]),'Ib':int(v[3]),'V':float(v[4])})
            self.plot_mesh(preserve_view=True)
        except: pass
    
    def on_bound_data_changed(self, item):
        if self.is_updating_table: return
        self.engine.boundaries = []
        try:
            for r in range(self.table_bound.rowCount()):
                n = self.table_bound.item(r,0); v = self.table_bound.item(r,1)
                if n and v: self.engine.boundaries.append({'Node':int(n.text()),'V':float(v.text())})
        except: pass

    def load_file_dialog(self):
        f, _ = QFileDialog.getOpenFileName(self, "Open", "", "DAT (*.dat)")
        if f:
            if self.engine.load(f):
                self.current_filepath = f
                self.populate_ui()
                self.plot_mesh(preserve_view=False)
                self.reset_mesh_view()
                self.status_label.setText(f"Loaded: {f}")
            else:
                QMessageBox.critical(self, "Error", "파일 불러오기에 실패했습니다.")

    def save_file_dialog(self):
        f, _ = QFileDialog.getSaveFileName(self, "Save", "", "DAT (*.dat)")
        if f:
            self.current_filepath = f
            self._sync_ui_to_engine() # UI에 있는 데이터를 물리 엔진에 반영
            if self.engine.save(f):   # 실제 파일에 쓰기
                QMessageBox.information(self, "Success", "파일이 성공적으로 저장되었습니다.")
                self.status_label.setText(f"Saved: {f}")
            else:
                QMessageBox.critical(self, "Error", "파일 저장 중 오류가 발생했습니다.")

    def _sync_ui_to_engine(self):
        # 1. 기존 파라미터 텍스트박스 동기화
        for k, le in self.inputs.items():
            if k in self.engine.params_phys: self.engine.params_phys[k] = le.text()
            elif k in self.engine.params_space: self.engine.params_space[k] = le.text()
            elif k in self.engine.params_conf: self.engine.params_conf[k] = le.text()
            
        # 2. [추가] Electrodes 테이블 현재 상태 강제 동기화
        self.engine.electrodes = []
        for r in range(self.table_elec.rowCount()):
            try:
                v = [self.table_elec.item(r, c).text() for c in range(5)]
                self.engine.electrodes.append({'Ja':int(v[0]),'Jb':int(v[1]),'Ia':int(v[2]),'Ib':int(v[3]),'V':float(v[4])})
            except: pass
            
        # 3. [추가] Boundaries 테이블 현재 상태 강제 동기화
        self.engine.boundaries = []
        for r in range(self.table_bound.rowCount()):
            try:
                n = self.table_bound.item(r,0)
                v = self.table_bound.item(r,1)
                if n and v: self.engine.boundaries.append({'Node':int(n.text()),'V':float(v.text())})
            except: pass
    
    def on_electrode_select(self): s = self.table_elec.selectionModel().selectedRows(); self.selected_elec_idx = s[0].row() if s else -1; self.plot_mesh(preserve_view=True)
    
    def add_vertical_line(self): 
        if len(self.selected_nodes)==2: self.save_state(); s, r = self.engine.add_mesh_column_logic(self.selected_nodes[0][1], self.selected_nodes[1][1]); 
        if s: self._update_all_tables_and_plot(r, "Column")
    
    def add_horizontal_line(self):
        if len(self.selected_nodes)==2: self.save_state(); s, r = self.engine.add_mesh_row_logic(self.selected_nodes[0][0], self.selected_nodes[1][0]); 
        if s: self._update_all_tables_and_plot(r, "Row")
        
    # [새로 추가할 함수 1] 세로줄 삭제 버튼 연결
    def delete_vertical_line(self):
        if not self.selected_nodes: 
            QMessageBox.warning(self, "Warning", "삭제할 라인 위의 점을 먼저 선택하세요.")
            return
        
        # 선택된 점의 열(Column) 인덱스 가져오기
        target_col = self.selected_nodes[-1][1]
        
        self.save_state() # 실행 취소(Undo)를 위해 현재 상태 저장
        if self.engine.remove_mesh_column_logic(target_col):
            self._update_all_tables_and_plot(None, "Column")
            self.status_label.setText(f"Column {target_col} deleted.")
        else:
            QMessageBox.warning(self, "Warning", "삭제할 수 없거나 최소 라인 개수 도달.")

    # [새로 추가할 함수 2] 가로줄 삭제 버튼 연결
    def delete_horizontal_line(self):
        if not self.selected_nodes: 
            QMessageBox.warning(self, "Warning", "삭제할 라인 위의 점을 먼저 선택하세요.")
            return
            
        # 선택된 점의 행(Row) 인덱스 가져오기
        target_row = self.selected_nodes[-1][0]
        
        self.save_state() # 실행 취소(Undo)를 위해 현재 상태 저장
        if self.engine.remove_mesh_row_logic(target_row):
            self._update_all_tables_and_plot(None, "Row")
            self.status_label.setText(f"Row {target_row} deleted.")
        else:
            QMessageBox.warning(self, "Warning", "삭제할 수 없거나 최소 라인 개수 도달.")
    
    def _update_all_tables_and_plot(self, r, t):
        self.is_updating_table = True
        for i, tb in enumerate([self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr]): self.fill_mesh_table(tb, self.engine.mesh_tables[i])
        self.is_updating_table = False; self.selected_nodes = []; self.plot_mesh(preserve_view=True)
        
        # [수정된 코드] Ctrl+Z 순서가 변경된 버전
    def keyPressEvent(self, e):
        focused_widget = QApplication.focusWidget()

        # 1. Ctrl + C (복사)
        if e.modifiers() & Qt.KeyboardModifier.ControlModifier and e.key() == Qt.Key.Key_C:
            if isinstance(focused_widget, QTableWidget):
                self.copy_selection_to_clipboard(focused_widget)
                return

        # 2. Ctrl + V (붙여넣기)
        if e.modifiers() & Qt.KeyboardModifier.ControlModifier and e.key() == Qt.Key.Key_V:
            if isinstance(focused_widget, QTableWidget):
                self.paste_selection_from_clipboard(focused_widget)
                return

        # 3. [중요] Ctrl + Z (실행 취소) - 위치 이동됨!
        if e.modifiers() & Qt.KeyboardModifier.ControlModifier and e.key() == Qt.Key.Key_Z:
            self.undo_last_action()
            return

        # 4. 입력창/테이블 포커스 시 기본 동작 방어 (다른 키 입력 무시)
        if isinstance(focused_widget, (QLineEdit, QTableWidget)):
            super().keyPressEvent(e)
            return

        # 5. 메인 윈도우 단축키 (Space, Esc 등)
        if e.key() == Qt.Key.Key_Space:
            current_tab_idx = self.main_tabs.currentIndex()
            if current_tab_idx == 0:
                if self.simulation_finished_flag:
                    self.main_tabs.setCurrentIndex(1)
                    self.simulation_finished_flag = False
                else:
                    self.btn_run.click()
            elif current_tab_idx == 1:
                self.btn_run_traj.click()
            elif current_tab_idx == 2:
                self.btn_run_sourcea_tab3.click()
            elif current_tab_idx == 3:
                self.btn_run_sourcep.click()
            elif current_tab_idx == 4:
                self.btn_load_ray_tab6.click()
            elif current_tab_idx == 5:
                self.btn_rerun_sourceb.click()
            return

        if e.key() == Qt.Key.Key_Escape:
            self.selected_nodes = []
            self.selected_elec_idx = -1
            self.table_elec.clearSelection()
            self.plot_mesh(True)

        super().keyPressEvent(e)

    # 복사 기능
    def copy_selection_to_clipboard(self, table_widget):
        selection = table_widget.selectedRanges()
        if not selection: return
        
        rows = sorted(list(set(r for range_ in selection for r in range(range_.topRow(), range_.bottomRow() + 1))))
        cols = sorted(list(set(c for range_ in selection for c in range(range_.leftColumn(), range_.rightColumn() + 1))))
        if not rows or not cols: return

        text_data = ""
        for r in rows:
            row_data = []
            for c in cols:
                item = table_widget.item(r, c)
                row_data.append(item.text() if item is not None else "")
            text_data += "\t".join(row_data) + "\n"
            
        QApplication.clipboard().setText(text_data)

    # 붙여넣기 기능
    def paste_selection_from_clipboard(self, table_widget):
        text = QApplication.clipboard().text()
        if not text: return

        # [중요] 상태 저장 (Ctrl+Z용)
        self.save_state()

        rows_data = text.split('\n')
        if rows_data and rows_data[-1] == '': rows_data.pop()
        
        current_row = table_widget.currentRow()
        current_col = table_widget.currentColumn()
        if current_row < 0: current_row = 0
        if current_col < 0: current_col = 0

        table_widget.blockSignals(True)
        try:
            for r_idx, row_text in enumerate(rows_data):
                cols_data = row_text.split('\t')
                for c_idx, cell_data in enumerate(cols_data):
                    target_row = current_row + r_idx
                    target_col = current_col + c_idx

                    if target_row < table_widget.rowCount() and target_col < table_widget.columnCount():
                        if table_widget.item(target_row, target_col) is None:
                            table_widget.setItem(target_row, target_col, QTableWidgetItem(cell_data))
                        else:
                            table_widget.item(target_row, target_col).setText(cell_data)
        finally:
            table_widget.blockSignals(False)

        self.refresh_data_after_paste(table_widget)

    # 데이터 갱신
    def refresh_data_after_paste(self, table_widget):
        if table_widget == self.table_elec:
            self.on_elec_data_changed(None)
        elif table_widget == self.table_bound:
            self.on_bound_data_changed(None)
        elif table_widget in [self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr]:
            t_idx = -1
            if table_widget == self.tab_z: t_idx = 0
            elif table_widget == self.tab_r: t_idx = 1
            elif table_widget == self.tab_rcz: t_idx = 2
            elif table_widget == self.tab_rcr: t_idx = 3
            
            if t_idx != -1:
                rows = self.engine.mesh_tables[t_idx]['rows']
                cols = self.engine.mesh_tables[t_idx]['cols']
                for r_idx, r_val in enumerate(rows):
                    for c_idx, c_val in enumerate(cols):
                        item = table_widget.item(r_idx + 1, c_idx + 1)
                        if item:
                            try:
                                val = float(item.text())
                                self.engine.mesh_tables[t_idx]['data'][(r_val, c_val)] = val
                            except ValueError: pass
                self.engine.rebuild_physical_mesh()
                self.plot_mesh(True)    
    
    def make_linear_interp(self):
        if len(self.selected_nodes)!=2: return
        self.save_state(); (r1, c1), (r2, c2) = self.selected_nodes[0], self.selected_nodes[1]
        z1, r_v1 = self.engine.mesh_tables[0]['data'].get((r1,c1),0), self.engine.mesh_tables[1]['data'].get((r1,c1),0)
        z2, r_v2 = self.engine.mesh_tables[0]['data'].get((r2,c2),0), self.engine.mesh_tables[1]['data'].get((r2,c2),0)
        dr, dc = r2-r1, c2-c1; steps = max(abs(dr), abs(dc))
        for i in range(1, steps):
            t = i/steps; cr, cc = int(round(r1+dr*t)), int(round(c1+dc*t))
            self.engine.mesh_tables[0]['data'][(cr,cc)], self.engine.mesh_tables[1]['data'][(cr,cc)] = z1+(z2-z1)*t, r_v1+(r_v2-r_v1)*t
        self.selected_nodes = []; self.engine.rebuild_physical_mesh(); self.is_updating_table = True
        for i, tb in enumerate([self.tab_z, self.tab_r]): self.fill_mesh_table(tb, self.engine.mesh_tables[i])
        self.is_updating_table = False; self.plot_mesh(True)
    
    def move_selected_nodes_batch(self):
        if not self.selected_nodes: return
        try: dz, dr = float(self.le_dz.text()), float(self.le_dr.text())
        except: return
        self.save_state()
        for r,c in self.selected_nodes:
            if (r,c) in self.engine.mesh_tables[0]['data']: self.engine.mesh_tables[0]['data'][(r,c)]+=dz
            if (r,c) in self.engine.mesh_tables[1]['data']: self.engine.mesh_tables[1]['data'][(r,c)]+=dr
        self.engine.rebuild_physical_mesh(); self.is_updating_table=True
        for i, tb in enumerate([self.tab_z, self.tab_r]): self.fill_mesh_table(tb, self.engine.mesh_tables[i])
        self.is_updating_table=False; self.plot_mesh(True)
    
    def on_scroll(self, e):
        target_ax = None
        target_canvas = None
        
        # 1, 5, 7번 탭의 ax와 canvas 연결
        if e.inaxes == self.ax:
            target_ax = self.ax
            target_canvas = self.canvas
        elif e.inaxes == self.ray_ax:
            target_ax = self.ray_ax
            target_canvas = self.ray_canvas
        elif hasattr(self, 'xbri_ax') and e.inaxes == self.xbri_ax:
            target_ax = self.xbri_ax
            target_canvas = self.xbri_canvas
        
        if target_ax is None: return

        # 스크롤 줌 로직 (위로: 줌인, 아래로: 줌아웃)
        sf = 1/1.15 if e.button == 'up' else 1.15
        xl, yl = target_ax.get_xlim(), target_ax.get_ylim()
        
        # [예외 처리] 7번 탭 파장 모드처럼 x축이 양수 영역에만 존재해야 하는 경우 음수로 넘어가는 것 방지
        if hasattr(self, 'xbri_ax') and target_ax == self.xbri_ax and xl[0] < 0:
            xl = (max(0, xl[0]), xl[1])

        w, h = (xl[1] - xl[0]) * sf, (yl[1] - yl[0]) * sf
        
        # 마우스 커서 위치를 기준으로 비율 계산
        rx = (e.xdata - xl[0]) / (xl[1] - xl[0]) if (xl[1] - xl[0]) != 0 else 0.5
        ry = (e.ydata - yl[0]) / (yl[1] - yl[0]) if (yl[1] - yl[0]) != 0 else 0.5

        # 새 범위 설정
        new_xlim = [e.xdata - w * rx, e.xdata + w * (1 - rx)]
        new_ylim = [e.ydata - h * ry, e.ydata + h * (1 - ry)]
        
        # X선 그래프의 경우 Y축 스케일이 1e14 단위로 크기 때문에, Y 최솟값이 0 미만으로 내려가는 것을 방지
        if hasattr(self, 'xbri_ax') and target_ax == self.xbri_ax:
            new_ylim[0] = max(0, new_ylim[0])

        target_ax.set_xlim(new_xlim)
        target_ax.set_ylim(new_ylim)
        target_canvas.draw_idle()


        
      # 1. [업그레이드] 현재 상태 저장 (Mesh + 전극 + 경계조건 모두 저장)
    def save_state(self):
        state = {
            'mesh': copy.deepcopy(self.engine.mesh_tables),
            'electrodes': copy.deepcopy(self.engine.electrodes),
            'boundaries': copy.deepcopy(self.engine.boundaries)
        }
        self.undo_stack.append(state)

    # 2. [업그레이드] 실행 취소 (모든 테이블 데이터 복구)
    def undo_last_action(self):
        if not self.undo_stack: return
        
        state = self.undo_stack.pop()
        
        # 데이터 복구 (구버전 호환성 체크)
        if isinstance(state, list): 
            # 혹시 예전 방식 데이터가 남아있으면 Mesh만 복구
            self.engine.mesh_tables = state
        elif isinstance(state, dict):
            # 새로운 방식이면 전체 복구
            self.engine.mesh_tables = state['mesh']
            self.engine.electrodes = state['electrodes']
            self.engine.boundaries = state['boundaries']

        self.engine.rebuild_physical_mesh()
        self.is_updating_table = True
        
        # (1) Mesh 테이블 UI 갱신
        for i, tb in enumerate([self.tab_z, self.tab_r, self.tab_rcz, self.tab_rcr]): 
            self.fill_mesh_table(tb, self.engine.mesh_tables[i])
            
        # (2) 전극(Electrodes) 테이블 UI 갱신
        self.table_elec.setRowCount(0)
        for e in self.engine.electrodes:
            r = self.table_elec.rowCount()
            self.table_elec.insertRow(r)
            for c, k in enumerate(['Ja','Jb','Ia','Ib','V']):
                self.table_elec.setItem(r, c, QTableWidgetItem(str(e[k])))
                
        # (3) 경계조건(Boundaries) 테이블 UI 갱신
        self.table_bound.setRowCount(0)
        for b in self.engine.boundaries:
            r = self.table_bound.rowCount()
            self.table_bound.insertRow(r)
            for c, k in enumerate(['Node', 'V']):
                self.table_bound.setItem(r, c, QTableWidgetItem(str(b[k])))

        self.is_updating_table = False
        self.selected_nodes = []
        self.plot_mesh(True)

    # 3. [수정됨] 붙여넣기 기능 (Ctrl+Z를 위해 save_state 먼저 호출)
    def paste_selection_from_clipboard(self, table_widget):
        text = QApplication.clipboard().text()
        if not text: return

        # ★★★ 붙여넣기 전에 상태 저장 (이게 있어야 Ctrl+Z 가능) ★★★
        self.save_state()

        rows_data = text.split('\n')
        if rows_data and rows_data[-1] == '': rows_data.pop()
        
        current_row = table_widget.currentRow()
        current_col = table_widget.currentColumn()
        if current_row < 0: current_row = 0
        if current_col < 0: current_col = 0

        table_widget.blockSignals(True)
        try:
            for r_idx, row_text in enumerate(rows_data):
                cols_data = row_text.split('\t')
                for c_idx, cell_data in enumerate(cols_data):
                    target_row = current_row + r_idx
                    target_col = current_col + c_idx

                    # 테이블 크기 내에서만 값 수정
                    if target_row < table_widget.rowCount() and target_col < table_widget.columnCount():
                        if table_widget.item(target_row, target_col) is None:
                            table_widget.setItem(target_row, target_col, QTableWidgetItem(cell_data))
                        else:
                            table_widget.item(target_row, target_col).setText(cell_data)
        finally:
            table_widget.blockSignals(False)

        # 붙여넣은 값으로 내부 데이터 및 그래프 갱신
        self.refresh_data_after_paste(table_widget)

    def toggle_measure_mode(self, checked):
        if checked:
            self.btn_measure.setStyleSheet("background-color: #ffc107; color: black; font-weight: bold;") # 켜짐(노란색)
            self.ray_canvas.setCursor(Qt.CursorShape.CrossCursor) # 십자 커서
        else:
            self.btn_measure.setStyleSheet("background-color: #f8f9fa; color: black; font-weight: bold;") # 꺼짐(회색)
            self.ray_canvas.setCursor(Qt.CursorShape.ArrowCursor) # 기본 커서
            # 기능이 꺼지면 그려진 측정선 지우기
            if getattr(self, 'measure_line', None):
                try: self.measure_line.remove()
                except: pass
            if getattr(self, 'measure_text', None):
                try: self.measure_text.remove()
                except: pass
            self.measure_line = None
            self.measure_text = None
            self.ray_canvas.draw_idle()

    def on_click(self, e):
        target_ax = None
        # 1, 5, 7번 탭의 ax 중 이벤트가 발생한 ax 판별
        if e.inaxes == self.ax: target_ax = self.ax
        elif e.inaxes == self.ray_ax: target_ax = self.ray_ax
        elif hasattr(self, 'xbri_ax') and e.inaxes == self.xbri_ax: target_ax = self.xbri_ax
        
        if target_ax is None: return

        # 마우스 휠 클릭(가운데 버튼 = 2) 시 이동(Pan) 활성화
        if e.button == 2:
            self.pan_active = True
            self.pan_ax = target_ax 
            self.pan_start_xy = (e.x, e.y)
            self.pan_start_xlim = target_ax.get_xlim()
            self.pan_start_ylim = target_ax.get_ylim()
            return

        # =========================================================================
        # [NEW] Measure Tool: 측정 시작 (왼쪽 마우스 클릭)
        # =========================================================================
        if e.inaxes == self.ray_ax and getattr(self, 'btn_measure', None) and self.btn_measure.isChecked():
            if e.button == 1: # 왼쪽 클릭
                self.measure_active = True
                self.measure_start = (e.xdata, e.ydata)
                
                # 기존에 그린 선이 있으면 제거
                if getattr(self, 'measure_line', None):
                    try: self.measure_line.remove()
                    except: pass
                if getattr(self, 'measure_text', None):
                    try: self.measure_text.remove()
                    except: pass
                    
                # 점선 점(그리기 시작) 생성
                self.measure_line, = self.ray_ax.plot([e.xdata, e.xdata], [e.ydata, e.ydata], 
                                                      color='#28a745', linestyle='--', lw=2, zorder=30)
                self.measure_text = self.ray_ax.text(e.xdata, e.ydata, '', color='#28a745', fontweight='bold',
                                                     bbox=dict(facecolor='white', alpha=0.9, edgecolor='#28a745', pad=3), 
                                                     zorder=30, ha='center', va='center')
                self.ray_canvas.draw_idle()
                return # 측정이 활성화된 상태에서는 다른 클릭 이벤트(노드 잡기 등) 무시
        # =========================================================================
        

        # (기존 SOURCEM 메쉬 편집용 클릭 로직은 그대로 유지)
        if target_ax == self.ax:
            s = QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier
            if s and e.button==3:
                n = self._find_nearest_node(e.xdata, e.ydata)
                if n: 
                    for (r,c) in self.engine.mesh_tables[0]['data']: 
                        if c==n[1] and (r,c) not in self.selected_nodes: self.selected_nodes.append((r,c))
                    self.plot_mesh(True); return
            if s and e.button==1: n = self._find_nearest_node(e.xdata, e.ydata); (self.selected_nodes.remove(n) if n in self.selected_nodes else self.selected_nodes.append(n)) if n else None; self.plot_mesh(True); return
            if e.button==1: n = self._find_nearest_node(e.xdata, e.ydata); (self.save_state(), setattr(self, 'drag_active', True), setattr(self, 'drag_node', n), self.plot_mesh(True)) if n else None

    def _find_nearest_node(self, z, r):
        md, t = float('inf'), None
        for r_i in self.engine.mesh_tables[0]['rows']:
            for c_i in self.engine.mesh_tables[0]['cols']:
                vz, vr = self.engine.mesh_tables[0]['data'].get((r_i,c_i)), self.engine.mesh_tables[1]['data'].get((r_i,c_i))
                if vz is not None and vr is not None: d = math.hypot(vz-z, vr-r); (md, t) = (d, (r_i, c_i)) if d<md else (md, t)
        return t if md<(self.ax.get_xlim()[1]-self.ax.get_xlim()[0])*0.02 else None
    
    def on_drag(self, e):
        if self.pan_active and self.pan_ax:
            if e.inaxes != self.pan_ax: return
            dx = (e.x - self.pan_start_xy[0]) * ((self.pan_start_xlim[1] - self.pan_start_xlim[0]) / self.pan_ax.bbox.width)
            dy = (e.y - self.pan_start_xy[1]) * ((self.pan_start_ylim[1] - self.pan_start_ylim[0]) / self.pan_ax.bbox.height)
            self.pan_ax.set_xlim(self.pan_start_xlim[0] - dx, self.pan_start_xlim[1] - dx)
            self.pan_ax.set_ylim(self.pan_start_ylim[0] - dy, self.pan_start_ylim[1] - dy)
            self.pan_ax.figure.canvas.draw_idle()
            return

        # =========================================================================
        # [NEW] Measure Tool: 드래그하며 선과 길이 업데이트 (Shift 키 직교 모드 포함)
        # =========================================================================
        if getattr(self, 'measure_active', False) and getattr(self, 'measure_start', None) and e.inaxes == self.ray_ax:
            if e.xdata is None or e.ydata is None: return
            
            start_x, start_y = self.measure_start
            cur_x, cur_y = e.xdata, e.ydata
            
            # [핵심] Shift 키가 눌려있는지 확인하여 90도(수평/수직) 고정
            modifiers = QApplication.keyboardModifiers()
            if modifiers & Qt.KeyboardModifier.ShiftModifier:
                # X축 이동량이 큰지, Y축 이동량이 큰지에 따라 방향 고정
                if abs(cur_x - start_x) > abs(cur_y - start_y):
                    cur_y = start_y  # 수평선으로 고정
                else:
                    cur_x = start_x  # 수직선으로 고정
                    
            # 선 데이터 업데이트
            self.measure_line.set_data([start_x, cur_x], [start_y, cur_y])
            
            # 길이 계산 및 텍스트 업데이트
            dist = math.hypot(cur_x - start_x, cur_y - start_y)
            
            scale_idx = self.cmb_ray_scale.currentIndex()
            unit_str = "mm" if scale_idx == 0 else "m" if scale_idx == 1 else "um"
            
            # 텍스트를 선의 중앙에 배치
            mid_x, mid_y = (start_x + cur_x) / 2.0, (start_y + cur_y) / 2.0
            self.measure_text.set_position((mid_x, mid_y))
            self.measure_text.set_text(f"{dist:.4f} {unit_str}")
            
            self.ray_canvas.draw_idle()
            return
        # =========================================================================       

        if e.inaxes == self.ax and self.drag_active and self.drag_node:
            self.engine.mesh_tables[0]['data'][self.drag_node], self.engine.mesh_tables[1]['data'][self.drag_node] = e.xdata, e.ydata
            self.engine.rebuild_physical_mesh()
            self.plot_mesh(True)
    
    def on_release(self, e):
        self.pan_active = False
        self.pan_ax = None
        
        if getattr(self, 'measure_active', False):
            self.measure_active = False
            return
        
        if self.drag_active: 
            self.drag_active=False; self.drag_node=None; self.is_updating_table=True
            [self.fill_mesh_table(t, self.engine.mesh_tables[i]) for i,t in enumerate([self.tab_z, self.tab_r])]
            self.is_updating_table=False; self.plot_mesh(True)
    
    def on_mesh_cell_changed(self, item, t_idx):
        if self.is_updating_table: return
        
        # 1. 최상단 'IDX' 글자 셀 자체를 건드린 경우 무시
        if item.row() == 0 and item.column() == 0:
            return
            
        # 2. 메쉬 컬럼 주소(가로축 IDX)가 변경된 경우
        if item.row() == 0 and item.column() > 0:
            try:
                new_c = int(item.text())
                old_c = self.engine.mesh_tables[t_idx]['cols'][item.column() - 1] 
                if new_c != old_c:
                    self.save_state()
                    if self.engine.rename_mesh_col(old_c, new_c):
                        self._update_all_tables_and_plot(None, "Rename Col")
                    else:
                        self.is_updating_table = True
                        item.setText(str(old_c))
                        self.is_updating_table = False
            except ValueError: pass
            return
            
        # 3. 메쉬 로우 주소(세로축 IDX)가 변경된 경우
        if item.column() == 0 and item.row() > 0:
            try:
                new_r = int(item.text())
                old_r = self.engine.mesh_tables[t_idx]['rows'][item.row() - 1]
                if new_r != old_r:
                    self.save_state()
                    if self.engine.rename_mesh_row(old_r, new_r):
                        self._update_all_tables_and_plot(None, "Rename Row")
                    else:
                        self.is_updating_table = True
                        item.setText(str(old_r))
                        self.is_updating_table = False
            except ValueError: pass
            return
            
        # 4. 일반 데이터 셀이 변경된 경우 (기존 로직)
        try: 
            r = int(self.mesh_tabs.widget(t_idx).item(item.row(), 0).text())
            c = int(self.mesh_tabs.widget(t_idx).item(0, item.column()).text())
            self.engine.mesh_tables[t_idx]['data'][(r,c)] = float(item.text())
            self.engine.rebuild_physical_mesh()
            self.plot_mesh(True)
        except: 
            pass
    
    def fill_mesh_table(self, t, m):
        t.blockSignals(True); t.clear(); rows, cols = sorted(m['rows']), sorted(m['cols'])
        if not rows: t.setRowCount(0); t.blockSignals(False); return
        t.setRowCount(len(rows)+1); t.setColumnCount(len(cols)+1); t.setItem(0,0,QTableWidgetItem("IDX"))
        for c,v in enumerate(cols): t.setItem(0,c+1,QTableWidgetItem(str(v)))
        for r,v in enumerate(rows): t.setItem(r+1,0,QTableWidgetItem(str(v)))
        for ri,r in enumerate(rows): 
            for ci,c in enumerate(cols): t.setItem(ri+1,ci+1,QTableWidgetItem(f"{m['data'].get((r,c),0):.5g}"))
        t.blockSignals(False)

    def run_ray_analysis(self):
        if not self.current_filepath:
            QMessageBox.warning(self, "Warning", "파일을 먼저 저장하거나 Load하세요.")
            return

        bd = os.path.dirname(os.path.abspath(__file__)) if not getattr(sys, 'frozen', False) else os.path.dirname(sys.executable)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        
        bd_dat = os.path.dirname(self.current_filepath)
        ray_file = os.path.join(bd_dat, f"{rn}.ray")
        
        if not os.path.exists(ray_file):
             if os.path.exists(os.path.join(bd_dat, "LaV.ray")):
                 ray_file = os.path.join(bd_dat, "LaV.ray")
        
        if not os.path.exists(ray_file):
            QMessageBox.critical(self, "Error", f"Ray file not found: {ray_file}")
            return
            
        self.lbl_ray_status.setText(f"Processing: {os.path.basename(ray_file)}")
        QApplication.processEvents()

        if self.engine.grid_z is None:
            dat_file = self.current_filepath
            if os.path.exists(dat_file):
                print(f"Auto-loading geometry from: {dat_file}")
                if not self.engine.load(dat_file):
                     QMessageBox.warning(self, "Warning", "Geometry loading failed.")

        scale_idx = self.cmb_ray_scale.currentIndex()
        scale_val = 1000.0 
        if scale_idx == 1: scale_val = 1.0
        elif scale_idx == 2: scale_val = 1000000.0
        
        try: tol_val = float(self.le_ray_tol.text())
        except: tol_val = 0.005

        self.last_ray_trajectories = self.engine.parse_ray_file(ray_file, scale=scale_val, slope_tol=tol_val)
        
        if not self.last_ray_trajectories:
            self.lbl_ray_status.setText("Failed to parse ray file.")
            return

        self.draw_ray_scene()
        
    def draw_ray_scene(self, preserve_view=False):
        if not hasattr(self, 'last_ray_trajectories') or not self.last_ray_trajectories:
            return

        saved_xlim = self.ray_ax.get_xlim()
        saved_ylim = self.ray_ax.get_ylim()
        self.ray_ax.clear()

        hide_n = getattr(self, 'spin_hide_rays', None)
        hide_count = hide_n.value() if hide_n else 0
        total_rays = len(self.last_ray_trajectories)
        
        if hide_count * 2 >= total_rays and total_rays > 0:
            hide_count = max(0, (total_rays // 2) - 1)
            if hasattr(self, 'spin_hide_rays'):
                self.spin_hide_rays.blockSignals(True)
                self.spin_hide_rays.setValue(hide_count)
                self.spin_hide_rays.blockSignals(False)
            
        if hide_count > 0:
            rays_to_plot = self.last_ray_trajectories[hide_count : -hide_count]
        else:
            rays_to_plot = self.last_ray_trajectories

        visible_rays = len(rays_to_plot)
        if hasattr(self, 'lbl_current_rays'):
            self.lbl_current_rays.setText(f"(현재 레이: {visible_rays} / {total_rays})")

        # -----------------------------------------------------------------
        # [스케일 로직 초기화] parse_ray_file에서 이미 단위에 맞게 변환되었으므로 
        # 화면에 그릴 때는 배율 조작 없이 그대로(1.0) 그립니다!
        # -----------------------------------------------------------------
        dat_unit = self.engine.params_conf.get('Units', 'mm').lower()
        disp_unit = "um" if "micron" in dat_unit else "mm"
        
        # UI 콤보박스 단위를 강제로 일치시킴 (글자 표기용)
        if not preserve_view:
            target_idx = 2 if "micron" in dat_unit else 0
            if self.cmb_ray_scale.currentIndex() != target_idx:
                self.cmb_ray_scale.blockSignals(True)
                self.cmb_ray_scale.setCurrentIndex(target_idx)
                self.cmb_ray_scale.blockSignals(False)

        Z = self.engine.grid_z
        R = self.engine.grid_r

        if Z is not None and R is not None:
            if self.chk_ray_core_mesh.isChecked():
                for r in range(Z.shape[0]):
                    self.ray_ax.plot(Z[r, :], R[r, :], color='#e0e0e0', lw=0.5, zorder=1)
                    self.ray_ax.plot(Z[r, :], -R[r, :], color='#e0e0e0', lw=0.5, zorder=1)
                for c in range(Z.shape[1]):
                    self.ray_ax.plot(Z[:, c], R[:, c], color='#e0e0e0', lw=0.5, zorder=1)
                    self.ray_ax.plot(Z[:, c], -R[:, c], color='#e0e0e0', lw=0.5, zorder=1)

            for i, e in enumerate(self.engine.electrodes):
                try:
                    ja, jb, ia, ib = e['Ja'], e['Jb'], e['Ia'], e['Ib']
                    if ib < Z.shape[0] and jb < Z.shape[1]:
                        z_poly = [Z[ia,ja], Z[ia,jb], Z[ib,jb], Z[ib,ja], Z[ia,ja]]
                        r_poly = [R[ia,ja], R[ia,jb], R[ib,jb], R[ib,ja], R[ia,ja]]
                        if not np.isnan(z_poly).any():
                            self.ray_ax.fill(z_poly, r_poly, color='#cccccc', alpha=0.6, zorder=2)
                            self.ray_ax.plot(z_poly, r_poly, 'k-', lw=1.5, zorder=3)
                            self.ray_ax.fill(z_poly, [-r for r in r_poly], color='#cccccc', alpha=0.6, zorder=2)
                            self.ray_ax.plot(z_poly, [-r for r in r_poly], 'k-', lw=1.5, zorder=3)
                except: pass

            if self.chk_ray_show_cathode.isChecked():
                try:
                    if self.engine.mesh_tables[0]['cols'] and Z is not None and R is not None:
                        first_col_idx = sorted(self.engine.mesh_tables[0]['cols'])[0]
                        cz_full = Z[:, first_col_idx]
                        cr_full = R[:, first_col_idx]
                        mask = ~np.isnan(cz_full) & ~np.isnan(cr_full)
                        if np.any(mask):
                            cz = cz_full[mask]
                            cr = cr_full[mask]
                            self.ray_ax.plot(cz, cr, 'k-', lw=2.0, zorder=5)
                            self.ray_ax.plot(cz, -cr, 'k-', lw=2.0, zorder=5)
                            min_z_idx = np.argmin(cz)
                            back_z = cz[min_z_idx]
                            back_r = cr[min_z_idx]
                            self.ray_ax.plot([back_z, back_z], [back_r, -back_r], 'k-', lw=2.0, zorder=5)
                except Exception as e:
                    pass

        # 뻥튀기 없이 파일에서 변환된 정확한 1:1 수치 그대로 렌더링
        for z_arr, r_arr in rays_to_plot:
            self.ray_ax.plot(z_arr, r_arr, 'r-', lw=0.5, alpha=0.7, zorder=10)
            self.ray_ax.plot(z_arr, [-r for r in r_arr], 'r-', lw=0.5, alpha=0.7, zorder=10)
                           
        # 빔 사이즈 측정
        if self.chk_ray_show_beamsize.isChecked() and rays_to_plot:
            last_z_list = [z_arr[-1] for z_arr, r_arr in rays_to_plot]
            target_z = np.max(last_z_list)
            
            end_r_values = []
            for z_arr, r_arr in rays_to_plot:
                # [수정] 중간에 전극에 부딪혀 탈락한 궤적은 무시합니다.
                # 끝까지 살아남아 도달한 궤적(마지막 Z값이 target_z와 거의 일치)만 취합합니다.
                if abs(z_arr[-1] - target_z) < 1e-3:
                    end_r_values.append(r_arr[-1])
               
            if end_r_values:
                max_r = np.max(end_r_values)
                min_r = np.min(end_r_values)
                beam_diameter = abs(max_r - min_r) * 2.0
                
                self.calculated_beam_size_um = beam_diameter
                
                arrow_x = target_z
                arrow_y_top = max_r 
                arrow_y_bot = -max_r 
                
                self.ray_ax.annotate('', xy=(arrow_x, arrow_y_top), xytext=(arrow_x, arrow_y_bot),
                                     arrowprops=dict(arrowstyle='<->', color='blue', lw=1.5), zorder=15)
                
                self.ray_ax.text(arrow_x + (self.ray_ax.get_xlim()[1] - self.ray_ax.get_xlim()[0])*0.01, 0,
                                 f"Beam Size\n{self.calculated_beam_size_um:.4f} {disp_unit}", 
                                 color='blue', fontweight='bold', fontsize=9,
                                 va='center', ha='left',
                                 bbox=dict(facecolor='white', alpha=0.8, edgecolor='none', pad=2),
                                 zorder=15)

        self.ray_ax.set_xlabel(f"Z ({disp_unit})")
        self.ray_ax.set_ylabel(f"R ({disp_unit})")
        
        try: tol_val = float(self.le_ray_tol.text())
        except: tol_val = 0.005
        self.ray_ax.set_title(f"Optimized Electron Beam Trajectories (Units: {disp_unit}, Tol: {tol_val})")
        self.ray_ax.grid(True, which='both', linestyle='--', linewidth=0.5, zorder=0)

        if hasattr(self, 'chk_ray_aspect') and self.chk_ray_aspect.isChecked():
            self.ray_ax.set_aspect('equal')
        else:
            self.ray_ax.set_aspect('auto')
        
        if preserve_view:
            self.ray_ax.set_xlim(saved_xlim)
            self.ray_ax.set_ylim(saved_ylim)
        else:
            if Z is not None and R is not None:
                max_r_geo = np.nanmax(R)
                self.ray_ax.set_ylim(-max_r_geo*1.2, max_r_geo*1.2)
        
        self.ray_fig.tight_layout()
        self.ray_canvas.draw()
        
        self.lbl_ray_status.setText(f"Loaded {len(self.last_ray_trajectories)} rays.")
    
    def apply_custom_zoom(self):
        try:
            z_min = float(self.le_zoom_zmin.text())
            z_max = float(self.le_zoom_zmax.text())
            r_min = float(self.le_zoom_rmin.text())
            r_max = float(self.le_zoom_rmax.text())
            
            if z_min >= z_max or r_min >= r_max:
                return 
            
            self.ray_ax.set_xlim(z_min, z_max)
            self.ray_ax.set_ylim(r_min, r_max)
            self.ray_canvas.draw()
        except ValueError:
            pass 

    def save_ray_image(self):
        f, _ = QFileDialog.getSaveFileName(self, "Save Image", "trajectory_plot.png", "PNG Files (*.png);;JPEG Files (*.jpg)")
        if f:
            self.ray_fig.savefig(f, dpi=150)
            QMessageBox.information(self, "Success", f"Plot saved to {f}")

    # =========================================================================
    # [NEW] .RAY 궤적 데이터를 CSV로 추출하는 기능
    # =========================================================================
    def export_ray_data_to_csv(self):
        if not hasattr(self, 'last_ray_trajectories') or not self.last_ray_trajectories:
            QMessageBox.warning(self, "Warning", "추출할 궤적 데이터가 없습니다. 먼저 [Load .RAY & Optimize]를 실행하세요.")
            return

        f, _ = QFileDialog.getSaveFileName(self, "Export Ray Data", "Ray_Trajectories.csv", "CSV Files (*.csv)")
        if not f: return

        try:
            import csv
            from itertools import zip_longest

            with open(f, 'w', newline='', encoding='utf-8') as csvfile:
                writer = csv.writer(csvfile)

                # 1. 엑셀 상단 헤더 만들기 (Ray1_Z, Ray1_R, Ray2_Z, Ray2_R ...)
                headers = []
                for i in range(len(self.last_ray_trajectories)):
                    headers.extend([f"Ray{i+1}_Z", f"Ray{i+1}_R"])
                writer.writerow(headers)

                # 2. 열(Column) 단위로 데이터 재구성
                # self.last_ray_trajectories는 [(z배열, r배열), (z배열, r배열), ...] 형태임
                columns = []
                for z_vals, r_vals in self.last_ray_trajectories:
                    columns.append(z_vals)
                    columns.append(r_vals)

                # 3. zip_longest로 길이가 다른 궤적 리스트들을 병합하여 줄 단위로 쓰기
                # 길이가 짧은 궤적은 빈칸("")으로 채워 엑셀이 틀어지지 않게 방지
                for row_data in zip_longest(*columns, fillvalue=""):
                    writer.writerow(row_data)

            QMessageBox.information(self, "Success", f"총 {len(self.last_ray_trajectories)}가닥의 궤적 데이터가 성공적으로 저장되었습니다.")
            
        except Exception as e:
            QMessageBox.critical(self, "Error", f"데이터 추출 중 오류 발생:\n{str(e)}")

    # [NEW] Run SOURCEB from Tab 5
    def run_sourceb_from_tab5(self):
        """Tab 5에서 버튼 클릭 시 호출. Tab 6으로 이동 후 실행 로직 시작"""
        self.main_tabs.setCurrentIndex(5)  # 6번째 탭 (인덱스 5)으로 이동
        self.run_sourceb_logic()

    def run_sourceb_logic(self):
        """SOURCEB 실행을 위한 준비 및 워커 스레드 시작"""
        if not self.current_filepath:
            QMessageBox.warning(self, "Warning", "파일을 먼저 저장하세요.")
            return

        # 경로 설정
        bd = os.path.dirname(self.current_filepath)
        rn = os.path.splitext(os.path.basename(self.current_filepath))[0]
        exe_path = engine_script("B")
        
        # 사용자 입력값 가져오기 (Tab 6의 입력 필드)
        try:
            max_alpha = float(self.le_bri_max_alpha.text())
            step_alpha = float(self.le_bri_step_alpha.text())
        except ValueError:
            QMessageBox.warning(self, "Input Error", "Max Alpha와 Increment에는 숫자를 입력해주세요.")
            return

        # UI 상태 업데이트
        self.btn_rerun_sourceb.setEnabled(False)
        self.status_label.setText(pname('B') + " 실행 중...")
        self.progress_bar.setVisible(True)
        self.progress_bar.setRange(0, 0)  # Indeterminate mode

        # 워커 스레드 설정 및 시작
        self.sourceb_worker = RunSourceBWorker(exe_path, rn, bd, max_alpha, step_alpha)
        self.sourceb_worker.finished_signal.connect(self.on_sourceb_finished)
        self.sourceb_worker.error_signal.connect(self.on_sourceb_error)
        self.sourceb_worker.start()

    def on_sourceb_finished(self, result):
        """SOURCEB 실행 완료 콜백"""
        self.btn_rerun_sourceb.setEnabled(True)
        self.progress_bar.setVisible(False)
        self.status_label.setText(pname('B') + " 완료")
        
        bri_path = result['bri_path']
        # 결과 파일 파싱 및 시각화
        self.load_and_plot_bri_data(bri_path)
        QMessageBox.information(self, "Success", pname('B') + " 계산이 완료되었습니다.")

    def on_sourceb_error(self, msg):
        """SOURCEB 실행 에러 콜백"""
        self.btn_rerun_sourceb.setEnabled(True)
        self.progress_bar.setVisible(False)
        self.status_label.setText(pname('B') + " 오류")
        QMessageBox.critical(self, "Error", msg)
             
    def load_and_plot_bri_data(self, filepath):
        """생성된 .bri 파일을 파싱하여 Tab 6의 테이블과 그래프 업데이트"""
        header, data = self.engine.parse_bri_results(filepath)

        # [수정 1] 단위 매핑 딕셔너리 추가
        unit_map = {
            'Tc': 'Tc (K)',
            'dV': 'dV (eV)',
            'Dcross': 'Dcross (um)',
            'Zcross': 'Zcross (mm)',
            'Cs': 'Cs (mm)',
            'Cc': 'Cc (mm)'
        }

        # 1. 속성 테이블 업데이트 (Header Info)
        self.bri_prop_table.setRowCount(0)
        if header:
            self.bri_prop_table.setRowCount(len(header))
            for i, (k, v) in enumerate(header.items()):
                # 키 값이 unit_map에 있으면 단위가 포함된 이름으로 변경
                disp_key = unit_map.get(k, k)
                self.bri_prop_table.setItem(i, 0, QTableWidgetItem(disp_key))
                self.bri_prop_table.setItem(i, 1, QTableWidgetItem(str(v)))

        # 2. 데이터 테이블 업데이트
        self.bri_data_table.setRowCount(0)
        alphas = []
        brights = []
        eff_ds = []

        if data:
            self.bri_data_table.setRowCount(len(data))
            for i, row in enumerate(data):
                self.bri_data_table.setItem(i, 0, QTableWidgetItem(f"{row['alpha']:.3f}"))
                self.bri_data_table.setItem(i, 1, QTableWidgetItem(f"{row['brightness']:.4e}"))
                self.bri_data_table.setItem(i, 2, QTableWidgetItem(f"{row['d_eff']:.4f}"))
                self.bri_data_table.setItem(i, 3, QTableWidgetItem(f"{row['current']:.4e}"))
                
                alphas.append(row['alpha'])
                brights.append(row['brightness'])
                eff_ds.append(row['d_eff'])

        # 3. 그래프 그리기
        self.bri_fig.clear()

        # 상단 그래프: Brightness vs Alpha
        ax1 = self.bri_fig.add_subplot(211)
        if alphas and brights:
            ax1.plot(alphas, brights, 'b.-', label='Brightness')
            ax1.set_ylabel('Brightness (A/cm²/sr)')
            ax1.set_xlabel('Beam Half Angle (mrad)')
            ax1.set_title('Brightness vs Beam Half Angle')
            ax1.grid(True, linestyle='--', alpha=0.6)
            ax1.legend()

        # 하단 그래프: Effective Crossover Diameter vs Alpha
        ax2 = self.bri_fig.add_subplot(212)
        if alphas and eff_ds:
            ax2.plot(alphas, eff_ds, 'r.-', label='Eff. Crossover')
            ax2.set_ylabel('Eff. Diameter (um)')
            ax2.set_xlabel('Beam Half Angle (mrad)')
            ax2.set_title('Effective Crossover Diameter')
            ax2.grid(True, linestyle='--', alpha=0.6)
            ax2.legend()

        self.bri_fig.tight_layout()
        self.bri_canvas.draw()

    # =========================================================================
    # [TAB 7] X-ray Brightness (표 헤더에 단위 추가 버전)
    # =========================================================================
    def _init_xray_bri_tab(self):
        layout = QHBoxLayout(self.tab_xray_bri) 
        splitter = QSplitter(Qt.Orientation.Horizontal)
        layout.addWidget(splitter)

        # (1) 왼쪽 패널 스크롤 설정
        left_scroll = QScrollArea()
        left_scroll.setWidgetResizable(True)
        left_scroll.setMinimumWidth(550)
        
        input_widget = QWidget()
        input_vbox = QVBoxLayout(input_widget)

        # 1. 파라미터 입력 폼
        param_group = QGroupBox("X-ray Source Parameters (Manual Edit Allowed)")
        grid = QGridLayout()
        
        self.xbri_params = {
            'voltage': QLineEdit("100.0"),  'spot_size': QLineEdit("0.13"),
            'current': QLineEdit("45.0"),   'target_z': QLineEdit("74"),
            'f_R': QLineEdit("0.826"),      'g_psi': QLineEdit("1.2"),
            'be_trans': QLineEdit("0.984"), 'filter_t': QLineEdit("0.5") 
        }
        for key in self.xbri_params:
            self.xbri_params[key].setStyleSheet("background-color: white;")
        
        grid.addWidget(QLabel("Accel. Voltage (kV):"), 0, 0); grid.addWidget(self.xbri_params['voltage'], 0, 1)
        grid.addWidget(QLabel("Tube Current (uA):"), 1, 0);   grid.addWidget(self.xbri_params['current'], 1, 1)
        grid.addWidget(QLabel("Focal Spot Size (um):"), 2, 0);grid.addWidget(self.xbri_params['spot_size'], 2, 1)
        grid.addWidget(QLabel("Target Atomic No. (Z):"), 3, 0);grid.addWidget(self.xbri_params['target_z'], 3, 1)
        grid.addWidget(QLabel("Self-Absorption (f_R):"), 4, 0);grid.addWidget(self.xbri_params['f_R'], 4, 1)
        grid.addWidget(QLabel("Angular Dist. g(ψ):"), 5, 0);   grid.addWidget(self.xbri_params['g_psi'], 5, 1)
        grid.addWidget(QLabel("Be Window Trans.:"), 6, 0);     grid.addWidget(self.xbri_params['be_trans'], 6, 1)
        grid.addWidget(QLabel("Be Thickness (mm):"), 7, 0);    grid.addWidget(self.xbri_params['filter_t'], 7, 1)
        
        # 버튼 2개 가로 배치 레이아웃
        action_btn_layout = QHBoxLayout()
        self.btn_fetch_data = QPushButton("1. Import Simulation Data")
        self.btn_fetch_data.setStyleSheet("background-color: #007bff; color: white; font-weight: bold; height: 35px;")
        self.btn_fetch_data.clicked.connect(self.fetch_sim_data_for_xray)

        self.btn_calc_xbri = QPushButton("2. Calculate Exact Brilliance")
        self.btn_calc_xbri.setStyleSheet("background-color: #e67e22; color: white; font-weight: bold; height: 35px;") 
        self.btn_calc_xbri.clicked.connect(self.calculate_xray_brightness)

        action_btn_layout.addWidget(self.btn_fetch_data)
        action_btn_layout.addWidget(self.btn_calc_xbri)
        grid.addLayout(action_btn_layout, 8, 0, 1, 2)
        
        param_group.setLayout(grid)
        input_vbox.addWidget(param_group)

        # 3. 7단계 요약 테이블
        input_vbox.addSpacing(10)
        input_vbox.addWidget(QLabel("<b>[기본 계산 결과 요약]</b>"))
        self.xbri_res_table = QTableWidget(9, 2)
        self.xbri_res_table.setHorizontalHeaderLabels(["Calculation Step", "Result Value"])
        self.xbri_res_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.xbri_res_table.verticalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.xbri_res_table.setMinimumHeight(280)
        self.xbri_res_table.setItem(0, 0, QTableWidgetItem("1. Conversion Eff. (η) [%]"))
        self.xbri_res_table.setItem(1, 0, QTableWidgetItem("2. Beam Power (P_e) [W]"))
        self.xbri_res_table.setItem(2, 0, QTableWidgetItem("2. X-ray Power (P_x) [mW]"))
        self.xbri_res_table.setItem(3, 0, QTableWidgetItem("3. Mean Energy (E_avg) [J]"))
        self.xbri_res_table.setItem(4, 0, QTableWidgetItem("3. Total Flux (Φ_t) [ph/s]"))
        self.xbri_res_table.setItem(5, 0, QTableWidgetItem("5. Brightness (B_0) [ph/s·mrad²]"))
        self.xbri_res_table.setItem(6, 0, QTableWidgetItem("6. After Be Window [ph/s·mrad²]"))
        self.xbri_res_table.setItem(7, 0, QTableWidgetItem("7. Focal Spot Area (A_f) [mm²]"))
        self.xbri_res_table.setItem(8, 0, QTableWidgetItem("7. Brilliance (B) [ph/s·mrad²·mm²]"))
        self.xbri_res_table.setAlternatingRowColors(True)
        input_vbox.addWidget(self.xbri_res_table)

        # =====================================================================
        # 4. 특성 X선 테이블 (헤더에 단위 추가)
        # =====================================================================
        input_vbox.addSpacing(10)
        input_vbox.addWidget(QLabel("<b>[특성 X선 피크의 Brightness / Brilliance]</b>"))
        self.peak_table = QTableWidget(4, 5) 
        self.peak_table.setHorizontalHeaderLabels(["선", "E (keV)", "Φ_char (ph/s)", "B_char (ph/s·mrad²)", "𝔅_char (ph/s·mrad²·mm²)"])
        self.peak_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.peak_table.verticalHeader().setVisible(False) 
        self.peak_table.setFixedHeight(140)
        self.peak_table.setAlternatingRowColors(True)
        input_vbox.addWidget(self.peak_table)

        # =====================================================================
        # 5. 에너지 구간별 적분 테이블 (헤더에 단위 추가)
        # =====================================================================
        input_vbox.addSpacing(10)
        input_vbox.addWidget(QLabel("<b>[에너지 구간별 적분 Brightness / Brilliance]</b>"))
        self.bin_table = QTableWidget(6, 4) 
        self.bin_table.setHorizontalHeaderLabels(["에너지 범위", "B (ph/s·mrad²)", "𝔅 (ph/s·mrad²·mm²)", "전체 비율"])
        self.bin_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.bin_table.verticalHeader().setVisible(False) 
        self.bin_table.setFixedHeight(210)
        self.bin_table.setAlternatingRowColors(True)
        input_vbox.addWidget(self.bin_table)

        # 6. 핵심 결론
        input_vbox.addSpacing(10)
        self.conclusion_label = QLabel("※ Calculate 버튼을 누르면 스펙트럼 데이터가 출력됩니다.")
        self.conclusion_label.setStyleSheet("background-color: #fdfdfd; border: 1px solid #ccc; padding: 10px; font-size: 13px;")
        self.conclusion_label.setWordWrap(True)
        input_vbox.addWidget(self.conclusion_label)

        input_vbox.addStretch()
        left_scroll.setWidget(input_widget)
        splitter.addWidget(left_scroll)

        # =====================================================================
        # [NEW] 테이블 엑셀 내보내기 이벤트 연결 (좌클릭 더블클릭 & 우클릭 메뉴)
        # =====================================================================
        self.xbri_res_table.cellDoubleClicked.connect(lambda r, c: self.export_table_to_excel(self.xbri_res_table, "Step1_7_Summary"))
        self.peak_table.cellDoubleClicked.connect(lambda r, c: self.export_table_to_excel(self.peak_table, "Characteristic_Xray_Peaks"))
        self.bin_table.cellDoubleClicked.connect(lambda r, c: self.export_table_to_excel(self.bin_table, "Energy_Bins_Integration"))

        for tbl in [self.xbri_res_table, self.peak_table, self.bin_table]:
            tbl.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
            tbl.customContextMenuRequested.connect(lambda pos, t=tbl: self.show_table_context_menu(pos, t))
        # =====================================================================

        # =====================================================================
        # (2) 오른쪽: 스펙트럼 그래프 & 툴바 & 변환 버튼 영역
        # =====================================================================
        right_widget = QWidget()
        right_vbox = QVBoxLayout(right_widget)
        
        # 상단 툴바 레이아웃 구성
        tb_layout = QHBoxLayout()
        self.xbri_fig = Figure(facecolor='white')
        self.xbri_canvas = FigureCanvas(self.xbri_fig)
        
        # [NEW] 그래프 캔버스 우클릭 이벤트 연결
        self.xbri_canvas.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.xbri_canvas.customContextMenuRequested.connect(self.show_graph_context_menu)
        
        self.xbri_toolbar = MyNavigationToolbar(self.xbri_canvas, self.tab_xray_bri)
        self.xbri_toolbar.custom_home_callback = self.update_xray_plot 
        
        self.xbri_plot_mode = 'energy' 
        self.xbri_plot_data = None     
        
        self.btn_toggle_xaxis = QPushButton("Switch to Wavelength (Å)")
        self.btn_toggle_xaxis.setStyleSheet("background-color: #17a2b8; color: white; font-weight: bold; padding: 5px 15px;")
        self.btn_toggle_xaxis.clicked.connect(self.toggle_xray_plot_mode)
        
        tb_layout.addWidget(self.xbri_toolbar)
        tb_layout.addStretch()
        tb_layout.addWidget(self.btn_toggle_xaxis)
        
        right_vbox.addLayout(tb_layout)
        
        self.xbri_ax = self.xbri_fig.add_subplot(111)
        right_vbox.addWidget(self.xbri_canvas)
        splitter.addWidget(right_widget)
        
        splitter.setSizes([600, 1200])

    def fetch_sim_data_for_xray(self):
        """파란 버튼 클릭 시: Tab 1, 5, 6의 시뮬레이션 데이터를 입력칸에 덮어씁니다."""
        
        # 1. 가속 전압 가져오기 (Tab 1: SOURCEM)
        accel_v = 0.0
        for row in range(self.table_bound.rowCount()):
            try:
                node_item = self.table_bound.item(row, 0)
                val_item = self.table_bound.item(row, 1)
                if node_item and val_item and int(float(node_item.text())) == 1: 
                    accel_v = abs(float(val_item.text()))
                    break 
            except ValueError: pass
            
        if accel_v > 0: 
            self.xbri_params['voltage'].setText(f"{accel_v / 1000.0:.1f}") 
        else: 
            QMessageBox.warning(self, "Warning", "Tab 1에서 Node 1(가속 전압)을 찾을 수 없습니다.")

        # =====================================================================
        # [수정완료] 2. Focal Spot Size 가져오기 (오직 1곳에서만 처리하여 덮어쓰기 방지)
        # 1순위: Tab 5의 Beam Size (um) / 2순위: Tab 6의 Dcross
        # =====================================================================
        spot_size_found = False
        
        if hasattr(self, 'calculated_beam_size_um') and self.calculated_beam_size_um > 0:
            # 5번 탭의 값이 있으면 우선 적용!
            self.xbri_params['spot_size'].setText(f"{self.calculated_beam_size_um:.4f}")
            spot_size_found = True
        else:
            # 5번 탭 값이 없으면 6번 탭 Dcross 적용
            for row in range(self.bri_prop_table.rowCount()):
                item_key = self.bri_prop_table.item(row, 0)
                if item_key and "Dcross" in item_key.text():
                    self.xbri_params['spot_size'].setText(self.bri_prop_table.item(row, 1).text())
                    spot_size_found = True
                    break
                    
        if not spot_size_found: 
            QMessageBox.warning(self, "Warning", "Tab 5에서 Beam Size를 측정하거나 Tab 6에서 Dcross를 계산해주세요.")
        # =====================================================================

        # 3. 튜브 전류 가져오기 (Tab 6: SOURCEB)
        current_found = False
        if self.bri_data_table.rowCount() > 0:
            item_current = self.bri_data_table.item(self.bri_data_table.rowCount() - 1, 3) 
            if item_current:
                self.xbri_params['current'].setText(item_current.text())
                current_found = True
                
        if not current_found: 
            QMessageBox.warning(self, "Warning", "Tab 6에서 전류 값을 찾을 수 없습니다.")
            
        # 4. 모두 성공했을 때 상태 표시줄 업데이트
        if accel_v > 0 and spot_size_found and current_found: 
            self.status_label.setText("Simulation parameters successfully imported.")

    def calculate_xray_brightness(self):
        """정밀 수식 계산 (타겟 물질별 자기흡수 f_R 자동 계산 기능 포함)"""
        try:
            # 1. 텍스트 박스에서 기본 파라미터 읽기
            V_kv = float(self.xbri_params['voltage'].text())
            I_ua = float(self.xbri_params['current'].text())
            D_um = float(self.xbri_params['spot_size'].text())
            Z = int(float(self.xbri_params['target_z'].text())) 
            g_psi = float(self.xbri_params['g_psi'].text())
            be_trans_avg = float(self.xbri_params['be_trans'].text())
            t_Be_mm = float(self.xbri_params['filter_t'].text())

            # =================================================================
            # [NEW] 타겟 물질(Z)별 자기흡수(f_R) 자동 계산 로직
            # =================================================================
            # 전자 침투 깊이는 밀도에 반비례한다고 가정 (W 기준 l = 16.67 um)
            target_props = {
                74: {'sym': 'W',  'rho': 19.3,  'mu_rho_mean': 5.92}, # 텅스텐
                42: {'sym': 'Mo', 'rho': 10.22, 'mu_rho_mean': 7.50}, # 몰리브덴
                29: {'sym': 'Cu', 'rho': 8.96,  'mu_rho_mean': 1.20}, # 구리
                47: {'sym': 'Ag', 'rho': 10.49, 'mu_rho_mean': 11.0}, # 은
                45: {'sym': 'Rh', 'rho': 12.41, 'mu_rho_mean': 8.50}, # 로듐
            }

            if Z in target_props:
                t_rho = target_props[Z]['rho']
                t_mu_rho = target_props[Z]['mu_rho_mean']
                
                # W(밀도 19.3)의 경로 1.667e-3 cm를 기준으로 밀도에 따른 투과 경로 비례 계산
                l_cm = 1.667e-3 * (19.3 / t_rho) 
                mu_linear = t_mu_rho * t_rho # 선형 감쇠 계수
                
                # 새로운 f_R 계산 및 UI 자동 업데이트
                auto_f_R = math.exp(-mu_linear * l_cm)
                self.xbri_params['f_R'].setText(f"{auto_f_R:.3f}")
            
            # (자동 업데이트 되었거나 사용자가 수동 입력한) 최종 f_R 값 읽기
            f_R_avg = float(self.xbri_params['f_R'].text())
            
            # =================================================================
            # 2. 기본 7단계 스칼라 계산 (첫 번째 테이블용)
            # =================================================================
            V = V_kv * 1000.0          
            i_e = I_ua * 1e-6          
            D_mm = D_um * 1e-3         
            
            C = 1.1e-9
            eta_thick = C * Z * V
            P_e = V * i_e              
            P_x = eta_thick * P_e      
            
            E_mean_kev = V_kv / 3.0    
            E_mean_J = E_mean_kev * 1000.0 * 1.60218e-19 
            Phi_t = P_x / E_mean_J     
            
            B_0_mrad = (Phi_t / (4.0 * math.pi)) * f_R_avg * g_psi / 1e6    
            B_after = B_0_mrad * be_trans_avg
            
            A_f = math.pi * ((D_mm / 2.0) ** 2) 
            Brilliance = B_after / A_f if A_f > 0 else 0.0
            
            # 첫 번째 요약 테이블 채우기
            def set_res(row, val, fmt):
                self.xbri_res_table.setItem(row, 1, QTableWidgetItem(f"{val:{fmt}}"))
            set_res(0, eta_thick * 100.0, ".4f") 
            set_res(1, P_e, ".3f")
            set_res(2, P_x * 1000.0, ".2f")
            set_res(3, E_mean_J, ".3e")
            set_res(4, Phi_t, ".2e")
            set_res(5, B_0_mrad, ".2e")
            set_res(6, B_after, ".2e")
            set_res(7, A_f, ".2e")
            set_res(8, Brilliance, ".2e")

            # =================================================================
            # 3. 특성 X선 피크 정보 표 채우기
            # =================================================================
            xray_db = {
                74: {'sym': 'W',  'edge': 69.5,  'ka1': 59.32, 'ka2': 57.98, 'kb1': 67.24},
                42: {'sym': 'Mo', 'edge': 20.0,  'ka1': 17.48, 'ka2': 17.37, 'kb1': 19.61}, 
                29: {'sym': 'Cu', 'edge': 8.98,  'ka1': 8.05,  'ka2': 8.03,  'kb1': 8.91},  
                47: {'sym': 'Ag', 'edge': 25.51, 'ka1': 22.16, 'ka2': 21.99, 'kb1': 24.94}, 
                45: {'sym': 'Rh', 'edge': 23.22, 'ka1': 20.22, 'ka2': 20.07, 'kb1': 22.72}, 
                24: {'sym': 'Cr', 'edge': 5.99,  'ka1': 5.41,  'ka2': 5.40,  'kb1': 5.95},
            }
            
            phi_ka1 = phi_ka2 = phi_kb1 = 0
            if Z in xray_db and V_kv >= xray_db[Z]['edge']:
                scale = I_ua / 45.0
                phi_ka1 = 5.0e11 * scale
                phi_ka2 = 2.5e11 * scale
                phi_kb1 = 1.5e11 * scale
                
            phi_char_total = phi_ka1 + phi_ka2 + phi_kb1

            def pop_peak_tbl(r, name, E, phi):
                B = phi * g_psi / (4 * math.pi * 1e6)
                Bril = B / A_f if A_f > 0 else 0
                self.peak_table.setItem(r, 0, QTableWidgetItem(name))
                self.peak_table.setItem(r, 1, QTableWidgetItem(f"{E}" if E > 0 else "-"))
                self.peak_table.setItem(r, 2, QTableWidgetItem(f"{phi:.1e}"))
                self.peak_table.setItem(r, 3, QTableWidgetItem(f"{B:.2e}"))
                self.peak_table.setItem(r, 4, QTableWidgetItem(f"{Bril:.2e}"))

            k_data = xray_db.get(Z, {'ka1':0, 'ka2':0, 'kb1':0})
            pop_peak_tbl(0, "K_α1", k_data['ka1'], phi_ka1)
            pop_peak_tbl(1, "K_α2", k_data['ka2'], phi_ka2)
            pop_peak_tbl(2, "K_β1", k_data['kb1'], phi_kb1)
            pop_peak_tbl(3, "K선 합계", 0, phi_char_total)
            for j in range(5): self.peak_table.item(3, j).setFont(QFont("Arial", weight=QFont.Weight.Bold))

            # =================================================================
            # 4. 에너지 배열 및 스펙트럼 생성
            # =================================================================
            energies = np.linspace(5, max(V_kv, 6), 1000)
            dE = energies[1] - energies[0]
            
            K0 = 4.53e8 * (I_ua / 45.0) 
            dPhi_gen = K0 * Z * (V_kv - energies) / energies
            dPhi_gen[dPhi_gen < 0] = 0 
            
            # 텅스텐(W) 기준 근사 스펙트럼 곡선 유지 (UI용 시각화)
            E_W_data = np.array([5, 10, 20, 30, 40, 50, 60, 69.49, 69.51, 80, 90, 100])
            mu_rho_W_data = np.array([200, 100, 26.2, 8.94, 4.44, 2.60, 1.69, 1.17, 6.86, 5.19, 4.03, 3.21])
            mu_W = np.interp(energies, E_W_data, mu_rho_W_data) * 19.3
            f_R_E = np.exp(-mu_W * 1.667e-3)
            
            E_Be_data = np.array([5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
            mu_rho_Be_data = np.array([4.20, 0.600, 0.207, 0.174, 0.166, 0.160, 0.155, 0.150, 0.143, 0.136, 0.130])
            mu_Be = np.exp(np.interp(np.log(energies), np.log(E_Be_data), np.log(mu_rho_Be_data))) * 1.848
            T_Be_E = np.exp(-mu_Be * (t_Be_mm / 10.0))
            
            dPhi_out = dPhi_gen * f_R_E * T_Be_E
            dPhi_graph = np.copy(dPhi_out)
            
            if Z in xray_db and V_kv >= xray_db[Z]['edge']:
                pw = V_kv * 0.005 
                scale = I_ua / 45.0
                dPhi_graph += (5e11 * scale) * np.exp(-((energies - xray_db[Z]['ka1'])**2) / (2 * pw**2))
                dPhi_graph += (2.5e11 * scale) * np.exp(-((energies - xray_db[Z]['ka2'])**2) / (2 * pw**2))
                dPhi_graph += (1.5e11 * scale) * np.exp(-((energies - xray_db[Z]['kb1'])**2) / (2 * pw**2))

            # =================================================================
            # 5. 에너지 구간 적분 표
            # =================================================================
            bins = [(5, 20), (20, 40), (40, 55), (55, 70), (70, 100)]
            bin_labels = ["5-20 keV", "20-40 keV", "40-55 keV", "55-70 keV", "70-100 keV"]
            total_B = total_Bril = 0
            results_B, results_Bril = [], []

            for i, (b_min, b_max) in enumerate(bins):
                idx = (energies >= b_min) & (energies < min(b_max, V_kv))
                phi_cont = np.sum(dPhi_out[idx]) * dE if np.any(idx) else 0
                if Z in xray_db and V_kv >= xray_db[Z]['edge']:
                    if b_min <= xray_db[Z]['ka1'] < b_max: phi_cont += phi_ka1
                    if b_min <= xray_db[Z]['ka2'] < b_max: phi_cont += phi_ka2
                    if b_min <= xray_db[Z]['kb1'] < b_max: phi_cont += phi_kb1

                B_bin = phi_cont * g_psi / (4 * math.pi * 1e6); Bril_bin = B_bin / A_f if A_f > 0 else 0
                results_B.append(B_bin); results_Bril.append(Bril_bin)
                total_B += B_bin; total_Bril += Bril_bin

            for i in range(5):
                ratio = (results_B[i] / total_B * 100.0) if total_B > 0 else 0
                self.bin_table.setItem(i, 0, QTableWidgetItem(bin_labels[i]))
                self.bin_table.setItem(i, 1, QTableWidgetItem(f"{results_B[i]:.2e}"))
                self.bin_table.setItem(i, 2, QTableWidgetItem(f"{results_Bril[i]:.2e}"))
                self.bin_table.setItem(i, 3, QTableWidgetItem(f"{ratio:.1f}%"))
                
            self.bin_table.setItem(5, 0, QTableWidgetItem("전체 합계"))
            self.bin_table.setItem(5, 1, QTableWidgetItem(f"{total_B:.2e}"))
            self.bin_table.setItem(5, 2, QTableWidgetItem(f"{total_Bril:.2e}"))
            self.bin_table.setItem(5, 3, QTableWidgetItem("100.0%"))
            for j in range(4): self.bin_table.item(5, j).setFont(QFont("Arial", weight=QFont.Weight.Bold))

            # =================================================================
            # 6. 핵심 결론 텍스트
            # =================================================================
            max_idx = np.argmax(dPhi_out) if len(dPhi_out) > 0 else 0
            peak_spec_Bril = (dPhi_out[max_idx] * g_psi / (4 * math.pi * 1e6)) / A_f if A_f > 0 else 0
            ka1_Bril = (phi_ka1 * g_psi / (4 * math.pi * 1e6)) / A_f if A_f > 0 else 0
            target_sym = xray_db[Z]['sym'] if Z in xray_db else f"Z={Z}"
            
            self.conclusion_label.setText(
                f"<b style='font-size:14px; color:#c0392b;'>[핵심 결론]</b><br>"
                f"<b>Bremsstrahlung 피크 (~ {energies[max_idx]:.1f} keV)에서의 spectral brilliance:</b><br>"
                f"&nbsp;&nbsp;d𝔅/dE = <span style='color:blue;'>{peak_spec_Bril:.2e}</span> ph/(s·mrad²·mm²·keV)<br><br>"
                f"<b>{target_sym} K_α1 특성선 피크의 brilliance:</b><br>"
                f"&nbsp;&nbsp;𝔅_Kα1 = <span style='color:blue;'>{ka1_Bril:.2e}</span> ph/(s·mrad²·mm²)"
            )

            # 계산된 데이터 보관 (토글 버튼을 위해 필요)
            self.xbri_plot_data = {
                'E': energies,
                'gen_E': dPhi_gen,
                'out_E': dPhi_graph,
                'target_sym': target_sym,
                'V_kv': V_kv,
                't_Be_mm': t_Be_mm
            }
            
            # 그래프 즉시 렌더링 호출
            self.update_xray_plot()
            self.status_label.setText(f"Calculation complete. Target: {target_sym}, Auto f_R: {f_R_avg:.3f}")
            
        except Exception as e:
            QMessageBox.critical(self, "Error", f"계산 중 오류 발생: {str(e)}")

    # =========================================================================
    # [NEW] 테이블 및 그래프 엑셀 데이터 추출 함수 모음
    # =========================================================================
    def show_table_context_menu(self, pos, table_widget):
        """표에서 우클릭 시 엑셀 저장 메뉴를 띄웁니다."""
        menu = QMenu(self)
        export_action = menu.addAction("표 데이터 Excel(CSV)로 내보내기")
        action = menu.exec(table_widget.mapToGlobal(pos))
        
        if action == export_action:
            default_name = "Exported_Table"
            if table_widget == self.xbri_res_table: default_name = "Step1_7_Summary"
            elif table_widget == self.peak_table: default_name = "Characteristic_Xray_Peaks"
            elif table_widget == self.bin_table: default_name = "Energy_Bins_Integration"
            self.export_table_to_excel(table_widget, default_name)

    def export_table_to_excel(self, table_widget, default_name):
        """선택한 테이블의 데이터를 CSV로 저장합니다."""
        import csv 
        path, _ = QFileDialog.getSaveFileName(self, "Export Table to Excel", f"{default_name}.csv", "CSV Files (*.csv);;All Files (*)")
        if not path: return
            
        try:
            with open(path, 'w', newline='', encoding='utf-8-sig') as f:
                writer = csv.writer(f)
                headers = [table_widget.horizontalHeaderItem(c).text() if table_widget.horizontalHeaderItem(c) else "" for c in range(table_widget.columnCount())]
                writer.writerow(headers)
                for r in range(table_widget.rowCount()):
                    writer.writerow([table_widget.item(r, c).text() if table_widget.item(r, c) else "" for c in range(table_widget.columnCount())])
            QMessageBox.information(self, "Export Success", f"테이블 데이터가 성공적으로 저장되었습니다:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Error", f"데이터 저장 중 오류가 발생했습니다:\n{str(e)}")

    def show_graph_context_menu(self, pos):
        """그래프 캔버스에서 우클릭 시 엑셀 저장 메뉴를 띄웁니다."""
        menu = QMenu(self)
        export_action = menu.addAction("Export Graph Data")
        action = menu.exec(self.xbri_canvas.mapToGlobal(pos))
        
        if action == export_action:
            self.export_graph_data_to_csv()

    def export_graph_data_to_csv(self):
        """그래프의 1000개 포인트 로우 데이터를 CSV로 저장합니다."""
        import csv
        if getattr(self, 'xbri_plot_data', None) is None:
            QMessageBox.warning(self, "Warning", "저장할 그래프 데이터가 없습니다. 먼저 계산을 실행하세요.")
            return

        path, _ = QFileDialog.getSaveFileName(self, "Save Graph Raw Data", "Spectrum_RawData.csv", "CSV Files (*.csv);;All Files (*)")
        if not path: return
            
        try:
            data = self.xbri_plot_data
            E_arr = data['E']
            gen_E = data['gen_E']
            out_E = data['out_E']
            
            with open(path, 'w', newline='', encoding='utf-8-sig') as f:
                writer = csv.writer(f)
                writer.writerow(["[Simulation Parameters]"])
                writer.writerow(["Target Material", data['target_sym']])
                writer.writerow(["Accel. Voltage (kV)", data['V_kv']])
                writer.writerow(["Be Thickness (mm)", data['t_Be_mm']])
                writer.writerow([]) 
                writer.writerow(["Energy (keV)", "Wavelength (Å)", "Internal Gen (ph/s/keV)", "Final Output (ph/s/keV)"])
                
                for i in range(len(E_arr)):
                    e_val = E_arr[i]
                    wl_val = 12.398 / e_val if e_val > 0 else 0.0 
                    writer.writerow([f"{e_val:.4f}", f"{wl_val:.4f}", f"{gen_E[i]:.4e}", f"{out_E[i]:.4e}"])
                    
            QMessageBox.information(self, "Export Success", f"그래프 원본 데이터가 성공적으로 저장되었습니다:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Error", f"데이터 저장 중 오류가 발생했습니다:\n{str(e)}")          

    # =========================================================================
    # [NEW] 토글 버튼 이벤트 및 실제 플로팅 함수
    # =========================================================================
    def toggle_xray_plot_mode(self):
        """에너지(keV)와 파장(Å) 모드를 전환합니다."""
        if not hasattr(self, 'xbri_plot_mode'):
            self.xbri_plot_mode = 'energy'
            
        if self.xbri_plot_mode == 'energy':
            self.xbri_plot_mode = 'wavelength'
            self.btn_toggle_xaxis.setText("Switch to Energy (keV)")
            self.btn_toggle_xaxis.setStyleSheet("background-color: #6f42c1; color: white; font-weight: bold; padding: 5px 15px;")
        else:
            self.xbri_plot_mode = 'energy'
            self.btn_toggle_xaxis.setText("Switch to Wavelength (Å)")
            self.btn_toggle_xaxis.setStyleSheet("background-color: #17a2b8; color: white; font-weight: bold; padding: 5px 15px;")
            
        self.update_xray_plot()

    def update_xray_plot(self):
        """저장된 데이터를 바탕으로 현재 모드(Energy/Wavelength)에 맞게 그래프를 그립니다."""
        if not hasattr(self, 'xbri_plot_data') or self.xbri_plot_data is None:
            return
            
        data = self.xbri_plot_data
        self.xbri_ax.clear()
        
        if self.xbri_plot_mode == 'energy':
            x = data['E']
            y_gen = data['gen_E']
            y_out = data['out_E']
            
            self.xbri_ax.plot(x, y_gen, color='gray', linestyle='--', linewidth=1.5, label='Internal Gen')
            self.xbri_ax.plot(x, y_out, color='blue', linewidth=2.0, label='Final Output')
            self.xbri_ax.fill_between(x, y_out, color='blue', alpha=0.2)
            
            self.xbri_ax.set_title(f"X-ray Spectrum by Energy (Target {data['target_sym']}, {data['V_kv']} kV, Be={data['t_Be_mm']}mm)")
            self.xbri_ax.set_xlabel("Photon Energy (keV)")
            self.xbri_ax.set_ylabel("Intensity (ph/s/keV)")
            self.xbri_ax.set_xlim(0, data['V_kv'] * 1.05) # 0부터 관전압+5% 까지
            
        else: # Wavelength 모드
            # E(keV) = 12.398 / λ(Å) 관계 이용
            # dPhi/dλ = dPhi/dE * |dE/dλ| = dPhi/dE * (E^2 / 12.398)
            x_wl = 12.398 / data['E']
            jacobian = (data['E']**2) / 12.398
            
            y_gen_wl = data['gen_E'] * jacobian
            y_out_wl = data['out_E'] * jacobian
            
            # 파장 순서대로 배열 정렬 (fill_between을 꼬임 없이 그리기 위함)
            sort_idx = np.argsort(x_wl)
            x_wl_sorted = x_wl[sort_idx]
            y_gen_wl_sorted = y_gen_wl[sort_idx]
            y_out_wl_sorted = y_out_wl[sort_idx]
            
            self.xbri_ax.plot(x_wl_sorted, y_gen_wl_sorted, color='gray', linestyle='--', linewidth=1.5, label='Internal Gen')
            self.xbri_ax.plot(x_wl_sorted, y_out_wl_sorted, color='darkgreen', linewidth=2.0, label='Final Output')
            self.xbri_ax.fill_between(x_wl_sorted, y_out_wl_sorted, color='darkgreen', alpha=0.2)
            
            self.xbri_ax.set_title(f"X-ray Spectrum by Wavelength (Target {data['target_sym']}, {data['V_kv']} kV, Be={data['t_Be_mm']}mm)")
            self.xbri_ax.set_xlabel("Wavelength ($\AA$)")
            self.xbri_ax.set_ylabel("Intensity (ph/s/$\AA$)")
            self.xbri_ax.set_xlim(0, max(x_wl_sorted) * 1.05) # 파장 최대치 (저에너지 5keV 기준 약 2.48Å)

        self.xbri_ax.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
        self.xbri_ax.grid(True, linestyle=':', alpha=0.7)
        self.xbri_ax.legend(loc='upper right')
        self.xbri_canvas.draw()
    
    # =========================================================================
    # [NEW] 주기율표 (이미지 완벽 매칭: 주기율표 상단 빈 공간에 범례 배치)
    # =========================================================================
    def _init_periodic_tab(self):
        main_layout = QHBoxLayout(self.tab_periodic)
        splitter = QSplitter(Qt.Orientation.Horizontal)
        main_layout.addWidget(splitter)

        try:
            from PyQt6.QtWidgets import QTextBrowser, QLabel, QScrollArea, QGridLayout, QPushButton, QVBoxLayout, QHBoxLayout, QWidget, QFrame, QSizePolicy
            from PyQt6.QtCore import Qt
            
            if not ELEMENT_DATA: # 파일이 없을 때를 대비한 안전장치
                raise ImportError("element_db.py 파일이 없습니다.")

            # --- 1. 왼쪽 정보 패널 (이제 상세 정보만 깔끔하게 표시) ---
            pt_info_widget = QWidget()
            pt_info_layout = QVBoxLayout(pt_info_widget)
            pt_info_layout.addWidget(QLabel("<b>[원소 상세 정보]</b>"))
            
            self.element_info_display = QTextBrowser()
            self.element_info_display.setStyleSheet("background-color: #f8f9fa; font-size: 14px; padding: 10px; border: 1px solid #ced4da; border-radius: 5px;")
            self.element_info_display.setText("<b>주기율표가 로드되었습니다!</b><br><br>1. 오른쪽에서 <b>원소를 클릭</b>하면 상세 정보가 표시됩니다.<br>2. 상단의 <b>범례 블록을 클릭</b>하면 해당 계열만 하이라이트됩니다.")
            pt_info_layout.addWidget(self.element_info_display, 1)
            
            # 필터 초기화 버튼 추가 (편의성)
            btn_reset = QPushButton("🔄 필터 초기화 (전체 보기)")
            btn_reset.setStyleSheet("background-color: #ecf0f1; border: 1px solid #bdc3c7; border-radius: 3px; font-size: 13px; font-weight: bold; padding: 8px;")
            btn_reset.setCursor(Qt.CursorShape.PointingHandCursor)
            btn_reset.clicked.connect(lambda: self.apply_pt_filter("type:reset"))
            pt_info_layout.addWidget(btn_reset)

            # =================================================================
            # [NEW] 선택한 원소의 일함수를 Tab 1 음극재(Cathode)로 보내는 버튼 추가
            # =================================================================
            self.btn_apply_wf = QPushButton("⚡ 선택한 원소를 음극재 일함수로 적용 (Tab 1)")
            self.btn_apply_wf.setStyleSheet("background-color: #28a745; color: white; border: 1px solid #218838; border-radius: 3px; font-size: 13px; font-weight: bold; padding: 8px; margin-top: 5px;")
            self.btn_apply_wf.setCursor(Qt.CursorShape.PointingHandCursor)
            self.btn_apply_wf.clicked.connect(self.apply_wf_to_cathode)
            self.btn_apply_wf.setEnabled(False) # 초기에는 비활성화 (원소 선택 시 활성화됨)
            pt_info_layout.addWidget(self.btn_apply_wf)
            # =================================================================

            splitter.addWidget(pt_info_widget)

            # --- 2. 오른쪽 주기율표 그리드 패널 ---
            pt_grid_widget = QWidget()
            self.pt_grid_layout = QGridLayout(pt_grid_widget)
            self.pt_grid_layout.setSpacing(1)
            
            # =================================================================
            # [핵심 반영] 주기율표 상단 빈공간(row 1~3, col 3~12)에 범례 삽입
            # =================================================================
            legend_frame = QFrame()
            legend_frame.setFixedSize(540, 160) # 올려주신 캡처와 비슷한 황금비율
            legend_frame.setStyleSheet("background-color: transparent;")
            legend_layout = QGridLayout(legend_frame)
            legend_layout.setSpacing(3)
            legend_layout.setContentsMargins(0, 0, 0, 0)
            
            # 범례 상단 타이틀 (ㄷ자 테두리 구현)
            lbl_metal = QLabel("금속")
            lbl_metal.setAlignment(Qt.AlignmentFlag.AlignCenter | Qt.AlignmentFlag.AlignBottom)
            lbl_metal.setStyleSheet("font-weight: bold; font-size: 16px; border-top: 2px solid black; border-left: 2px solid black; border-right: 2px solid black; padding-bottom: 2px; margin-bottom: 1px;")
            lbl_semi = QLabel("준금속")
            lbl_semi.setAlignment(Qt.AlignmentFlag.AlignCenter | Qt.AlignmentFlag.AlignBottom)
            lbl_semi.setStyleSheet("font-weight: bold; font-size: 16px; margin-bottom: 1px;")
            lbl_nonmetal = QLabel("비금속")
            lbl_nonmetal.setAlignment(Qt.AlignmentFlag.AlignCenter | Qt.AlignmentFlag.AlignBottom)
            lbl_nonmetal.setStyleSheet("font-weight: bold; font-size: 16px; border-top: 2px solid black; border-left: 2px solid black; border-right: 2px solid black; padding-bottom: 2px; margin-bottom: 1px;")
            
            legend_layout.addWidget(lbl_metal, 0, 0, 1, 5)
            legend_layout.addWidget(lbl_semi, 0, 5, 1, 1)
            legend_layout.addWidget(lbl_nonmetal, 0, 6, 1, 2)
            
            TYPE_COLORS = {
                '알칼리 금속': '#f2c75c', '알칼리 토금속': '#ece85f', '란타넘족': '#e8d0a4', '악티늄족': '#f5c6d3',
                '전이 금속': '#f2bda8', '전이후 금속': '#a9d4e5', '준금속': '#9fdfc4', '반응성 비금속': '#8be574',
                '비활성 기체': '#dfbaed'
            }
            
            def make_btn(text, type_name):
                btn = QPushButton(text)
                color = TYPE_COLORS.get(type_name, "#ffffff")
                btn.setStyleSheet(f"""
                    QPushButton {{ background-color: {color}; font-size: 13px; font-family: 'Malgun Gothic'; font-weight: bold; border: 1px solid #777; border-radius: 0px; }}
                    QPushButton:hover {{ border: 2px solid black; }}
                """)
                btn.setCursor(Qt.CursorShape.PointingHandCursor)
                btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
                btn.clicked.connect(lambda checked=False, val=type_name: self.apply_pt_filter(f"type:{val}"))
                return btn
                
            # \n을 활용한 세로 글씨 적용 및 병합 배치
            legend_layout.addWidget(make_btn("알\n칼\n리\n\n금\n속", '알칼리 금속'), 1, 0, 2, 1)
            legend_layout.addWidget(make_btn("알\n칼\n리\n\n토\n금\n속", '알칼리 토금속'), 1, 1, 2, 1)
            legend_layout.addWidget(make_btn("란타넘족", '란타넘족'), 1, 2, 1, 1)
            legend_layout.addWidget(make_btn("악티늄족", '악티늄족'), 2, 2, 1, 1)
            legend_layout.addWidget(make_btn("전\n이\n\n금\n속", '전이 금속'), 1, 3, 2, 1)
            legend_layout.addWidget(make_btn("전\n이\n후\n\n금\n속", '전이후 금속'), 1, 4, 2, 1)
            legend_layout.addWidget(make_btn("준\n금\n속", '준금속'), 1, 5, 2, 1)
            legend_layout.addWidget(make_btn("비\n금\n속", '반응성 비금속'), 1, 6, 2, 1)
            legend_layout.addWidget(make_btn("비\n활\n성\n\n기\n체", '비활성 기체'), 1, 7, 2, 1)
            
            legend_layout.setRowStretch(0, 1)
            legend_layout.setRowStretch(1, 4)
            legend_layout.setRowStretch(2, 4)
            
            # 그리드 좌표 (row: 1, col: 3) 위치에 병합(rowSpan=3, colSpan=10)하여 정확히 빈 공간에 꽂아 넣습니다.
            self.pt_grid_layout.addWidget(legend_frame, 1, 3, 3, 10, alignment=Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignHCenter)
            # =================================================================

            col_subtitles = {15: "15족 원소", 16: "16족 원소", 17: "할로젠"}
            for c in range(1, 19):
                header_text = f"{c}"
                if c in col_subtitles: header_text += f"<br><span style='font-size:10px; color:blue;'>{col_subtitles[c]}</span>"
                lbl = QLabel(header_text)
                lbl.setAlignment(Qt.AlignmentFlag.AlignCenter | Qt.AlignmentFlag.AlignBottom)
                lbl.setStyleSheet("font-size: 18px; font-family: 'Malgun Gothic'; color: #003366; padding-bottom: 2px;")
                self.pt_grid_layout.addWidget(lbl, 0, c)

            for r in range(1, 8):
                lbl = QLabel(str(r))
                lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                lbl.setStyleSheet("font-size: 18px; font-family: 'Malgun Gothic'; color: #003366; padding-right: 5px;")
                self.pt_grid_layout.addWidget(lbl, r, 0)
                
            lbl_lan = QLabel("6")
            lbl_lan.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            lbl_lan.setStyleSheet("font-size: 16px; font-family: 'Malgun Gothic'; color: #3b76a0; padding-right: 5px;")
            self.pt_grid_layout.addWidget(lbl_lan, 9, 2)
            
            lbl_act = QLabel("7")
            lbl_act.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            lbl_act.setStyleSheet("font-size: 16px; font-family: 'Malgun Gothic'; color: #3b76a0; padding-right: 5px;")
            self.pt_grid_layout.addWidget(lbl_act, 10, 2)

            # 라벨 (57-71, 89-103)
            lbl_lan_range = QLabel("57-71")
            lbl_lan_range.setAlignment(Qt.AlignmentFlag.AlignCenter)
            lbl_lan_range.setStyleSheet("font-size: 11px; font-weight: bold; color: #555; background-color: #fdfdfd; border: 1px dashed #ccc;")
            self.pt_grid_layout.addWidget(lbl_lan_range, 6, 3)

            lbl_act_range = QLabel("89-103")
            lbl_act_range.setAlignment(Qt.AlignmentFlag.AlignCenter)
            lbl_act_range.setStyleSheet("font-size: 11px; font-weight: bold; color: #555; background-color: #fdfdfd; border: 1px dashed #ccc;")
            self.pt_grid_layout.addWidget(lbl_act_range, 7, 3)

            self.pt_buttons = {}
            self.pt_labels = {}
            self.current_pt_filter = None

            if ELEMENT_DATA:
                # [NEW] 더블클릭을 정밀하게 잡아내기 위한 클릭 카운터 및 타이머 딕셔너리
                self.click_timers = {}
                self.click_counts = {}

                for atomic_number, data in ELEMENT_DATA.items():
                    btn = QPushButton()  # <--- DoubleClickButton 대신 기본 QPushButton 사용!
                    btn.setFixedSize(65, 80)
                    
                    bg_color = TYPE_COLORS.get(data.get('type', ''), "#ffffff")
                    btn.setStyleSheet(f"QPushButton {{ background-color: {bg_color}; border: 1px solid #999; border-radius: 0px; }} QPushButton:hover {{ border: 2px solid #000; }}")
                    
                    btn_layout = QVBoxLayout(btn)
                    btn_layout.setContentsMargins(4, 2, 4, 2)
                    btn_layout.setSpacing(0)
                    
                    phase = data.get('phase', '미지')
                    if phase == '기체': t_color = "#cc0000"
                    elif phase == '액체': t_color = "blue"
                    elif phase == '고체': t_color = "black"
                    else: t_color = "gray"
                    
                    lbl_num = QLabel(str(atomic_number))
                    lbl_num.setStyleSheet(f"color: {t_color}; font-size: 11px; font-family: Arial; font-weight: normal; background: transparent; border: none;")
                    lbl_num.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                    lbl_num.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)  
                    
                    lbl_sym = QLabel(data['symbol'])
                    lbl_sym.setStyleSheet(f"color: {t_color}; font-size: 24px; font-weight: bold; font-family: Arial; background: transparent; border: none; margin-bottom: -2px;")
                    lbl_sym.setAlignment(Qt.AlignmentFlag.AlignCenter)
                    lbl_sym.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)  
                    
                    mass_val = data.get('mass', '')
                    try: mass_str = f"{float(mass_val):.3f}" if mass_val != 'N/A' else mass_val
                    except: mass_str = mass_val
                        
                    lbl_name = QLabel(f"<span style='font-size: 11px;'>{data['name']}</span><br><span style='font-size: 10px;'>{mass_str}</span>")
                    lbl_name.setStyleSheet(f"color: {t_color}; font-family: 'Malgun Gothic'; background: transparent; border: none; line-height: 1.1;")
                    lbl_name.setAlignment(Qt.AlignmentFlag.AlignCenter)
                    lbl_name.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)  
                    
                    btn_layout.addWidget(lbl_num)
                    btn_layout.addWidget(lbl_sym)
                    btn_layout.addWidget(lbl_name)
                    
                    self.pt_buttons[atomic_number] = btn
                    self.pt_labels[atomic_number] = (lbl_num, lbl_sym, lbl_name)
                    
                    act_row = data['row'] + 1; act_col = data['col'] + 1

                    # =========================================================
                    # [핵심] 완벽한 더블클릭 인식 로직 (QTimer 활용)
                    # =========================================================
                    self.click_counts[atomic_number] = 0
                    self.click_timers[atomic_number] = QTimer()
                    self.click_timers[atomic_number].setSingleShot(True)

                    def handle_clicks(num=atomic_number):
                        """단일 클릭과 더블클릭을 구분하여 처리하는 헬퍼 함수"""
                        self.click_counts[num] += 1
                        
                        if self.click_counts[num] == 1:
                            # 첫 번째 클릭: 타이머 시작 (300ms 대기)
                            # 300ms 안에 두 번째 클릭이 안 오면 단일 클릭으로 간주
                            self.click_timers[num].start(300)
                            
                        elif self.click_counts[num] == 2:
                            # 두 번째 클릭: 더블클릭으로 인정! 타이머 정지
                            self.click_timers[num].stop()
                            self.click_counts[num] = 0
                            
                            # (1) 정보도 띄우고
                            self.show_element_info(num)
                            # (2) 7번 탭으로 휙! 넘어가서 계산!
                            self.set_target_atomic_no(num)

                    def on_timeout(num=atomic_number):
                        """타이머 종료 시 (단일 클릭 확정)"""
                        self.click_counts[num] = 0
                        self.show_element_info(num)

                    # 타이머 시간 초과 시그널 연결
                    self.click_timers[atomic_number].timeout.connect(lambda n=atomic_number: on_timeout(n))
                    
                    # 버튼 클릭 시그널 연결
                    btn.clicked.connect(lambda checked=False, n=atomic_number: handle_clicks(n))
                    # =========================================================

                    self.pt_grid_layout.addWidget(btn, act_row, act_col)
            
            self.pt_grid_layout.setRowMinimumHeight(8, 20)
            self.pt_grid_layout.setColumnMinimumWidth(0, 30)

            pt_scroll = QScrollArea()
            pt_scroll.setWidget(pt_grid_widget)
            pt_scroll.setWidgetResizable(True)
            pt_scroll.setStyleSheet("QScrollArea { border: none; }")
            splitter.addWidget(pt_scroll)
            splitter.setSizes([350, 1450])

        except Exception as e:
            error_widget = QWidget(); error_layout = QVBoxLayout(error_widget)
            error_layout.addWidget(QLabel(f"<h2>주기율표 로드 실패</h2><b style='color:red;'>{str(e)}</b>"))
            splitter.addWidget(error_widget)
   
    # -------------------------------------------------------------------------
    # 필터 기능 (범례 버튼 클릭 시 조건에 안 맞는 원소 암전)
    # -------------------------------------------------------------------------
    def apply_pt_filter(self, filter_query):
        if not ELEMENT_DATA: return
        filter_type, filter_val = filter_query.split(":")
        
        # 'reset' 버튼을 눌렀거나, 이미 선택된 필터를 다시 누른 경우 해제
        if filter_val == "reset" or getattr(self, 'current_pt_filter', None) == (filter_type, filter_val):
            self.current_pt_filter = None
        else:
            self.current_pt_filter = (filter_type, filter_val)
            
        TYPE_COLORS = {
            '알칼리 금속': '#f2c75c', '알칼리 토금속': '#ece85f', '란타넘족': '#e8d0a4', 
            '악티늄족': '#f5c6d3', '전이 금속': '#f2bda8', '전이후 금속': '#a9d4e5', 
            '준금속': '#9fdfc4', '반응성 비금속': '#8be574', '비활성 기체': '#dfbaed', '미지': '#e8e8e8'
        }
        
        for num, btn in self.pt_buttons.items():
            data = ELEMENT_DATA.get(num, {})
            is_match = False
            
            if self.current_pt_filter is None: 
                is_match = True
            else:
                if filter_type == 'phase': is_match = (data.get('phase', '미지') == filter_val)
                elif filter_type == 'type': is_match = (data.get('type', '') == filter_val)
                    
            lbl_num, lbl_sym, lbl_name = self.pt_labels[num]
            orig_phase = data.get('phase', '미지')
            
            if is_match or self.current_pt_filter is None:
                bg_color = TYPE_COLORS.get(data.get('type', ''), "#ffffff")
                border_color = "#999"
                hover_border = "black"
                p_color = "#cc0000" if orig_phase == '기체' else "blue" if orig_phase == '액체' else "gray" if orig_phase == '미지' else "black"
                t_color = "#333"
            else:
                bg_color = "#f4f4f4" 
                border_color = "#ddd"
                hover_border = "#ccc"
                p_color = "#bbb"
                t_color = "#ccc"

            btn.setStyleSheet(f"QPushButton {{ background-color: {bg_color}; border: 1px solid {border_color}; border-radius: 0px; }} QPushButton:hover {{ border: 2px solid {hover_border}; }}")
            lbl_num.setStyleSheet(f"font-size: 11px; color: {t_color}; border:none; background:transparent;")
            lbl_sym.setStyleSheet(f"font-size: 24px; font-weight: bold; color: {p_color}; border:none; background:transparent;")
            lbl_name.setStyleSheet(f"font-size: 11px; color: {t_color}; border:none; background:transparent;")

    # -------------------------------------------------------------------------
    # [추가] 더블클릭 시 7번 탭으로 원자번호 전달 및 이동 (즉시 계산 포함)
    # -------------------------------------------------------------------------
    def set_target_atomic_no(self, atomic_number):
        # 1. 7번 탭의 Target Atomic No. 칸에 원자번호 입력
        self.xbri_params['target_z'].setText(str(atomic_number))
        
        # 2. 7번 탭(인덱스 6)으로 화면 전환
        self.main_tabs.setCurrentIndex(6) 
        self.status_label.setText(f"Target Atomic No. set to {atomic_number}.")
        
        # 3. [핵심 추가] 값이 바뀌었으니 곧바로 X-ray 휘도 계산 함수를 자동 실행!
        self.calculate_xray_brightness()

    # -------------------------------------------------------------------------
    # 원소 클릭 시 왼쪽 패널에 상세 정보 표시 (+ 일함수 연동)
    # -------------------------------------------------------------------------
    def show_element_info(self, atomic_number):
        if not ELEMENT_DATA: return
        
        try:
            data = ELEMENT_DATA.get(atomic_number)
            if not data: return
            
            # 현재 선택된 원소 번호 기억 (버튼 클릭 시 사용)
            self.current_selected_atomic_number = atomic_number
            
            mass = data.get('mass', 'N/A')
            phase = data.get('phase', 'N/A')
            density = data.get('density', 'N/A')
            melt = data.get('melt', 'N/A')
            boil = data.get('boil', 'N/A')
            en = data.get('en', 'N/A')
            e_config = data.get('e_config', 'N/A')
            wf = data.get('wf', 'N/A')  # [NEW] 일함수 데이터 로드
            desc = data.get('desc', '해당 원소에 대한 설명이 없습니다.')
            
            info_html = f"""
            <div style='font-family: "Malgun Gothic", sans-serif; color:#2c3e50;'>
                <h1 style='margin-bottom: 5px; border-bottom: 2px solid #3498db; padding-bottom: 5px;'>
                    <span style='font-size: 32px; color: #e74c3c;'>{data['symbol']}</span> 
                    <span style='font-size: 22px;'>{data['name']}</span>
                </h1>
                <div style='font-size: 14px; color: #7f8c8d; margin-bottom: 15px;'>
                    원자 번호: <b>{atomic_number}</b> &nbsp;|&nbsp; 계열: <b>{data['type']}</b>
                </div>
                <div style='background-color:#ecf0f1; padding:12px; border-radius:6px; margin-bottom: 15px; font-size: 13px; line-height: 1.5;'>
                    {desc}
                </div>
                <table style='width: 100%; border-collapse: collapse; font-size: 14px;'>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e; width: 40%;'><b>상태 (STP)</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{phase}</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>원자량</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{mass} u</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>밀도</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{density} g/cm³</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>녹는점</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{melt} °C</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>끓는점</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{boil} °C</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>전기 음성도</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#2c3e50;'>{en}</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>일함수 (Work Func.)</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#c0392b; font-weight: bold;'>{wf}{' eV' if wf != 'N/A' else ''}</td></tr>
                    <tr><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; color:#34495e;'><b>전자 배치</b></td><td style='padding: 8px 4px; border-bottom: 1px solid #bdc3c7; font-family: "Consolas", monospace; font-size: 13px;'>{e_config}</td></tr>
                </table>
            </div>
            """
            self.element_info_display.setHtml(info_html)
            
            # [NEW] 일함수 적용 버튼 상태 업데이트
            if hasattr(self, 'btn_apply_wf'):
                if wf != 'N/A':
                    self.btn_apply_wf.setEnabled(True)
                    self.btn_apply_wf.setText(f"⚡ {data['symbol']} 일함수({wf} eV) Tab 1에 적용")
                    self.btn_apply_wf.setStyleSheet("background-color: #28a745; color: white; border: 1px solid #218838; border-radius: 3px; font-size: 13px; font-weight: bold; padding: 8px; margin-top: 5px;")
                else:
                    self.btn_apply_wf.setEnabled(False)
                    self.btn_apply_wf.setText(f"⚡ {data['symbol']} (일함수 데이터 없음)")
                    self.btn_apply_wf.setStyleSheet("background-color: #6c757d; color: #e9ecef; border: 1px solid #5a6268; border-radius: 3px; font-size: 13px; font-weight: bold; padding: 8px; margin-top: 5px;")
            
        except Exception as e:
            self.element_info_display.setText(f"데이터 로드 에러: {str(e)}")


    # -------------------------------------------------------------------------
    # [NEW] 선택한 원소의 일함수 값을 Tab 1 (SOURCEM)에 적용하는 함수
    # -------------------------------------------------------------------------
    def apply_wf_to_cathode(self):
        if not hasattr(self, 'current_selected_atomic_number'): return
        
        data = ELEMENT_DATA.get(self.current_selected_atomic_number)
        if not data: return
        
        wf = data.get('wf', 'N/A')
        if wf != 'N/A':
            # Tab 1의 입력 칸에 값 설정
            if 'Work Function' in self.inputs:
                self.inputs['Work Function'].setText(str(wf))
                
                # 빈칸이라면 Richardson 상수도 보편적인 금속 기준(120 A/cm²K²)으로 채워주면 편함
                if 'Richardson' in self.inputs and not self.inputs['Richardson'].text():
                    self.inputs['Richardson'].setText("120")
            
            # Tab 1로 자동 이동
            self.main_tabs.setCurrentIndex(0)
            self.status_label.setText(f"Cathode Work Function set to {wf} eV ({data['symbol']}).")



# =========================================================================
    # [NEW] 메쉬 안전성 진단 및 스마트 분할 로직 모음
    # =========================================================================
    def update_mesh_warning(self):
        self.engine.check_mesh_validity(silent=True)
        ar = self.engine.max_aspect_ratio
        
        if not hasattr(self, 'lbl_mesh_warn'): return
        
        if ar > 20.0:
            self.lbl_mesh_warn.setText(f"🚨 위험: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: white; background-color: red; font-weight: bold; padding: 2px 5px;")
        elif ar > 10.0:
            self.lbl_mesh_warn.setText(f"⚠️ 주의: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: black; background-color: yellow; font-weight: bold; padding: 2px 5px;")
        else:
            self.lbl_mesh_warn.setText(f"✅ 안전: 종횡비({ar:.1f})")
            self.lbl_mesh_warn.setStyleSheet("color: white; background-color: green; font-weight: bold; padding: 2px 5px;")

    def diagnose_mesh_safety(self):
        """현재 메쉬에서 엔진이 터질 가능성이 가장 높은 칼국수 구간을 찾아내어 도면에 표시합니다."""
        self.engine.check_mesh_validity()
        ar = self.engine.max_aspect_ratio
        
        msg = f"<b>현재 최대 종횡비(Aspect Ratio): {ar:.1f}</b><br><br>"
        if ar > 20.0:
            msg += "<span style='color:red;'><b>🚨 매우 위험합니다!</b></span><br>런게-쿠타 적분 시 스텝 수가 폭증하여 메모리 누수(Crash)가 발생할 확률이 매우 높습니다.<br>"
        elif ar > 10.0:
            msg += "<span style='color:orange;'><b>⚠️ 주의가 필요합니다.</b></span><br>계산이 매우 느려지거나 일부 궤적이 소실될 수 있습니다.<br>"
        else:
            msg += "<span style='color:green;'><b>✅ 안전한 메쉬입니다.</b></span><br>현재 상태로도 충분히 쾌적하게 계산됩니다."
            
        if hasattr(self.engine, 'worst_element_poly') and self.engine.worst_element_poly and ar > 10.0:
            z_coords, r_coords = self.engine.worst_element_poly
            z_mid = sum(z_coords) / 4.0
            r_mid = sum(r_coords) / 4.0
            
            msg += f"<br><br><b>📍 문제 위치:</b> Z = {z_mid:.3f} mm, R = {r_mid:.3f} mm 부근<br>"
            msg += "<b>(도면에서 빨간색 박스로 강조된 곳 양 끝점을 선택하고 '스마트 분할' 하세요)</b>"
            
            self.plot_mesh(preserve_view=True)
            
            z_poly = [z_coords[0], z_coords[1], z_coords[2], z_coords[3], z_coords[0]]
            r_poly = [r_coords[0], r_coords[1], r_coords[2], r_coords[3], r_coords[0]]
            self.ax.plot(z_poly, r_poly, color='red', lw=4.0, zorder=20)
            self.ax.fill(z_poly, r_poly, color='red', alpha=0.4, zorder=19)
            
            self.ax.annotate("최악의 종횡비 구간", 
                             xy=(z_mid, r_mid), xycoords='data',
                             xytext=(0, 60), textcoords='offset points',
                             arrowprops=dict(facecolor='red', shrink=0.05, width=2),
                             fontsize=13, fontweight='bold', color='white',
                             bbox=dict(boxstyle="round,pad=0.3", fc="red", ec="black", lw=2),
                             ha='center', zorder=21)
            self.canvas.draw()
            
        QMessageBox.information(self, "Mesh Safety Diagnostics", msg)

    def smart_z_split(self):
        """선택된 두 Column 사이의 Z 구간을 안전 종횡비 내에 들어오도록 자동 분할합니다."""
        if len(self.selected_nodes) != 2:
            QMessageBox.warning(self, "Warning", "분할할 구간의 양 끝 점(서로 다른 Column) 2개를 선택하세요.")
            return
            
        c1 = self.selected_nodes[0][1]
        c2 = self.selected_nodes[1][1]
        if c1 == c2:
            QMessageBox.warning(self, "Warning", "서로 다른 Column(가로축)에 있는 점을 선택하세요.")
            return

        c_start, c_end = min(c1, c2), max(c1, c2)
        
        r_idx = self.selected_nodes[0][0]
        z_start = self.engine.mesh_tables[0]['data'].get((r_idx, c_start))
        z_end = self.engine.mesh_tables[0]['data'].get((r_idx, c_end))
        if z_start is None or z_end is None: return
        
        dz_total = abs(z_end - z_start)
        
        min_dr = 999.0
        cols = sorted(self.engine.mesh_tables[1]['cols'])
        for i in range(len(self.engine.mesh_tables[1]['rows'])-1):
            r1 = self.engine.mesh_tables[1]['data'].get((self.engine.mesh_tables[1]['rows'][i], c_start), 0)
            r2 = self.engine.mesh_tables[1]['data'].get((self.engine.mesh_tables[1]['rows'][i+1], c_start), 0)
            min_dr = min(min_dr, abs(r2 - r1))
            
        if min_dr == 0 or min_dr == 999.0: min_dr = 0.001
        
        target_dz = min_dr * 10.0
        needed_splits = int(dz_total / target_dz)
        available_indices = c_end - c_start - 1
        
        if available_indices <= 0:
            QMessageBox.critical(self, "Error", f"Column 인덱스({c_start} ~ {c_end}) 사이에 번호 여유가 없습니다.\n먼저 Column 인덱스를 여유있게 수정(Rename)하세요.")
            return
            
        actual_splits = min(needed_splits, available_indices)
        if actual_splits <= 0:
            QMessageBox.information(self, "Info", "이미 충분히 촘촘하거나 더 이상 쪼갤 수 없습니다.")
            return

        reply = QMessageBox.question(self, "Smart Split", 
                                     f"Z거리: {dz_total:.3f} mm\n권장 분할 수: {needed_splits}개\n적용 가능 분할 수: {actual_splits}개\n\n자동 분할을 진행하시겠습니까?",
                                     QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
        
        if reply == QMessageBox.StandardButton.Yes:
            self.save_state()
            step_z = dz_total / (actual_splits + 1)
            step_idx = (c_end - c_start) / (actual_splits + 1)
            
            for i in range(1, actual_splits + 1):
                new_c = int(c_start + step_idx * i)
                new_z = z_start + step_z * i
                
                if new_c not in self.engine.mesh_tables[0]['cols']:
                    for t_idx in range(4):
                        table = self.engine.mesh_tables[t_idx]
                        table['cols'].append(new_c)
                        for r in table['rows']:
                            v1 = table['data'].get((r, c_start))
                            v2 = table['data'].get((r, c_end))
                            if v1 is not None and v2 is not None:
                                if t_idx == 0:
                                    table['data'][(r, new_c)] = v1 + (v2 - v1) * (i / (actual_splits + 1))
                                else:
                                    table['data'][(r, new_c)] = v1 + (v2 - v1) * (i / (actual_splits + 1))
                    
            for t in self.engine.mesh_tables:
                t['cols'] = sorted(list(set(t['cols'])))
                
            self._update_all_tables_and_plot(None, "Smart Split")
            QMessageBox.information(self, "Success", f"{actual_splits}개의 라인이 삽입되었습니다.\n빨간 불이 꺼졌는지 확인하세요.")
            
# =============================================================================
# [NEW] 무단 튕김 방지 시스템 (Global Exception Handler)
# 파이썬 에러 발생 시 프로그램이 꺼지지 않고 에러 메시지 창을 띄웁니다.
# =============================================================================
import traceback

def global_exception_handler(exc_type, exc_value, exc_traceback):
    """에러가 발생하면 강제 종료하는 대신 팝업창을 띄웁니다."""
    error_msg = "".join(traceback.format_exception(exc_type, exc_value, exc_traceback))
    print(error_msg) # 콘솔에도 출력
    
    # 에러 팝업창 생성
    msg_box = QMessageBox()
    msg_box.setIcon(QMessageBox.Icon.Critical)
    msg_box.setWindowTitle("프로그램 오류 발생")
    msg_box.setText("아래의 [Show Details...] 버튼을 눌러 원인을 확인하세요.")
    msg_box.setDetailedText(error_msg)
    msg_box.exec()

# 파이썬의 기본 에러 처리기를 위에서 만든 함수로 교체
sys.excepthook = global_exception_handler
        
        
if __name__ == "__main__":
    app = QApplication(sys.argv)
    window = SourceGUI_Final_v17_12()
    window.show()
    sys.exit(app.exec())
