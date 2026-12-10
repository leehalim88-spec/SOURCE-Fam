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
import base64
import zlib
import tempfile
import atexit
import shutil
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
# ---------------------------------------------------------------------------
# Where the engine programs live.
#
# SOURCEGUI2 is meant to be carried around as a single file, so the five
# engine programs it drives (V, T, A, P, B) are stored inside this file as
# zlib + base64 blobs instead of sitting in the same folder.  They are
# unpacked into a temporary folder the first time an engine is started and
# that folder is removed again when the GUI exits.
#
#   * If the loose engine files ARE present beside this script, they are used
#     directly, so working with the plain files still behaves as before.
#   * Otherwise the bundled copy is unpacked and used.
# ---------------------------------------------------------------------------
if getattr(sys, 'frozen', False):
    APP_DIR = os.path.dirname(os.path.abspath(sys.executable))
else:
    APP_DIR = os.path.dirname(os.path.abspath(__file__))

_ENGINE_TEMP_DIR = None
_ENGINE_TEMP_PATHS = {}
_ENGINE_CLEANUP_READY = False


def _remove_engine_temp_dir():
    # Called by atexit: the unpacked engines are throw-away copies.
    global _ENGINE_TEMP_DIR
    folder = _ENGINE_TEMP_DIR
    _ENGINE_TEMP_DIR = None
    if not folder:
        return
    try:
        shutil.rmtree(folder, ignore_errors=True)
    except Exception:
        pass


def _engine_dir():
    # Folder that holds the unpacked engine scripts.  Created on first use so
    # that a GUI session which never runs an engine leaves no files behind.
    global _ENGINE_TEMP_DIR, _ENGINE_CLEANUP_READY
    if _ENGINE_TEMP_DIR is not None:
        return _ENGINE_TEMP_DIR
    _ENGINE_TEMP_DIR = tempfile.mkdtemp(prefix='sourcegui2_')
    if not _ENGINE_CLEANUP_READY:
        atexit.register(_remove_engine_temp_dir)
        _ENGINE_CLEANUP_READY = True
    return _ENGINE_TEMP_DIR


def _extract_engine(key):
    # Unpack one bundled engine and return the path of the written script.
    # Returns None when nothing is bundled for that key.
    entry = _EMBEDDED_ENGINES.get(key)
    if entry is None:
        return None
    done = _ENGINE_TEMP_PATHS.get(key)
    if done and os.path.exists(done):
        return done
    name, blob = entry
    try:
        raw = zlib.decompress(base64.b64decode(blob))
    except Exception:
        return None
    path = os.path.join(_engine_dir(), name)
    try:
        with open(path, 'wb') as fh:
            fh.write(raw)
    except Exception:
        return None
    _ENGINE_TEMP_PATHS[key] = path
    return path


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
    # key ('M', 'V', 'T', 'A', 'P', 'B').
    #
    # A loose file beside the GUI wins, so editing the plain engine files
    # keeps working.  When there is none, the copy bundled into this file is
    # unpacked into a temporary folder and used instead.
    candidates = PROGRAM_FILES.get(key)
    if not candidates:
        raise KeyError('unknown engine program: %r' % (key,))
    for name in candidates:
        path = os.path.join(APP_DIR, name)
        if os.path.exists(path):
            return path
    extracted = _extract_engine(key)
    if extracted:
        return extracted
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
        
        
# ---------------------------------------------------------------------------
# Bundled engine programs.
#
# SOURCEGUI2 is meant to be carried around as one file, so the five Python
# engines it drives are stored here as zlib + base64 blobs instead of sitting
# next to the GUI.  They are unpacked into a temporary folder the first time
# an engine is started and removed again when the GUI exits.
#
#   V  potentials and space charge   ->  .par .pot .ray .fcs
#   T  trajectories                  ->  .res .ray
#   A  optical properties            ->  .opt .ray
#   P  plots                         ->  png / csv
#   B  brightness                    ->  .bri
# ---------------------------------------------------------------------------
_EMBEDDED_ENGINES = {
    'V': (
        'SOURCEV.py',
        """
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
        """,
    ),
    'T': (
        'SOURCET.py',
        """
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
zVhFPLatReaEERV9DEQUXZxsUdhdc6GFcEjPPIwnFSPZGN/8Id5SiVeyZQnm0V+1MAhJzfQ5pzQu8jUme4LJOVzI4oYyFeBh
BAxFnfEYzWlFO4UMN6G938CqrMVeIPzXIVDgoeWMsUarwJ8TiFi70/kbtMwp9pHu2EsbrXLt+Of4sLOfByQm8+kqQOsSr//V
S/reRLiWCtGNgTdDwOo19efWKHmFzcOFt0yC4SiA5UYwxP1DzvRGo/EsmmbsjQebClyNcJbQKYWXpp5/BkuwdM48BpVPGbyb
0dFG86ffPbmdLEeLeI6HAizxJoFirIPZQE0ajDg9Pw1XgeisJIVOVqOU+eJXvumGCVSe5b249oMFGl/wTziPnKiV8Kc8BDd/
f2gmJrWTKkTjd3/2y/f/7df/7//8/fu//J8ffvN37MN//9fv/+rfvf/3f/HhP/3ph3/7v9//6k/f/+q3Xfbhb//vh9/8kr3/
1f/68Ot/eP9ff/v+b/5OsPB3//K37//6H9j7P/3l+7/+uw+//PsP/+XPut1uQ29S8/Gzrx/jTbxt9rMgG829eIx32MXxcqEl
PcXJXOnPeBkN/WmY96LeBj6qiu8+z//T02p+mSVpMCN7lpfgw8NSAXjYpY9kEwqjJPUiP2jKx3Q7RUv6h1HGsrwAT/YsTKn1
vVhM4mg/PGqA0r5zUE7dcPzhV7/93X/8N+zDb/8D+/AXwN6/YO//9tcf/tVvWId9+PNfvv9L+P43f/bhV7/+8D/+BfL+d//5
zz/85u9/9+fQe3/1D7wLTtRlF4wXPxh5/kWXKoCR4VsSRpTJEfwRh3e20cXfiGQjPmUywf+AR8Mh6pLhEJfgjeEQ+2o4bAhe
4AAgBEUPA6r/D9o7kdo=
        """,
    ),
    'A': (
        'SOURCEA.py',
        """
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
94Ezs1jgzgl8ZFvpKC0/Islu24v978sqvooUKdtJZs65c7cx40giWSySVUWyWFVkWrd5NMI84SZcxYhWca20tag5DU39i9DU
/8IpXezNHU3abzcF/B126GYfTsQ/ngdT8Q8fmDO339rsKdfXqcWeqT0fC0ozZa5FmVtLFNw6ZZiUOrfWEiLWq//Umdtlfpa6
W/aUcv/t77ll/zuu1SzNy8Id14VnXFMl5lNbcXIVGu/z4Hino9PHW0gEZ7y1OKDjmhw7roEd3XJdyS1dDlEYDon11BXrSUuS
spugXE6PEOujNFj85nSxzkah7dYhNAdHy/URC9VxqC2D0wS7d7Wp2jj0NBHXAKgAufc3H9KuW2lJ7AVIRrC9eb0NJIxYKCER
CKQe5ES/Qdr1fZAMhp1DH5wEXzMRngcmwhfvb1+k6jxd3Xm6yrOt9oTOTO358TxKutWeFg860oySKBGnA4849dMukacDjzz1
E/XAA1DTNZWr7JT58qWHFS/aEZ++Kz59Z+zXeqf2NOoM/yIw/EI0eAdSSk7veAn50KaMQRdlCMFxEmVoiUJHPz1+Vq2X5UZE
/nlYl6WcMaP8Wdw+FNW8zFaYUsGl8V+ydV0XGcS9KeYQyQVvKBIh7DicMcAQlLAdKxi9WtqM3fStq9fxbnUVtos/ZrOnbIoh
vJZRti14qSqHADiAGxpK4QVd1GCUTOx0WjF2PQN1QnCm9MnnkVLun0nG8e/Mz5ViHuY3ULSrcdNwxCa131WcDUVxZhdPVXF2
L24lFScnfbsFqW5BalpwLVqQkhbcdLQgNS2YgbWxwt3g0tmC1LRgZrXgRrVgpFqQyhZQQ9pOcYIhfuSg7dfozGaHKxJeC9qo
XPqbAAI6Bxqjw/+0CdoKXXqh6NxoiY4m6Pggq96YqplV9dqp+kqio8AKOOuOqq+tqte0amlibdo9MWGaPO2eWO2eHNHuiW73
xNvuyrR7wqyqnXZPrHZPjmj35Nqq2tPu/XpttAJqYM87RsyM1sYteGUK+vpbFVxvjBdTm0TaRGWP/Y1n6NwmTEwTfJ1vOt5t
wsQ0wdt1qqBpwiRpj3abPuxhbDchEwfj+7V6RZm536jXRKTq5FQk6/Qrkb4x8HChVOkCuDaqdP4bkaqTb0WyTheKhYoCjO2V
fCYVCfSDxBI8qDTkWKIKHw34K5OTVjFyIV67HyTi4K9lqpDYw0ddBRuanKQK5raCua0Qx6BiuPZ2RSwlSU51pkUVDLdIXttC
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
Bwk=
        """,
    ),
    'P': (
        'SOURCEP.py',
        """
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
nrDfbo4FvmFLhv1YmZ+qk9nFtSwvJ071/Kr7lG91S1feY94SrxeVujWaNZeNgjs6E7sdqz65e5JZmK9CYd7udNpmfnjCG7Xu
lVP15Pv2mdK3Wqf85WP+VXCFwbzVee2V7Glp0K1WRw/NvFurWDWtOK3V20h0PZQi8928NBznVWnvl+6Op0e1U8OVnPHtvi6K
TalypS17pdGJqqgFL1/lzVu+Pl5e8bX22fT6tfJ0Nit0++PLp9VZ04mMe6Xd7aweNUd7vKrclXjHmFs393ermsLLXul+Kj49
XfW907vqw2tlXh2ZV6+PlenMLXZb5qA7MSudO6OdtwtjFqbwNLdOlMt9UZw1kFhqTG1v2SyZN6qqHTrzq1K5xj+N+fPaa7c+
PuFvukcrSbOlvKSP660H9Wb/3qpYnXnfivT98XHULLn7c69nnZ2fHo/OrJY2v27fIS1iX+d7d7P95aB/OC6ZnXlntDyvNjvy
ZeG+bzWVTrPRqllPvF2vS2zoxpb1WDluLos9dVXt3Uxfu0pfOvfcutAu8cNWvTrtDNHa3aiVqovifbN6etOWLuqVvGVbQ/us
fNU5n3n31iAvdyPjvn/0ONce7k+8B6u30uczNKdWRdu9U1X7pKEMSst8+2S8ckej2Wn1ftor6mOzLB2JI69XuztqnXUaV51l
5TXSd7uldGY8mjJP4p11XunejGZ66el8wpcetCPdeLp6cAbCoeYqzeX9q9c90V8L97WCpYhz67HQV6+6qqw9lR0lIkO03pW9
WNzftfr385Iyq47qF97k1H7gL/qv0kR/etIfpLtX947XkabWP+89PpWXp253dXhRmCvKTCyuxo9F/T6irazO7R7/Wj6/nTrD
VrN42JwL11eu7t081F2t8zSpNLy2+rrsjfLdk4f50m7zZV7f3296+XK3Nm6NhstjqVg4ZmEOryfnNytvdVYenQ4mq5YnyA/C
k9btOa3Fo3prVfutPm8JE6189qh79/p5cdos7T+dTOy+WDs+Pb/STvODu2VE1nUfWwv95uL2tPVQWU6uu83G6Oah8nSne70n
uyKJ7clUutDn4vnj9Mi6OeMvlWn36rB0/1gpNdqN27lSnDQvL+oDFqbudmZd6eJuoatCV2mdC2X19OGpdWgVpLnuPfB9vtW8
Wi2Ldtmq123xpttVrdWN8cALujwxb5uvk6NCvdKOrJvthile9/Pdp6vKTeumoXd7p/Jk2rkztWWpbrXE5X71+J6/7AoXNevi
pupZl26zep0/NfOXrQe91Td6onKjVyP82dMvl6WBpAuPs4exPB7mT0X7oaqonTvPWV4/6h212DTuz1yv0po1q42Tp9mwYPas
85Zzqy/cvGIde3qveDKN4Fl0qtLjbfO8tRg6eaVkD6vGxanUm58/rW6a02upOuf3K+fXzcVph9cez4ui0Ls+a6yG7YU0yR9r
xav7Vt14iPDnNZLD3qtXeHKs82P7cGg+1rT2xarfe5g5o8FI7y/LN03vtGheFh/vDLV6Wm7UWpZ01RX3NbvwenhpV/I3zsMJ
C7MzHU+VZnuYb9mlfvHSvHanp7UbpFkvHsQHTRhIljnv9ixndLk0h7fHs0ax3e3v74+PzaFwzpca3Zv8TB+8ehGYk0Oh01oU
83fDTunWKT08NZaT1tlt5ea+OPEe6k+9zsmFsKhP6vbhaHKljIcz5Xj1evjUmtyIZ9e9k/60wesVIypDaq7SuKnp7U7l6EJp
vo4V+dRx+JFed9X2+KmD9Oh5a6wdXUt869TsLV77ktQaPx7f6w9GZzay9X1jv3cekSHDi9Hp3Gla9caT6eyfXpzmu6+OrvTL
vXnpktf66lG5UTgX707qx9P2rdMtDp6eJqfy6rw2enjkl4e2aXXKZ/0aC7PWqYz5+mNf7cjjB6dQnVzWWhVzuJCanRNp+VC5
rSN5Ut9/vR5OFvwSCc+lO7ksHTXFlqusyuahWD+87ZRnDyzMldJdneiNu4v9WnvRG5x3DPumdvzYE/ur8eDVMSVXHfClkXV1
lX+d159Wzcd6fs73e493jf1ZuWBPe0hpOL0QIrykdB6vahdHN8rVpXjblCberWS/6jf7D0jgNgtXh9KN1FHH7uB1fqsVe2fF
132lNTd7gnrefVDP9HHfmyj108h8Fx4HLa1ZP78eTYpWr9WTZf7u7MksNJ86gi2oyuz0UWiVy6qEZKRQcop9aYSKT277cvtQ
nMyE2aXYuBROtIg+P50bl/pN9bQnlsZnVrs6bpfuH54Kpau2+3DfaV0XzwzxqnA+0jpL13KvrXytbx0e3R89yfPOamjbUqM9
uLMi+nzZat91HtyzQ36sTGyreXF/rZn50cpB4hSNkqbtj5qDo7Mn7Xhfaxaa19KNJ+8P7MFNe36+nCstz92fvj54UmTdvLHc
yWwlnbfv55N6t9BT2uX2ZLIcnM8mUu2ys6+4TudmITSXzcLqTmpkPWNhToTF49GV2JgKF4XH4ok+v+8cmrWTVv+s6d4ZzUXj
5rFg1PijV6fjdS5Hp2qzIppn+0q3c7x/dnP62FmhTax8b7Iwj25eq+3+0XWn/XAv6QPHsFWh1e+eCXV+1jh+yLc6t8bjdWl4
+VrzTobj9qB7KQ3nzcN7eSKeOaLUanfyQqEVWY8Gzdbd5b1zuHT3F+PW7YnXPdfc6pHudI9nEzRpvEdJNW+arUW9J/Kj+cXJ
FW89nA6K/f7+7eiwpNVPjfHNUz6y071tGfpwcVY76ZaWt6/yBVJqljCHJmfy9Pp63FsYr/akfVHWnoR8Xr12TyW5s69226qT
N0/shnD5eF+86cznkb1MXz+uXxX6+eKjUD991F71187pvF2/t5qTwyukC5VXgpK/KF7eWUvJPsyfNyb2efPxNm+apdHF2dHR
/sUdGo2InuzdPdXOqxdiXtD4+nzmXj50WmXpGG3W7HJLbz4Ky7NWv3Qztqv3hn2pHxW67fHF4+1N7Um6G8/2H147nadh4zWi
f9YEub7sFh+OlJsSv2ye8pNZ9eLxcKL0i2em1evN0ELWHTfa06K7PC+ULq/qulnzeN7U7vhSc94tVZzy06UbmUdLSz3pVS4m
q2nr4n5wWyudtxsNwXngx3m5eiFP7M65ZE0EURfyXvHu9vp43HDkR7faRar91empt5Ln4mPdjlg4BIfXLq9uRoPLyl13OnKv
pxdzq9q7KC36xxdIhx0JvXGnfzuemyNneaR2xoOh5lhnx7bXkqavncd5+d5pHU9uI3Lp/CEvdPf15grtj2xHerqpePnK/eS2
+jQ8uTqzbm/G9wPt4QkpKtNTbVk7c17n50fuojqqjcXD7mHtVO2eoM1HRJ9fyU9CWzye2Plj6fq4c3moX1SOSvU7++Lo/HSx
3yoP9sV9o9lcTESh0Xqqdo4K54p+eDesTmb58a0n5bvS8WEEpn68XLXlzt3Ae3gqH508jNxWZ2q03Hnl3FmdnF1dVkePbRvV
a3hXzgkSi+12vmu3loV+7ajvVHn9vn5xNRMjMO967aeTa6lbGpjzSbd7278QayXxYVG4NaXL2y7abRy65d7N6unw8mJyeimf
t177uvTakYVCxzuWLG+xL0tXt5E9l9u9aR/OHo+tu7P9crkyXS2Gx7dduz7ol0vXJ6Z2ajbKzu3o8uLSnR/XH12rN2md3Hvt
seJ5zSO52KofdTqN0yYLE2nYfacuXuQvCyNHLpYE5VBC6sDqqHFdLi2PL/YHDe3wdi4fPU29K61dOT90Pe32/K6mNPt87Xq6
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
0hS9sGlqcFC4RePfQAnJOYu/kdcp+j8UGnhO
        """,
    ),
    'B': (
        'SOURCEB.py',
        """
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
p1Q1UYgN8qnC6LMNw8mgcQNr6hlHbFi1yu6gV92FGGObycHpucZP4v3hU2NjbvbVVEV9Pu67h9xMqInHfWdfqSk7vVbbtcrj
lfjUy0cnrYZSl1qWH+OktSoKi/g8yw1am5002ieah+V6ENsldymxlZ/tkslkTDLKuWSGnajJ/DGfTEi7JLSynNWjQtJKCr1D
ridM09GeH66QimXzAhvdzXZSsr/vAcBhKtZbvBoCrDFCTJQ6eyGZj+WzhWxdfe1NM6dFJsUne6eTWE9Ho+tmL7dJnJrRwS4a
4LTjOisdk0qvsWS7q3lCWz91Ns1l53n6LOq9YlMad9lOeWYs+qt6ZzpXEspgyW4O+7bUKcbKzcZ+2TssNvtOc8Qt/XDbz9nS
a7TVyVV5uRkfZ/ejemrYaumKlDj0D/kR3y9ER3k2vrEOG2uc1bvastyOrtdCQlesKlfl++Vyo7OLt1ebAFzD7C9GjXHx9CyM
M8v0tPayKbdKh/UsPtbiT8V1tzmfTiunGL8/DrUhp67SQrGyyPCdXcrkNhszoRaeF/GayWf0kh/uYF19Lr90V+Vouiou2EV3
vi2P6/vFeHzgD/H6Yc+xyay5yQ9mq+5mqxal19RBKqfX+1EFbNlypVfdxqvjfSk5Lgdmhp5P10aZ6WAmFualkyL2nsdNAzqg
mOVS1xp1VlKM3bTS/ELryD1j2k33toVNrja39NrzMDtin3bVKacdy9t1IzBuo36sY2Y7s0VC2hReLKu4Wg8TlpIsF1KcvFJU
Vopx0/x+pC8svRjbGWYhMT3ERke5dajsS9vOUoyunze91LIwqvvhvvRf2kn2qa03Rxmja85PufFzKaUNBgKfeW2+NnvP+U17
yup8Vx1MRIutNAQu1ejwiX5h1pMrXXml1tlhrzlKpQP8m5HMDNfhEqtuR1lVx7FmtcF3uk81vrWJTrjTYFvIbMx9UdYn3U1K
ndS31Xid441DQl1MlG5qyb+W+B2bbtWM7i4geTqdYre9EHd5w9jteivA6rAvWa9rM208F8e6Kh8r8/xTfMrJp3GibHRLi+5r
ZsSe9ttpMRMbxdXh2noVuFY2u/XD7bbn0yobexpWjaTFd6aZhaWWzfyqwp5O81WhWsyv0uVxZtM1c/l02nqZd5Ivo/pi39oP
FFFM9EfT6nM3F0u218sAXL7f3cUFXkk9NQcnQyjmX3rV0nYwLCe0MispTTb6oqfquzzMh4Gs8rvUINvbFHmeLW43mcxmKWbq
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
nPWyDM0AWaYc9pDgFDdAZck6gN9IV5L+L7OqGS4=
        """,
    ),
}

if __name__ == "__main__":
    app = QApplication(sys.argv)
    window = SourceGUI_Final_v17_12()
    window.show()
    sys.exit(app.exec())
