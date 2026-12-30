from __future__ import annotations

import hashlib
import json
import tempfile
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
from collections import OrderedDict, deque
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
from PyQt5 import QtCore
from PyQt5.QtCore import (
    QEasingCurve,
    QEvent,
    QElapsedTimer,
    QFile,
    QDir,
    QPointF,
    QSize,
    QRectF,
    QPropertyAnimation,
    QProcess,
    QThread,
    QTimer,
    Qt,
    pyqtSignal,
)
from PyQt5.QtGui import (
    QColor, QCursor, QFont, QFontDatabase, QFontMetricsF, QImage, QImageReader,
    QKeySequence, QLinearGradient, QPainter, QPainterPath, QPen, QPixmap, QPolygonF, QTransform,
)
from PyQt5.QtWidgets import (
    QAction,
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QButtonGroup,
    QStyle,
    QStyledItemDelegate,
    QHeaderView,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QInputDialog,
    QActionGroup,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QProgressDialog,
    QPushButton,
    QMenu,
    QShortcut,
    QScrollArea,
    QSlider,
    QSizePolicy,
    QStackedWidget,
    QTabWidget,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties, fontManager


GUI_DIR = Path(__file__).resolve().parent
REPO_ROOT = GUI_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from visual import export_visuals
from visual.gui_case_exporters import (
    _compute_protocol_von_mises,
    _merged_points_and_cells,
    _triangulation,
    read_csv_table_cached,
    read_mesh_cached,
)

if __package__ in (None, ""):
    if str(GUI_DIR) not in sys.path:
        sys.path.insert(0, str(GUI_DIR))
    import desktop
    from case_registry import (
        BOOL_FIELDS,
        CASE_DEFINITIONS,
        CASE_REGISTRY,
        CATEGORY_LABELS,
        CATEGORY_ORDER,
        COMPUTE_FIELD_SPECS,
        CURVE_AXIS_LABELS,
        INT_FIELDS,
        MESH_FIELD_SPECS,
        POSTPROCESS_VIEWS,
        RUN_PROFILE_LABELS,
        RUN_PROFILE_ORDER,
        SCAN_EDITOR_SPECS,
        first_case_for_category,
        iter_cases_for_category,
    )
    from run_manifest import RunManifest, dedupe_existing_paths, make_run_id, manifest_file_payloads, open_bundle, portable_manifest, write_manifest
else:
    from . import desktop
    from .case_registry import (
        BOOL_FIELDS,
        CASE_DEFINITIONS,
        CASE_REGISTRY,
        CATEGORY_LABELS,
        CATEGORY_ORDER,
        COMPUTE_FIELD_SPECS,
        CURVE_AXIS_LABELS,
        INT_FIELDS,
        MESH_FIELD_SPECS,
        POSTPROCESS_VIEWS,
        RUN_PROFILE_LABELS,
        RUN_PROFILE_ORDER,
        SCAN_EDITOR_SPECS,
        first_case_for_category,
        iter_cases_for_category,
    )
    from .run_manifest import RunManifest, dedupe_existing_paths, make_run_id, manifest_file_payloads, open_bundle, portable_manifest, write_manifest


RESULTS_DIR = GUI_DIR / "gui_results"
MANIFEST_DIR = RESULTS_DIR / "manifests"
RUNS_DIR = RESULTS_DIR / "runs"
VISUAL_EXPORT_DIR = RESULTS_DIR / "visual_exports"
STOP_FLAG = GUI_DIR / "gui_stop.flag"
TRANSIENT_CACHE_PREF_PATH = GUI_DIR / ".gui_cache_pref.json"
DEFAULT_PARAMS_PATH = GUI_DIR / "params_default.json"
APP_FONT_SIZE = 13
DATA_FONTS = {
    "darwin": ("Helvetica Neue", "Helvetica", "Arial"),
    "win32": ("Arial", "Segoe UI"),
}.get(sys.platform, ("Liberation Sans", "Noto Sans", "Arial")) + ("DejaVu Sans",)
SERIES_STYLES = ("-", "--", "-.", ":")
# Preserve the established paper figure typography only while producing files.
EXPORT_STYLE = {
    "font.family": "serif",
    "font.serif": ["Times", "Times New Roman", "Nimbus Roman No9 L", "TeX Gyre Termes",
                   "Liberation Serif", "DejaVu Serif"],
    "font.size": 16, "axes.titlesize": 16, "axes.labelsize": 16,
    "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.fontsize": 16,
    "xtick.direction": "in", "ytick.direction": "in",
}
ANIMATION_TOAST_STAY_MS = 2200
LIVE_CURVE_REFRESH_INTERVAL_MS = 120
POSTPROCESS_REFRESH_DEBOUNCE_MS = 16
JULIA_COMMAND = "julia"
DEFAULT_JULIA_THREADS = "2"
CASE_HEADER_SUMMARIES = {
    "sent_tension": "Single-edge notched tension (SENT) under monotonic tensile loading.",
    "sens_shear": "Single-edge notched shear (SENS) under monotonic shear loading.",
    "tpb_fatigue": "Three-point bending (TPB) under cyclic loading.",
    "offset_double_notch_fatigue": "Offset double notch under cyclic tension.",
    "fang_flat_grooved_scan": "Flat grooved specimen with varying hardening modulus.",
    "double_notched_monotonic": "Double-notched specimen under monotonic biaxial loading.",
    "sent_elasto_plastic_fatigue": "Single-edge notched tension (SENT) under elastoplastic cyclic loading.",
    "ct_elasto_plastic_fatigue": "Compact tension (CT) under elastoplastic cyclic loading.",
}
FIELD_PRESENTATION = {
    "W": ("Width", "mm"), "H": ("Height", "mm"), "a0": ("Crack length", "mm"),
    "h_fine": ("Fine size", "mm"), "h_coarse": ("Coarse size", "mm"),
    "hfc": ("Tip size", "mm"), "hf": ("Refined size", "mm"), "h": ("Far-field size", "mm"),
    "h_band": ("Band size", "mm"), "BAND_MARGIN_Y": ("Refinement margin", "mm"),
    "E": ("Young’s modulus", "MPa"), "E_mat": ("Young’s modulus", "GPa"),
    "nu": ("Poisson’s ratio", ""), "nu_mat": ("Poisson’s ratio", ""),
    "sigma_y0": ("Yield stress", "MPa"), "H_hard": ("Hardening modulus", "MPa"),
    "n": ("Hardening exponent", ""), "Q_inf": ("Saturation stress", "MPa"),
    "b": ("Voce rate", ""), "C": ("Kinematic modulus", "MPa"), "gamma": ("Dynamic recovery", ""),
    "Gc": ("Fracture energy", "N/mm"), "GcI": ("Mode I energy", "N/mm"),
    "GcII": ("Mode II energy", "N/mm"),
    "l0": ("Length scale", "mm"), "ls": ("Length scale", "mm"), "lc": ("Length scale", "mm"),
    "eta_k": ("Residual stiffness", ""), "alpha_T": ("Fatigue threshold", "MPa"),
    "eta_plastic": ("Plastic weight", ""),
    "N_steps_coarse": ("Initial steps", ""), "du_coarse": ("Initial Δu", "mm"),
    "du_fine": ("Fine Δu", "mm"), "du_shear": ("Shear Δu", "mm"),
    "u_end": ("Final displacement", "mm"), "U_MAX": ("Peak displacement", "mm"),
    "u_total": ("Total displacement", "mm"), "u_max": ("Peak displacement", "mm"),
    "F_MAX_3D": ("Peak pin force", "N"),
    "R_RATIO": ("Load ratio", ""), "R_load": ("Load ratio", ""), "R_LOAD": ("Load ratio", ""),
    "snapshot_every": ("Save every", "steps"), "N_CYCLES": ("Cycles", ""),
    "MAX_CYCLES": ("Cycle limit", ""), "N_CYCLES_TOTAL": ("Total cycles", ""),
    "N_STEPS": ("Load steps", ""), "N_STEPS_PER_CYCLE": ("Steps per cycle", ""),
    "CYCLE_JUMP": ("Cycles per jump", ""), "SAVE_CYCLE_INTERVAL": ("Save every", "cycles"),
    "SAVE_PNG_EVERY": ("Save images every", "cycles"), "ENABLE_PNG": ("Save images", ""),
}
FIELD_DEFINITIONS = {
    "W": "Specimen width W", "H": "Specimen height H", "a0": "Initial crack length a₀ from the left edge",
    "hfc": "Crack-tip element size", "hf": "Refined element size", "h": "Far-field element size",
    "h_band": "Element size in the refinement band", "BAND_MARGIN_Y": "Vertical margin of the refinement band",
    "h_fine": "Fine element size", "h_coarse": "Coarse element size",
    "E": "Young’s modulus E", "E_mat": "Young’s modulus E", "nu": "Poisson’s ratio ν", "nu_mat": "Poisson’s ratio ν",
    "sigma_y0": "Initial yield stress σᵧ₀", "H_hard": "Linear hardening modulus H", "n": "Hardening exponent n",
    "Q_inf": "Voce saturation hardening Q∞", "b": "Voce hardening rate b",
    "C": "Kinematic hardening modulus C", "gamma": "Dynamic recovery coefficient γ",
    "Gc": "Critical energy release rate G_c", "GcI": "Mode I critical energy release rate G_cI",
    "GcII": "Mode II critical energy release rate G_cII", "l0": "Phase-field length scale ℓ₀",
    "ls": "Phase-field length scale ℓ_s", "lc": "Phase-field length scale ℓ_c",
    "eta_k": "Residual stiffness factor η", "alpha_T": "Fatigue threshold α_T",
    "eta_plastic": "Plastic energy weight β", "N_steps_coarse": "Number of initial loading steps",
    "du_coarse": "Initial displacement increment", "du_fine": "Refined displacement increment",
    "du_shear": "Shear displacement increment", "u_end": "Final prescribed displacement",
    "U_MAX": "Maximum displacement", "u_total": "Total applied displacement", "u_max": "Maximum displacement",
    "F_MAX_3D": "Maximum resultant force on one pin before division by thickness",
    "snapshot_every": "Snapshot interval", "SAVE_PNG_EVERY": "Image output interval",
    "SAVE_CYCLE_INTERVAL": "Cycle output interval", "ENABLE_PNG": "Enable PNG output (true or false)",
    "CYCLE_JUMP": "Maximum number of cycles advanced in one jump",
}
STUDY_FIELDS = {
    "bl_radius_mm": ("Lower-left radius", "mm", "Radius of the lower-left notch"),
    "tr_radius_mm": ("Upper-right radius", "mm", "Radius of the upper-right notch"),
    "u_total_mm": ("Top displacement", "mm", "Vertical displacement amplitude at the top edge"),
    "left_scale": ("Displacement ratio", "", "Left-edge horizontal displacement amplitude divided by the top-edge vertical amplitude"),
    "h_ratio": ("Hardening ratio", "", "Hardening modulus divided by Young’s modulus (H/E)"),
    "y_left_mm": ("Left notch height", "mm", "Left notch centre measured from the bottom edge"),
    "y_right_mm": ("Right notch height", "mm", "Right notch centre measured from the bottom edge"),
}
STUDY_GEOMETRY = {"bl_radius_mm", "tr_radius_mm", "y_left_mm", "y_right_mm"}


def study_key(row):
    return row.get("tag") or row.get("label", "")


def precise_number(value, decimals=0):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError
    text = f"{number:.{decimals}f}"
    return text if float(text) == number else repr(number)


def study_description(row):
    try:
        if "left_scale" in row:
            ratio = precise_number(row["left_scale"], 2)
            return ("Equal biaxial" if float(ratio) == 1 else "Unequal biaxial"), ratio
        if "h_ratio" in row:
            return "H/E = " + precise_number(row["h_ratio"], 2), ""
        if "y_left_mm" in row and "y_right_mm" in row:
            delta = abs(float(row["y_left_mm"]) - float(row["y_right_mm"]))
            return ("Aligned" if delta == 0 else f"{delta:.10g} mm offset"), ""
    except (TypeError, ValueError):
        return "Check study values", ""
    return "Saved study", ""


def same_study(a, b, keys=STUDY_FIELDS):
    try:
        return bool(a and b and study_key(a) == study_key(b)
                    and all(float(a[key]) == float(b[key]) for key in keys if key in a or key in b))
    except (KeyError, ValueError, TypeError):
        return False


@lru_cache(maxsize=1)
def data_family():
    installed = set(QFontDatabase().families())
    chart_fonts = {entry.name for entry in fontManager.ttflist}
    if "DejaVu Sans" not in installed:
        bundled = Path(mpl.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
        if QFontDatabase.addApplicationFont(str(bundled)) >= 0:
            installed.add("DejaVu Sans")
    for family in DATA_FONTS:
        if family in installed and family in chart_fonts:
            metrics = QFontMetricsF(QFont(family))
            widths = [metrics.horizontalAdvance(c) for c in "0123456789"]
            if max(widths) - min(widths) < .1:
                return family
    return QFontDatabase.systemFont(QFontDatabase.FixedFont).family()


def data_font(pixels=13, italic=False):
    font = QFont()
    font.setFamilies([data_family(), "DejaVu Sans"])
    font.setPixelSize(pixels)
    font.setItalic(italic)
    return font


def log_font():
    # Check the resolved glyphs at the size used by the log. On Windows,
    # Qt can substitute a proportional font for the system fixed font.
    installed = set(QFontDatabase().families())
    system = QFontDatabase.systemFont(QFontDatabase.FixedFont)
    for family in ("Consolas", "Menlo", "Liberation Mono", "DejaVu Sans Mono", "Courier New", system.family()):
        if family not in installed:
            continue
        font = QFont(family)
        font.setStyleHint(QFont.Monospace)
        font.setFixedPitch(True)
        font.setPixelSize(12)
        metrics = QFontMetricsF(font)
        widths = [metrics.horizontalAdvance(c) for c in "iW0. "]
        if max(widths) - min(widths) < .1:
            return font
    bundled = Path(mpl.get_data_path()) / "fonts" / "ttf" / "DejaVuSansMono.ttf"
    font_id = QFontDatabase.addApplicationFont(str(bundled))
    if font_id >= 0:
        system = QFont(QFontDatabase.applicationFontFamilies(font_id)[0])
    system.setStyleHint(QFont.Monospace)
    system.setFixedPitch(True)
    system.setPixelSize(12)
    return system


def display_value(value):
    if not math.isfinite(value):
        return "Unavailable"
    if value == 0:
        return "0"
    return f"{value:.3e}" if abs(value) < .001 or abs(value) >= 10000 else f"{value:.4g}"


def mesh_file_name(protocol_case_name: str) -> str:
    return f"mesh_{protocol_case_name}.msh"


def mesh_png_name(protocol_case_name: str) -> str:
    return f"mesh_{protocol_case_name}.png"


def curve_csv_name(protocol_case_name: str) -> str:
    return f"F_u_curve_{protocol_case_name}.csv"


def damage_final_name(protocol_case_name: str) -> str:
    return f"d_final_{protocol_case_name}.png"


def displacement_final_name(protocol_case_name: str) -> str:
    return f"u_mag_final_{protocol_case_name}.png"


def von_mises_final_name(protocol_case_name: str) -> str:
    return f"von_mises_final_{protocol_case_name}.png"


def result_prefix(protocol_case_name: str) -> str:
    return f"result_{protocol_case_name}_"


def latest_manifest_path(case_id: str) -> Path:
    return MANIFEST_DIR / f"{case_id}_latest.json"


def case_runs_dir(case_id: str) -> Path:
    return RUNS_DIR / case_id


def run_dir(case_id: str, run_id: str) -> Path:
    return case_runs_dir(case_id) / run_id


def run_native_dir(case_id: str, run_id: str) -> Path:
    return run_dir(case_id, run_id) / "native"


def run_manifest_path(case_id: str, run_id: str) -> Path:
    return run_dir(case_id, run_id) / "manifest.json"


def run_runtime_params_path(case_id: str, run_id: str) -> Path:
    return run_dir(case_id, run_id) / "runtime_params.json"


def latest_archived_manifest_path(case_id: str) -> Path | None:
    manifest_paths = sorted(
        path for path in case_runs_dir(case_id).glob("*/manifest.json") if path.is_file()
    )
    return manifest_paths[-1] if manifest_paths else None


def first_existing(*paths: Path) -> Path | None:
    for path in paths:
        if path.exists():
            return path
    return None


def load_runtime_param_map(runtime_params_path: Path | None) -> dict[str, object]:
    if runtime_params_path is None or not runtime_params_path.exists():
        return {}
    try:
        payload = json.loads(runtime_params_path.read_text(encoding="utf-8"))
    except Exception:
        return {}
    if isinstance(payload, dict) and isinstance(payload.get("params"), dict):
        return dict(payload["params"])
    return dict(payload) if isinstance(payload, dict) else {}


def is_visual_export_view(view_name: str | None) -> bool:
    return (view_name or "") == "Visual Export"


def postprocess_view_display_name(case, view_name: str) -> str:
    if view_name == "Curve":
        return "Force–displacement" if case.curve_kind == "force_displacement" else "Crack growth"
    return {"Mesh": "Finite element mesh", "Von Mises": "Equivalent stress",
            "Visual Export": "Result figures", "Comparison Curve": "Compare curves",
            "Summary Table": "Study summary"}.get(view_name, view_name)


def frame_description(view, path):
    stem = path.stem
    field = {"Von Mises": "Equivalent stress", "Damage": "Damage", "Displacement": "Displacement"}.get(view, view)
    if re.search(r"(?:^|_)final(?:_|$)", stem, re.I):
        return "Final result"
    cycle = re.search(r"(?:^|_)(?:cycle|N)_?(\d+)(?:_|$)", stem, re.I)
    if cycle:
        return f"{field} at cycle {int(cycle[1])}"
    step = (re.search(r"(?:^|_)step_?(\d+)(?:_|$)", stem, re.I)
            or re.search(r"^(?:snap|u_mag|von_mises)_(?:SENT_|SENS_)?(\d+)$", stem, re.I))
    if step:
        return f"{field} at step {int(step[1])}"
    if re.search(r"(?:^|_)onset(?:_|$)", stem, re.I):
        return f"{field} at onset"
    return field


def active_conda_prefix() -> Path | None:
    raw_prefix = os.environ.get("CONDA_PREFIX")
    if not raw_prefix:
        return None
    return Path(raw_prefix)


def active_conda_env_name() -> str | None:
    raw_name = os.environ.get("CONDA_DEFAULT_ENV")
    if raw_name:
        return raw_name
    prefix = active_conda_prefix()
    if prefix is None:
        return None
    return prefix.name


def repo_julia_project_dir() -> Path | None:
    project_file = REPO_ROOT / "Project.toml"
    if project_file.is_file():
        return REPO_ROOT
    return None


def resolved_julia_project() -> str | None:
    explicit_project = os.environ.get("JULIA_PROJECT")
    if explicit_project:
        return explicit_project
    installed = desktop.solver_settings()
    if installed:
        return installed["project"]
    repo_project = repo_julia_project_dir()
    if repo_project is not None:
        return str(repo_project)
    prefix = active_conda_prefix()
    env_name = active_conda_env_name()
    if prefix is None or not env_name:
        return None
    return str(prefix / "share" / "julia" / "environments" / env_name)


def resolved_julia_depot() -> str | None:
    explicit_depot = os.environ.get("JULIA_DEPOT_PATH")
    if explicit_depot:
        return explicit_depot
    installed = desktop.solver_settings()
    if installed:
        return installed["depot"]
    if repo_julia_project_dir() is not None:
        return None
    prefix = active_conda_prefix()
    if prefix is None:
        return None
    return str(prefix / "share" / "julia")


def julia_subprocess_env():
    env = dict(os.environ)
    project = resolved_julia_project()
    depot = resolved_julia_depot()
    if project:
        env["JULIA_PROJECT"] = project
    if depot:
        env["JULIA_DEPOT_PATH"] = depot
    env.setdefault("JULIA_NUM_THREADS", DEFAULT_JULIA_THREADS)
    env.setdefault("JULIA_NUM_PRECOMPILE_TASKS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", DEFAULT_JULIA_THREADS)
    env["GKS_WSTYPE"] = "100"
    for key in (
        "DISPLAY",
        "WAYLAND_DISPLAY",
        "QT_QPA_PLATFORM",
        "QT_PLUGIN_PATH",
        "QML2_IMPORT_PATH",
        "XDG_RUNTIME_DIR",
    ):
        env.pop(key, None)
    return env


def load_transient_cache_preference() -> bool:
    try:
        payload = json.loads(TRANSIENT_CACHE_PREF_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return True
    return not isinstance(payload, dict) or payload.get("keep_transient_results") is not False


def write_transient_cache_preference(enabled: bool) -> None:
    payload = {"keep_transient_results": bool(enabled)}
    TRANSIENT_CACHE_PREF_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def normalize_run_profile(raw_profile: str | None, fallback: str = "full") -> str:
    profile = (raw_profile or "").strip().lower()
    if profile in RUN_PROFILE_ORDER:
        return profile
    return fallback if fallback in RUN_PROFILE_ORDER else "full"


def apply_run_profile_overrides(base_params: dict[str, object], profile_overrides: dict[str, dict[str, object]], run_profile: str):
    effective_params = dict(base_params)
    normalized_profile = normalize_run_profile(run_profile)
    if normalized_profile == "full":
        return effective_params
    for key, value in profile_overrides.get(normalized_profile, {}).items():
        effective_params[key] = value
    return effective_params


def parse_scan_value(raw_value: str, input_type: str, label: str):
    text = raw_value.strip()
    if input_type == "str":
        if not text:
            raise ValueError(f"{label} cannot be empty.")
        return text
    if not text:
        raise ValueError(f"{label} cannot be empty.")
    if input_type == "int":
        return int(text)
    if input_type == "bool":
        lowered = text.lower()
        if lowered in {"1", "true", "yes", "on"}:
            return True
        if lowered in {"0", "false", "no", "off"}:
            return False
        raise ValueError(f"{label} must be a boolean value.")
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"{label} must be finite.")
    return value


def serialize_scan_cases(scan_rows, scan_columns):
    if not scan_columns:
        return []
    if not scan_rows:
        raise ValueError("At least one scan case is required.")
    serialized_rows = []
    names = set()
    for row_index, row in enumerate(scan_rows, start=1):
        payload = {}
        for column in scan_columns:
            label = f"Scan row {row_index} / {column.label}"
            payload[column.key] = parse_scan_value(str(row.get(column.key, "")), column.input_type, label)
        name = payload.get("label", payload.get("tag", ""))
        if not re.fullmatch(r"[^\W_][\w.-]*", name) or name.casefold() in names:
            raise ValueError(f"Scan row {row_index} needs a unique, file-safe name.")
        names.add(name.casefold())
        serialized_rows.append(payload)
    return serialized_rows


def draw_chevron(painter, x, y, expanded, color="#64646b"):
    painter.setRenderHint(QPainter.Antialiasing)
    painter.setPen(QPen(QColor(color), 1.6, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
    points = ((-3.5, -1.5), (0, 2), (3.5, -1.5)) if expanded else ((-1.5, -3.5), (2, 0), (-1.5, 3.5))
    painter.drawPolyline(QPolygonF([QPointF(x + dx, y + dy) for dx, dy in points]))


class StopButton(QPushButton):
    def arm(self):
        self._started = QElapsedTimer()
        self._started.start()
        self._pointer = QCursor.pos()

    def mousePressEvent(self, event):
        if (hasattr(self, "_started") and self._started.elapsed() < QApplication.doubleClickInterval()
                and (event.globalPos() - self._pointer).manhattanLength() < QApplication.startDragDistance()):
            event.ignore()
            return
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        event.ignore()


class SettingsButton(QToolButton):
    def __init__(self):
        super().__init__()
        self.setAccessibleName("Settings")
        self.setFocusPolicy(Qt.StrongFocus)
        self.setFixedSize(32, 30)
        self.setPopupMode(QToolButton.InstantPopup)

    def paintEvent(self, event):
        super().paintEvent(event)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.translate(self.width()/2, self.height()/2)
        painter.setPen(QPen(QColor("#54545a"), 1.5, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        outline = QPainterPath()
        for i in range(8):
            for step, radius in ((-2, 7), (-1.1, 7), (-.8, 9), (.8, 9), (1.1, 7)):
                angle = (4 * i + step) * math.pi/16
                point = QPointF(radius * math.cos(angle), radius * math.sin(angle))
                if outline.isEmpty() and i == 0 and step == -2:
                    outline.moveTo(point)
                else:
                    outline.lineTo(point)
        outline.closeSubpath()
        painter.drawPath(outline)
        painter.drawEllipse(QPointF(), 3, 3)


class DisclosureButton(QPushButton):
    def __init__(self, title, expanded=True):
        super().__init__(title)
        self.setObjectName("Disclosure")
        self.setCheckable(True)
        self.setChecked(expanded)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setFixedHeight(28)

    def paintEvent(self, event):
        super().paintEvent(event)
        draw_chevron(QPainter(self), 9, self.height()/2, self.isChecked())

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Left, Qt.Key_Right):
            self.setChecked(event.key() == Qt.Key_Right)
        elif event.key() in (Qt.Key_Enter, Qt.Key_Return):
            self.click()
        else:
            super().keyPressEvent(event)


class PopupButton(QComboBox):
    def __init__(self):
        super().__init__()
        self.setFocusPolicy(Qt.StrongFocus)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.setFixedHeight(28)

    def paintEvent(self, event):
        super().paintEvent(event)
        draw_chevron(QPainter(self), self.width()-14, self.height()/2, True)

    def wheelEvent(self, event):
        if self.view().isVisible():
            super().wheelEvent(event)
        else:
            event.ignore()


class StudyDelegate(QStyledItemDelegate):
    def paint(self, painter, option, index):
        super().paint(painter, option, index)
        ratio = index.data(Qt.UserRole + 1)
        if ratio:
            painter.save()
            painter.setFont(data_font())
            painter.setPen(QColor("#0057ae" if option.state & QStyle.State_Selected else "#626267"))
            painter.drawText(option.rect.adjusted(8, 0, -9, 0), Qt.AlignVCenter | Qt.AlignRight, ratio)
            painter.restore()


class CaseDelegate(QStyledItemDelegate):
    def sizeHint(self, option, index):
        return QSize(0, 32 if index.parent().isValid() else 36)

    def paint(self, painter, option, index):
        painter.save()
        r = option.rect
        group = not index.parent().isValid()
        selected = bool(option.state & QStyle.State_Selected) and not group
        focus = bool(option.state & QStyle.State_HasFocus)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.setPen(QPen(QColor("#0066cc"), 1.2) if focus else Qt.NoPen)
        painter.setBrush(QColor("#dcebfc") if selected else
                         QColor("#e1e2e6") if option.state & QStyle.State_MouseOver else Qt.NoBrush)
        painter.drawRoundedRect(QRectF(r.adjusted(6, 1, -6, -1)), 6, 6)
        font = option.font
        if group:
            font.setPixelSize(12)
            font.setBold(True)

        painter.setFont(font)
        painter.setPen(QColor("#5e5e65" if group else "#0057ae" if selected else "#1d1d1f"))
        rect = r.adjusted(14 if group else 20, 6 if group else 0, -10, 0)
        text = painter.fontMetrics().elidedText(index.data(), Qt.ElideRight, rect.width())
        painter.drawText(rect, Qt.AlignVCenter | Qt.AlignLeft, text)
        painter.restore()


class CurveCanvas(FigureCanvas):
    # QtAgg multiplies the base DPI by the screen DPR. Convert logical pixels only once.
    DPI = 96
    PT = 72 / DPI

    def __init__(self):
        self.figure = Figure(figsize=(5, 3), dpi=self.DPI, layout="constrained")
        self.axes = self.figure.add_subplot(111)
        self.set_curve_kind("force_displacement")
        super().__init__(self.figure)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.setMinimumHeight(150)
        self.axes.set_visible(False)
        family = [data_family(), "DejaVu Sans"]
        self.tick_font = FontProperties(family=family, size=12*self.PT, math_fontfamily="dejavusans")
        self.label_font = FontProperties(family=family, size=13*self.PT, math_fontfamily="dejavusans")

    def set_curve_kind(self, curve_kind: str):
        self._x_label, self._y_label = CURVE_AXIS_LABELS.get(curve_kind, ("x", "y"))

    def update_curve(self, x_values, y_values):
        self.update_curves([{"x": x_values, "y": y_values, "label": ""}])

    def update_curves(self, series):
        series = [s for s in series if len(s["x"]) and len(s["y"])]
        ax = self.axes
        ax.set_visible(bool(series))
        if not series:
            if ax.lines:
                ax.clear()
                ax.set_visible(False)
                self.draw_idle()
            return
        if len(series) == 1 and len(ax.lines) == 1 and not series[0].get("label") and not ax.get_legend():
            ax.lines[0].set_data(series[0]["x"], series[0]["y"])
            ax.relim()
            ax.autoscale_view()
        else:
            ax.clear()
            for index, item in enumerate(series):
                position = item.get("style_index", index) if len(series) > 1 else 0
                ax.plot(item["x"], item["y"], linewidth=1.6, color="black",
                        linestyle=SERIES_STYLES[position % len(SERIES_STYLES)], label=item.get("label", ""))
            ax.grid(False)
            for side, spine in ax.spines.items():
                spine.set_visible(side in ("bottom", "left"))
                spine.set_linewidth(.8)
                spine.set_color("black")
            ax.tick_params(direction="in", colors="black", labelsize=12*self.PT,
                           length=4, width=.8, pad=4*self.PT)
            for axis, intervals in ((ax.xaxis, 5), (ax.yaxis, 4)):
                axis.set_major_locator(mpl.ticker.MaxNLocator(nbins=intervals, min_n_ticks=4))
                formatter = mpl.ticker.ScalarFormatter(useOffset=False, useMathText=True)
                formatter.set_powerlimits((-3, 4))
                axis.set_major_formatter(formatter)
                axis.get_offset_text().set_fontproperties(self.tick_font)
                for label in axis.get_ticklabels():
                    label.set_fontproperties(self.tick_font)
            if any(item.get("label") for item in series):
                metrics = QFontMetricsF(data_font(12))
                width = max(metrics.horizontalAdvance(s.get("label", "")) for s in series) + 62
                columns = max(1, min(len(series), int((self.width()-95) / width)))
                ax.legend(prop=self.tick_font, frameon=False, loc="lower center",
                          bbox_to_anchor=(.5, 1.03), ncols=columns, columnspacing=1.2, handlelength=2.6)
        ax.set_xlabel(self._x_label, fontproperties=self.label_font, color="black")
        ax.set_ylabel(self._y_label, fontproperties=self.label_font, color="black")
        self.draw_idle()


class SpecimenGeometry:
    """Undeformed dimensions in millimetres, in the same axes as the benchmark scripts."""

    def __init__(self, case, params, row):
        self.case = case
        self.beam = case == "tpb_fatigue"
        self.offset = case == "offset_double_notch_fatigue"
        self.grooved = case == "fang_flat_grooved_scan"
        self.double = case == "double_notched_monotonic"
        self.compact = case == "ct_elasto_plastic_fatigue"
        self.elastic = case in ("sent_tension", "sens_shear")
        if self.compact:
            self.w, self.h = 50., 48.
        elif self.beam:
            self.w, self.h = 8., 2.
        elif self.grooved or self.offset:
            self.w, self.h = 18., 50.
        elif self.double:
            self.w, self.h = 10., 10.
        elif self.elastic:
            self.w, self.h = float(params["W"]), float(params["H"])
        else:
            self.w, self.h = 1., 1.
        w, h = self.w, self.h
        if not all(math.isfinite(v) and v > 0 for v in (w, h)):
            raise ValueError("Invalid specimen size")
        body = QPainterPath()
        body.addRect(0., 0., w, h)
        cuts = QPainterPath()
        self.features = []

        def circle(x, y, r):
            cuts.addEllipse(QPointF(x, y), r, r)

        def polygon(*vertices):
            cuts.addPolygon(QPolygonF([QPointF(*xy) for xy in vertices]))
            cuts.closeSubpath()

        if self.double:
            self.r1, self.r2 = float(row["bl_radius_mm"]), float(row["tr_radius_mm"])
            if not all(0 < r < w for r in (self.r1, self.r2)) or self.r1 + self.r2 >= math.hypot(w, h):
                raise ValueError("Invalid notch radius")
            circle(0, 0, self.r1)
            circle(w, h, self.r2)
            self.features = [(self.r1, 0), (0, self.r1), (w - self.r2, h), (w, h - self.r2)]
        elif self.grooved:
            circle(0, 30, 2.5)
            circle(w, 20, 2.5)
            self.features = [(2.5, 30), (15.5, 20)]
        elif self.beam:
            polygon((3.9, 0), (4, .4), (4.1, 0))
            self.features = [(3.9, 0), (4, .4), (4.1, 0)]
        elif self.compact:
            for y in (13, 35):
                circle(8, y, 5)
            base = 14 - 1 / math.tan(math.radians(15))
            polygon((0, 23), (base, 23), (14, 24), (base, 25), (0, 25))
            self.features = [(14, 24), (13, 13), (13, 35)]
        elif self.offset:
            self.yl, self.yr = float(row["y_left_mm"]), float(row["y_right_mm"])
            band = float(params["h_band"])
            if not all(0 < band/2 < y < h - band/2 for y in (self.yl, self.yr)):
                raise ValueError("Invalid notch height")
            cuts.addRect(0., self.yl - band/2, 2.5, band)
            cuts.addRect(w - 2.5, self.yr - band/2, 2.5, band)
            self.features = [(2.5, self.yl), (w - 2.5, self.yr)]
        else:
            self.a = float(params["a0"]) if self.elastic else .5
            gap = float(params["h_fine"])
            if not 0 < self.a < w or not 0 < gap < h:
                raise ValueError("Invalid crack dimensions")
            tip = self.a if self.elastic else self.a - gap
            polygon((0, (h-gap)/2), (tip, (h-gap)/2), (self.a, h/2),
                    (tip, (h+gap)/2), (0, (h+gap)/2))
            self.features = [(self.a, h/2)]
        # Path subtraction flattens curves in drawing units. Work at sub-millimetre precision.
        transform = QTransform.fromScale(1000., 1000.)
        self.shape = transform.inverted()[0].map(transform.map(body).subtracted(transform.map(cuts)))

    def matches(self, bounds, points):
        import numpy as np

        tol = max(self.w, self.h) * 1e-6
        if not np.allclose(bounds, (0, 0, self.w, self.h), rtol=0, atol=tol):
            return False
        return all(np.any((np.abs(points[:, 0] - x) <= tol) & (np.abs(points[:, 1] - y) <= tol))
                   for x, y in self.features)


def peak_field(mesh, field, case_id):
    if case_id != "tpb_fatigue":
        return None
    key = {"Displacement": "u_peak", "Von Mises": "sigmaeq_peak"}.get(field)
    return key if key and (key in mesh.point_data or key in mesh.cell_data) else None


def spatial_values(mesh, field, case_id):
    """Read native node or cell values in the file's order, without interpolation."""
    import numpy as np

    key = peak_field(mesh, field, case_id) or {"Damage": "d", "Displacement": "uh", "Von Mises": "sigmaeq"}[field]
    if key == "uh" and key not in mesh.point_data and key not in mesh.cell_data:
        key = "u"
    if key in mesh.point_data:
        values = np.asarray(mesh.point_data[key], dtype=float)
        nodal = True
    elif key in mesh.cell_data:
        blocks = [mesh.cell_data[key][i] for i, block in enumerate(mesh.cells)
                  if block.type in ("triangle", "triangle6")]
        values = np.concatenate(blocks).astype(float, copy=False)
        nodal = False
    else:
        raise KeyError(f"No {field.lower()} data")
    if field == "Displacement":
        if values.ndim != 2 or values.shape[1] < 2:
            raise ValueError("Expected a two-component displacement")
        values = np.linalg.norm(values[:, :2], axis=1)
    if not np.isfinite(values).all() or not values.size:
        raise ValueError("Missing or non-finite field data")
    return values.ravel(), nodal


class SpatialReader(QThread):
    """Rasterise the original triangles off the GUI thread, without resampling a screenshot."""

    def __init__(self, key, geometry, parent):
        super().__init__(parent)
        self.key, self.geometry = key, geometry
        self.image = QImage()
        self.error = ""

    def run(self):
        try:
            self._render()
        except Exception as exc:
            self.error = str(exc)

    def _render(self):
        import numpy as np
        from matplotlib.backends.backend_agg import RendererAgg
        from matplotlib.path import Path as PlotPath
        from matplotlib.transforms import Affine2D

        version, field, palette, limit, resolution, stress_unit, material, case_id = self.key
        mesh = read_mesh_cached(version[0])
        points = np.asarray(mesh.points[:, :2], dtype=float)
        blocks = [(i, block.data[:, :3]) for i, block in enumerate(mesh.cells)
                  if block.type in ("triangle", "triangle6")]
        if not blocks or any(block.type in ("quad", "quad8", "quad9") for block in mesh.cells):
            raise ValueError("No complete triangular surface")
        cells = np.concatenate([part for _, part in blocks])
        if field != "Mesh":
            try:
                values, nodal = spatial_values(mesh, field, case_id)
            except KeyError:
                if field != "Von Mises" or material is None:
                    raise
                points, cells, _ = _triangulation(mesh)
                values = _compute_protocol_von_mises(points, cells, None, mesh, *material)
                nodal = True
            if len(values) != (len(points) if nodal else len(cells)):
                raise ValueError("Incomplete field data")
        lo = points[np.unique(cells)]
        x, y = lo.min(axis=0)
        w, h = lo.max(axis=0) - (x, y)
        if not all(np.isfinite([x, y, w, h])) or min(w, h) <= 0:
            raise ValueError("Invalid spatial bounds")
        self.bounds = tuple(map(float, (x, y, w, h)))
        self.counts = (len(lo), len(cells))
        self.at_peak = bool(peak_field(mesh, field, case_id))
        self.has_stress = bool(peak_field(mesh, "Von Mises", case_id)) or "sigmaeq" in mesh.point_data or "sigmaeq" in mesh.cell_data
        self.data_range = None
        self.matched = self.geometry is not None and self.geometry.matches(self.bounds, lo)
        width, height = max(1, round(resolution*w/max(w, h))), max(1, round(resolution*h/max(w, h)))
        transform = Affine2D().translate(-x, -y).scale(width/w, height/h)
        raster = RendererAgg(width, height, 72)
        pen = raster.new_gc()
        self.legend = None
        if field == "Mesh":
            pen.set_foreground("black")
            pen.set_linewidth(.55)
            pen.set_antialiased(True)
            pen.set_snap(False)
            for start in range(0, len(cells), 2048):
                if self.isInterruptionRequested():
                    return
                part = cells[start:start+2048]
                vertices = points[part[:, [0, 1, 2, 0]]].reshape(-1, 2)
                codes = np.tile(np.array([1, 2, 2, 79], dtype=np.uint8), len(part))
                raster.draw_path(pen, PlotPath(vertices, codes), transform)
        else:
            self.data_range = float(values.min()), float(values.max())
            if limit is None:
                # Only a live preview can lack a completed comparison group.
                limit = max(0., float(values.max()))
            cmap = mpl.colormaps[palette]
            units = {"Damage": "d", "Displacement": "mm", "Von Mises": stress_unit}
            stops = cmap(np.linspace(0, 1 if limit else 0, 256), bytes=True)
            self.legend = (units[field], limit, stops)
            colors = cmap(mpl.colors.Normalize(0., limit)(values))
            for start in range(0, len(cells), 8192):
                if self.isInterruptionRequested():
                    return
                part = cells[start:start+8192]
                rgba = colors[part] if nodal else np.repeat(colors[start:start+len(part), None, :], 3, axis=1)
                raster.draw_gouraud_triangles(pen, points[part], rgba, transform)
        pen.restore()
        # Use the file's exterior edges even when a saved geometry differs from the current controls.
        if field != "Mesh":
            # Gridap can emit coincident nodes on neighbouring cells. Merge only for boundary detection.
            points, cells, _ = _merged_points_and_cells(points, cells)
        edges = np.vstack((cells[:, :2], cells[:, 1:], cells[:, [2, 0]]))
        edges.sort(axis=1)
        ids, counts = np.unique(edges[:, 0].astype(np.int64) * len(points) + edges[:, 1], return_counts=True)
        boundary = ids[counts == 1]
        self.outline = QPainterPath()
        # Join neighbouring edges so antialiasing does not darken each shared endpoint.
        neighbours = {}
        for a, b in zip(boundary // len(points), boundary % len(points)):
            if a != b:
                neighbours.setdefault(a, set()).add(b)
                neighbours.setdefault(b, set()).add(a)
        while neighbours:
            start = node = next(iter(neighbours))
            self.outline.moveTo(*points[node])
            while node in neighbours:
                other = neighbours[node].pop()
                neighbours[other].remove(node)
                for vertex in (node, other):
                    if not neighbours[vertex]:
                        del neighbours[vertex]
                node = other
                if node == start:
                    self.outline.closeSubpath()
                    break
                self.outline.lineTo(*points[node])
        self.image = QImage(raster.buffer_rgba(), width, height, 4 * width, QImage.Format_RGBA8888).copy()


class SpatialDrawing:
    def __init__(self, geometry, layer=None):
        self.geometry = geometry
        self.pixmap = None
        self.legend = None
        self.filtered = None
        self.provisional = False
        self.at_peak = False
        if layer:
            self.pixmap, self.bounds, self.outline, self.legend, matched, self.counts, self.has_stress, self.data_range, self.at_peak = layer
            if not matched:
                self.geometry = None
        else:
            self.bounds = (0., 0., geometry.w, geometry.h)
            self.outline = geometry.shape

    def plot_rect(self, width, height):
        _, _, w, h = self.bounds
        compact = width < 390 or height < 270
        left = 52 if compact else 69
        right = 12 if compact else 18
        top, bottom = (22, 49) if compact else (38, 70)
        scale = min(max(8, width - left - right) / w, max(8, height - top - bottom) / h)
        return QRectF((width+left-right-scale*w)/2, (height+top-bottom-scale*h)/2, scale*w, scale*h)

    def paint(self, painter, widget):
        painter.setRenderHint(QPainter.Antialiasing)
        painter.setRenderHint(QPainter.SmoothPixmapTransform)
        painter.fillRect(widget.rect(), Qt.white)
        painter.setFont(data_font(12))
        rect = self.plot_rect(widget.width(), widget.height())
        x, y, w, h = self.bounds
        scale = rect.width()/w
        def point(px, py):
            return QPointF(rect.left() + (px-x)*scale, rect.bottom() - (py-y)*scale)
        if self.pixmap:
            image = self.filtered or self.pixmap
            painter.drawPixmap(rect, image, QRectF(image.rect()))
        painter.save()
        painter.translate(point(0, 0))
        painter.scale(scale, -scale)
        pen = QPen(Qt.black, 1.6 / scale)
        pen.setJoinStyle(Qt.RoundJoin)
        pen.setCapStyle(Qt.RoundCap)
        painter.setPen(pen)
        if not self.pixmap:
            painter.setBrush(Qt.white)
        painter.drawPath(self.outline)
        painter.restore()
        mode = widget.annotation_mode
        if mode == "None" or rect.width() < 20 or rect.height() < 16:
            return
        ink = QColor(Qt.black)
        guide = QPen(ink, .6)
        dimension_pen = QPen(ink, .8)

        def arrowhead(tip, tail):
            delta = tail - tip
            length = math.hypot(delta.x(), delta.y())
            if length < 1:
                return
            shaft = delta * (min(8., .32*length) / length)
            offset = QPointF(-shaft.y(), shaft.x()) * .3
            painter.save()
            painter.setPen(Qt.NoPen)
            painter.setBrush(ink)
            painter.drawPolygon(QPolygonF([tip, tip + shaft + offset, tip + shaft - offset]))
            painter.restore()

        def text(pos, label, rotate=False):
            painter.save()
            painter.translate(pos)
            if rotate:
                painter.rotate(-90)
            size = painter.fontMetrics().horizontalAdvance(label) + 6
            box = QRectF(-size/2, -9, size, 18)
            painter.fillRect(box, QColor(255, 255, 255, 240))
            painter.setPen(ink)
            painter.drawText(box, Qt.AlignCenter, label)
            painter.restore()
        def dimension(a, b, distance, label):
            vertical = abs(a.x()-b.x()) < 1.e-6
            shift = QPointF(distance, 0) if vertical else QPointF(0, distance)
            side = 1 if distance > 0 else -1
            tick = QPointF(4, 0) if vertical else QPointF(0, 4)
            painter.setPen(guide)
            for p in (a, b):
                painter.drawLine(p+tick*side, p+shift+tick*side)
            painter.setPen(dimension_pen)
            painter.drawLine(a+shift, b+shift)
            arrowhead(a+shift, b+shift)
            arrowhead(b+shift, a+shift)
            pos = (a+b)*.5 + shift + tick * (side*3.5)
            text(pos, label, vertical)
        def leader(p, dest, label):
            painter.setPen(dimension_pen)
            painter.drawLine(p, dest)
            arrowhead(p, dest)
            text(dest, label)

        bl, br, tl = rect.bottomLeft(), rect.bottomRight(), rect.topLeft()
        tight = widget.width() < 390 or widget.height() < 270
        if mode == "Coordinates":
            for i in range(3):
                u = i/2
                px, py = point(x + u*w, y), point(x, y + u*h)
                painter.setPen(guide)
                painter.drawLine(px, px+QPointF(0, 6))
                painter.drawLine(py, py-QPointF(6, 0))
                text(px+QPointF(0, 16), f"{x+u*w:.5g}")
                text(py-QPointF(19, 0), f"{y+u*h:.5g}")
            text((bl+br)*.5+QPointF(0, 35), "x (mm)")
            text((bl+tl)*.5-QPointF(40, 0), "y (mm)", True)
            return
        g = self.geometry
        detailed = widget.detailed and not tight
        side = -24 if tight else -40
        dimension(bl, br, 22 if tight else 26, f"{w:g} mm")
        dimension(bl, tl, side, f"{h:g} mm")
        if not g or tight:
            return
        if g.double:
            for center, r, sign in ((bl, g.r1, 1), (rect.topRight(), g.r2, -1)):
                p = center + QPointF(sign, -sign)*(r*scale/math.sqrt(2))
                target = center + QPointF(20*sign, -20*sign)
                if r*scale < 82:
                    target = center + QPointF(26*sign, 13*sign)
                leader(p, target, f"R {precise_number(r, 1)} mm")
        elif g.compact:
            start = point(0, 24)
            dimension(start, point(14, 24), 29, "14 mm")
            p = point(8 + 5/math.sqrt(2), 35 + 5/math.sqrt(2))
            leader(p, p + QPointF(45, -28), "Ø 10 mm")
            if detailed:
                dimension(point(8, 13), point(8, 35), 96, "22 mm")
        elif g.beam:
            p = point(4, .4)
            leader(p, p + QPointF(43, -17), "0.4 mm")
            if detailed:
                leader(point(4.1, 0), point(4.1, 0)+QPointF(70, 13), "0.2 mm wide")
        elif g.offset or g.grooved:
            yl, yr = (g.yl, g.yr) if g.offset else (30., 20.)
            if g.offset or detailed:
                dimension(bl, point(0, yl), -11, f"{yl:g} mm")
                dimension(br, point(w, yr), 13, f"{yr:g} mm")
            if g.grooved or detailed:
                label = "R 2.5 mm" if g.grooved else "2.5 mm"
                leader(point(2.5, yl), point(0, yl) + QPointF(-88, -34), label)
                if detailed and rect.right() + 112 < widget.width():
                    leader(point(w-2.5, yr), point(w, yr) + QPointF(72, -34), label)
            if g.offset and detailed:
                text((rect.topLeft()+rect.topRight())*.5 - QPointF(0, 16), f"{abs(yl-yr):g} mm offset")
        else:
            dimension(point(0, h/2), point(g.a, h/2), 27, f"{g.a:g} mm")


def scale_ticks(unit, limit, height):
    """Use identical positions and labels for all frames with a shared scale."""
    if unit == "d":
        ticks = [0, .25, .5, .75, 1] if height >= 98 else [0, .5, 1]
        return [(t, f"{t:g}") for t in ticks], ""
    if limit == 0:
        return [(0., "0")], ""
    exponent = math.floor(math.log10(limit)) if limit < .01 or limit >= 1.e4 else 0
    factor = 10. ** exponent
    upper = limit / factor
    count = 4 if height >= 100 else 2
    ticks = mpl.ticker.MaxNLocator(nbins=count, steps=(1, 2, 2.5, 5, 10)).tick_values(0, upper)
    interior = [float(x) for x in ticks if 0 < x < upper and (upper-x)*height/upper > 21]
    if len(interior) < count-1:
        interior = [upper*i/count for i in range(1, count)]
    labels = [(v/upper, f"{v:.4g}") for v in (0., *interior, upper)]
    power = str(exponent).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return labels, f"×10{power}" if exponent else ""


class ColorScale(QWidget):
    """The scale stays in the viewport while the specimen pans or zooms."""

    def __init__(self):
        super().__init__()
        self.setFixedWidth(100)
        self.drawing = None
        self.setAccessibleName("Field color scale")
        self.hide()

    def set_drawing(self, drawing):
        self.drawing = drawing
        self.setVisible(drawing is not None)
        if drawing and drawing.legend:
            unit, limit, _ = drawing.legend
            suffix = "" if unit == "d" else " " + unit
            low, high = drawing.data_range
            self.setToolTip(f"Display scale: 0 – {limit!r}{suffix}\nMinimum: {low!r}{suffix}\nMaximum: {high!r}{suffix}")
        else:
            self.setToolTip("")
        self.update()

    @staticmethod
    def _title(p, x, y, unit):
        regular = data_font(13)
        italic = data_font(13, italic=True)
        if unit == "d":
            pieces = (("d", italic, 0),)
        elif unit == "mm":
            pieces = (("‖", regular, 0), ("u", italic, 0), ("‖ (mm)", regular, 0))
        else:
            pieces = (("σ", italic, 0), ("eq", data_font(10), 3), (f" ({unit})", regular, 0))
        widths = [QFontMetricsF(font).horizontalAdvance(text) for text, font, _ in pieces]
        left = x - sum(widths)/2
        for (text, font, offset), width in zip(pieces, widths):
            p.setFont(font)
            p.drawText(QPointF(left, y+offset), text)
            if text == "σ":
                p.setPen(QPen(Qt.black, 1.0))
                wave = QPainterPath(QPointF(left+2, y-9))
                wave.cubicTo(left+4, y-12, left+6, y-7, left+8, y-10)
                p.drawPath(wave)
            left += width

    def paintEvent(self, event):
        scene = self.drawing
        if not scene or not scene.legend:
            return
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.setRenderHint(QPainter.TextAntialiasing)
        unit, limit, stops = scene.legend
        minimum, maximum = scene.data_range
        overflow = maximum > limit
        underflow = minimum < 0
        height = self.height()
        extra = 38 if overflow or underflow or scene.provisional else 0
        span = scene.plot_rect(max(1, self.parent().width()-self.width()-4), height-4).height()
        length = min(320., max(114., span*.66), max(35, height - 72 - extra))
        ticks, multiplier = scale_ticks(unit, limit, length)
        top = max(49 if multiplier else 32, (height-length)/2 - 12)
        top = min(top, height-length-14-extra)
        bar = QRectF(31.5, round(top)+.5, 14, round(length))
        gradient = QLinearGradient(bar.bottomLeft(), bar.topLeft())
        for index, color in enumerate(stops):
            gradient.setColorAt(index/(len(stops)-1), QColor(*map(int, color)))
        p.fillRect(bar, gradient)
        p.setPen(QPen(Qt.black, .94))
        p.drawRect(bar)
        self._title(p, bar.center().x(), bar.top() - (32 if multiplier else 13), unit)
        p.setFont(data_font(12))
        if multiplier:
            p.drawText(QRectF(0, bar.top()-26, 77, 17), Qt.AlignCenter, multiplier)
        for position, label in ticks:
            y = bar.bottom() - position*bar.height()
            p.drawLine(QPointF(bar.right(), y), QPointF(bar.right()+4, y))
            p.drawText(QRectF(bar.right()+9, y-9, self.width()-bar.right()-9, 18),
                       Qt.AlignLeft | Qt.AlignVCenter, label)
        for clipped, y, sign, color in ((overflow, bar.top(), -1, stops[-1]),
                                        (underflow, bar.bottom(), 1, stops[0])):
            if clipped:
                p.setBrush(QColor(*map(int, color)))
                p.drawPolygon(QPolygonF([QPointF(bar.left(), y), QPointF(bar.right(), y),
                                         QPointF(bar.center().x(), y+sign*6)]))
        note = []
        if scene.provisional:
            note.append("Live scale")
        if overflow:
            note.append("Max " + display_value(maximum))
        if underflow:
            note.append("Min " + display_value(minimum))
        p.setFont(data_font(12))
        p.drawText(QRectF(0, bar.bottom()+11, self.width(), height-bar.bottom()-11),
                   Qt.AlignTop | Qt.AlignHCenter, "\n".join(note))


def file_version(path):
    try:
        stat = path.stat()
    except OSError:
        return None
    return path, stat.st_mtime_ns, stat.st_size, stat.st_dev, stat.st_ino


class PixmapCache:
    """GUI-thread LRU. The byte limit covers retained pixel buffers."""

    def __init__(self, budget):
        self.budget = budget
        self.used = 0
        self.items = OrderedDict()

    def __len__(self):
        return len(self.items)

    def get(self, key):
        entry = self.items.get(key)
        if entry is not None:
            self.items.move_to_end(key)
            return entry[0]

    def put(self, key, pixmap):
        cost = ((pixmap.width() * pixmap.depth() + 31) // 32) * 4 * pixmap.height()
        if not cost or cost > self.budget:
            return
        if key in self.items:
            self.used -= self.items.pop(key)[1]
        while self.used + cost > self.budget:
            self.used -= self.items.popitem(last=False)[1][1]
        self.items[key] = (pixmap, cost)
        self.used += cost


class FrameReader(QThread):
    """Decode a single frame. QPixmaps and both LRUs stay on the main thread."""

    def __init__(self, version, token, parent):
        super().__init__(parent)
        self.version = version
        self.token = token
        self.image = QImage()

    def run(self):
        self.image = QImageReader(str(self.version[0])).read()


class PreviewImage(QLabel):
    drawing = None
    annotation_mode = "Dimensions"
    detailed = False

    def paintEvent(self, event):
        if self.drawing is not None:
            self.drawing.paint(QPainter(self), self)
            return
        pixmap = self.pixmap()
        if pixmap is None or pixmap.isNull() or pixmap.width() >= self.width() * self.devicePixelRatioF():
            super().paintEvent(event)
            return
        # Paint only the visible portion at high zoom, without allocating a magnified bitmap.
        dest = QRectF(event.rect())
        sx, sy = pixmap.width() / self.width(), pixmap.height() / self.height()
        source = QRectF(dest.x()*sx, dest.y()*sy, dest.width()*sx, dest.height()*sy)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.SmoothPixmapTransform)
        painter.drawPixmap(dest, pixmap, source)


class ImagePreviewWidget(QWidget):
    def __init__(self, placeholder_text: str, *, surface_variant="framed", fixed_fit=False, caches=None):
        super().__init__()
        self._placeholder_text = placeholder_text
        self._pan_origin = None
        self._base_pixmap = QPixmap()
        self._scale_factor = 1.0
        self._fit_to_view = True
        self._fixed_fit = fixed_fit
        self._last_render_signature = None
        self._render_pending = False
        self._originals, self._scaled_pixmap_cache = caches or (PixmapCache(96 << 20), PixmapCache(64 << 20))
        self._image_version = None
        self._image_group = None
        self.spatial_key = None
        self._loading = False

        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self.image_label = PreviewImage(placeholder_text)
        self.image_label.setObjectName("PreviewContentLabel")
        self.image_label.setAlignment(Qt.AlignCenter)
        self.image_label.setWordWrap(True)

        self.scroll_area = QScrollArea()
        self.scroll_area.setObjectName("PreviewImageArea")
        self.scroll_area.setProperty("surface_variant", surface_variant)
        self.scroll_area.setWidget(self.image_label)
        self.scroll_area.setWidgetResizable(False)
        self.scroll_area.setAlignment(Qt.AlignCenter)
        self.scroll_area.setFrameShape(QScrollArea.NoFrame)
        if self._fixed_fit:
            self.scroll_area.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            self.scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        else:
            self.scroll_area.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
            self.scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.scroll_area.setFocusPolicy(Qt.StrongFocus)
        self.scroll_area.viewport().setFocusPolicy(Qt.StrongFocus)
        self.scroll_area.installEventFilter(self)
        self.scroll_area.viewport().installEventFilter(self)
        self.image_label.installEventFilter(self)
        layout.addWidget(self.scroll_area, stretch=1)
        self.color_scale = ColorScale()
        layout.addWidget(self.color_scale)

        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.setMinimumHeight(100)
        self.setFocusPolicy(Qt.StrongFocus)
        self._zoom_shortcuts = []
        if not self._fixed_fit:
            self._install_zoom_shortcuts()
        self._update_controls()

    def has_image(self) -> bool:
        return not self._loading and (self.image_label.drawing is not None or not self._base_pixmap.isNull())

    def _install_zoom_shortcuts(self):
        shortcut_bindings = (
            ("Ctrl+=", self.zoom_in),
            ("Ctrl++", self.zoom_in),
            ("Ctrl+-", self.zoom_out),
            ("Ctrl+0", self.fit_to_view),
            ("Ctrl+1", self.show_actual_size),
        )
        for sequence_text, handler in shortcut_bindings:
            shortcut = QShortcut(QKeySequence(sequence_text), self)
            shortcut.setContext(Qt.WidgetWithChildrenShortcut)
            shortcut.activated.connect(handler)
            self._zoom_shortcuts.append(shortcut)

    def _schedule_render_pixmap(self):
        if self._render_pending:
            return
        self._render_pending = True
        QTimer.singleShot(0, self._flush_scheduled_render)

    def _flush_scheduled_render(self):
        self._render_pending = False
        if self.isVisible():
            self._render_pixmap()

    def clear_image(self, placeholder_text: str):
        self._placeholder_text = placeholder_text
        self._pan_origin = None
        self._base_pixmap = QPixmap()
        self._scale_factor = 1.0
        self._fit_to_view = True
        self._last_render_signature = None
        self._render_pending = False
        self._image_group = None
        self.spatial_key = None
        self._loading = False
        self._image_version = None
        self.image_label.drawing = None
        self.color_scale.set_drawing(None)
        self.image_label.setPixmap(QPixmap())
        self.image_label.setText(placeholder_text)
        self.image_label.adjustSize()
        self.image_label.unsetCursor()
        self._update_controls()

    def show_loading(self, message):
        self.spatial_key = None
        self.image_label.drawing = None
        self.color_scale.drawing = None
        self.color_scale.update()
        self._loading = True
        self._last_render_signature = None
        self.image_label.setText(message)
        if self.image_label.width() < 180:
            self.image_label.adjustSize()

    def show_spatial(self, drawing, group, version=None):
        if self._image_group != group:
            self._fit_to_view = True
            self._scale_factor = 1.0
        self._image_group = group
        self._image_version = version
        self._base_pixmap = QPixmap()
        self._loading = False
        self.image_label.clear()
        self.image_label.drawing = drawing
        self.color_scale.set_drawing(drawing)
        self.layout().activate()
        self._render_pixmap()
        self.image_label.update()

    def set_image(self, image_path, placeholder_text, group=None):
        version = file_version(image_path) if image_path else None
        if version is None:
            self.clear_image(placeholder_text)
            return
        pixmap = self._originals.get(version)
        if pixmap is None:
            image = QImageReader(str(image_path)).read()
            if image.isNull() or file_version(image_path) != version:
                self.clear_image(placeholder_text)
                return
            pixmap = QPixmap.fromImage(image)
            self._originals.put(version, pixmap)
        self.show_pixmap(version, pixmap, group)

    def show_pixmap(self, version, pixmap, group):
        self.spatial_key = None
        if not self._loading and not self.image_label.drawing and self._image_version == version and self._image_group == group:
            return
        keep_view = group is not None and self._image_group == group and self._base_pixmap.size() == pixmap.size()
        self._loading = False
        self.image_label.drawing = None
        self.color_scale.set_drawing(None)
        self.layout().activate()
        self._image_version = version
        self._image_group = group
        self._base_pixmap = pixmap
        if not keep_view:
            self._scale_factor = 1.0
            self._fit_to_view = True
        self._last_render_signature = None
        self._render_pixmap()

    def _cached_scaled_pixmap(self, key, width, height, ratio):
        scaled = self._scaled_pixmap_cache.get(key)
        if scaled is None:
            scaled = self._base_pixmap.scaled(width, height, Qt.KeepAspectRatio, Qt.SmoothTransformation)
            scaled.setDevicePixelRatio(ratio)
            self._scaled_pixmap_cache.put(key, scaled)
        return scaled

    def fit_to_view(self):
        if not self.has_image():
            return
        self._fit_to_view = True
        self._render_pixmap()

    def show_actual_size(self):
        if not self.has_image() or self._fixed_fit:
            return
        drawing = self.image_label.drawing
        if drawing and drawing.pixmap:
            size = self.scroll_area.maximumViewportSize()
            width = drawing.plot_rect(size.width(), size.height()).width()
            self._set_manual_scale(drawing.pixmap.width()/width)
        else:
            self._set_manual_scale(1.0)

    def zoom_in(self):
        if self._fixed_fit:
            return
        self._set_manual_scale(self._current_scale_factor() * 1.2)

    def zoom_out(self):
        if self._fixed_fit:
            return
        self._set_manual_scale(self._current_scale_factor() / 1.2)

    def scroll_up(self):
        self._scroll_vertically(-1)

    def scroll_down(self):
        self._scroll_vertically(1)

    def _set_manual_scale(self, scale_factor: float, anchor=None):
        if not self.has_image() or self._fixed_fit:
            return
        viewport = self.scroll_area.viewport()
        if anchor is None:
            anchor = viewport.rect().center()
        pos = self.image_label.mapFrom(viewport, anchor)
        frac_x = pos.x() / max(1, self.image_label.width())
        frac_y = pos.y() / max(1, self.image_label.height())
        self._fit_to_view = False
        self._scale_factor = max(0.02, min(scale_factor, 6.0))
        self._render_pixmap()
        self.scroll_area.horizontalScrollBar().setValue(round(frac_x * self.image_label.width() - anchor.x()))
        self.scroll_area.verticalScrollBar().setValue(round(frac_y * self.image_label.height() - anchor.y()))

    def _current_scale_factor(self) -> float:
        if not self.has_image():
            return 1.0
        if not self._fit_to_view:
            return self._scale_factor
        if self.image_label.drawing:
            return 1.0
        view = self.scroll_area.maximumViewportSize()
        return min(max(1, view.width()-4) / self._base_pixmap.width(),
                   max(1, view.height()-4) / self._base_pixmap.height())

    def _render_pixmap(self):
        if not self.has_image() or self._loading:
            return
        scale = self._current_scale_factor()
        if self.image_label.drawing:
            view = self.scroll_area.maximumViewportSize()
            self.image_label.resize(max(160, round((view.width()-4)*scale)), max(140, round((view.height()-4)*scale)))
            drawing = self.image_label.drawing
            if drawing.pixmap:
                rect = drawing.plot_rect(self.image_label.width(), self.image_label.height())
                ratio = self.devicePixelRatioF()
                width, height = max(1, round(rect.width()*ratio)), max(1, round(rect.height()*ratio))
                drawing.filtered = None
                if width < drawing.pixmap.width() and height < drawing.pixmap.height():
                    key = (self.spatial_key[0], width, height, ratio)
                    drawing.filtered = self._scaled_pixmap_cache.get(key)
                    if drawing.filtered is None:
                        drawing.filtered = drawing.pixmap.scaled(width, height, Qt.KeepAspectRatio, Qt.SmoothTransformation)
                        self._scaled_pixmap_cache.put(key, drawing.filtered)
            self.image_label.setCursor(Qt.ArrowCursor if self._fit_to_view else Qt.OpenHandCursor)
            self._update_controls("Fit" if self._fit_to_view else f"{scale:.0%}")
            return
        base = self._base_pixmap
        width, height = max(1, round(base.width()*scale)), max(1, round(base.height()*scale))
        ratio = self.devicePixelRatioF()
        key = (self._image_version, width, height, ratio)
        if key != self._last_render_signature:
            if scale * ratio > 1.0:
                pixmap = base
            else:
                pixmap = self._cached_scaled_pixmap(
                    key, max(1, round(width*ratio)), max(1, round(height*ratio)), ratio
                )
            self._last_render_signature = key
            self.image_label.setPixmap(pixmap)
            self.image_label.resize(width, height)
        self.image_label.setCursor(Qt.ArrowCursor if self._fixed_fit or self._fit_to_view else Qt.OpenHandCursor)
        self._update_controls("Fit" if self._fit_to_view else f"{scale:.0%}")

    def _handle_ctrl_wheel_zoom(self, event, cursor_pos=None):
        delta = event.angleDelta().y() or event.angleDelta().x()
        if delta:
            self._set_manual_scale(self._current_scale_factor() * (1.15 if delta > 0 else 1/1.15), cursor_pos)

    def _scroll_vertically(self, direction: int):
        scrollbar = self.scroll_area.verticalScrollBar()
        step = max(60, int(round(self.scroll_area.viewport().height() * 0.18)))
        scrollbar.setValue(scrollbar.value() + direction * step)

    def _update_controls(self, scale_text: str | None = None):
        if self._fixed_fit:
            tooltip = "Fixed fit preview"
        else:
            key = "Command" if sys.platform == "darwin" else "Ctrl"
            tooltip = f"{key} + wheel to zoom, drag to pan\n{key} + 0 to fit, {key} + 1 for actual size"
        if scale_text is not None:
            tooltip = f"{tooltip}\nCurrent Scale: {scale_text}"
        self.scroll_area.viewport().setToolTip(tooltip)

    def eventFilter(self, watched, event):
        if watched is self.image_label and self.has_image() and not self._fixed_fit:
            if event.type() == QEvent.MouseButtonPress and event.button() == Qt.LeftButton and not self._fit_to_view:
                self._pan_origin = event.globalPos()
                self.image_label.setCursor(Qt.ClosedHandCursor)
                return True
            if event.type() == QEvent.MouseMove and self._pan_origin is not None:
                delta = event.globalPos() - self._pan_origin
                self._pan_origin = event.globalPos()
                for bar, shift in ((self.scroll_area.horizontalScrollBar(), delta.x()),
                                   (self.scroll_area.verticalScrollBar(), delta.y())):
                    bar.setValue(bar.value() - shift)
                return True
            if event.type() == QEvent.MouseButtonRelease and self._pan_origin is not None:
                self._pan_origin = None
                self.image_label.setCursor(Qt.OpenHandCursor)
                return True
        if watched in {self.scroll_area, self.scroll_area.viewport(), self.image_label} and self.isVisible():
            if self._fixed_fit and event.type() == QEvent.Wheel and (event.modifiers() & Qt.ControlModifier):
                return True
            if not self._fixed_fit and event.type() == QEvent.Wheel and self.has_image() and (event.modifiers() & Qt.ControlModifier):
                cursor_pos = event.pos()
                if watched is not self.scroll_area.viewport():
                    cursor_pos = watched.mapTo(self.scroll_area.viewport(), event.pos())
                self._handle_ctrl_wheel_zoom(event, cursor_pos)
                return True
            if not self._fixed_fit and event.type() == QEvent.MouseButtonDblClick and self.has_image():
                if self._fit_to_view:
                    self.show_actual_size()
                else:
                    self.fit_to_view()
                return True
        return super().eventFilter(watched, event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if (self._fit_to_view or self.image_label.drawing) and self.has_image():
            self._schedule_render_pixmap()

    def showEvent(self, event):
        super().showEvent(event)
        if self.has_image():
            self._schedule_render_pixmap()


class JuliaDiagnostics:
    """Keep the first Julia error and its traceback, even after the GUI log rolls over."""

    def __init__(self):
        self.tail = deque(maxlen=60)
        self.error = []
        self.exit_code = None

    def record(self, raw_line):
        line = raw_line.rstrip("\r\n")
        if self.error or re.match(r"^\s*(?:ERROR(?:\s|:)|LoadError:|ArgumentError:|[A-Za-z]+Error:)", line):
            self.error.append(line)
        elif line.strip():
            self.tail.append(line)

    def summary(self, code):
        self.exit_code = code
        if self.error:
            text = re.sub(r"^\s*ERROR:?\s*(?:LoadError:\s*)?", "", self.error[0]).strip()
            if not text and len(self.error) > 1:
                text = self.error[1].strip()
            if text:
                return text[:260]
        if self.tail:
            return self.tail[-1].strip()[:260]
        return f"Julia exited with code {code} without diagnostic output."

    def report(self, message):
        original = "\n".join(self.error or self.tail) or message
        project = str(resolved_julia_project() or REPO_ROOT)
        depot = resolved_julia_depot() or "Julia default"
        hint = ""
        if re.search(r"does not seem to be installed|not found in current path|not found in the current path|"
                     r"package .+? is required but|run .{0,20}pkg\.instantiate", original, re.I):
            args = [JULIA_COMMAND, f"--project={REPO_ROOT}", "-e", "using Pkg; Pkg.instantiate()"]
            if sys.platform == "win32":
                command = "& " + " ".join("'" + arg.replace("'", "''") + "'" for arg in args)
            else:
                command = shlex.join(args)
            hint = ("Install the repository dependencies in a terminal using the same Julia depot, "
                    "then retry with JULIA_PROJECT set to this repository.\n\n" + command)
        if message.startswith("Could not launch Julia.") and not shutil.which(JULIA_COMMAND):
            hint = "Install Julia 1.12 and add its executable to PATH. Start the GUI again from a new terminal."
        if hint and os.environ.get("PFF_MANAGED") == "1":
            hint = "Open Settings → Set up Julia to check the installation and retry."
        context = [f"Julia project: {project}", f"Julia depot: {depot}"]
        if self.exit_code is not None:
            context.append(f"Exit code: {self.exit_code}")
        return hint, "\n".join(context) + "\n\n" + original


class _JuliaWorker(QThread):
    log_line = pyqtSignal(str)
    progress_update = pyqtSignal(float)
    step_update = pyqtSignal(float, float, float, int)
    snapshot_update = pyqtSignal(str)
    vtk_update = pyqtSignal(str)
    displacement_update = pyqtSignal(str)
    von_mises_update = pyqtSignal(str)
    status_update = pyqtSignal(str)
    finished_state = pyqtSignal(bool, str, str, str)

    def __init__(self, case_id: str, script_path: Path, params_path: Path, run_mode: str):
        super().__init__()
        self.case_id = case_id
        self.script_path = script_path
        self.params_path = params_path
        self.run_mode = run_mode
        self._process = None
        self._stop_requested = False
        self.diagnostics = JuliaDiagnostics()
        self.mesh_done = False
        self.mesh_label = ""
        self.mesh_count = ""

    def _signal_mesh(self, force=False):
        process = self._process
        if process is None or process.returncode is not None:
            return
        try:
            if os.name == "posix":
                # Only mesh jobs start a private session. Include their rendering subprocesses.
                os.killpg(process.pid, signal.SIGKILL if force else signal.SIGTERM)
            elif force:
                process.kill()
            else:
                process.terminate()
        except ProcessLookupError:
            pass

    def stop(self):
        if self._stop_requested:
            return
        self._stop_requested = True
        if self.run_mode == "mesh":
            self._signal_mesh()
            QTimer.singleShot(1500, self._force_cancel_mesh)
        else:
            self._stop_compute()

    def _force_cancel_mesh(self):
        self._signal_mesh(force=True)

    def _mesh_status(self, line):
        if line.startswith("MESH GENERATING"):
            self.mesh_label = line[len("MESH GENERATING"):].strip()
            self.mesh_count = ""
            self.status_update.emit("Generating mesh…" + (f"\n{self.mesh_label}" if self.mesh_label else ""))
        elif line.startswith("MESH GENERATED"):
            count = line[len("MESH GENERATED"):].strip()
            self.mesh_count = f"\n{int(count):,} elements" if count.isdecimal() else ""
            self.status_update.emit("Mesh generated" + self.mesh_count)
        elif line == "MESH RENDERING":
            self.status_update.emit(f"Rendering mesh…{self.mesh_count}")
        elif line in ("DONE", "Mesh stage completed."):
            self.mesh_done = True

    def run(self):
        mesh = self.run_mode == "mesh"
        installed = desktop.solver_settings()
        julia = installed["executable"] if installed else shutil.which(JULIA_COMMAND) or JULIA_COMMAND
        cmd = [julia, str(self.script_path), str(self.params_path)]
        if not mesh:
            self.status_update.emit("Preparing simulation…")
        success = False
        message = ""
        try:
            if self._stop_requested:
                return
            self._process = subprocess.Popen(
                cmd,
                cwd=str(REPO_ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                bufsize=1,
                env=julia_subprocess_env(),
                start_new_session=mesh and os.name == "posix",
            )
            # A cancellation may arrive while the child process is starting.
            if self._stop_requested and mesh:
                self._signal_mesh(force=True)
            assert self._process.stdout is not None
            with self._process.stdout as stream:
                for raw_line in stream:
                    self.diagnostics.record(raw_line)
                    line = raw_line.rstrip()
                    if not line or (mesh and self._stop_requested):
                        continue
                    self.log_line.emit(line)
                    if mesh:
                        self._mesh_status(line)
                    else:
                        self._handle_protocol(line)
            return_code = self._process.wait()
            if return_code != 0:
                message = self.diagnostics.summary(return_code)
            elif mesh and not self.mesh_done:
                message = "Julia exited before confirming the mesh preview."
            else:
                success = True
                message = "Mesh generated." if mesh else "Simulation complete"
                if not mesh and not self._stop_requested:
                    self.progress_update.emit(100.0)
        except Exception as exc:
            message = f"Could not launch Julia. {exc}" if self._process is None else f"Worker error: {exc}"
            if self._process is not None and mesh:
                self._signal_mesh(force=True)
                self._process.wait()
            if self.diagnostics.error:
                message = self.diagnostics.summary(self._process.poll())
            self.log_line.emit(message)
        finally:
            if self._stop_requested:
                success, message = not mesh, "Stopped by user."
            self.finished_state.emit(success, self.case_id, self.run_mode, message)


class ProtocolJuliaWorker(_JuliaWorker):
    def __init__(self, case_id: str, protocol_case_name: str, params_path: Path, run_mode: str):
        super().__init__(case_id, GUI_DIR / "gui_solver.jl", params_path, run_mode)
        self.protocol_case_name = protocol_case_name

    def _stop_compute(self):
        STOP_FLAG.write_text("stop\n", encoding="utf-8")
        self.status_update.emit("Stopping solver...")

    def _handle_protocol(self, line: str):
        if line.startswith("INFO "):
            self.status_update.emit(line[5:])
            return
        if line.startswith("ERROR "):
            self.status_update.emit(line)
            return
        if line.startswith("PROGRESS "):
            try:
                self.progress_update.emit(float(line.split()[1]))
            except (IndexError, ValueError):
                pass
            return
        if line.startswith("SNAPSHOT "):
            self.snapshot_update.emit(line.split(" ", 1)[1])
            return
        if line.startswith("VTK "):
            self.vtk_update.emit(line.split(" ", 1)[1])
            return
        if line.startswith("DISPLACEMENT "):
            self.displacement_update.emit(line.split(" ", 1)[1])
            return
        if line.startswith("VON_MISES "):
            self.von_mises_update.emit(line.split(" ", 1)[1])
            return
        if line.startswith("DONE"):
            self.status_update.emit("Simulation complete")
            if self.run_mode == "compute":
                self.progress_update.emit(100.0)
            return
        if not line.startswith("STEP "):
            return

        tokens = line.split()
        try:
            step = int(tokens[1])
            u_value = float(tokens[3])
            f_value = float(tokens[5])
            dmax = float(tokens[7])
        except (IndexError, ValueError):
            return
        self.step_update.emit(u_value, f_value * 1.0e-3, dmax, step)


class BatchJuliaWorker(_JuliaWorker):
    def _stop_compute(self):
        self.status_update.emit("Stopping benchmark...")
        if self._process is not None and self._process.poll() is None:
            self._process.terminate()

    def _handle_protocol(self, line):
        self.status_update.emit(line)


class FieldRangeWorker(QThread):
    """Reduce a run's VTU values in the background, across all saved study cases."""

    range_ready = pyqtSignal(object)
    indexed = pyqtSignal(object)
    frame_ready = pyqtSignal(object, int)
    status = pyqtSignal(object, str)

    def __init__(self, manifest, cache_dir=None, parent=None, *, field="Von Mises", unit="MPa"):
        super().__init__(parent)
        self.field = field
        self.unit = unit
        self.limit = None
        self.previous = None
        self.case_id = manifest.case_id
        self.run_id = manifest.run_id
        self.sources = tuple(dict.fromkeys(map(Path, manifest.vtk_paths)))
        self.version_key = (id(manifest), id(manifest.vtk_paths), len(manifest.vtk_paths), self.run_id, field, unit)
        self.runtime = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
        self.cache_dir = cache_dir
        self.selected = len(self.sources) - 1
        self.paths = []
        self.error = ""

    def _check(self):
        if self.isInterruptionRequested():
            raise InterruptedError("Rendering cancelled")

    def _versions(self):
        versions = []
        for path in self.sources:
            self._check()
            version = file_version(path)
            if not version:
                raise FileNotFoundError(f"Missing VTU: {path.name}")
            versions.append(version)
        return versions, file_version(self.runtime) if self.runtime else None

    def _field(self, index):
        self._check()
        source = self.sources[index]
        if file_version(source) != self.versions[index]:
            raise ValueError(f"{source.name} changed. Retry to update the stress range.")
        mesh = read_mesh_cached(source)
        points, cells, tri = _triangulation(mesh)
        stress = _compute_protocol_von_mises(points, cells, None, mesh, self.young, self.poisson)
        return tri, stress

    def _displacement_max(self):
        maximum = 0.
        for i, path in enumerate(self.sources):
            self._check()
            values, _ = spatial_values(read_mesh_cached(path), "Displacement", self.case_id)
            maximum = max(maximum, float(values.max()))
            if i % 10 == 0:
                self.status.emit(self, f"Reading displacements   {i + 1}/{len(self.sources)}")
        return maximum

    def _stress_max(self):
        import numpy as np

        # Preserve the pooled 98th percentile without retaining every mesh or triangulation.
        step = 0.2 if self.unit == "GPa" else 200.
        threshold = 0.01 if self.unit == "GPa" else 10.
        with tempfile.TemporaryFile() as temp:
            for index, source in enumerate(self.sources):
                self._check()
                if CASE_DEFINITIONS[self.case_id].protocol_case_name:
                    _, values = self._field(index)
                else:
                    values, _ = spatial_values(read_mesh_cached(source), "Von Mises", self.case_id)
                values = np.asarray(values, dtype=np.float64)
                values[np.isfinite(values) & (values > threshold)].tofile(temp)
                if index % 10 == 0:
                    self.status.emit(self, f"Reading stress fields   {index + 1}/{len(self.sources)}")
            self._check()
            if not temp.tell():
                return step
            temp.flush()
            data = np.memmap(temp, dtype=np.float64, mode="r+")
            percentile = float(np.percentile(data, 98.0, overwrite_input=True))
            del data
            return step * math.ceil(percentile / step)

    @mpl.rc_context(EXPORT_STYLE)
    def _draw(self, index, norm):
        from matplotlib.backends.backend_agg import FigureCanvasAgg

        tri, stress = self._field(index)
        figure = Figure(figsize=(7.0, 5.6), dpi=180, facecolor="white")
        FigureCanvasAgg(figure)
        ax = figure.add_subplot(111)
        ax.tripcolor(tri, stress, cmap="plasma", norm=norm, shading="gouraud", rasterized=True)
        ax.set_aspect("equal")
        ax.axis("off")
        colorbar = figure.colorbar(
            mpl.cm.ScalarMappable(norm=norm, cmap="plasma"), ax=ax,
            orientation="horizontal", fraction=0.05, pad=0.05,
        )
        colorbar.set_label("MPa", fontsize=12, labelpad=4)
        colorbar.ax.tick_params(labelsize=10)
        figure.subplots_adjust(left=0.04, right=0.98, bottom=0.12, top=0.98)
        path = self.paths[index]
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".tmp", delete=False) as temp:
            staged = Path(temp.name)
        try:
            self._check()
            figure.savefig(staged, format="png", bbox_inches="tight")
            self._check()
            if file_version(self.sources[index]) != self.versions[index] or (
                self.runtime and file_version(self.runtime) != self.runtime_version
            ):
                raise ValueError("Stress inputs changed. Retry to refresh the figures.")
            os.replace(staged, path)
        finally:
            staged.unlink(missing_ok=True)
            figure.clear()

    def run(self):
        try:
            self.versions, self.runtime_version = self._versions()
            params = load_runtime_param_map(self.runtime)
            self.young = float(params.get("E", 210000.0))
            self.poisson = float(params.get("nu", 0.3))
            self.version_map = dict(zip(self.sources, self.versions))
            if self.previous and self.previous[:2] == (self.version_map, self.runtime_version):
                self.limit = self.previous[2]
            else:
                self.limit = self._displacement_max() if self.field == "Displacement" else self._stress_max()
                if self._versions() != (self.versions, self.runtime_version):
                    raise ValueError("Input files changed while reading the field scale. Retry.")
            self._check()
            self.range_ready.emit(self)
            if self.cache_dir is None:
                return
            key = (self.case_id, self.run_id, self.versions, self.runtime_version, self.young, self.poisson)
            directory = self.cache_dir / hashlib.sha256(repr(key).encode()).hexdigest()[:24]
            directory.mkdir(parents=True, exist_ok=True)
            self.paths = [directory / f"von_mises_{path.stem}.png" for path in self.sources]
            self.indexed.emit(self)
            pending = {i: None for i, path in enumerate(self.paths) if not path.is_file()}
            if not pending:
                return
            norm = mpl.colors.Normalize(0.0, self.limit)
            while pending:
                self._check()
                preferred = self.selected
                index = preferred if preferred in pending else next(iter(pending))
                del pending[index]
                self._draw(index, norm)
                self.frame_ready.emit(self, index)
                self.status.emit(self, f"Rendering stress fields   {len(self.paths) - len(pending)}/{len(self.paths)}")
            if self._versions() != (self.versions, self.runtime_version):
                raise ValueError("Stress inputs changed. Retry to refresh the figures.")
        except InterruptedError:
            return
        except Exception as exc:
            self.error = str(exc)


class SaveResultsWorker(QThread):
    progress = pyqtSignal(int)

    def __init__(self, manifest, target, parent=None, *, imported=False):
        super().__init__(parent)
        self.manifest = RunManifest.from_dict(manifest.to_dict())
        self.imported = imported
        self.target = target
        self.destination = None
        self.error = ""
        self.cancelled = False

    def _check(self):
        if self.isInterruptionRequested():
            raise InterruptedError("Save cancelled")

    def _copy(self, source, destination, version, completed, total):
        destination.parent.mkdir(parents=True, exist_ok=True)
        with source.open("rb") as src, destination.open("xb") as dst:
            while True:
                self._check()
                chunk = src.read(1024 * 1024)
                if not chunk:
                    break
                dst.write(chunk)
                completed += len(chunk)
                percent = min(99, 100 * completed // max(1, total))
                if percent != self._percent:
                    self._percent = percent
                    self.progress.emit(percent)
        if file_version(source) != version or destination.stat().st_size != version[2]:
            raise OSError(f"{source.name} changed while saving. Try again.")
        shutil.copystat(source, destination)
        return completed

    def _save(self):
        manifest = self.manifest
        root = Path(manifest.run_dir).resolve() if manifest.run_dir else None
        bundle = root is not None and root.is_dir()
        files = {}
        directories = []
        if bundle:
            if self.target.resolve().is_relative_to(root):
                raise ValueError("Select an output folder outside the source run.")
            # A user-selected folder can contain unrelated files alongside the results.
            sources = manifest_file_payloads(manifest) if self.imported else root.rglob("*")
            for path in sources:
                self._check()
                rel = path.relative_to(root)
                if path.is_symlink():
                    raise ValueError(f"Cannot archive a symbolic link: {rel}")
                if rel == Path("manifest.json"):
                    continue
                if path.is_dir():
                    directories.append(rel)
                else:
                    files[rel] = path
            for path in map(Path, manifest.exported_visual_paths.values()):
                files[Path("visual_exports") / path.name] = path
        else:
            sources = manifest_file_payloads(manifest)
            if (self.target / "manifest.json").exists():
                raise FileExistsError("Select a folder without an existing manifest.json.")
            for path in sources:
                name = Path(path.name)
                if name in files and files[name] != path:
                    raise ValueError(f"Multiple results have the name {name}. Select a complete run bundle.")
                files[name] = path
                if (self.target / name).exists():
                    raise FileExistsError(f"{name} already exists. Select a different output folder.")
        if not files:
            raise FileNotFoundError("No result files were found.")
        versions = {}
        for path in files.values():
            self._check()
            versions[path] = file_version(path)
            if versions[path] is None or not path.is_file():
                raise FileNotFoundError(f"Missing result: {path}")
        total = sum(versions[path][2] for path in files.values())
        self._percent = completed = 0
        with tempfile.TemporaryDirectory(prefix=".phasefield-save-", dir=self.target) as staging:
            payload = Path(staging) / "results"
            payload.mkdir()
            for directory in directories:
                self._check()
                (payload / directory).mkdir(parents=True, exist_ok=True)
            for name, source in files.items():
                completed = self._copy(source, payload / name, versions[source], completed, total)
            self._check()
            write_manifest(payload / "manifest.json", portable_manifest(manifest, flat=not bundle))
            self._check()
            # Publish only complete copies. Qt refuses to rename over an existing destination.
            if bundle:
                destination = self.target / root.name
                i = 2
                while destination.exists():
                    destination = self.target / f"{root.name} ({i})"
                    i += 1
                if not QDir().rename(str(payload), str(destination)):
                    raise OSError(f"Could not save {destination}")
                self.destination = destination
            else:
                published = []
                try:
                    for name in (*files, Path("manifest.json")):
                        self._check()
                        path = self.target / name
                        source = QFile(str(payload / name))
                        if not source.rename(str(path)):
                            raise OSError(f"Could not save {name}: {source.errorString()}")
                        published.append(file_version(path))
                except Exception:
                    for version in published:
                        if version and file_version(version[0]) == version:
                            version[0].unlink()
                    raise
                self.destination = self.target
        self.progress.emit(100)

    def run(self):
        try:
            self._save()
        except InterruptedError:
            self.cancelled = True
        except Exception as exc:
            self.error = str(exc)


class VisualExportWorker(QThread):
    finished_state = pyqtSignal(str, str, str, object, str)

    def __init__(
        self,
        case_id: str,
        run_id: str,
        manifest_path: Path,
        exporter_name: str,
        native_output_dir: Path,
        output_dir: Path,
        runtime_params_path: Path | None,
    ):
        super().__init__()
        self.case_id = case_id
        self.run_id = run_id
        self.manifest_path = manifest_path
        self.exporter_name = exporter_name
        self.native_output_dir = native_output_dir
        self.output_dir = output_dir
        self.runtime_params_path = runtime_params_path

    @mpl.rc_context(EXPORT_STYLE)
    def run(self):
        exported_paths: dict[str, str] = {}
        error_message = ""
        try:
            exported_paths = export_visuals(
                self.exporter_name,
                self.native_output_dir,
                self.output_dir,
                self.runtime_params_path,
            )
        except Exception as exc:
            error_message = str(exc)
        self.finished_state.emit(
            self.case_id,
            self.run_id,
            str(self.manifest_path),
            exported_paths,
            error_message,
        )


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Phase-Field Fracture Workbench")
        self._display = None
        self._fit_screen(QApplication.primaryScreen(), initial=True)

        self.worker = None
        self._setup_process = None
        self.visual_export_workers: dict[tuple[str, str], VisualExportWorker] = {}
        self._render_worker = None
        self._save_worker = None
        self._stress_job = None
        self._pending_scale = None
        self._recheck_range = False
        self._stress_version = None
        self.active_run_mode = None
        self.active_case_id = None
        self.active_run_profile = None
        self.runtime_params_path = None
        self.active_run_id = None
        self.active_run_dir = None
        self.active_native_output_dir = None
        self.active_mesh_artifact_path = None
        self._syncing_inputs = False
        self._syncing_history = False
        self._syncing_run_profile = False
        self._syncing_study = False
        self._syncing_postprocess_view = False
        self._syncing_postprocess_timeline = False
        self._history_model = None
        self._frame_token = None
        self._frame_reader = None
        self._next_frame = None
        self._prefetch_timer = QTimer(self)
        self._prefetch_timer.setSingleShot(True)
        self._prefetch_timer.setInterval(65)
        self._prefetch_timer.timeout.connect(self._prefetch_neighbor)
        self._image_caches = (PixmapCache(96 << 20), PixmapCache(64 << 20))
        self._spatial_reader = None
        self._spatial_queue = {}
        self._layer_meta = OrderedDict()
        self._available_stress = None
        self.annotation_mode = "Dimensions"
        self._viewers = []
        self._closing = False
        self._dirty_views = set()
        self._log_timer = QTimer(self)
        self._log_timer.setSingleShot(True)
        self._log_timer.setInterval(64)
        self._log_timer.timeout.connect(self._flush_log)
        self._log_pending = 0
        self._log_case = None
        self._log_reset = True
        self._toast_hide_timer = QTimer(self)
        self._toast_hide_timer.setSingleShot(True)
        self._toast_hide_timer.timeout.connect(self._hide_toast)
        self._edit_timer = QTimer(self)
        self._edit_timer.setSingleShot(True)
        self._edit_timer.setInterval(120)
        self._edit_timer.timeout.connect(self._sync_current_page)
        self._curve_refresh_timer = QTimer(self)
        self._curve_refresh_timer.setSingleShot(True)
        self._curve_refresh_timer.timeout.connect(self._flush_live_curve_refresh)
        self._postprocess_refresh_timer = QTimer(self)
        self._postprocess_refresh_timer.setSingleShot(True)
        self._postprocess_refresh_timer.timeout.connect(self._flush_postprocess_refresh)
        self._pending_postprocess_refresh = None
        self._csv_xy_cache: dict[tuple[str, int, int, str, str], tuple[list[float], list[float]]] = {}
        self._compute_curve_collapsed = False
        self.keep_transient_results = load_transient_cache_preference()

        self.run_profile_overrides = {}
        self.default_scan_cases = {}
        self.default_params = self._load_default_params()
        self.current_category = CATEGORY_ORDER[0]
        self.current_case = first_case_for_category(self.current_category).case_id
        self.case_states = {case.case_id: self._new_case_state(case.case_id) for case in CASE_REGISTRY}

        self.inputs = {}
        self.field_bindings = {}
        self.section_bindings = []

        self._build_ui()
        self._progress_animation = QPropertyAnimation(self.progress_bar, b"value", self)
        self._progress_animation.setDuration(110)
        self._progress_animation.setEasingCurve(QEasingCurve.OutCubic)
        self._apply_theme()
        self.toast_label = self._build_toast_label(self.centralWidget().viewport())
        self._sync_transient_cache_button()
        self._apply_case_params_to_inputs(self.current_case)
        self._apply_case_state_to_ui()
        self._set_idle_state()

    def _load_default_params(self):
        with DEFAULT_PARAMS_PATH.open("r", encoding="utf-8") as handle:
            raw = json.load(handle)

        common = {key: self._format_value(value) for key, value in raw["common"].items()}
        case_defaults_raw = raw.get("case_defaults", {})
        self.run_profile_overrides = {
            case_id: {profile: dict(values) for profile, values in profile_map.items()}
            for case_id, profile_map in raw.get("run_profiles", {}).items()
        }
        self.default_scan_cases = {
            case_id: [
                {key: self._format_value(value) for key, value in row.items()}
                for row in rows
            ]
            for case_id, rows in raw.get("scan_defaults", {}).items()
        }
        defaults = {}
        for case in CASE_REGISTRY:
            merged = {}
            if case.protocol_case_name:
                merged.update(common)
                merged.update(
                    {
                        key: self._format_value(value)
                        for key, value in raw["cases"].get(case.protocol_case_name, {}).items()
                    }
                )
            merged.update(
                {
                    key: self._format_value(value)
                    for key, value in case_defaults_raw.get(case.case_id, {}).items()
                }
            )
            defaults[case.case_id] = merged
        return defaults

    def _format_value(self, value):
        if isinstance(value, bool):
            return "true" if value else "false"
        if isinstance(value, int):
            return str(value)
        if isinstance(value, float):
            return precise_number(value)
        return str(value)

    def _clone_default_scan_cases(self, case_id: str):
        return [dict(row) for row in self.default_scan_cases.get(case_id, [])]

    def _run_profile_overrides_for_case(self, case_id: str):
        return self.run_profile_overrides.get(case_id, {})

    def _scan_columns_for_case(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        return SCAN_EDITOR_SPECS.get(case.scan_editor_kind, ())

    def _collect_scan_cases(self, case):
        return serialize_scan_cases(self.case_states[case.case_id]["scan_cases"], self._scan_columns_for_case(case.case_id))

    def _new_case_state(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        profile = normalize_run_profile(case.default_run_profile, fallback="full")
        params = apply_run_profile_overrides(self.default_params[case_id], self._run_profile_overrides_for_case(case_id), profile)
        return {
            "params": {k: self._format_value(v) for k, v in params.items()},
            "run_profile": profile,
            "profile_values": {},
            "split": "amor",
            "scan_cases": self._clone_default_scan_cases(case_id),
            "study_key": "", "study_aliases": {}, "saved_studies": {}, "saved_params": {},
            "study_history": {},
            "mesh_ready": False,
            "mesh_artifact_path": None,
            "mesh_preview_path": None,
            "mesh_status": self._default_mesh_status(case),
            "compute_completed": False,
            "curve_x": [],
            "curve_y": [],
            "compute_status": self._default_compute_status(case),
            "progress": 0,
            "latest_damage_path": None,
            "latest_displacement_path": None,
            "latest_von_mises_path": None,
            "latest_vtk_path": "",
            "visual_export_paths": {},
            "log_lines": deque(maxlen=500),
            "history_selection": {view_name: None for view_name in POSTPROCESS_VIEWS},
            "history_index": {}, "frame_sources": {}, "field_ranges": {}, "stress_sources": {},
            "manifest_path": None,
            "manifest": None,
            "manifest_checked": False,
            "run_id": None,
            "run_dir": None,
            "runtime_params_path": None,
        }

    def _current_case_def(self):
        return CASE_DEFINITIONS[self.current_case]

    def _current_state(self):
        return self.case_states[self.current_case]

    def _active_state(self):
        return self.case_states[self.active_case_id or self.current_case]

    def _current_postprocess_view(self):
        view_name = self.postprocess_view_combo.currentData()
        if isinstance(view_name, str) and view_name:
            return view_name
        return self.postprocess_view_combo.currentText()

    def _default_mesh_status(self, case):
        if not case.is_ready:
            return "Planned case. Compute is not available yet."
        if not case.mesh_stage_enabled:
            return "This benchmark builds its mesh during compute."
        return "Ready to generate"

    def _default_compute_status(self, case):
        if not case.is_ready:
            return "Planned case. Waiting for future integration."
        return "Ready to run"

    def _case_header_summary(self, case):
        return CASE_HEADER_SUMMARIES.get(
            case.case_id,
            f"{case.display_name} benchmark in {case.category_label} with mesh, solve, and post-process workflow.",
        )

    def _build_ui(self):
        root = QWidget()
        root.setObjectName("AppRoot")
        layout = QVBoxLayout(root)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        header = QWidget()
        header.setFixedHeight(48)
        header.setObjectName("HeaderCard")
        top = QHBoxLayout(header)
        top.setContentsMargins(16, 8, 16, 8)
        top.setSpacing(12)

        self.window_title_label = QLabel()
        self.window_title_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.window_title_label.setObjectName("WindowTitleLabel")
        top.addWidget(self.window_title_label, 1)

        self.stage_bar = QWidget()
        self.stage_bar.setObjectName("StageBar")
        self.stage_bar.setFixedHeight(30)
        segments = QHBoxLayout(self.stage_bar)
        segments.setContentsMargins(2, 2, 2, 2)
        segments.setSpacing(2)
        self.stages = QButtonGroup(self)
        for index, name in enumerate(("Mesh", "Compute", "Post-Process")):
            button = QPushButton(name)
            button.setCheckable(True)
            button.setFocusPolicy(Qt.StrongFocus)
            button.setObjectName("Stage")
            button.setFixedSize({"Mesh": 78, "Compute": 98, "Post-Process": 122}[name], 26)
            self.stages.addButton(button, index)
            segments.addWidget(button)
        top.addWidget(self.stage_bar, 0, Qt.AlignCenter)

        actions = QHBoxLayout()
        actions.setSpacing(6)
        actions.addStretch(1)
        self.more_button = SettingsButton()
        self.more_menu = QMenu(self.more_button)
        self.annotations = QActionGroup(self)
        for mode in ("Dimensions", "Coordinates", "None"):
            action = self.more_menu.addAction(mode)
            action.setCheckable(True)
            action.setChecked(mode == self.annotation_mode)
            self.annotations.addAction(action)
        self.annotations.triggered.connect(self._set_annotations)
        self.details_action = self.more_menu.addAction("Show detailed dimensions")
        self.details_action.setCheckable(True)
        self.details_action.toggled.connect(self._set_annotations)
        self.more_menu.addSeparator()
        self.actual_action = self.more_menu.addAction("Actual size")
        self.actual_action.triggered.connect(self._actual_size)
        self.more_menu.addSeparator()
        self.addAction(self.more_menu.addAction("Open Results…", self._open_results, QKeySequence.Open))
        self.keep_cache_action = QAction("Restore previous results", self)
        self.keep_cache_action.setCheckable(True)
        self.keep_cache_action.toggled.connect(self.on_keep_cache_toggled)
        self.more_menu.addAction(self.keep_cache_action)
        if os.environ.get("PFF_MANAGED") == "1":
            self.more_menu.addSeparator()
            self.more_menu.addAction("Set up Julia…", self._setup_julia)
        self.more_menu.aboutToShow.connect(self._sync_view_actions)
        self.more_button.setMenu(self.more_menu)
        actions.addWidget(self.more_button)
        top.addLayout(actions, 1)
        layout.addWidget(header)

        self.navigator = QTreeWidget()
        self.navigator.setHeaderHidden(True)
        self.navigator.setIndentation(0)
        self.navigator.setRootIsDecorated(False)
        self.navigator.setMouseTracking(True)
        self.navigator.setItemDelegate(CaseDelegate(self.navigator))
        metrics = self.navigator.fontMetrics()
        longest = max(metrics.horizontalAdvance(c.display_name) for c in CASE_REGISTRY)
        self.navigator.setFixedWidth(max(210, longest + 42))
        self.navigator.setItemsExpandable(False)
        self.navigator.setAccessibleName("Benchmarks")
        self.navigator.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.navigator.setExpandsOnDoubleClick(False)
        self.case_items = {}
        for category in CATEGORY_ORDER:
            group = QTreeWidgetItem(self.navigator, [CATEGORY_LABELS[category]])
            group.setFlags(Qt.ItemIsEnabled)
            for case in iter_cases_for_category(category):
                item = QTreeWidgetItem(group, [case.display_name])
                item.setData(0, Qt.UserRole, case.case_id)
                item.setToolTip(0, case.display_name + "\n" + self._case_header_summary(case))
                self.case_items[case.case_id] = item
            group.setExpanded(True)
        self.navigator.currentItemChanged.connect(self._select_benchmark)

        self.tabs = QTabWidget()
        self.tabs.tabBar().hide()
        self.mesh_tab_index = self.tabs.addTab(self._build_mesh_tab(), "Mesh")
        self.compute_tab_index = self.tabs.addTab(self._build_compute_tab(), "Compute")
        self.post_tab_index = self.tabs.addTab(self._build_postprocess_tab(), "Post-Process")
        self.stages.buttonClicked[int].connect(self.tabs.setCurrentIndex)
        self.tabs.currentChanged.connect(self.on_tab_changed)

        self.inspector = QStackedWidget()
        self.inspector.setObjectName("Inspector")
        self.inspector.addWidget(self.mesh_inspector)
        self.inspector.addWidget(self.compute_inspector)
        self.inspector.addWidget(self.post_inspector)
        self.inspector.setFixedWidth(max(332, self.fontMetrics().horizontalAdvance("Displacement ratio") + 188))
        workspace = QHBoxLayout()
        workspace.setContentsMargins(0, 0, 0, 0)
        workspace.setSpacing(0)
        workspace.addWidget(self.navigator)
        workspace.addWidget(self.tabs, 1)
        workspace.addWidget(self.inspector)
        layout.addLayout(workspace, 1)
        # Keep the native window inside small work areas; only an undersized workspace scrolls.
        self.workspace = QScrollArea()
        self.workspace.setObjectName("Workspace")
        self.workspace.setWidgetResizable(True)
        self.workspace.setFrameShape(QScrollArea.NoFrame)
        self.workspace.setWidget(root)
        self.setCentralWidget(self.workspace)

    def _sync_stages(self):
        for index in range(self.tabs.count()):
            button = self.stages.button(index)
            button.setEnabled(self.tabs.isTabEnabled(index))
            button.setChecked(index == self.tabs.currentIndex())

    def _select_benchmark(self, item, previous):
        case_id = item.data(0, Qt.UserRole) if item else None
        if not case_id or case_id == self.current_case or self.active_run_mode is not None:
            return
        self.current_category = CASE_DEFINITIONS[case_id].category_id
        self.current_case = case_id
        self._apply_case_params_to_inputs(case_id)
        self._apply_case_state_to_ui()
        self.mesh_left_scroll.verticalScrollBar().setValue(0)
        self.compute_left_scroll.verticalScrollBar().setValue(0)
        self._set_idle_state()

    def _inspector_panel(self, title):
        panel = QWidget()
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        heading = self._create_section_label(title)
        heading.setContentsMargins(16, 0, 12, 0)
        heading.setFixedHeight(44)
        layout.addWidget(heading)
        content = QWidget()
        content.setObjectName("PanelCard")
        form = QVBoxLayout(content)
        form.setContentsMargins(16, 0, 12, 12)
        form.setSpacing(12)
        form.setAlignment(Qt.AlignTop)
        scroll = self._wrap_panel_scroll(content)
        layout.addWidget(scroll, 1)
        footer = QWidget()
        footer.setObjectName("Actions")
        bottom = QVBoxLayout(footer)
        bottom.setContentsMargins(16, 12, 16, 14)
        bottom.setSpacing(8)
        layout.addWidget(footer)
        return panel, form, scroll, bottom

    def _section(self, layout, name):
        section = QWidget()
        section.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        column = QVBoxLayout(section)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(4)
        if name == "Advanced":
            heading = DisclosureButton(name, expanded=False)
        else:
            heading = QLabel(name)
            heading.setObjectName("GroupHeading")
            heading.setFixedHeight(23)
        body = QWidget()
        rows = QVBoxLayout(body)
        rows.setContentsMargins(0, 0, 0, 0)
        rows.setSpacing(6)
        column.addWidget(heading)
        column.addWidget(body)
        if isinstance(heading, DisclosureButton):
            heading.toggled.connect(body.setVisible)
            body.hide()
        layout.addWidget(section)
        return section, rows

    def _input_row(self, rows, name, control, unit=None):
        row = QWidget()
        row.setFixedHeight(28)
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(8)
        label = QLabel(name)
        label_width = max(144, label.fontMetrics().horizontalAdvance("Displacement ratio"))
        label.setFixedWidth(label_width)
        if label.fontMetrics().horizontalAdvance(name) > label_width:
            label.setWordWrap(True)
            row.setFixedHeight(max(34, 2 * label.fontMetrics().lineSpacing() + 2))
        label.setBuddy(control)
        control.setAccessibleName(name)
        if isinstance(control, QLineEdit):
            control.setFont(data_font())
        line.addWidget(label)
        line.addWidget(control, 1)
        suffix = None
        if unit is not None:
            suffix = QLabel(unit)
            suffix.setObjectName("Unit")
            suffix.setFont(data_font(12))
            suffix.setFixedWidth(46)
            line.addWidget(suffix)
        rows.addWidget(row)
        return row, suffix

    def _build_fields(self, layout, groups, mesh=False):
        advanced_keys = {"eta_k", "snapshot_every", "SAVE_CYCLE_INTERVAL", "ENABLE_PNG",
                         "SAVE_PNG_EVERY", "CYCLE_JUMP", "BAND_MARGIN_Y"}
        ordinary, advanced = [], []
        for title, fields in groups:
            ordinary.append((title, [f for f in fields if f.key not in advanced_keys]))
            advanced.extend(f for f in fields if f.key in advanced_keys)
        for title, fields in [*ordinary, ("Advanced", advanced)]:
            section, rows = self._section(layout, {"Smoke": "Steps", "Phase Field": "Phase field"}.get(title, title))
            keys = []
            for field in fields:
                name, unit = FIELD_PRESENTATION[field.key]
                edit = QLineEdit(self._current_state()["params"].get(field.key, ""))
                edit.setFixedHeight(28)
                edit.setMinimumWidth(54)
                edit.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
                edit.setAlignment(Qt.AlignRight)
                edit.textChanged.connect(lambda text, key=field.key: self.on_input_changed(key, mesh))
                row, suffix = self._input_row(rows, name, edit, unit)
                hint = FIELD_DEFINITIONS.get(field.key, field.label)
                row.setToolTip(f"{hint}" + (f" ({unit})" if unit else "") + f"\n{field.key}")
                self.inputs[field.key] = edit
                self.field_bindings[field.key] = (row, suffix)
                keys.append(field.key)
            self.section_bindings.append((section, keys))

    def _build_mesh_tab(self):
        self.mesh_inspector, form, self.mesh_left_scroll, bottom = self._inspector_panel("Mesh settings")
        self.mesh_form = form
        self._build_fields(form, MESH_FIELD_SPECS, mesh=True)
        self.generate_mesh_button = QPushButton("Generate Mesh")
        self.generate_mesh_button.setProperty("variant", "primary")
        self.generate_mesh_button.clicked.connect(self.start_mesh_generation)
        self.cancel_mesh_button = StopButton("Cancel")
        self.cancel_mesh_button.clicked.connect(self.stop_run)
        self.cancel_mesh_button.setProperty("variant", "danger")
        self.mesh_status_label = QLabel()
        self.mesh_status_label.setObjectName("StatusCard")
        self.mesh_status_label.setWordWrap(True)
        self.mesh_status_label.setMinimumHeight(44)
        self.mesh_status_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        actions = QHBoxLayout()
        actions.addWidget(self.mesh_status_label, 1)
        bottom.addLayout(actions)
        for action in (self.generate_mesh_button, self.cancel_mesh_button):
            action.setFixedHeight(32)
            action.setFixedWidth(148)
            actions.addWidget(action)

        page = QWidget()
        page.setObjectName("TabPage")
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 0, 16, 12)
        layout.setSpacing(0)
        self.mesh_preview_label = self._create_image_viewer("Waiting for mesh preview…")
        self.mesh_preview_card = page
        head = QHBoxLayout()
        head.setSpacing(8)
        self.preview_title = self._create_section_label("Specimen outline")
        self.preview_title.setFixedHeight(44)
        head.addWidget(self.preview_title, 1)
        self.mesh_zoom = self._zoom_tools(self.mesh_preview_label)
        head.addWidget(self.mesh_zoom)
        layout.addLayout(head)
        layout.addWidget(self.mesh_preview_label, 1)
        return page

    def _build_compute_tab(self):
        self.compute_inspector, form, self.compute_left_scroll, bottom = self._inspector_panel("Compute settings")
        self.compute_form = form
        self.run_profile_box, options = self._section(form, "Run setup")
        self.run_profile_combo = PopupButton()
        for profile_id in RUN_PROFILE_ORDER:
            self.run_profile_combo.addItem(RUN_PROFILE_LABELS[profile_id], profile_id)
        self.run_profile_combo.setToolTip("Preview uses a shorter load history. Full uses the benchmark settings.")
        self.run_profile_combo.currentIndexChanged.connect(self.on_run_profile_changed)
        self._input_row(options, "Profile", self.run_profile_combo)
        self.split_combo = PopupButton()
        self.split_combo.addItem("Amor", "amor")
        self.split_combo.addItem("Miehe spectral", "spectral")
        self.split_combo.currentIndexChanged.connect(self.on_split_changed)
        self.split_row, _ = self._input_row(options, "Energy split", self.split_combo)
        self._build_fields(form, COMPUTE_FIELD_SPECS)

        self.scan_editor_box, study = self._section(form, "Parameter study")
        self.study_list = QListWidget()
        self.study_list.setAccessibleName("Study cases")
        self.study_list.setItemDelegate(StudyDelegate(self.study_list))
        self.study_list.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.study_list.setSelectionMode(QListWidget.SingleSelection)
        self.study_list.currentRowChanged.connect(self._study_selected)
        self.study_list.itemDoubleClicked.connect(self._rename_study)
        study.addWidget(self.study_list)
        actions = QHBoxLayout()
        actions.setSpacing(5)
        self.scan_add_button = QPushButton("Add")
        self.scan_remove_button = QPushButton("Remove")
        self.scan_reset_button = QPushButton("Reset")
        self.rename_study_button = QPushButton("Rename")
        for button, slot in (
            (self.scan_add_button, self.on_scan_add_row),
            (self.scan_remove_button, self.on_scan_remove_row),
            (self.rename_study_button, self._rename_study),
            (self.scan_reset_button, self.on_scan_reset_default),
        ):
            button.setObjectName("StudyAction")
            button.clicked.connect(slot)
            actions.addWidget(button)
        study.addLayout(actions)
        self.study_description = self._create_control_label("")
        study.addWidget(self.study_description)
        self.study_fields = {}
        for key, (label, unit, hint) in STUDY_FIELDS.items():
            edit = QLineEdit()
            edit.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            edit.setFixedHeight(28)
            edit.setMinimumWidth(54)
            edit.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
            edit.textEdited.connect(lambda value, key=key: self._edit_study(key, value))
            edit.editingFinished.connect(lambda key=key: self._format_ratio(key))
            row, _ = self._input_row(study, label, edit, unit)
            row.setToolTip(hint + (f" ({unit})" if unit else ""))
            self.study_fields[key] = (row, edit)
        self._study_form = form
        self._study_form.removeWidget(self.scan_editor_box)
        self.mesh_form.insertWidget(0, self.scan_editor_box)
        self._study_form = self.mesh_form

        self.compute_status_label = QLabel()
        self.compute_status_label.setObjectName("StatusCard")
        self.compute_status_label.setWordWrap(True)
        self.compute_status_label.setMinimumHeight(34)
        self.compute_status_label.setMaximumHeight(56)
        bottom.addWidget(self.compute_status_label)
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setFixedHeight(4)
        bottom.addWidget(self.progress_bar)
        actions = QHBoxLayout()
        actions.setSpacing(8)
        self.run_button = QPushButton("Run")
        self.stop_button = StopButton("Stop")
        self.run_button.setProperty("variant", "primary")
        self.stop_button.setProperty("variant", "danger")
        self.run_button.clicked.connect(self.start_run)
        self.stop_button.clicked.connect(self.stop_run)
        for button in (self.run_button, self.stop_button):
            button.setFixedHeight(32)
            actions.addWidget(button, 1)
        bottom.addLayout(actions)

        page = QWidget()
        page.setObjectName("TabPage")
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 0, 16, 8)
        layout.setSpacing(4)
        self.compute_preview_card = page
        self.compute_view_title = self._create_section_label("Finite element mesh")
        self.compute_view_title.setFixedHeight(40)
        canvas_bar = QHBoxLayout()
        canvas_bar.addWidget(self.compute_view_title)
        self.field_bar = QWidget()
        self.field_bar.setObjectName("StageBar")
        self.field_bar.setFixedHeight(29)
        buttons = QHBoxLayout(self.field_bar)
        buttons.setContentsMargins(2, 2, 2, 2)
        buttons.setSpacing(2)
        self.field_selector = QButtonGroup(self)
        for index, name in enumerate(("Damage", "Stress")):
            button = QPushButton(name)
            button.setObjectName("Stage")
            button.setCheckable(True)
            button.setFixedSize(82, 25)
            button.setToolTip("Damage d" if index == 0 else "Effective von Mises stress (MPa)")
            buttons.addWidget(button)
            self.field_selector.addButton(button, index)
        self.field_selector.button(0).setChecked(True)
        self.field_selector.buttonClicked[int].connect(self._refresh_compute_live_previews)
        canvas_bar.addWidget(self.field_bar)
        self.live_scale_hint = self._create_control_label("Live scale")
        self.live_scale_hint.hide()
        canvas_bar.addWidget(self.live_scale_hint)
        canvas_bar.addStretch()
        self.compute_mesh = self._create_image_viewer("Finite element mesh")
        self.compute_zoom = self._zoom_tools(self.compute_mesh)
        canvas_bar.addWidget(self.compute_zoom)
        bar = QWidget()
        bar.setFixedHeight(44)
        canvas_bar.setContentsMargins(0, 0, 0, 0)
        bar.setLayout(canvas_bar)
        layout.addWidget(bar)
        layout.addWidget(self.compute_mesh, 65)
        self.compute_curve_card = QWidget()
        curve = QVBoxLayout(self.compute_curve_card)
        curve.setContentsMargins(0, 0, 0, 0)
        curve.setSpacing(2)
        self.curve_toggle_button = DisclosureButton("Live curve")
        self.curve_toggle_button.toggled.connect(self.toggle_compute_curve_card)
        curve_title = QHBoxLayout()
        curve_title.addWidget(self.curve_toggle_button)
        self.curve_peak = self._create_control_label("")
        self.curve_peak.setFont(data_font(12))
        curve_title.addWidget(self.curve_peak)
        curve.addLayout(curve_title)
        self.curve_canvas = CurveCanvas()
        self.curve_surface = self.curve_canvas
        curve.addWidget(self.curve_canvas, 1)
        layout.addWidget(self.compute_curve_card, 35)

        self.log_toggle = DisclosureButton("Run log", expanded=False)
        self.log_box = QPlainTextEdit()
        self.log_box.setObjectName("LogPanel")
        self.log_box.setReadOnly(True)
        self.log_box.setFont(log_font())
        self.log_box.setMaximumBlockCount(500)
        self.log_box.setFixedHeight(100)
        self.log_box.hide()
        self.log_toggle.toggled.connect(self._toggle_log)
        layout.addWidget(self.log_toggle)
        layout.addWidget(self.log_box)
        self.compute_curve_card.hide()
        self.field_bar.hide()
        return page

    def _zoom_tools(self, viewer):
        tools = QWidget()
        tools.setObjectName("ZoomTools")
        tools.setFixedHeight(28)
        row = QHBoxLayout(tools)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(2)
        for label, tip, handler in (
            ("−", "Zoom out", viewer.zoom_out),
            ("Fit", "Fit to window", viewer.fit_to_view),
            ("+", "Zoom in", viewer.zoom_in),
        ):
            button = QToolButton()
            button.setText(label)
            button.setObjectName("Zoom")
            button.setFixedSize(28 if len(label) == 1 else 42, 26)
            button.setToolTip(tip)
            button.setAccessibleName(tip)
            button.setFocusPolicy(Qt.StrongFocus)
            button.clicked.connect(handler)
            row.addWidget(button)
        return tools

    def _build_postprocess_tab(self):
        page = QWidget()
        page.setObjectName("TabPage")
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 0, 16, 12)
        layout.setSpacing(0)
        self.post_inspector, form, self.post_scroll, bottom = self._inspector_panel("Results")
        self.postprocess_view_combo = PopupButton()
        self.postprocess_view_combo.setAccessibleName("Result view")
        self.postprocess_view_combo.currentTextChanged.connect(self.on_postprocess_view_changed)
        self.post_study = PopupButton()
        self.post_study.setAccessibleName("Saved study")
        self.post_study.currentIndexChanged.connect(self._post_study_selected)
        self.history_combo = PopupButton()
        self.history_combo.setAccessibleName("Result file or frame")
        self.history_combo.currentIndexChanged.connect(self.on_history_changed)
        self.post_rows = {}
        for title, control in (("View", self.postprocess_view_combo), ("Study", self.post_study),
                               ("Frame", self.history_combo)):
            row = QWidget()
            stack = QVBoxLayout(row)
            stack.setContentsMargins(0, 0, 0, 0)
            stack.setSpacing(5)
            heading = QLabel(title)
            heading.setObjectName("GroupHeading")
            heading.setBuddy(control)
            stack.addWidget(heading)
            stack.addWidget(control)
            self.post_rows[control] = (row, heading)
            form.addWidget(row)
        self.post_rows[self.history_combo][0].hide()
        self.post_rows[self.post_study][0].hide()
        self.postprocess_detail_label = self._create_control_label("")
        self.vtk_label = self._create_control_label("")
        self.result_metadata = self._create_control_label("")
        self.results_notice = self._create_control_label("")
        for label in (self.postprocess_detail_label, self.result_metadata, self.vtk_label, self.results_notice):
            label.setTextInteractionFlags(Qt.TextSelectableByMouse)
            label.setWordWrap(True)
            label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
            form.addWidget(label)
        self.spatial_facts, facts = self._section(form, "Details")
        self.spatial_facts.hide()
        self.fact_values = {}
        for title in ("Size", "Nodes", "Elements", "Minimum", "Maximum"):
            line = QHBoxLayout()
            line.addWidget(self._create_control_label(title))
            value = QLabel()
            value.setFont(data_font())
            value.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            value.setTextInteractionFlags(Qt.TextSelectableByMouse)
            line.addWidget(value, 1)
            facts.addLayout(line)
            self.fact_values[title] = (line.itemAt(0).widget(), value)
        self.stress_status = self._create_control_label("")
        self.stress_status.setWordWrap(True)
        self.stress_action = QPushButton("Cancel")
        self.stress_action.clicked.connect(self._stress_action_clicked)
        self.stress_status.hide()
        self.stress_action.hide()
        form.addWidget(self.stress_status)
        form.addWidget(self.stress_action)
        self.export_results_button = QPushButton("Save Results")
        self.export_results_button.setProperty("variant", "primary")
        self.export_results_button.setFixedHeight(32)
        self.export_results_button.clicked.connect(self.export_results)
        bottom.addWidget(self.export_results_button)
        self.postprocess_label = self._create_image_viewer("Choose a result")
        self.post_zoom = self._zoom_tools(self.postprocess_label)
        self.post_title = self._create_section_label("Finite element mesh")
        self.post_title.setFixedHeight(44)
        head = QHBoxLayout()
        head.addWidget(self.post_title, 1)
        head.addWidget(self.post_zoom)
        layout.addLayout(head)

        self.postprocess_stack = QStackedWidget()
        self.postprocess_stack.setObjectName("PreviewSurface")
        self.postprocess_image_panel = self.postprocess_label
        self.postprocess_curve_canvas = CurveCanvas()
        self.postprocess_table = QTableWidget(0, 0)
        self.postprocess_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.postprocess_table.setSelectionMode(QTableWidget.NoSelection)
        self.postprocess_table.verticalHeader().setVisible(False)
        self.postprocess_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.postprocess_table.horizontalHeader().setStretchLastSection(True)
        self.postprocess_stack.addWidget(self.postprocess_image_panel)
        self.postprocess_stack.addWidget(self.postprocess_curve_canvas)
        self.postprocess_stack.addWidget(self.postprocess_table)
        layout.addWidget(self.postprocess_stack, 1)
        self.postprocess_timeline_stack = QWidget()
        timeline = QHBoxLayout(self.postprocess_timeline_stack)
        timeline.setContentsMargins(0, 8, 0, 0)
        timeline.setSpacing(12)
        self.postprocess_timeline_slider = QSlider(Qt.Horizontal)
        self.postprocess_timeline_slider.setRange(0, 0)
        self.postprocess_timeline_slider.setSingleStep(1)
        self.postprocess_timeline_slider.setAccessibleName("Result frame")
        self.postprocess_timeline_slider.setMinimumHeight(22)
        self.postprocess_timeline_slider.valueChanged.connect(self.on_postprocess_timeline_changed)
        self.postprocess_timeline_slider.sliderReleased.connect(self._flush_postprocess_refresh)
        self.postprocess_timeline_value_label = self._create_control_label("")
        self.postprocess_timeline_value_label.setFont(data_font(12))
        timeline.addWidget(self.postprocess_timeline_slider, 1)
        timeline.addWidget(self.postprocess_timeline_value_label)
        self.postprocess_timeline_stack.hide()
        layout.addWidget(self.postprocess_timeline_stack)
        return page

    def _build_toast_label(self, parent: QWidget):
        label = QLabel(parent)
        label.setObjectName("ToastLabel")
        label.setWordWrap(True)
        label.hide()
        return label

    def _create_image_viewer(self, text: str, *, surface_variant: str = "framed", fixed_fit: bool = False):
        viewer = ImagePreviewWidget(text, surface_variant=surface_variant, fixed_fit=fixed_fit, caches=self._image_caches)
        self._viewers.append(viewer)
        return viewer

    def _wrap_panel_scroll(self, content: QWidget):
        scroll = QScrollArea()
        scroll.setObjectName("PanelScrollArea")
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setWidget(content)
        return scroll

    def _create_control_label(self, text: str):
        label = QLabel(text)
        label.setObjectName("ControlLabel")
        return label

    def _create_section_label(self, text: str):
        label = QLabel(text)
        label.setObjectName("SectionLabel")
        return label

    def _apply_theme(self):
        self.setStyleSheet("""
            QWidget#AppRoot, QWidget#TabPage, QWidget#PreviewInnerFrame,
            QScrollArea#PreviewImageArea, QStackedWidget#PreviewSurface, QTabWidget::pane {
                background: white; border: none;
            }
            QWidget#HeaderCard {background: #f7f7f8; border-bottom: 1px solid #dcdce0;}
            QTabWidget, QTabBar {border: none; background: white;}
            QTreeWidget {
                background: #eeeef1; border: none; border-right: 1px solid #dcdce0; padding: 6px 2px; outline: none;
            }
            QStackedWidget#Inspector {border-left: 1px solid #dcdce0;}
            QLabel#GroupHeading {font-size: 13px; font-weight: 600;}
            QStackedWidget#Inspector, QWidget#PanelCard, QScrollArea#PanelScrollArea, QWidget#Actions {
                background: #f6f6f8; border: none;
            }
            QWidget#Actions {border-top: 1px solid #dedee3;}
            QLabel {color: #1d1d1f; background: transparent;}
            QLabel#WindowTitleLabel {font-size: 15px; font-weight: 600;}
            QLabel#SectionLabel {font-size: 14px; font-weight: 600;}
            QLabel#Unit, QLabel#MetaCard, QLabel#ControlLabel, QLabel#HintLabel, QLabel#PreviewContentLabel {
                font-size: 12px; color: #67676d;
            }
            QLabel#StatusCard {font-size: 12px; color: #55555b;}
            QLabel#ToastLabel {color: white; background: #39393e; border-radius: 8px; padding: 8px 12px;}
            QLineEdit, QComboBox, QPlainTextEdit, QTableWidget {
                color: #1d1d1f; background: white; selection-background-color: #dcebfc;
                selection-color: #1d1d1f; border: 1px solid #d2d2d7; border-radius: 5px;
            }
            QLineEdit {padding: 0 7px;}
            QComboBox {padding: 0 24px 0 8px;}
            QComboBox::drop-down {width: 0; border: none;}
            QComboBox::down-arrow {image: none; width: 0; height: 0;}
            QComboBox QAbstractItemView {
                color: #1d1d1f; background: white; selection-background-color: #0066cc; selection-color: white;
            }
            QPlainTextEdit#LogPanel {padding: 4px; background: #f8f8fa;}
            QListWidget {background: white; border: 1px solid #d2d2d7; border-radius: 6px; padding: 3px;}
            QListWidget::item {border-radius: 4px; padding: 0 8px; color: #28282b;}
            QListWidget::item:selected {background: #dcebfc; color: #0057ae;}
            QListWidget::item:hover:!selected {background: #f1f1f4;}
            QListWidget:focus {border-color: #0066cc;}
            QTableWidget {font-size: 12px;}
            QHeaderView::section {
                background: #efeff2; color: #494950; padding: 4px 2px; font-size: 12px;
                border: none; border-bottom: 1px solid #d9d9de;
            }
            QToolButton, QPushButton {
                padding: 4px 10px; color: #252528; background: white;
                border: 1px solid #cccdd2; border-radius: 6px; min-height: 18px;
            }
            QToolButton {background: transparent; border-color: transparent; padding: 4px 6px;}
            QPushButton#StudyAction {padding: 4px 5px; font-size: 12px;}
            QToolButton::menu-indicator {image: none; width: 0;}
            QToolButton#Zoom {font-size: 12px; padding: 0;}
            QWidget#ZoomTools {background: #f3f3f5; border-radius: 6px;}
            QToolButton#Zoom:hover {background: #e6e6ea;}
            QPushButton:hover, QToolButton:hover {background: #e8e8ec;}
            QPushButton:pressed, QToolButton:pressed {background: #dcdce1;}
            QPushButton[variant="primary"] {color: white; background: #0066cc; border-color: #0066cc; font-weight: 600;}
            QPushButton[variant="primary"]:hover {background: #005bb8;}
            QPushButton[variant="primary"]:pressed {background: #004d9a;}
            QPushButton[variant="danger"]:enabled {color: #b3261e;}
            QToolButton:disabled, QPushButton:disabled, QLineEdit:disabled, QComboBox:disabled {
                color: #929298; background: #ededf0; border-color: #dedee2;
            }
            QPushButton#Disclosure {
                border: 1px solid transparent; padding: 0 2px 0 20px; font-weight: 600;
                background: transparent; text-align: left; border-radius: 4px;
            }
            QPushButton#Disclosure:hover {background: #e9e9ed;}
            QWidget#StageBar {background: #e4e4e9; border-radius: 8px;}
            QPushButton#Stage {
                padding: 0 6px; border: 1px solid transparent; background: transparent;
                color: #45454b; font-weight: 500; border-radius: 6px;
            }
            QPushButton#Stage:hover {background: #eeeeef;}
            QPushButton#Stage:disabled {color: #83838b;}
            QPushButton#Stage:checked {
                color: #1d1d1f; background: white; font-weight: 600; border-color: #d4d4d9;
            }
            QPushButton#Stage:focus, QPushButton#Disclosure:focus, QToolButton:focus, QPushButton:focus,
            QLineEdit:focus, QComboBox:focus, QPlainTextEdit:focus, QTableWidget:focus {border-color: #0066cc;}
            QMenu {background: white; color: #1d1d1f; padding: 4px;}
            QMenu::item {padding: 5px 22px; border-radius: 4px;}
            QMenu::item:selected {background: #0066cc; color: white;}
            QSlider::groove:horizontal {height: 4px; background: #dedee2; border-radius: 2px;}
            QSlider::sub-page:horizontal {background: #3478d2; border-radius: 2px;}
            QSlider::handle:horizontal {width: 14px; margin: -6px 0; background: #fff;
                                       border: 1px solid #a9a9af; border-radius: 8px;}
            QSlider::handle:horizontal:focus {border-color: #0066cc;}
            QProgressBar {border: none; border-radius: 2px; background: #e2e2e6;}
            QProgressBar::chunk {border-radius: 2px; background: #0066cc;}
            QScrollBar:vertical {background: transparent; width: 9px; border: none; margin: 2px 2px 2px 0;}
            QScrollBar:horizontal {background: transparent; height: 9px; border: none; margin: 0 2px 2px 2px;}
            QScrollBar::handle {background: #bcbcc2; border-radius: 3px;}
            QScrollBar::handle:vertical {min-height: 32px;}
            QScrollBar::handle:horizontal {min-width: 32px;}
            QScrollBar::handle:hover {background: #96969c;}
            QScrollBar::add-line, QScrollBar::sub-line {width: 0; height: 0; border: none;}
            QScrollBar::add-page, QScrollBar::sub-page {background: transparent;}
        """)

    def _set_progress_value(self, value: float, animate: bool):
        target = max(0, min(100, round(value)))
        anim = self._progress_animation
        if not animate or target in (0, 100) or not self.progress_bar.isVisible() or not self._animations_enabled():
            anim.stop()
            if self.progress_bar.value() != target:
                self.progress_bar.setValue(target)
        elif anim.state() == QPropertyAnimation.Running:
            if anim.endValue() != target:
                anim.setEndValue(target)
        elif self.progress_bar.value() != target:
            anim.setStartValue(self.progress_bar.value())
            anim.setEndValue(target)
            anim.start()

    def _animations_enabled(self) -> bool:
        app = QApplication.instance()
        return bool(app is not None and app.platformName() != "offscreen" and self.isVisible())

    def _position_toast(self):
        if not hasattr(self, "toast_label"):
            return
        self.toast_label.adjustSize()
        width = min(max(self.toast_label.sizeHint().width(), 220), 360)
        self.toast_label.resize(width, self.toast_label.sizeHint().height())
        margin = 22
        x_pos = margin
        y_pos = self.centralWidget().height() - self.toast_label.height() - margin
        self.toast_label.move(x_pos, max(margin, y_pos))

    def _show_toast(self, text: str, tone: str):
        self._toast_hide_timer.stop()
        self.toast_label.setProperty("tone", tone)
        self.style().unpolish(self.toast_label)
        self.style().polish(self.toast_label)
        self.toast_label.setText(text)
        self._position_toast()
        self.toast_label.raise_()
        self.toast_label.show()

        self._toast_hide_timer.start(ANIMATION_TOAST_STAY_MS)

    def _hide_toast(self):
        self.toast_label.hide()

    def _update_case_title(self):
        case = self._current_case_def()
        self.window_title_label.setText(case.display_name)
        self.window_title_label.setToolTip(self._case_header_summary(case))

    def _set_annotations(self, *_):
        self.annotation_mode = self.annotations.checkedAction().text()
        self.details_action.setEnabled(self.annotation_mode == "Dimensions")
        for viewer in self._viewers:
            viewer.image_label.annotation_mode = self.annotation_mode
            viewer.image_label.detailed = self.details_action.isChecked()
            if viewer.isVisible():
                viewer.image_label.update()

    def _actual_size(self):
        for viewer in self._viewers:
            if viewer.isVisible():
                viewer.show_actual_size()
                break

    def _sync_view_actions(self):
        viewer = next((v for v in self._viewers if v.isVisible()), None)
        spatial = bool(viewer and viewer.image_label.drawing)
        self.annotations.setEnabled(spatial)
        self.details_action.setEnabled(spatial and self.annotation_mode == "Dimensions" and
                                       viewer.image_label.drawing.geometry is not None)
        self.actual_action.setEnabled(bool(viewer and viewer.has_image()))

    def _scan_row(self):
        state = self._current_state()
        return next((row for row in state["scan_cases"] if study_key(row) == state["study_key"]), {})

    def _study_caption(self, row, *, saved=False, case_id=None):
        state = self.case_states[case_id or self.current_case]
        key = study_key(row)
        title, ratio = study_description(row)
        alias = state["study_aliases"].get(key)
        if saved and alias:
            current = next((r for r in state["scan_cases"] if study_key(r) == key), {})
            if not same_study(current, row):
                alias = None
        return alias or (f"{title}  {ratio}" if ratio else title)

    def _saved_study_name(self, case_id, key):
        saved = self.case_states[case_id]["saved_studies"]
        if key in saved:
            title = self._study_caption(saved[key], saved=True, case_id=case_id)
            return f"Saved study {list(saved).index(key) + 1}" if title == "Saved study" else title
        return "Saved study"

    def _remember_studies(self, case_id, manifest):
        state = self.case_states[case_id]
        state["study_history"].clear()
        state["saved_studies"] = {}
        runtime = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
        state["saved_params"] = load_runtime_param_map(runtime)
        if not CASE_DEFINITIONS[case_id].scan_editor_kind:
            return
        rows = []
        if runtime and runtime.is_file():
            try:
                rows = json.loads(runtime.read_text(encoding="utf-8")).get("scan_cases", [])
            except (ValueError, OSError, AttributeError):
                pass
        if not rows:
            summary = self._summary_csv_path(case_id)
            table = read_csv_table_cached(summary) if summary else []
            if table:
                keys = [{"case_tag": "tag", "case_label": "label", "H_ratio": "h_ratio"}.get(k, k)
                        for k in table[0]]
                rows = [dict(zip(keys, row)) for row in table[1:]]
        for row in rows:
            if isinstance(row, dict) and study_key(row):
                state["saved_studies"][study_key(row)] = dict(row)
        if not state["saved_studies"]:
            # Folder identifiers alone do not determine the original numerical inputs.
            for path in (*manifest.mesh_paths, *manifest.snapshot_paths, *manifest.damage_paths, *manifest.curve_csv_paths):
                parent = Path(path).parent
                if parent != Path(manifest.native_output_dir) and parent.name not in state["saved_studies"]:
                    state["saved_studies"][parent.name] = {"label": parent.name}

    def _study_mesh_changed(self):
        state = self._current_state()
        saved = state["saved_studies"]
        if not saved or not self._current_case_def().scan_editor_kind:
            return False
        return len(saved) != len(state["scan_cases"]) or any(
            not same_study(row, saved.get(study_key(row)), STUDY_GEOMETRY) for row in state["scan_cases"]
        )

    def _inputs_changed(self):
        state = self._current_state()
        if not state["manifest"]:
            return False
        saved = state["saved_studies"]
        if saved and (len(saved) != len(state["scan_cases"]) or any(
                not same_study(row, saved.get(study_key(row))) for row in state["scan_cases"])):
            return True
        if self._current_case_def().protocol_case_name and state["saved_params"].get("split", state["split"]) != state["split"]:
            return True
        for key, value in state["saved_params"].items():
            if key not in self._active_field_keys(self.current_case):
                continue
            raw = state["params"].get(key, "")
            if key in BOOL_FIELDS:
                if str(value).lower() != raw.lower():
                    return True
                continue
            try:
                if float(value) != float(raw):
                    return True
            except (TypeError, ValueError):
                return True
        return False

    def _selected_paths(self, state, paths):
        if not state["saved_studies"]:
            return [Path(p) for p in paths]
        return [Path(p) for p in paths if Path(p).parent.name == state["study_key"]]

    def _study_mesh(self, state, suffix):
        manifest = state["manifest"]
        if not self._current_case_def().scan_editor_kind:
            return state["mesh_preview_path" if suffix == ".png" else "mesh_artifact_path"]
        if not manifest:
            return None
        if self.tabs.currentIndex() != self.post_tab_index:
            row = self._scan_row()
            if not same_study(row, state["saved_studies"].get(study_key(row)), STUDY_GEOMETRY):
                return None
        return next((p for p in self._selected_paths(state, manifest.mesh_paths)
                     if p.suffix == suffix and p.is_file()), None)

    def _sync_compute_canvas(self):
        if self.tabs.currentIndex() != self.compute_tab_index:
            return
        state = self._current_state()
        has_curve = bool(state["curve_x"] and state["curve_y"]) and not self._inputs_changed()
        self.compute_curve_card.setVisible(has_curve)
        self.curve_surface.setVisible(not self._compute_curve_collapsed)
        self.compute_curve_card.setMaximumHeight(28 if self._compute_curve_collapsed else 16777215)
        self.curve_toggle_button.setText("Live curve" if self.active_run_mode == "compute" else "Response curve")

    def toggle_compute_curve_card(self, expanded=None):
        if expanded is None:
            self.curve_toggle_button.toggle()
            return
        self._compute_curve_collapsed = not expanded
        if expanded and "curve" in self._dirty_views:
            self._flush_live_curve_refresh()
        else:
            self._sync_compute_canvas()

    def _sync_transient_cache_button(self):
        enabled = bool(self.keep_transient_results)
        self.keep_cache_action.blockSignals(True)
        self.keep_cache_action.setChecked(enabled)
        self.keep_cache_action.blockSignals(False)
        hint = ("Open the latest saved run for each benchmark on startup." if enabled
                else "Start with default inputs. Saved files stay on disk.")
        self.keep_cache_action.setToolTip(hint)
        self.more_menu.setToolTipsVisible(True)
        self.more_button.setToolTip("Settings\n" + hint)

    def on_keep_cache_toggled(self, checked: bool):
        self.keep_transient_results = bool(checked)
        write_transient_cache_preference(self.keep_transient_results)
        self._sync_transient_cache_button()
        self._show_toast(
            "Previous results will reopen automatically" if self.keep_transient_results else "Automatic restore off. Files stay on disk.",
            "success" if self.keep_transient_results else "warning",
        )

    def _load_manifest_file(self, manifest_path: Path | None):
        if manifest_path is None or not manifest_path.exists():
            return None
        try:
            payload = json.loads(manifest_path.read_text(encoding="utf-8"))
            if payload.get("run_dir") == ".":
                return open_bundle(manifest_path)
            manifest = RunManifest.from_dict(payload)
        except (OSError, ValueError, TypeError, KeyError, AttributeError, RuntimeError):
            return None
        if "run_profile" not in payload:
            runtime_params_path = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
            inferred_profile = self._load_run_profile_from_runtime_params(runtime_params_path, fallback=None)
            manifest.run_profile = inferred_profile or CASE_DEFINITIONS.get(manifest.case_id, CASE_DEFINITIONS[self.current_case]).default_run_profile
        return manifest

    def _load_run_profile_from_runtime_params(self, runtime_params_path: Path | None, fallback: str | None = "full"):
        if runtime_params_path is None or not runtime_params_path.exists():
            return fallback
        try:
            payload = json.loads(runtime_params_path.read_text(encoding="utf-8"))
        except Exception:
            return fallback
        if "run_profile" not in payload:
            return fallback
        return normalize_run_profile(payload.get("run_profile"), fallback="full")

    def _load_saved_manifest_for_case(self, case):
        if not self.keep_transient_results:
            return None, None
        latest_path = latest_manifest_path(case.case_id)
        manifest = self._load_manifest_file(latest_path)
        if manifest is not None:
            return latest_path, manifest

        archived_path = latest_archived_manifest_path(case.case_id)
        manifest = self._load_manifest_file(archived_path)
        if manifest is not None:
            return archived_path, manifest

        return None, None

    def _ensure_manifest_loaded(self, case_id: str):
        state = self.case_states[case_id]
        if state.get("manifest_checked"):
            return
        case = CASE_DEFINITIONS[case_id]
        manifest_path, manifest = self._load_saved_manifest_for_case(case)
        if manifest is not None and manifest.case_id == case_id and manifest_path is not None:
            self._restore_run(case, manifest_path, manifest)
        else:
            state["manifest_checked"] = True

    def _restore_run(self, case, manifest_path, manifest):
        case_id = case.case_id
        state = self.case_states[case_id]
        self._apply_manifest_to_state(case_id, manifest_path, manifest)
        runtime = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
        saved = load_runtime_param_map(runtime)
        if saved:
            for key in state["params"].keys() & saved.keys():
                state["params"][key] = self._format_value(saved[key])
            if case.protocol_case_name:
                state["split"] = saved.get("split", "spectral")
            elif case.scan_editor_kind and state["saved_studies"]:
                rows = state["saved_studies"].values()
                if all(all(col.key in row for col in self._scan_columns_for_case(case_id)) for row in rows):
                    state["scan_cases"] = [{k: self._format_value(v) for k, v in row.items()} for row in rows]
        elif case.protocol_case_name:
            state["mesh_ready"] = False
            state["mesh_status"] = "Saved inputs unavailable. Regenerate this mesh before computing."

    def _open_results(self):
        if self.worker or self._save_worker or self.visual_export_workers:
            self._show_toast("Wait for the current task to finish.", "warning")
            return
        name, _ = QFileDialog.getOpenFileName(self, "Open Results", str(RUNS_DIR), "Run manifest (manifest.json)")
        if not name:
            return
        path = Path(name)
        try:
            manifest = open_bundle(path)
            case = CASE_DEFINITIONS.get(manifest.case_id)
            if not case or case.category_id != manifest.category_id:
                raise ValueError("Unknown benchmark in the selected run.")
            previous = self.case_states[case.case_id]
            self.case_states[case.case_id] = self._new_case_state(case.case_id)
            try:
                self._restore_run(case, path, manifest)
            except Exception:
                self.case_states[case.case_id] = previous
                raise
        except (OSError, ValueError, TypeError, KeyError, AttributeError, RuntimeError) as exc:
            QMessageBox.warning(self, "Cannot open results", str(exc))
            return

        self.current_case = case.case_id
        self.current_category = case.category_id
        state = self._current_state()
        state["imported"] = True
        state["mesh_ready"] = False
        state["mesh_status"] = "Imported results. Generate a mesh before computing."
        self._log_reset = True
        self._apply_case_params_to_inputs(case.case_id)
        self._apply_case_state_to_ui()
        self._set_idle_state()
        view = ("Damage" if manifest.damage_paths or manifest.snapshot_paths else
                "Comparison Curve" if case.comparison_curve_columns and manifest.curve_csv_paths else
                "Curve" if manifest.curve_csv_paths else "Mesh" if manifest.mesh_paths else
                "Visual Export" if manifest.exported_visual_paths else "Von Mises")
        index = self.postprocess_view_combo.findData(view)
        if index >= 0:
            self.postprocess_view_combo.setCurrentIndex(index)
        self.tabs.setCurrentIndex(self.post_tab_index)

    def _make_manifest(
        self,
        case,
        native_output_dir: Path,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
        mesh_paths=(),
        snapshot_paths=(),
        vtk_paths=(),
        curve_csv_paths=(),
        damage_paths=(),
        displacement_paths=(),
        von_mises_paths=(),
    ):
        mesh_paths = dedupe_existing_paths(mesh_paths)
        snapshot_paths = dedupe_existing_paths(snapshot_paths)
        vtk_paths = dedupe_existing_paths(vtk_paths)
        curve_csv_paths = dedupe_existing_paths(curve_csv_paths)
        damage_paths = dedupe_existing_paths(damage_paths)
        displacement_paths = dedupe_existing_paths(displacement_paths)
        von_mises_paths = dedupe_existing_paths(von_mises_paths)
        if not any([mesh_paths, snapshot_paths, vtk_paths, curve_csv_paths, damage_paths, displacement_paths, von_mises_paths]):
            return None

        source_script = (
            str((GUI_DIR / "gui_solver.jl").resolve())
            if case.backend_mode == "protocol_julia"
            else str(case.script_abspath.resolve()) if case.script_abspath else ""
        )
        return RunManifest(
            category_id=case.category_id,
            case_id=case.case_id,
            run_id=run_id or make_run_id(case.case_id),
            status="completed",
            backend_mode=case.backend_mode,
            curve_kind=case.curve_kind,
            run_profile=normalize_run_profile(run_profile, fallback="full"),
            source_script=source_script,
            run_dir=str(run_dir_path.resolve()) if run_dir_path is not None else "",
            runtime_params_path=str(runtime_params_path.resolve()) if runtime_params_path is not None else "",
            native_output_dir=str(native_output_dir.resolve()),
            mesh_paths=mesh_paths,
            snapshot_paths=snapshot_paths,
            vtk_paths=vtk_paths,
            curve_csv_paths=curve_csv_paths,
            damage_paths=damage_paths,
            displacement_paths=displacement_paths,
            von_mises_paths=von_mises_paths,
        )

    def _build_manifest_from_disk(
        self,
        case,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = run_dir_path / "native" if run_dir_path is not None else None
        resolved_run_profile = run_profile or self._load_run_profile_from_runtime_params(runtime_params_path)
        if case.result_profile.startswith("protocol_"):
            manifest = self._build_protocol_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "elastic_fatigue_tpb":
            manifest = self._build_tpb_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "elastic_fatigue_offset_scan":
            manifest = self._build_offset_scan_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "plastic_fracture_flat_grooved_scan":
            manifest = self._build_fang_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "plastic_fracture_double_notched_scan":
            manifest = self._build_double_notched_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "plastic_fatigue_sent":
            manifest = self._build_plastic_fatigue_sent_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        elif case.result_profile == "plastic_fatigue_ct":
            manifest = self._build_plastic_fatigue_ct_manifest(
                case,
                native_output_dir=native_output_dir,
                run_profile=resolved_run_profile,
                run_id=run_id,
                run_dir_path=run_dir_path,
                runtime_params_path=runtime_params_path,
            )
        else:
            manifest = None
        if manifest is None:
            return None
        return manifest

    def _build_protocol_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        case_name = case.protocol_case_name
        native_output_dir = native_output_dir or RESULTS_DIR
        if not native_output_dir.exists():
            return None

        mesh_msh = native_output_dir / mesh_file_name(case_name)
        mesh_png = native_output_dir / mesh_png_name(case_name)
        curve_candidates = [native_output_dir / curve_csv_name(case_name)]
        damage_candidates = [native_output_dir / damage_final_name(case_name)]
        displacement_candidates = [native_output_dir / displacement_final_name(case_name)]
        von_mises_candidates = [native_output_dir / von_mises_final_name(case_name)]
        legacy_mode = run_dir_path is None
        if legacy_mode and case_name == "SENT":
            curve_candidates.append(native_output_dir / "F_u_curve.csv")
            damage_candidates.append(native_output_dir / "d_final.png")
            displacement_candidates.append(native_output_dir / "u_mag_final.png")
        curve_csv = first_existing(*curve_candidates)
        damage_final = first_existing(*damage_candidates)
        displacement_final = first_existing(*displacement_candidates)
        von_mises_final = first_existing(*von_mises_candidates)

        snapshot_paths = [path for path in native_output_dir.glob(f"snap_{case_name}_*.png") if path.is_file()]
        displacement_paths = [path for path in native_output_dir.glob(f"u_mag_{case_name}_*.png") if path.is_file()]
        von_mises_paths = [path for path in native_output_dir.glob(f"von_mises_{case_name}_*.png") if path.is_file()]
        vtk_paths = [path for path in native_output_dir.glob(f"{result_prefix(case_name)}*.vtu") if path.is_file()]
        if legacy_mode and case_name == "SENT":
            snapshot_paths.extend(
                path
                for path in native_output_dir.glob("snap_*.png")
                if path.is_file() and len(path.name) > 5 and path.name[5].isdigit()
            )
            displacement_paths.extend(path for path in native_output_dir.glob("u_mag_*.png") if path.is_file() and "final" not in path.name)
            legacy_final_vtk = native_output_dir / "result_final.vtu"
            if legacy_final_vtk.exists():
                vtk_paths.append(legacy_final_vtk)
        if displacement_final is not None:
            displacement_paths.append(displacement_final)
        if von_mises_final is not None:
            von_mises_paths.append(von_mises_final)

        return self._make_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=[mesh_msh, mesh_png],
            snapshot_paths=snapshot_paths,
            vtk_paths=vtk_paths,
            curve_csv_paths=[curve_csv] if curve_csv else [],
            damage_paths=[damage_final] if damage_final else [],
            displacement_paths=displacement_paths,
            von_mises_paths=von_mises_paths,
        )

    def _build_batch_manifest(
        self,
        case,
        native_output_dir: Path,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
        mesh_paths=(),
        snapshot_paths=(),
        vtk_paths=(),
        curve_csv_paths=(),
        damage_paths=(),
        displacement_paths=(),
        von_mises_paths=(),
    ):
        return self._make_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=mesh_paths,
            snapshot_paths=snapshot_paths,
            vtk_paths=vtk_paths,
            curve_csv_paths=curve_csv_paths,
            damage_paths=damage_paths,
            displacement_paths=displacement_paths,
            von_mises_paths=von_mises_paths,
        )

    def _collect_files(self, base_dir: Path, patterns, recursive: bool = True):
        files = []
        for pattern in patterns:
            iterator = base_dir.rglob(pattern) if recursive else base_dir.glob(pattern)
            files.extend(path for path in iterator if path.is_file())
        return files

    def _build_tpb_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None

        case_dir = native_output_dir / "AT1"
        mesh_paths = self._collect_files(native_output_dir, ("BeamWithNotchSymThreePtBending.msh", "mesh.png"), recursive=False)
        vtk_paths = self._collect_files(case_dir, ("cycle_*.vtu",), recursive=False) if case_dir.exists() else []
        curve_csv_paths = self._collect_files(case_dir, ("history.csv",), recursive=False) if case_dir.exists() else []
        damage_paths = self._collect_files(case_dir, ("damage_final.png",), recursive=False) if case_dir.exists() else []
        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=mesh_paths,
            vtk_paths=vtk_paths,
            curve_csv_paths=curve_csv_paths,
            damage_paths=damage_paths,
        )

    def _build_fang_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None

        scan_summary = native_output_dir / "scan_summary.csv"

        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=self._collect_files(native_output_dir, ("*.msh", "geometry_mesh.png")),
            snapshot_paths=self._collect_files(native_output_dir, ("damage_*.png",)),
            vtk_paths=self._collect_files(native_output_dir, ("result_*.vtu",)),
            curve_csv_paths=([scan_summary] if scan_summary.exists() else []) + self._collect_files(native_output_dir, ("force_displacement_*.csv",)),
        )

    def _build_offset_scan_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None
        scan_summary = native_output_dir / "scan_summary.csv"
        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=self._collect_files(native_output_dir, ("mesh_offset_double_notch.msh", "mesh.png")),
            vtk_paths=self._collect_files(native_output_dir, ("result_*.vtu",)),
            damage_paths=self._collect_files(native_output_dir, ("damage_final.png",)),
            curve_csv_paths=([scan_summary] if scan_summary.exists() else []) + self._collect_files(native_output_dir, ("history.csv",)),
        )

    def _build_double_notched_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None
        scan_summary = native_output_dir / "scan_summary.csv"
        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=self._collect_files(native_output_dir, ("mesh_double_notched.msh", "mesh_double_notched.png")),
            snapshot_paths=self._collect_files(native_output_dir, ("damage_*.png",)),
            vtk_paths=self._collect_files(native_output_dir, ("result_*.vtu",)),
            curve_csv_paths=([scan_summary] if scan_summary.exists() else []) + self._collect_files(native_output_dir, ("force_displacement.csv",)),
        )

    def _build_plastic_fatigue_sent_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None
        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=self._collect_files(native_output_dir, ("mesh.msh", "mesh.png"), recursive=False),
            snapshot_paths=self._collect_files(native_output_dir, ("damage_N*.png",), recursive=False),
            vtk_paths=self._collect_files(native_output_dir, ("result_*.vtu",), recursive=False),
            curve_csv_paths=self._collect_files(native_output_dir, ("cycle_summary.csv",), recursive=False),
        )

    def _build_plastic_fatigue_ct_manifest(
        self,
        case,
        native_output_dir: Path | None = None,
        *,
        run_profile: str | None = None,
        run_id: str | None = None,
        run_dir_path: Path | None = None,
        runtime_params_path: Path | None = None,
    ):
        native_output_dir = native_output_dir or case.native_output_abspath
        if native_output_dir is None or not native_output_dir.exists():
            return None
        return self._build_batch_manifest(
            case,
            native_output_dir,
            run_profile=run_profile,
            run_id=run_id,
            run_dir_path=run_dir_path,
            runtime_params_path=runtime_params_path,
            mesh_paths=self._collect_files(native_output_dir, ("CT_mesh.msh", "mesh_CT.png"), recursive=False),
            vtk_paths=self._collect_files(native_output_dir, ("result*.vtu",), recursive=False),
            curve_csv_paths=self._collect_files(native_output_dir, ("cycle_summary.csv",), recursive=False),
            damage_paths=self._collect_files(native_output_dir, ("damage_final.png",), recursive=False),
        )

    def _can_export_visuals(self, case, manifest: RunManifest):
        if not case.visual_exporter or not manifest.native_output_dir:
            return False
        return any([manifest.snapshot_paths, manifest.curve_csv_paths, manifest.damage_paths, manifest.vtk_paths])

    def _append_manifest_note(self, manifest: RunManifest, note: str):
        if note and note not in manifest.notes:
            manifest.notes.append(note)

    def _start_visual_export_worker(self, case, manifest: RunManifest, manifest_path: Path):
        if not self._can_export_visuals(case, manifest):
            return

        native_output_dir = Path(manifest.native_output_dir)
        if not native_output_dir.exists():
            self._append_manifest_note(manifest, f"Visual export skipped: missing output dir {native_output_dir}")
            write_manifest(manifest_path, manifest)
            if self.case_states[case.case_id].get("run_id") == manifest.run_id:
                write_manifest(latest_manifest_path(case.case_id), manifest)
            return

        worker_key = (case.case_id, manifest.run_id)
        existing_worker = self.visual_export_workers.get(worker_key)
        if existing_worker is not None:
            return

        runtime_params_path = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
        worker = VisualExportWorker(
            case.case_id,
            manifest.run_id,
            manifest_path,
            case.visual_exporter,
            native_output_dir,
            VISUAL_EXPORT_DIR / case.case_id / manifest.run_id,
            runtime_params_path,
        )
        worker.finished_state.connect(self.on_visual_export_finished)
        self.visual_export_workers[worker_key] = worker
        self._start_next_render()

    def _update_save_button(self):
        key = (self.current_case, self._current_state()["run_id"])
        preparing = key in self.visual_export_workers or self._stress_job is not None
        busy = self._save_worker is not None
        self.export_results_button.setEnabled(not busy and not preparing and bool(self._current_state()["manifest"]))
        self.export_results_button.setText("Saving…" if busy else "Preparing…" if preparing else "Save Results")
        self.export_results_button.setToolTip("Waiting for rendered figures" if preparing else "Copy results to a folder")

    def _start_next_render(self):
        # One Agg/pyplot job at a time. Never copy a run while its figures are being published.
        self._update_save_button()
        if self._render_worker or self._save_worker:
            return
        worker = self._stress_job or next(iter(self.visual_export_workers.values()), None)
        if worker:
            self._render_worker = worker
            worker.finished.connect(self._render_finished)
            worker.start()
        elif self._closing:
            self._finish_close()

    def _render_finished(self):
        worker, self._render_worker = self._render_worker, None
        if worker is self._stress_job:
            self._stress_finished(worker)
        worker.deleteLater()
        self._start_next_render()

    def on_visual_export_finished(
        self,
        case_id: str,
        run_id: str,
        manifest_path_raw: str,
        exported_paths: object,
        error_message: str,
    ):
        worker_key = (case_id, run_id)
        self.visual_export_workers.pop(worker_key, None)
        manifest_path = Path(manifest_path_raw)
        manifest = self._load_manifest_file(manifest_path)
        if manifest is None:
            return

        manifest.exported_visual_paths = {str(key): str(value) for key, value in dict(exported_paths or {}).items()}
        if error_message:
            self._append_manifest_note(manifest, f"Visual export failed: {error_message}")
        write_manifest(manifest_path, manifest)

        state = self.case_states[case_id]
        current_manifest = state.get("manifest")
        if current_manifest is not None and current_manifest.run_id == run_id:
            current_manifest.exported_visual_paths = dict(manifest.exported_visual_paths)
            if error_message:
                self._append_manifest_note(current_manifest, f"Visual export failed: {error_message}")
            state["visual_export_paths"] = dict(current_manifest.exported_visual_paths)
            state["history_index"].pop("Visual Export", None)
            visual_history = list(state["visual_export_paths"].values())
            state["history_selection"]["Visual Export"] = visual_history[-1] if visual_history else None
            write_manifest(latest_manifest_path(case_id), current_manifest)
            if self.current_case == case_id and self._current_postprocess_view() == "Visual Export":
                self.refresh_postprocess_view(prefer_latest=True)

    def _apply_manifest_to_state(self, case_id: str, manifest_path: Path, manifest: RunManifest):
        state = self.case_states[case_id]
        case = CASE_DEFINITIONS[case_id]
        state["history_index"].clear()
        state["field_ranges"].clear()
        state["stress_sources"].clear()
        state["imported"] = False
        state["manifest_path"] = manifest_path
        state["manifest"] = manifest
        state["manifest_checked"] = True
        state["run_profile"] = normalize_run_profile(manifest.run_profile, fallback="full")
        state["run_id"] = manifest.run_id
        state["run_dir"] = manifest.run_dir or None
        state["runtime_params_path"] = manifest.runtime_params_path or None
        self._remember_studies(case_id, manifest)
        state["frame_sources"] = {}
        # Only exact protocol step matches can replace a raster preview with physical coordinates.
        if case.protocol_case_name:
            for raw in manifest.vtk_paths:
                source = Path(raw)
                match = re.fullmatch(r"result_" + case.protocol_case_name + r"_(?:.*?step(\d+)|final)", source.stem)
                if match:
                    key = int(match[1]) if match[1] else "final"
                    state["frame_sources"][key] = source if key not in state["frame_sources"] else None
        else:
            # A tag is unique only inside its own study directory.
            for source in map(Path, manifest.vtk_paths):
                if source.stem.startswith("result_"):
                    tag = source.stem.removeprefix("result_")
                    state["frame_sources"][source.with_name(f"damage_{tag}.png")] = source
                elif case_id == "tpb_fatigue":
                    cycle = re.fullmatch(r"cycle_(\d+)", source.stem)
                    if cycle and str(int(cycle[1])) == str(state["saved_params"].get("N_CYCLES")):
                        state["frame_sources"][source.with_name("damage_final.png")] = source
        state["mesh_ready"] = any(Path(p).is_file() and p.endswith(".msh") for p in manifest.mesh_paths) or not case.mesh_stage_enabled
        state["mesh_artifact_path"] = self._first_file(manifest.mesh_paths, suffix=".msh")
        state["mesh_preview_path"] = self._first_file(manifest.mesh_paths, suffix=".png")
        state["latest_damage_path"] = self._last_file(manifest.damage_paths or manifest.snapshot_paths, suffix=".png")
        state["latest_displacement_path"] = self._last_file(manifest.displacement_paths, suffix=".png")
        state["latest_von_mises_path"] = self._last_file(manifest.von_mises_paths, suffix=".png")
        state["latest_vtk_path"] = str(self._last_file(manifest.vtk_paths, suffix=".vtu") or "")
        state["visual_export_paths"] = dict(manifest.exported_visual_paths)
        state["compute_completed"] = bool(
            manifest.snapshot_paths or manifest.curve_csv_paths or manifest.vtk_paths or manifest.exported_visual_paths
        )
        if case.mesh_stage_enabled:
            state["mesh_status"] = "Mesh ready" if state["mesh_ready"] else "Ready to generate"
        else:
            state["mesh_status"] = "Mesh generated inside benchmark run." if state["compute_completed"] else self._default_mesh_status(case)
        state["compute_status"] = "Results loaded" if state["compute_completed"] else self._default_compute_status(case)
        state["curve_x"], state["curve_y"] = self._load_curve_history(manifest, case)
        state["history_selection"]["Mesh"] = str(state["mesh_preview_path"]) if state["mesh_preview_path"] else None
        state["history_selection"]["Damage"] = str(state["latest_damage_path"]) if state["latest_damage_path"] else None
        state["history_selection"]["Displacement"] = (
            str(state["latest_displacement_path"]) if state["latest_displacement_path"] else None
        )
        state["history_selection"]["Von Mises"] = (
            str(state["latest_von_mises_path"]) if state["latest_von_mises_path"] else None
        )
        summary_csv = self._summary_csv_path(case_id)
        state["history_selection"]["Summary Table"] = str(summary_csv) if summary_csv else None
        state["history_selection"]["Comparison Curve"] = None
        visual_history = list(manifest.exported_visual_paths.values())
        state["history_selection"]["Visual Export"] = visual_history[-1] if visual_history else None

    def _available_postprocess_views(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        state = self.case_states[case_id]
        manifest = state["manifest"]
        views = ["Mesh", "Damage"]
        has_displacement = bool(state["latest_displacement_path"]) or bool(manifest and manifest.displacement_paths)
        if case.protocol_case_name or has_displacement or (manifest and manifest.vtk_paths):
            views.append("Displacement")
        has_von_mises = bool(state["latest_von_mises_path"]) or bool(manifest and manifest.von_mises_paths)
        if has_von_mises or (manifest and manifest.vtk_paths):
            views.append("Von Mises")
        if len(case.curve_columns) == 2:
            views.append("Curve")
        if case.scan_editor_kind:
            views.append("Summary Table")
        if len(case.comparison_curve_columns) == 2:
            views.append("Comparison Curve")
        if case.visual_exporter:
            views.append("Visual Export")
        return [view_name for view_name in POSTPROCESS_VIEWS if view_name in views]

    def _sync_postprocess_view_combo(self, case_id: str):
        available_views = self._available_postprocess_views(case_id)
        current_view = self._current_postprocess_view()
        if current_view not in available_views:
            current_view = available_views[0] if available_views else ""

        self._syncing_postprocess_view = True
        self.postprocess_view_combo.clear()
        for view_name in available_views:
            self.postprocess_view_combo.addItem(postprocess_view_display_name(CASE_DEFINITIONS[case_id], view_name), view_name)
        if current_view:
            index = self.postprocess_view_combo.findData(current_view)
            if index >= 0:
                self.postprocess_view_combo.setCurrentIndex(index)
        self._syncing_postprocess_view = False

    def _first_file(self, paths, suffix=""):
        for raw_path in paths:
            path = Path(raw_path)
            if path.exists() and (not suffix or path.suffix == suffix):
                return path
        return None

    def _last_file(self, paths, suffix=""):
        for raw_path in reversed(list(paths)):
            path = Path(raw_path)
            if path.exists() and (not suffix or path.suffix == suffix):
                return path
        return None

    def _csv_xy_cache_key(self, csv_path: Path, x_column: str, y_column: str):
        stat = csv_path.stat()
        return (str(csv_path.resolve()), stat.st_mtime_ns, stat.st_size, x_column, y_column)

    def _cached_xy_columns(self, csv_path: Path, x_column: str, y_column: str) -> tuple[list[float], list[float]]:
        cache_key = self._csv_xy_cache_key(csv_path, x_column, y_column)
        cached = self._csv_xy_cache.get(cache_key)
        if cached is not None:
            return cached

        x_values: list[float] = []
        y_values: list[float] = []
        rows = read_csv_table_cached(csv_path)
        if not rows:
            result = (x_values, y_values)
            self._csv_xy_cache[cache_key] = result
            return result

        header = rows[0]
        try:
            x_index = header.index(x_column)
            y_index = header.index(y_column)
        except ValueError:
            result = (x_values, y_values)
            self._csv_xy_cache[cache_key] = result
            return result

        for row in rows[1:]:
            if x_index >= len(row) or y_index >= len(row):
                continue
            try:
                x, y = float(row[x_index]), float(row[y_index])
                x_values.append(x)
                y_values.append(y)
            except (TypeError, ValueError):
                continue
        result = (x_values, y_values)
        self._csv_xy_cache[cache_key] = result
        if len(self._csv_xy_cache) > 64:
            self._csv_xy_cache.pop(next(iter(self._csv_xy_cache)))
        return result

    def _load_curve_csv(self, csv_path: Path, case) -> tuple[list[float], list[float]]:
        if len(case.curve_columns) != 2 or not csv_path.exists():
            return [], []

        x_column, y_column = case.curve_columns
        return self._cached_xy_columns(csv_path, x_column, y_column)

    def _load_curve_history(self, manifest: RunManifest, case) -> tuple[list[float], list[float]]:
        if not manifest.curve_csv_paths:
            return [], []
        return self._load_curve_csv(Path(manifest.curve_csv_paths[0]), case)

    def _summary_csv_path(self, case_id: str) -> Path | None:
        manifest = self.case_states[case_id]["manifest"]
        if manifest is None:
            return None
        for raw_path in manifest.curve_csv_paths:
            path = Path(raw_path)
            if path.exists() and path.name == "scan_summary.csv":
                return path
        return None

    def _comparison_curve_paths(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        manifest = self.case_states[case_id]["manifest"]
        if manifest is None or len(case.comparison_curve_columns) != 2:
            return []
        result = []
        for raw_path in manifest.curve_csv_paths:
            path = Path(raw_path)
            if not path.exists() or path.name == "scan_summary.csv":
                continue
            result.append(path)
        return result

    def _series_label_for_path(self, case_id: str, path: Path) -> str:
        return self._saved_study_name(case_id, path.parent.name)

    def _load_xy_from_csv(self, csv_path: Path, x_column: str, y_column: str) -> tuple[list[float], list[float]]:
        if not csv_path.exists():
            return [], []
        return self._cached_xy_columns(csv_path, x_column, y_column)

    def _comparison_curve_series(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        if len(case.comparison_curve_columns) != 2:
            return []
        x_column, y_column = case.comparison_curve_columns
        series = []
        order = {key: index for index, key in enumerate(self.case_states[case_id]["saved_studies"])}
        for path in self._comparison_curve_paths(case_id):
            x_values, y_values = self._load_xy_from_csv(path, x_column, y_column)
            if not x_values or not y_values:
                continue
            series.append(
                {
                    "x": x_values,
                    "y": y_values,
                    "label": self._series_label_for_path(case_id, path),
                    "style_index": order.get(path.parent.name, len(series)),
                }
            )
        return sorted(series, key=lambda item: item["style_index"])

    def _populate_summary_table(self, csv_path: Path | None):
        self.postprocess_table.clear()
        if csv_path is None or not csv_path.exists():
            self.postprocess_table.setRowCount(0)
            self.postprocess_table.setColumnCount(0)
            return
        rows = read_csv_table_cached(csv_path)
        if not rows:
            self.postprocess_table.setRowCount(0)
            self.postprocess_table.setColumnCount(0)
            return
        headers = rows[0]
        body = rows[1:]
        self.postprocess_table.setColumnCount(len(headers))
        self.postprocess_table.setRowCount(len(body))
        names = {
            "case_tag": "Study", "case_label": "Study", "label": "Study", "H_ratio": "H/E",
            "H_hard_MPa": "Hardening (MPa)", "runtime_s": "Time (s)", "n_steps": "Steps",
            "u_final_mm": "Final displacement (mm)", "f_peak_kN": "Peak force (kN)",
            "d_final": "Final damage", "epspeq_final": "Final plastic strain",
            "cycle_coalescence": "Coalescence cycle", "cycle_stagnation": "Stagnation cycle",
        }
        for key, (label, unit, _) in STUDY_FIELDS.items():
            names[key] = label + (f" ({unit})" if unit else "")
        self.postprocess_table.setHorizontalHeaderLabels([names.get(h, h.replace("_", " ").capitalize()) for h in headers])
        for row_index, row in enumerate(body):
            for column_index, (key, value) in enumerate(zip(headers, row)):
                text = self._saved_study_name(self.current_case, value) if key in ("case_tag", "case_label", "label") else value
                item = QTableWidgetItem(text)
                item.setToolTip(f"{key}: {value}")
                if key not in ("case_tag", "case_label", "label"):
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                    item.setFont(data_font(12))
                self.postprocess_table.setItem(row_index, column_index, item)

    def _active_field_keys(self, case_id: str):
        return CASE_DEFINITIONS[case_id].editable_field_keys

    def _field_is_applicable(self, field_key: str, case_id: str) -> bool:
        return field_key in CASE_DEFINITIONS[case_id].editable_field_keys

    def _sync_visible_fields(self):
        case = self._current_case_def()
        visible = set(case.editable_field_keys)
        for key, (row, unit) in self.field_bindings.items():
            row.setVisible(key in visible)
            if key == "Gc":
                text = "kN/mm" if case.category_id == "elastic_fatigue" else "N/mm"
                unit.setText(text)
                row.setToolTip(f"Critical energy release rate G_c ({text})\nGc")
        for section, keys in self.section_bindings:
            section.setVisible(bool(visible.intersection(keys)))
        self.scan_editor_box.setVisible(bool(case.scan_editor_kind))

    def _sync_run_profile_ui(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        state = self.case_states[case_id]
        self._syncing_run_profile = True
        index = self.run_profile_combo.findData(normalize_run_profile(state["run_profile"], fallback=case.default_run_profile))
        if index < 0:
            index = self.run_profile_combo.findData(case.default_run_profile)
        if index >= 0:
            self.run_profile_combo.setCurrentIndex(index)
        self.split_row.setVisible(bool(case.protocol_case_name))
        self.split_combo.setCurrentIndex(self.split_combo.findData(state["split"]))
        self._syncing_run_profile = False

    def _sync_scan_editor(self, case_id: str):
        state = self.case_states[case_id]
        rows = state["scan_cases"]
        self._syncing_study = True
        self.study_list.clear()
        selected = next((i for i, row in enumerate(rows) if study_key(row) == state["study_key"]), 0)
        for i, row in enumerate(rows):
            item = QListWidgetItem(self.study_list)
            item.setSizeHint(QSize(0, 28))
            self._set_study_item(item, row)
        self.study_list.setFixedHeight(8 + 28 * max(1, min(4, len(rows))))
        self.study_list.setCurrentRow(selected if rows else -1)
        state["study_key"] = study_key(rows[selected]) if rows else ""
        self._syncing_study = False
        self._sync_study_details()

    def _set_study_item(self, item, row):
        title, ratio = study_description(row)
        title = self._current_state()["study_aliases"].get(study_key(row), title)
        metrics = self.study_list.fontMetrics()
        width = max(120, self.inspector.width() - 86 - metrics.horizontalAdvance(ratio))
        item.setText(metrics.elidedText(title, Qt.ElideRight, width))
        item.setData(Qt.UserRole, study_key(row))
        item.setData(Qt.UserRole + 1, ratio)
        title = row.get("title")
        item.setToolTip("\n".join(filter(None, (self._study_caption(row), title, "Double-click to rename"))))

    def _sync_study_details(self):
        row = self._scan_row()
        for key, (line, edit) in self.study_fields.items():
            line.setVisible(key in row)
            if key in row:
                edit.setText(str(row[key]))
                self._format_ratio(key)
        self._show_study_description(row)
        self._update_scan_editor_enabled_state()

    def _format_ratio(self, key):
        if key not in ("h_ratio", "left_scale"):
            return
        edit = self.study_fields[key][1]
        try:
            edit.setText(precise_number(edit.text(), 2))
        except ValueError:
            pass

    def _show_study_description(self, row):
        custom = study_key(row) in self._current_state()["study_aliases"]
        self.study_description.setText("  ".join(study_description(row)).strip() if custom else "")
        self.study_description.setVisible(custom)

    def _rename_study(self, *_):
        state = self._current_state()
        row = self._scan_row()
        if not row or self.active_run_mode:
            return
        key = study_key(row)
        text, ok = QInputDialog.getText(self, "Rename study", "Display name (blank for automatic)",
                                        text=state["study_aliases"].get(key, ""))
        if not ok:
            return
        if text.strip():
            state["study_aliases"][key] = text.strip()
        else:
            state["study_aliases"].pop(key, None)
        self._set_study_item(self.study_list.currentItem(), row)
        self._show_study_description(row)
        state["history_index"].clear()
        self._dirty_views.add("post")

    def _edit_study(self, key, value):
        row = self._scan_row()
        if key not in row:
            return
        row[key] = value.strip()
        self._set_study_item(self.study_list.currentItem(), row)
        self._show_study_description(row)
        self._study_changed()

    def _study_selected(self, index):
        if self._syncing_study or index < 0:
            return
        self._select_study(self.study_list.item(index).data(Qt.UserRole))

    def _select_study(self, key):
        state = self._current_state()
        if key == state["study_key"]:
            return
        selection = state["history_selection"]
        for view in ("Mesh", "Damage", "Von Mises", "Displacement"):
            state["study_history"][state["study_key"], view] = selection[view]
            selection[view] = state["study_history"].get((key, view))
        state["study_key"] = key
        self._syncing_study = True
        self.study_list.setCurrentRow(next((i for i, row in enumerate(state["scan_cases"])
                                            if study_key(row) == key), -1))
        self._syncing_study = False
        self._sync_study_details()
        self._study_changed()

    def _study_changed(self):
        state = self._current_state()
        state["history_index"].clear()
        self._dirty_views.update(("mesh", "fields", "post", "curve"))
        mesh_changed = self._study_mesh_changed()
        if self.active_run_mode is None:
            self.run_button.setEnabled(state["mesh_ready"] and not mesh_changed)
            self.mesh_status_label.setText("Regenerate mesh" if mesh_changed else state["mesh_status"])
            status = "Regenerate mesh before running" if mesh_changed else (
                "Inputs changed. Run to update results." if self._inputs_changed() else state["compute_status"])
            self.compute_status_label.setText(status)
        self._sync_current_page()

    def _update_scan_editor_enabled_state(self):
        case = self._current_case_def()
        enabled = self.active_run_mode is None and case.is_ready and bool(case.scan_editor_kind)
        self.run_profile_box.setEnabled(self.active_run_mode is None and case.is_ready)
        self.run_profile_combo.setEnabled(self.active_run_mode is None and case.is_ready)
        self.study_list.setEnabled(enabled)
        for _, edit in self.study_fields.values():
            edit.setEnabled(enabled and self.study_list.currentRow() >= 0)
        self.scan_add_button.setEnabled(enabled)
        self.scan_remove_button.setEnabled(enabled and self.study_list.count() > 1 and self.study_list.currentRow() >= 0)
        self.rename_study_button.setEnabled(enabled and self.study_list.currentRow() >= 0)
        self.scan_reset_button.setEnabled(enabled)

    def _sync_post_studies(self, view):
        state = self._current_state()
        combo = self.post_study
        visible = bool(state["saved_studies"]) and view in ("Mesh", "Damage", "Displacement", "Von Mises")
        self.post_rows[combo][0].setVisible(visible)
        if not visible:
            return
        combo.blockSignals(True)
        combo.clear()
        for key in state["saved_studies"]:
            title = self._saved_study_name(self.current_case, key)
            combo.addItem(title, key)
            combo.setItemData(combo.count() - 1, title, Qt.ToolTipRole)
        key = state["study_key"]
        if combo.findData(key) < 0:
            combo.addItem("Not calculated", key)
        combo.setCurrentIndex(combo.findData(key))
        combo.setToolTip(combo.currentText())
        combo.blockSignals(False)

    def _post_study_selected(self, index):
        if index >= 0:
            self._select_study(self.post_study.itemData(index))

    def _apply_case_params_to_inputs(self, case_id: str):
        self._ensure_manifest_loaded(case_id)
        self._syncing_inputs = True
        params = self.case_states[case_id]["params"]
        for key, widget in self.inputs.items():
            widget.setText(params.get(key, ""))
        self._syncing_inputs = False
        self._sync_run_profile_ui(case_id)
        self._sync_scan_editor(case_id)
        self._sync_visible_fields()

    def _apply_case_state_to_ui(self):
        self._ensure_manifest_loaded(self.current_case)
        state = self._current_state()
        case = self._current_case_def()
        self._update_case_title()
        self._update_save_button()
        self.navigator.setCurrentItem(self.case_items[case.case_id])

        self.mesh_status_label.setText(state["mesh_status"])
        self.compute_status_label.setText(state["compute_status"])
        self.compute_status_label.setToolTip(state["compute_status"])
        self._set_progress_value(state["progress"], animate=False)
        for viewer in self._viewers:
            if viewer._loading:
                viewer.spatial_key = None
        self._log_reset = self._log_reset or self._log_case != self.current_case
        self._postprocess_refresh_timer.stop()
        self._pending_postprocess_refresh = None
        self._curve_refresh_timer.stop()
        self._available_stress = None
        self.field_selector.button(0).setChecked(True)
        self._dirty_views.update(("mesh", "fields", "curve", "post"))
        self._cancel_frame_request()
        self._cancel_stress_job()
        self._stress_version = None
        self._sync_postprocess_view_combo(case.case_id)
        self._update_tab_availability()
        self._sync_stages()
        self._sync_current_page()

    def _sync_current_page(self):
        page = self.tabs.currentIndex()
        if page == self.mesh_tab_index and "mesh" in self._dirty_views:
            self._dirty_views.discard("mesh")
            self._show_mesh(self.mesh_preview_label)
        elif page == self.compute_tab_index:
            if "fields" in self._dirty_views:
                self._refresh_compute_live_previews()
            if "curve" in self._dirty_views:
                self._flush_live_curve_refresh()
            self._flush_log()
        elif page == self.post_tab_index and "post" in self._dirty_views:
            self.refresh_postprocess_view(prefer_latest=False)

    def _update_input_enabled_state(self):
        case = self._current_case_def()
        inputs_enabled = self.active_run_mode is None and case.is_ready
        self.navigator.setEnabled(self.active_run_mode is None)
        for key, widget in self.inputs.items():
            widget.setEnabled(inputs_enabled and self._field_is_applicable(key, case.case_id))
        self._update_scan_editor_enabled_state()

    def _update_tab_availability(self):
        case = self._current_case_def()
        state = self._current_state()
        mesh_ready = state["mesh_ready"]

        self.tabs.setTabEnabled(self.mesh_tab_index, True)
        if not case.is_ready:
            self.tabs.setTabEnabled(self.compute_tab_index, True)
            self.tabs.setTabEnabled(self.post_tab_index, state["compute_completed"])
            return

        if case.mesh_stage_enabled:
            self.tabs.setTabEnabled(self.compute_tab_index, mesh_ready or self.active_run_mode == "compute")
            self.tabs.setTabEnabled(self.post_tab_index, mesh_ready or state["manifest"] is not None)
            if not mesh_ready and self.tabs.currentIndex() == self.compute_tab_index and self.active_run_mode is None:
                self.tabs.setCurrentIndex(self.mesh_tab_index)
        else:
            self.tabs.setTabEnabled(self.compute_tab_index, True)
            self.tabs.setTabEnabled(self.post_tab_index, state["compute_completed"])

    def _set_idle_state(self):
        case = self._current_case_def()
        state = self._current_state()
        self.active_run_mode = None
        self.active_case_id = None
        self._update_input_enabled_state()
        self.generate_mesh_button.setEnabled(case.is_ready and case.mesh_stage_enabled)
        self.generate_mesh_button.setText("Regenerate Mesh" if state["mesh_ready"] else "Generate Mesh")
        self.run_button.setText("Run Again" if state["compute_completed"] else "Run")
        self.run_button.show()
        self.stop_button.hide()
        self.generate_mesh_button.show()
        self.cancel_mesh_button.hide()
        self.cancel_mesh_button.setEnabled(False)
        mesh_changed = self._study_mesh_changed()
        self.run_button.setEnabled(case.is_ready and (not case.mesh_stage_enabled or state["mesh_ready"])
                                   and not mesh_changed)
        if mesh_changed:
            self.mesh_status_label.setText("Regenerate mesh")
            self.compute_status_label.setText("Regenerate mesh before running")
        elif self._inputs_changed():
            self.compute_status_label.setText("Inputs changed. Run to update results.")
        self.stop_button.setEnabled(False)
        self._sync_stages()

    def _set_busy_state(self, run_mode: str, case_id: str):
        self.active_run_mode = run_mode
        self.active_case_id = case_id
        self._update_input_enabled_state()
        self.generate_mesh_button.setEnabled(False)
        self.cancel_mesh_button.setVisible(run_mode == "mesh")
        self.generate_mesh_button.setVisible(run_mode != "mesh")
        self.cancel_mesh_button.setEnabled(run_mode == "mesh")
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(run_mode == "compute")
        self.stop_button.setVisible(run_mode == "compute")
        self.run_button.setVisible(run_mode != "compute")
        (self.stop_button if run_mode == "compute" else self.cancel_mesh_button).arm()
        if run_mode == "mesh":
            self.tabs.setTabEnabled(self.compute_tab_index, False)
        self.tabs.setTabEnabled(self.post_tab_index, False)
        self.tabs.setCurrentIndex(self.mesh_tab_index if run_mode == "mesh" else self.compute_tab_index)
        self._sync_stages()
        self._sync_compute_canvas()

    def _geometry(self, saved=False):
        state = self._current_state()
        row = state["saved_studies"].get(state["study_key"], {}) if saved else self._scan_row()
        params = state["saved_params"] if saved and state["saved_params"] else state["params"]
        try:
            return SpecimenGeometry(self.current_case, params, row)
        except (TypeError, ValueError, KeyError, OverflowError):
            return None

    def _show_outline(self, viewer):
        geometry = self._geometry()
        viewer.spatial_key = None
        if geometry is None:
            viewer.clear_image("Check the specimen dimensions.")
        else:
            viewer.show_spatial(SpatialDrawing(geometry), ("outline", self.current_case, self._current_state()["study_key"]))

    def _show_mesh(self, viewer):
        state = self._current_state()
        source = self._study_mesh(state, ".msh")
        png = self._study_mesh(state, ".png")
        version = file_version(source) if source else None
        if version and version[2] > 64:
            self._show_spatial(viewer, source, "Mesh", png)
        elif png:
            viewer.set_image(png, self._mesh_placeholder())
        else:
            self._show_outline(viewer)
        title = "Finite element mesh" if source or png else "Specimen outline"
        if viewer is self.mesh_preview_label:
            self.preview_title.setText(title)
        else:
            self.compute_view_title.setText(title)

    def _show_spatial(self, viewer, source, field, fallback=None, limit=None):
        version = file_version(source)
        if not version:
            viewer.set_image(fallback, "Result file unavailable")
            return
        palette = {"Mesh": "", "Damage": "turbo",
                   "Displacement": "viridis", "Von Mises": "plasma"}[field]
        if field == "Damage":
            limit = 1.
        stress_unit = "GPa" if self.current_category == "elastic_fatigue" else "MPa"
        state = self._current_state()
        material = None
        if field in ("Displacement", "Von Mises") and state["manifest"] and state["manifest"].vtk_paths:
            unit = "mm" if field == "Displacement" else stress_unit
            scale = self._group_scale(version, field, unit)
            if scale is None:
                self._pending_scale = (viewer, source, field, fallback)
                viewer.show_loading("Reading shared color scale…")
                return
            limit, material = scale
        elif field == "Von Mises" and self._current_case_def().protocol_case_name:
            params = state["saved_params"]
            material = (float(params.get("E", 210000)), float(params.get("nu", .3)))
        key = (version, field, palette, limit, 1800, stress_unit, material, self.current_case)
        group = (self.current_case, state["run_id"], state["study_key"], field)
        if viewer.spatial_key == (key, group) and (viewer.has_image() or viewer._loading):
            return
        geometry = self._geometry(saved=True)
        pixmap = self._image_caches[0].get(key)
        if pixmap is not None and key in self._layer_meta:
            self._layer_meta.move_to_end(key)
            viewer.spatial_key = (key, group)
            layer = (pixmap, *self._layer_meta[key])
            viewer.show_spatial(SpatialDrawing(geometry, layer), (group[:3], layer[1]), version)
            self._spatial_metadata(viewer, key)
            return
        viewer.show_loading("Reading mesh…" if field == "Mesh" else "Reading field…")
        viewer.spatial_key = (key, group)
        self._spatial_queue[viewer] = (key, group, geometry, fallback)
        self._start_spatial_read()

    def _spatial_metadata(self, viewer, key):
        drawing = viewer.image_label.drawing
        drawing.provisional = key[1] in ("Displacement", "Von Mises") and key[3] is None
        viewer.color_scale.update()
        if viewer is self.compute_mesh and key[1] == "Damage" and drawing.has_stress:
            self._available_stress = key[0]
            self.field_bar.show()
            self.compute_view_title.hide()
        if viewer is self.postprocess_label:
            self._update_postprocess_meta_cards(self._current_postprocess_view())

    def _start_spatial_read(self):
        if self._spatial_reader or self._closing:
            return
        while self._spatial_queue:
            viewer, (key, group, geometry, fallback) = self._spatial_queue.popitem()
            if viewer.spatial_key != (key, group):
                continue
            worker = SpatialReader(key, geometry, self)
            self._spatial_reader = worker
            worker.finished.connect(self._spatial_ready)
            worker.target = (viewer, group, fallback)
            worker.start()
            return

    def _spatial_ready(self):
        worker, self._spatial_reader = self._spatial_reader, None
        worker.deleteLater()
        if self._closing:
            self._finish_close()
            return
        viewer, group, fallback = worker.target
        key, version = worker.key, worker.key[0]
        current = viewer.spatial_key == (key, group)
        if file_version(version[0]) != version:
            if current:
                viewer.clear_image("Result changed. Select the frame again.")
        elif not worker.image.isNull():
            pixmap = QPixmap.fromImage(worker.image)
            self._image_caches[0].put(key, pixmap)
            self._layer_meta[key] = (worker.bounds, worker.outline, worker.legend, worker.matched,
                                     worker.counts, worker.has_stress, worker.data_range, worker.at_peak)
            while len(self._layer_meta) > 12:
                self._layer_meta.popitem(last=False)
            if current and viewer.isVisible():
                drawing = SpatialDrawing(worker.geometry, (pixmap, *self._layer_meta[key]))
                viewer.show_spatial(drawing, (group[:3], worker.bounds), version)
                self._spatial_metadata(viewer, key)
        elif current:
            viewer.set_image(fallback, "This file has no compatible spatial data.")
            viewer.setToolTip(worker.error)
            if viewer is self.compute_mesh and key[1] == "Damage" and viewer.has_image():
                self.live_scale_hint.setText("Original colors")
                self.live_scale_hint.show()
            if viewer is self.postprocess_label:
                self._update_postprocess_meta_cards(self._current_postprocess_view())
        if current and viewer is self.postprocess_label:
            self.post_zoom.setVisible(viewer.has_image())
        self._start_spatial_read()

    def _cancel_hidden_reads(self):
        for viewer, name in ((self.mesh_preview_label, "mesh"), (self.compute_mesh, "fields"),
                             (self.postprocess_label, "post")):
            if not viewer.isVisible() and viewer.spatial_key and viewer._loading:
                viewer.spatial_key = None
                self._spatial_queue.pop(viewer, None)
                self._dirty_views.add(name)

    def _mesh_placeholder(self):
        return "Generate mesh to view the mesh preview."

    def _damage_placeholder(self):
        return "Run compute to view the damage contour."

    def _displacement_placeholder(self):
        return "Run compute to view the displacement contour."

    def _von_mises_placeholder(self):
        return "Run compute to view the Von Mises contour."

    def _visual_placeholder(self):
        return "Result summary panels will appear here."

    def _frame_source(self, path):
        if path.suffix.lower() == ".vtu":
            return path
        sources = self._current_state()["frame_sources"]
        generated = self._current_state()["stress_sources"].get(path)
        if generated:
            return generated
        protocol = self._current_case_def().protocol_case_name
        if not protocol:
            return sources.get(path)
        if sources:
            match = re.fullmatch(rf"(?:snap|u_mag|von_mises)_{protocol}_(\d+)", path.stem)
            if match:
                return sources.get(int(match[1]))
            if re.fullmatch(rf"(?:d|u_mag|von_mises)_final_{protocol}", path.stem):
                return sources.get("final")
        return None

    def _refresh_compute_live_previews(self, *_):
        if self.tabs.currentIndex() != self.compute_tab_index:
            self._dirty_views.add("fields")
            return
        self._dirty_views.discard("fields")
        state = self._current_state()
        stress_unit = "GPa" if self.current_category == "elastic_fatigue" else "MPa"
        self.field_selector.button(1).setToolTip(f"Effective von Mises stress ({stress_unit})")
        damage, stress = state["latest_damage_path"], state["latest_von_mises_path"]
        if self._inputs_changed():
            damage = stress = None
        elif state["manifest"] and (state["scan_cases"] or not damage):
            paths = self._history_paths_for_case(self.current_case, "Damage")
            damage = paths[-1] if paths else None
        if damage and not stress and self._available_stress:
            source = self._frame_source(Path(damage))
            if source and file_version(source) == self._available_stress:
                stress = source
        choices = (damage, stress)
        index = self.field_selector.checkedId()
        if not choices[index]:
            index = 0 if damage or not stress else 1
            self.field_selector.button(index).setChecked(True)
        self.field_bar.setVisible(bool(damage and stress))
        self.compute_view_title.setVisible(not (damage and stress))
        self.live_scale_hint.setText("Live scale")
        self.live_scale_hint.setVisible(index == 1 and bool(stress) and self.active_run_mode == "compute")
        if self._pending_scale and self._pending_scale[0] is self.compute_mesh:
            if not index or not stress:
                self._cancel_stress_job()
            else:
                self._pending_scale = None
        if choices[index]:
            field = ("Damage", "Von Mises")[index]
            self.compute_view_title.setText(("Damage", "Equivalent stress")[index])
            path = Path(choices[index])
            source = self._frame_source(path)
            if field == "Damage" and self.active_run_mode != "compute" and (not source or not source.is_file()):
                self.live_scale_hint.setText("Original colors")
                self.live_scale_hint.show()
            if source:
                self._show_spatial(self.compute_mesh, source, field, path if source != path else None)
            else:
                self.compute_mesh.set_image(path, "Preview unavailable", (self.current_case, state["run_id"], field))
        else:
            self._show_mesh(self.compute_mesh)
        self._sync_compute_canvas()

    def _sync_postprocess_timeline(self, view_name):
        count = self.history_combo.count()
        index = self.history_combo.currentIndex()
        visible = view_name in {"Damage", "Displacement", "Von Mises"} and index >= 0
        slider = self.postprocess_timeline_slider
        self._syncing_postprocess_timeline = True
        slider.setRange(0, count - 1 if visible else 0)
        slider.setPageStep(max(1, count // 8))
        slider.setValue(index if visible else 0)
        slider.setEnabled(visible and count > 1)
        self._syncing_postprocess_timeline = False
        if visible:
            path = Path(self.history_combo.currentData())
            text = f"Frame {index + 1}/{count}"
            self.postprocess_timeline_value_label.setText(text)
            self.postprocess_timeline_value_label.setToolTip(str(path))
        self.postprocess_timeline_stack.setVisible(visible)
        row, heading = self.post_rows[self.history_combo]
        heading.setText("Frame" if visible else "Figure")
        row.setVisible(count > 1)

    def _cancel_frame_request(self):
        self._prefetch_timer.stop()
        self._next_frame = None
        self._frame_token = None

    def _request_frame(self, version, token):
        if self._frame_reader is not None:
            if self._frame_reader.version == version:
                self._frame_reader.token = token
            else:
                self._next_frame = (version, token)
            return
        self._frame_reader = FrameReader(version, token, self)
        self._frame_reader.finished.connect(self._frame_ready)
        self._frame_reader.start()

    def _frame_ready(self):
        reader, self._frame_reader = self._frame_reader, None
        version, token = reader.version, reader.token
        reader.deleteLater()
        if self._closing:
            self._finish_close()
            return
        if token == self._frame_token and self.tabs.currentIndex() == self.post_tab_index:
            if file_version(version[0]) != version:
                self.refresh_postprocess_view(False, debounce=True)
            elif not reader.image.isNull():
                pixmap = QPixmap.fromImage(reader.image)
                self._image_caches[0].put(version, pixmap)
                if version == token[1]:
                    self.postprocess_label.show_pixmap(version, pixmap, token[0])
                    self.post_zoom.show()
                    self._prefetch_timer.start()
            elif version == token[1]:
                self.postprocess_label.clear_image("Cannot read this frame.")
                self.post_zoom.hide()
        if self._next_frame:
            version, pending = self._next_frame
            self._next_frame = None
            if pending == self._frame_token:
                self._request_frame(version, pending)

    def _prefetch_neighbor(self):
        if self._frame_token is None or self._frame_reader or self.postprocess_timeline_slider.isSliderDown():
            return
        index = self.history_combo.currentIndex()
        if self.history_combo.count() <= 1:
            return
        neighbor = index + 1 if index + 1 < self.history_combo.count() else index - 1
        version = file_version(Path(self.history_combo.itemData(neighbor)))
        if version and version[0].suffix.lower() == ".png" and self._image_caches[0].get(version) is None:
            self._request_frame(version, self._frame_token)

    def _show_history_image(self, view_name, path, placeholder):
        viewer = self.postprocess_label
        if view_name == "Mesh":
            if path is not None and path.suffix == ".msh":
                self._show_spatial(viewer, path, "Mesh", self._study_mesh(self._current_state(), ".png"))
            else:
                viewer.set_image(path, placeholder)
            return
        if self._pending_scale and self._pending_scale[0] is viewer:
            self._pending_scale = None
        if view_name == "Von Mises" and self._stress_job and self._stress_job.cache_dir and path:
            self._stress_job.selected = self.history_combo.currentIndex()
        if path and view_name in ("Damage", "Displacement", "Von Mises"):
            source = self._frame_source(path)
            if source:
                self._show_spatial(viewer, source, view_name, path if source != path else None)
                return
        if view_name == "Von Mises" and self._stress_job:
            if path is not None:
                self._stress_job.selected = self.history_combo.currentIndex()
            if path is None or not path.is_file():
                viewer.show_loading("Preparing stress field…")
                return
        if path is None or self.postprocess_timeline_stack.isHidden():
            viewer.set_image(path, placeholder)
            return
        version = file_version(path)
        if version is None:
            viewer.clear_image(placeholder)
            return
        state = self._current_state()
        group = (self.current_case, state["run_id"], view_name, path.parent)
        self._frame_token = (group, version, self.history_combo.currentIndex())
        cached = self._image_caches[0].get(version)
        if cached is not None:
            viewer.show_pixmap(version, cached, group)
        else:
            size = QImageReader(str(path)).size()
            if size.width() * size.height() > 512 * 1024:
                viewer.show_loading("Loading frame…")
                self._request_frame(version, self._frame_token)
                return
            viewer.set_image(path, placeholder, group)
        self._prefetch_timer.start()

    def _render_postprocess_view(self, view_name: str, selected_path: str | None):
        self._cancel_frame_request()
        if self.postprocess_label._loading:
            self.postprocess_label.spatial_key = None
        self._sync_postprocess_timeline(view_name)
        if view_name == "Curve":
            self.postprocess_stack.setCurrentWidget(self.postprocess_curve_canvas)
            self.postprocess_curve_canvas.set_curve_kind(self._current_case_def().curve_kind)
            if selected_path:
                x_values, y_values = self._load_curve_csv(Path(selected_path), self._current_case_def())
            else:
                x_values, y_values = [], []
            self.postprocess_curve_canvas.update_curve(x_values, y_values)
        elif view_name == "Summary Table":
            self.postprocess_stack.setCurrentWidget(self.postprocess_table)
            if selected_path:
                self._populate_summary_table(Path(selected_path))
            else:
                self._populate_summary_table(None)
        elif view_name == "Comparison Curve":
            self.postprocess_stack.setCurrentWidget(self.postprocess_curve_canvas)
            comparison_curve_kind = self._current_case_def().comparison_curve_kind or self._current_case_def().curve_kind
            self.postprocess_curve_canvas.set_curve_kind(comparison_curve_kind)
            self.postprocess_curve_canvas.update_curves(self._comparison_curve_series(self.current_case))
        else:
            image_path, placeholder = self._visible_image_path(view_name)
            self.postprocess_stack.setCurrentWidget(self.postprocess_image_panel)
            self._show_history_image(view_name, image_path, placeholder)
        detail_text = self._postprocess_detail_text(view_name, selected_path)
        self.postprocess_detail_label.setText(detail_text if selected_path or view_name == "Comparison Curve" else "")
        self.postprocess_detail_label.setToolTip(selected_path or detail_text)
        self.post_zoom.setVisible(self.postprocess_stack.currentWidget() is self.postprocess_label
                                  and (self.postprocess_label.has_image() or self.postprocess_label._loading))
        self._update_postprocess_meta_cards(view_name)
        self.post_title.setText(postprocess_view_display_name(self._current_case_def(), view_name))

    def _visible_image_path(self, view_name: str):
        selected = self.history_combo.currentData()
        placeholders = {"Mesh": self._mesh_placeholder(), "Damage": self._damage_placeholder(),
                        "Displacement": self._displacement_placeholder(), "Von Mises": self._von_mises_placeholder(),
                        "Visual Export": self._visual_placeholder()}
        return (Path(selected) if selected else None), placeholders.get(view_name, "No results available")

    def _result_name(self, view, path, index):
        if view in ("Damage", "Displacement", "Von Mises"):
            name = frame_description(view, path)
            return name if name not in ("Damage", "Displacement", "Equivalent stress") else f"Frame {index+1}"
        if view == "Visual Export":
            key = next((k for k, p in self._current_state()["visual_export_paths"].items() if Path(p) == path), "")
            return {"field_panel": "Field comparison", "mesh_overview": "Mesh overview",
                    "load_curve": "Load curve", "curve_panel": "Response curves",
                    "force_curve": "Force–displacement"}.get(key, f"Figure {index + 1}")
        return postprocess_view_display_name(self._current_case_def(), view)

    def _postprocess_detail_text(self, view_name, selected_path):
        if view_name == "Comparison Curve":
            count = len(self.postprocess_curve_canvas.axes.lines)
            return f"{count} curves" if count else "No comparison available"
        if not selected_path:
            return ""
        if self.history_combo.count() > 1:
            return ""
        path = Path(selected_path)
        if view_name in ("Damage", "Displacement", "Von Mises", "Visual Export"):
            return self._result_name(view_name, path, 0)
        if view_name == "Summary Table":
            return f"{self.postprocess_table.rowCount()} studies"
        return ""

    def _von_mises_cache_dir(self, case_id: str) -> Path | None:
        state = self.case_states[case_id]
        if state.get("imported"):
            return RESULTS_DIR / "postprocess_cache" / case_id
        run_dir_value = state.get("run_dir")
        if not run_dir_value:
            return None
        return Path(run_dir_value) / "postprocess_cache" / "effective_von_mises"

    def _group_scale(self, version, field, unit):
        state = self._current_state()
        manifest = state["manifest"]
        key = (id(manifest), id(manifest.vtk_paths), len(manifest.vtk_paths), manifest.run_id, field, unit)
        cached = state["field_ranges"].get(field)
        if not self._recheck_range and cached and cached[0] == key:
            _, (versions, runtime, limit, material) = cached
            params = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
            if (versions.get(version[0]) == version
                    and (file_version(params) if params else None) == runtime):
                return limit, material
        if self._stress_job and self._stress_job.version_key == key:
            return None
        self._cancel_stress_job()
        worker = FieldRangeWorker(manifest, parent=self, field=field, unit=unit)
        self._start_range_job(worker)
        return None

    def _start_range_job(self, worker):
        state = self._current_state()
        previous = state["field_ranges"].get(worker.field)
        if previous and previous[0] == worker.version_key:
            worker.previous = previous[1]
        self._stress_job = worker
        self.stress_action.setText("Cancel")
        self.stress_action.show()
        self.stress_status.show()
        self._stress_status_changed(worker, "Reading shared color scale…")
        worker.range_ready.connect(self._range_ready)
        worker.status.connect(self._stress_status_changed)
        self._start_next_render()

    def _range_ready(self, worker):
        if worker is not self._stress_job or self._closing:
            return
        state = self._current_state()
        if id(state["manifest"]) != worker.version_key[0] or state["run_id"] != worker.run_id:
            self._cancel_stress_job()
            return
        self._recheck_range = False
        material = None
        if worker.field == "Von Mises" and self._current_case_def().protocol_case_name:
            # Legacy displacement-only frames must use the same parameters as the shared scale.
            material = (worker.young, worker.poisson)
        state["field_ranges"][worker.field] = (
            worker.version_key, (worker.version_map, worker.runtime_version, worker.limit, material)
        )
        pending, self._pending_scale = self._pending_scale, None
        if pending and pending[0].isVisible():
            viewer, path, field, fallback = pending
            if path not in worker.version_map:
                viewer.set_image(fallback, "Frame no longer belongs to this run.")
            else:
                self._show_spatial(viewer, path, field, fallback)

    def _cancel_stress_job(self):
        self._pending_scale = None
        worker, self._stress_job = self._stress_job, None
        if worker:
            self.case_states[worker.case_id]["history_index"].pop(worker.field, None)
            if self._render_worker is worker:
                worker.requestInterruption()
            else:
                worker.deleteLater()
            self._dirty_views.update(("fields", "post"))
            self._update_save_button()
        self.stress_status.hide()
        self.stress_action.hide()

    def _stress_action_clicked(self):
        if self._stress_job:
            self._cancel_stress_job()
            self._stress_failure("Rendering cancelled")
        else:
            self._current_state()["history_index"].pop(self._current_postprocess_view(), None)
            self.refresh_postprocess_view(False)

    def _stress_failure(self, message):
        self._cancel_frame_request()
        self._stress_version = None
        self.stress_action.setText("Retry")
        self.stress_action.show()
        self.stress_status.setText(message)
        self.stress_status.setToolTip(message)
        self.stress_status.show()
        self.postprocess_label.clear_image("Shared scale unavailable")
        self.post_zoom.hide()
        self.postprocess_timeline_stack.hide()
        self.postprocess_detail_label.clear()

    def _stress_status_changed(self, worker, message):
        if worker is self._stress_job:
            self.stress_status.setText(message)
            self.stress_status.setToolTip(message)

    def _stress_indexed(self, worker):
        if worker is not self._stress_job:
            return
        state = self._current_state()
        self._stress_version = (worker.versions, worker.runtime, worker.runtime_version)
        state["stress_sources"] = dict(zip(worker.paths, worker.sources))
        state["history_index"].pop("Von Mises", None)
        state["history_selection"]["Von Mises"] = str(worker.paths[worker.selected])
        self.refresh_postprocess_view(False)

    def _stress_frame_ready(self, worker, index):
        if worker is self._stress_job and self.history_combo.currentIndex() == index and not self.postprocess_label.spatial_key:
            self.refresh_postprocess_view(False)

    def _stress_finished(self, worker):
        self._stress_job = None
        if worker.error:
            state = self._current_state()
            state["history_index"].pop(worker.field, None)
            state["field_ranges"].pop(worker.field, None)
            self._pending_scale = None
            if self.tabs.currentIndex() == self.compute_tab_index:
                self.compute_mesh.clear_image("Shared scale unavailable")
                self.compute_mesh.setToolTip(worker.error)
                self.stress_status.hide()
                self.stress_action.hide()
            else:
                self._stress_failure(worker.error)
        else:
            self.stress_status.hide()
            self.stress_action.hide()
            if worker.cache_dir and self.postprocess_label._loading and not self.postprocess_label.spatial_key:
                self.refresh_postprocess_view(False)

    def _ensure_von_mises_history(self, case_id: str):
        state = self.case_states[case_id]
        manifest = state["manifest"]
        cache_dir = self._von_mises_cache_dir(case_id)
        if not manifest or not manifest.vtk_paths or self._closing:
            return []
        if not cache_dir:
            return [Path(p) for p in dedupe_existing_paths(manifest.vtk_paths)]
        if case_id != self.current_case or not CASE_DEFINITIONS[case_id].result_profile.startswith("protocol_"):
            return []
        if self._stress_job:
            return self._stress_job.paths
        worker = FieldRangeWorker(manifest, cache_dir, self)
        selected = state["history_selection"].get("Von Mises")
        if selected:
            worker.selected = next((i for i, path in enumerate(worker.sources)
                                    if Path(selected).stem == "von_mises_" + path.stem), worker.selected)
        self._stress_version = None
        worker.indexed.connect(self._stress_indexed)
        worker.frame_ready.connect(self._stress_frame_ready)
        self._start_range_job(worker)
        return []

    def _history_paths_for_case(self, case_id: str, view_name: str):
        state = self.case_states[case_id]
        manifest = state["manifest"]
        if view_name == "Visual Export":
            return [Path(path) for path in state["visual_export_paths"].values() if Path(path).is_file()]
        if view_name == "Mesh":
            if manifest:
                paths = self._selected_paths(state, manifest.mesh_paths)
                meshes = [p for p in paths if p.suffix == ".msh" and p.is_file() and p.stat().st_size > 64]
                return meshes or [p for p in paths if p.suffix == ".png" and p.is_file()]
            return [state["mesh_preview_path"]] if state["mesh_preview_path"] else []
        if manifest is None:
            return []
        if view_name in ("Damage", "Displacement", "Von Mises"):
            sources = {"Damage": (manifest.snapshot_paths, state["latest_damage_path"]),
                       "Displacement": (manifest.displacement_paths, state["latest_displacement_path"]),
                       "Von Mises": (manifest.von_mises_paths, state["latest_von_mises_path"])}
            frames, latest = sources[view_name]
            paths = self._selected_paths(state, frames)
            if view_name == "Damage":
                for path in self._selected_paths(state, manifest.damage_paths):
                    if path not in paths:
                        paths.append(path)
            if latest and not state["saved_studies"] and latest not in paths:
                paths.append(latest)
            found = [p for p in paths if p.is_file()]
            if view_name == "Damage" and found and manifest.vtk_paths and not CASE_DEFINITIONS[case_id].protocol_case_name:
                covered = {state["frame_sources"].get(p) for p in found}
                extra = [p for p in self._selected_paths(state, manifest.vtk_paths) if p not in covered]
                return [Path(p) for p in dedupe_existing_paths([*found, *extra])]
            if view_name == "Von Mises":
                if found and (len(found) == len(paths) or not manifest.vtk_paths):
                    return found
                if CASE_DEFINITIONS[case_id].protocol_case_name:
                    return self._ensure_von_mises_history(case_id)
            if found:
                return found
            # Read the actual stored frames when the run did not produce PNGs.
            return [Path(p) for p in dedupe_existing_paths(self._selected_paths(state, manifest.vtk_paths))]
        if view_name == "Curve":
            return [Path(path) for path in manifest.curve_csv_paths if Path(path).exists()]
        if view_name == "Summary Table":
            summary_csv = self._summary_csv_path(case_id)
            return [summary_csv] if summary_csv is not None else []
        return []

    def _update_postprocess_meta_cards(self, view_name):
        state = self._current_state()
        selected = self.history_combo.currentData()
        path = Path(selected) if selected else None
        meta = ""
        if path and path.suffix in (".msh", ".vtu"):
            meta = "Reading data…" if self.postprocess_label._loading else "Source coordinates unavailable"
        elif path and path.suffix == ".png" and view_name != "Visual Export":
            meta = "Original colors (no matching field)" if view_name == "Damage" else "Original image"
        elif view_name == "Curve" and self.postprocess_curve_canvas.axes.lines:
            line = self.postprocess_curve_canvas.axes.lines[0]
            unit = "kN" if self._current_case_def().curve_kind == "force_displacement" else "mm"
            meta = f"Peak {max(line.get_ydata()):.5g} {unit}"
        drawing = self.postprocess_label.image_label.drawing
        spatial = bool(drawing and path and self.postprocess_stack.currentWidget() is self.postprocess_label)
        self.spatial_facts.setVisible(spatial)
        if spatial:
            meta = "Peak load" if drawing.at_peak else ""
            if self.current_case == "tpb_fatigue" and drawing.data_range and not drawing.at_peak:
                meta = "End of cycle"
            _, _, width, height = drawing.bounds
            nodes, cells = drawing.counts
            values = {"Size": f"{width:g} × {height:g} mm", "Nodes": f"{nodes:,}", "Elements": f"{cells:,}"}
            if drawing.data_range:
                low, high = drawing.data_range
                suffix = "" if drawing.legend[0] == "d" else " " + drawing.legend[0]
                values["Minimum"] = display_value(low) + suffix
                values["Maximum"] = display_value(high) + suffix
            for title, (label, value) in self.fact_values.items():
                label.setVisible(title in values)
                value.setVisible(title in values)
                value.setText(values.get(title, ""))
                if drawing.data_range and title in ("Minimum", "Maximum"):
                    raw = low if title == "Minimum" else high
                    value.setToolTip(f"{raw!r}{suffix}\n{path}")
                else:
                    value.setToolTip(str(path))
        self.result_metadata.setText(meta)
        self.result_metadata.setVisible(bool(meta))
        self.result_metadata.setToolTip(str(path or ""))
        self.postprocess_detail_label.setVisible(bool(self.postprocess_detail_label.text()))
        vtk = state["latest_vtk_path"]
        if state["saved_studies"]:
            vtk = ""
        self.vtk_label.setVisible(bool(vtk) and not is_visual_export_view(view_name) and not (path and path.suffix == ".vtu"))
        self.vtk_label.setText("VTU data available")
        self.vtk_label.setToolTip(str(vtk))
        self.results_notice.setText("Saved results. Inputs changed." if self._inputs_changed() else "")
        self.results_notice.setVisible(bool(self.results_notice.text()))

    def _schedule_live_curve_refresh(self):
        self._dirty_views.add("curve")
        if self.tabs.currentIndex() != self.compute_tab_index or self._compute_curve_collapsed:
            return
        if not self._curve_refresh_timer.isActive():
            self._curve_refresh_timer.start(LIVE_CURVE_REFRESH_INTERVAL_MS)

    def _flush_live_curve_refresh(self):
        self._curve_refresh_timer.stop()
        if self.active_case_id not in (None, self.current_case):
            return
        if self.tabs.currentIndex() != self.compute_tab_index or self._compute_curve_collapsed:
            self._dirty_views.add("curve")
            return
        self._dirty_views.discard("curve")
        state = self._current_state()
        case = self._current_case_def()
        kind = case.comparison_curve_kind or case.curve_kind
        if case.scan_editor_kind and state["manifest"]:
            paths = self._selected_paths(state, state["manifest"].curve_csv_paths)
            path = next((p for p in paths if p.name != "scan_summary.csv" and p.is_file()), None)
            state["curve_x"], state["curve_y"] = (
                self._load_xy_from_csv(path, *case.comparison_curve_columns) if path else ([], [])
            )
        if not self._inputs_changed():
            self.curve_canvas.set_curve_kind(kind)
            if state["curve_x"] or self.curve_canvas.axes.lines:
                self.curve_canvas.update_curve(state["curve_x"], state["curve_y"])
            if state["curve_y"]:
                unit = "kN" if kind == "force_displacement" else "mm"
                self.curve_peak.setText(f"Peak {max(state['curve_y']):.5g} {unit}")
        self._sync_compute_canvas()

    def _flush_postprocess_refresh(self):
        self._postprocess_refresh_timer.stop()
        pending = self._pending_postprocess_refresh
        if pending is not None:
            self.refresh_postprocess_view(pending, debounce=False)

    def _refresh_history_combo(self, prefer_latest: bool):
        view = self._current_postprocess_view()
        state = self._current_state()
        manifest = state["manifest"]
        source = getattr(manifest, {
            "Mesh": "mesh_paths", "Damage": "snapshot_paths", "Displacement": "displacement_paths",
            "Von Mises": "von_mises_paths", "Curve": "curve_csv_paths", "Summary Table": "curve_csv_paths",
        }.get(view, ""), ())
        extra = (len(manifest.damage_paths), len(manifest.vtk_paths)) if manifest else ()
        version = (state["run_id"], id(manifest), id(source), len(source), state["study_key"], extra)
        cached = state["history_index"].get(view)
        selected = state["history_selection"].get(view)
        if cached and cached[0] == version:
            paths = cached[1]
            if view == "Von Mises" and self._stress_version:
                versions, runtime, params = self._stress_version
                index = self.history_combo.currentIndex()
                if ((0 <= index < len(versions) and file_version(versions[index][0]) != versions[index])
                        or (runtime and file_version(runtime) != params)):
                    self._cancel_stress_job()
                    self._stress_version = None
                    cached = None
            if selected and not self._stress_job and not Path(selected).is_file():
                cached = None
        else:
            cached = None
        if cached is None:
            paths = self._history_paths_for_case(self.current_case, view)
            state["history_index"][view] = (version, paths)
        self._syncing_history = True
        combo = self.history_combo
        if self._history_model is not paths:
            self._history_model = paths
            self._sync_post_studies(view)
            combo.clear()
            for i, path in enumerate(paths):
                combo.addItem(self._result_name(view, path, i), str(path))
                combo.setItemData(i, str(path), Qt.ToolTipRole)
            combo.setEnabled(bool(paths))
        if paths:
            if prefer_latest or selected is None:
                combo.setCurrentIndex(len(paths) - 1)
            elif selected != combo.currentData():
                index = combo.findData(selected)
                combo.setCurrentIndex(index if index >= 0 else len(paths) - 1)
        state["history_selection"][view] = combo.currentData()
        combo.setToolTip(combo.currentData() or "")
        self._syncing_history = False

    def on_input_changed(self, field_key: str, mesh_field: bool):
        if self._syncing_inputs:
            return
        state = self._current_state()
        state["params"][field_key] = self.inputs[field_key].text().strip()
        if mesh_field and self._current_case_def().mesh_stage_enabled:
            if state["mesh_ready"] or state["manifest"] or state["mesh_preview_path"] or state["compute_completed"]:
                self._invalidate_case_mesh_state(self.current_case, clear_log=False)
                self._dirty_views.update(("fields", "curve", "post"))
                self._dirty_views.discard("mesh")
                self.run_button.setEnabled(False)
                self.mesh_status_label.setText(state["mesh_status"])
                self.preview_title.setText("Specimen outline")
                self.generate_mesh_button.setText("Generate Mesh")
                self._update_tab_availability()
                self._sync_stages()
            self._show_outline(self.mesh_preview_label)
        else:
            self._inputs_edited()

    def on_run_profile_changed(self, _index: int):
        if self._syncing_run_profile:
            return
        state = self._current_state()
        profile = self.run_profile_combo.currentData()
        old = state["run_profile"]
        if not profile or profile == old:
            return
        presets = self._run_profile_overrides_for_case(self.current_case)
        keys = set().union(*(preset.keys() for preset in presets.values()))
        state["profile_values"][old] = {k: state["params"][k] for k in keys}
        values = apply_run_profile_overrides(self.default_params[self.current_case], presets, profile)
        edits = state["profile_values"].get(profile, {})
        state["params"].update({k: edits.get(k, self._format_value(values[k])) for k in keys})
        state["run_profile"] = profile
        self._syncing_inputs = True
        for key in keys:
            self.inputs[key].setText(state["params"][key])
        self._syncing_inputs = False
        self._inputs_edited()

    def _inputs_edited(self):
        state = self._current_state()
        if not state["compute_completed"]:
            return
        changed = self._inputs_changed()
        self.compute_status_label.setText("Inputs changed. Run to update results." if changed else state["compute_status"])
        self._dirty_views.update(("post", "fields", "curve"))
        if self.tabs.currentIndex() == self.compute_tab_index:
            if changed:
                self.compute_curve_card.hide()
                self.field_bar.hide()
                self.compute_view_title.show()
                self.compute_view_title.setText("Inputs changed")
                self.compute_mesh.clear_image("Run to update results")
            self._edit_timer.start()

    def on_split_changed(self, _index: int):
        if not self._syncing_run_profile:
            self._current_state()["split"] = self.split_combo.currentData()
            self._inputs_edited()

    def on_scan_add_row(self):
        state = self._current_state()
        rows = state["scan_cases"]
        if not rows:
            return
        copy = dict(self._scan_row() or rows[0])
        taken = {study_key(row).casefold() for row in rows} | {key.casefold() for key in state["saved_studies"]}
        index = len(rows) + 1
        while f"case_{index}" in taken:
            index += 1
        copy["tag" if "tag" in copy else "label"] = f"case_{index}"
        if "title" in copy:
            copy["title"] = f"Loading case {index}"
        rows.append(copy)
        state["study_key"] = study_key(copy)
        self._sync_scan_editor(self.current_case)
        self._study_changed()

    def on_scan_remove_row(self):
        state = self._current_state()
        rows = state["scan_cases"]
        index = self.study_list.currentRow()
        if index < 0 or len(rows) <= 1:
            return
        removed = rows.pop(index)
        state["study_aliases"].pop(study_key(removed), None)
        state["study_key"] = study_key(rows[min(index, len(rows) - 1)])
        self._sync_scan_editor(self.current_case)
        self._study_changed()

    def on_scan_reset_default(self):
        state = self._current_state()
        state["scan_cases"] = self._clone_default_scan_cases(self.current_case)
        state["study_aliases"].clear()
        self._sync_scan_editor(self.current_case)
        self._study_changed()

    def on_postprocess_view_changed(self, _view_name: str):
        if self._syncing_postprocess_view:
            return
        self._cancel_stress_job()
        self._stress_version = None
        view = self._current_postprocess_view()
        # Revalidate other frames on entry. Scrubbing only checks the selected source.
        self._recheck_range = view in ("Displacement", "Von Mises")
        self._current_state()["history_index"].pop(view, None)
        self.refresh_postprocess_view(prefer_latest=False, debounce=False)

    def on_history_changed(self, _index: int):
        if self._syncing_history:
            return
        view = self._current_postprocess_view()
        self._current_state()["history_selection"][view] = self.history_combo.currentData()
        self._cancel_frame_request()
        self.refresh_postprocess_view(False, debounce=self.postprocess_timeline_slider.isSliderDown())

    def on_postprocess_timeline_changed(self, frame_index: int):
        if not self._syncing_postprocess_timeline and 0 <= frame_index < self.history_combo.count():
            self.history_combo.setCurrentIndex(frame_index)

    def _toggle_log(self, expanded):
        self.log_box.setVisible(expanded)
        if expanded:
            self._flush_log()

    def _flush_log(self):
        self._log_timer.stop()
        if self.tabs.currentIndex() != self.compute_tab_index or not self.log_toggle.isChecked():
            return
        if not self._log_pending and not self._log_reset:
            return
        lines = self._current_state()["log_lines"]
        bar = self.log_box.verticalScrollBar()
        old_pos = bar.value()
        follow = self._log_reset or old_pos >= bar.maximum()
        dropped = max(0, self.log_box.blockCount() + self._log_pending - lines.maxlen)
        if self._log_reset or self._log_pending >= len(lines):
            self.log_box.setPlainText("\n".join(lines))
        else:
            self.log_box.appendPlainText("\n".join(list(lines)[-self._log_pending:]))
        bar.setValue(bar.maximum() if follow else max(0, old_pos - dropped))
        self._log_pending = 0
        self._log_case = self.current_case
        self._log_reset = False

    def append_log(self, text: str):
        state = self._active_state()
        lines = text.splitlines() or [""]
        state["log_lines"].extend(lines)
        if self.active_case_id != self.current_case:
            return
        self._log_pending += len(lines)
        if self.tabs.currentIndex() == self.compute_tab_index and self.log_toggle.isChecked():
            if text.startswith(("ERROR", "DONE", "LoadError")):
                self._flush_log()
            elif not self._log_timer.isActive():
                self._log_timer.start()

    def set_status(self, text: str):
        state = self._active_state()
        if self.active_run_mode == "mesh":
            if self.worker is not None and self.worker._stop_requested:
                return
            if text.startswith("Generating mesh…\n"):
                key = text.splitlines()[-1]
                row = next((r for r in state["scan_cases"] if study_key(r) == key), None)
                text = "Generating mesh…" + ("\n" + self._study_caption(row) if row else "")
            state["mesh_status"] = text
            if self.active_case_id == self.current_case:
                self.mesh_status_label.setText(text)
        else:
            if isinstance(self.worker, BatchJuliaWorker) and not text.startswith(("Preparing", "Stopping")):
                match = re.search(r"\b(step|cycle)\s*[:=]?\s*(\d+(?:/\d+)?)", text, re.I)
                text = f"{match[1].title()} {match[2]}" if match else "Simulation running"
            elif text.startswith("INFO "):
                text = "Simulation running"
            short = self.compute_status_label.fontMetrics().elidedText(
                text, Qt.ElideRight, max(240, self.compute_status_label.width()-8)
            )
            state["compute_status"] = short
            if self.active_case_id == self.current_case:
                self.compute_status_label.setText(short)
                self.compute_status_label.setToolTip(text)

    def update_progress(self, value: float):
        state = self._active_state()
        state["progress"] = value
        if self.active_case_id == self.current_case:
            self._set_progress_value(value, animate=True)

    def update_step(self, x_value: float, y_value: float, marker_value: float, step: int):
        state = self._active_state()
        state["curve_x"].append(x_value)
        state["curve_y"].append(y_value)
        state["compute_status"] = f"Step {step}     max d = {marker_value:.4f}\nu = {x_value:.5g} mm     F = {y_value:.5g} kN"
        if self.active_case_id == self.current_case:
            self.compute_status_label.setText(state["compute_status"])
            self._schedule_live_curve_refresh()

    def update_snapshot(self, image_path: str):
        path = Path(image_path)
        if not path.exists() or path.suffix.lower() != ".png":
            return
        state = self._active_state()
        if self.active_run_mode == "mesh":
            state["mesh_preview_path"] = path
            state["history_selection"]["Mesh"] = str(path)
            state["history_index"].pop("Mesh", None)
            if self.active_case_id == self.current_case:
                self._dirty_views.add("mesh")
                if self.tabs.currentIndex() == self.mesh_tab_index:
                    self._sync_current_page()
        else:
            state["latest_damage_path"] = path
            state["history_selection"]["Damage"] = str(path)
            state["history_index"].pop("Damage", None)
            if self.active_case_id == self.current_case:
                self._refresh_compute_live_previews()
        if self.active_case_id == self.current_case:
            self.refresh_postprocess_view(prefer_latest=True, debounce=True)

    def update_vtk_path(self, vtk_path: str):
        state = self._active_state()
        state["latest_vtk_path"] = vtk_path
        if self.active_case_id == self.current_case:
            self._dirty_views.add("post")

    def update_displacement_path(self, image_path: str):
        path = Path(image_path)
        if not path.exists():
            return
        state = self._active_state()
        state["latest_displacement_path"] = path
        state["history_selection"]["Displacement"] = str(path)
        state["history_index"].pop("Displacement", None)
        if self.active_case_id == self.current_case:
            self.refresh_postprocess_view(prefer_latest=True, debounce=True)

    def update_von_mises_path(self, image_path: str):
        path = Path(image_path)
        if not path.exists():
            return
        state = self._active_state()
        state["latest_von_mises_path"] = path
        state["history_selection"]["Von Mises"] = str(path)
        state["history_index"].pop("Von Mises", None)
        if self.active_case_id == self.current_case:
            self._refresh_compute_live_previews()
            self.refresh_postprocess_view(prefer_latest=True, debounce=True)

    def collect_params(self):
        params = {}
        for key in self._active_field_keys(self.current_case):
            raw = self.inputs[key].text().strip()
            if key in BOOL_FIELDS:
                if raw.lower() not in {"0", "1", "true", "false", "yes", "no", "on", "off"}:
                    raise ValueError(f"{key} must be true or false.")
                params[key] = raw.lower() in {"1", "true", "yes", "on"}
                continue
            try:
                value = int(raw) if key in INT_FIELDS else float(raw)
            except ValueError:
                raise ValueError(f"Check the value of {key}.") from None
            if not math.isfinite(value):
                raise ValueError(f"{key} must be finite.")
            if key in ("nu", "nu_mat"):
                if not -1 < value < .5:
                    raise ValueError("Poisson ratio must be between −1 and 0.5.")
            elif key in ("R_RATIO", "R_load", "R_LOAD"):
                if not 0 <= value < 1:
                    raise ValueError("Use a load ratio 0 ≤ R < 1.")
            elif key in {"n", "eta_plastic", "eta_k", "N_steps_coarse", "Q_inf", "C", "gamma", "b", "H_hard", "BAND_MARGIN_Y"}:
                if value < 0 or (key == "eta_plastic" and value > 1):
                    raise ValueError(f"Invalid {key}.")
            elif value <= 0:
                raise ValueError(f"{key} must be positive.")
            params[key] = value
        if params.get("N_STEPS_PER_CYCLE", 2) % 2:
            raise ValueError("Use an even number of steps per cycle so that the peak is sampled.")
        if "a0" in params and (params["a0"] >= params["W"] or params["h_fine"] >= params["H"]):
            raise ValueError("The notch must fit inside the specimen.")
        for fine, coarse in (("h_fine", "h_coarse"), ("h_band", "h_coarse"), ("hfc", "hf"), ("hf", "h")):
            if fine in params and params[fine] > params[coarse]:
                raise ValueError(f"{fine} cannot exceed {coarse}.")
        return params

    def _seed_run_with_mesh_assets(self, case):
        self.active_mesh_artifact_path = None
        if self.active_native_output_dir is None or not case.mesh_stage_enabled:
            return

        state = self.case_states[case.case_id]
        mesh_artifact_path = state["mesh_artifact_path"]
        mesh_preview_path = state["mesh_preview_path"]
        for source_path in (mesh_artifact_path, mesh_preview_path):
            if source_path is None or not Path(source_path).exists():
                continue
            destination = self.active_native_output_dir / Path(source_path).name
            if Path(source_path).resolve() != destination.resolve():
                shutil.copy2(source_path, destination)
            if Path(source_path).suffix == ".msh":
                self.active_mesh_artifact_path = destination

    def write_runtime_params(self, case, payload):
        params_path = run_runtime_params_path(case.case_id, self.active_run_id)
        params_path.parent.mkdir(parents=True, exist_ok=True)
        params_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
        self.runtime_params_path = params_path
        return self.runtime_params_path

    def _build_protocol_runtime_payload(self, case, params, run_mode: str, run_profile: str):
        payload = dict(params)
        payload["run_id"] = self.active_run_id
        payload["run_dir"] = str(self.active_run_dir.resolve())
        payload["output_dir"] = str(self.active_native_output_dir.resolve())
        payload["python_executable"] = sys.executable
        payload["case_name"] = case.protocol_case_name
        payload["split"] = self._current_state()["split"]
        payload["run_mode"] = run_mode
        payload["run_profile"] = normalize_run_profile(run_profile, fallback=case.default_run_profile)
        payload["mesh_file"] = str(self.active_mesh_artifact_path or self._current_state()["mesh_artifact_path"] or "")
        return payload

    def _build_batch_runtime_payload(self, case, params, run_mode: str, run_profile: str, scan_cases):
        return {
            "run_id": self.active_run_id,
            "run_dir": str(self.active_run_dir.resolve()),
            "output_dir": str(self.active_native_output_dir.resolve()),
            "case_id": case.case_id,
            "run_mode": run_mode,
            "run_profile": normalize_run_profile(run_profile, fallback=case.default_run_profile),
            "scan_cases": scan_cases,
            "params": params,
        }

    def cleanup_runtime_params(self):
        self.runtime_params_path = None
        self.active_run_dir = None
        self.active_native_output_dir = None
        self.active_mesh_artifact_path = None
        self.active_run_profile = None

    def _clear_case_compute_outputs(self, case_id: str, clear_log: bool):
        case = CASE_DEFINITIONS[case_id]
        state = self.case_states[case_id]
        state["compute_completed"] = False
        state["curve_x"] = []
        state["curve_y"] = []
        state["progress"] = 0
        if clear_log:
            state["log_lines"].clear()
            self._log_reset = True
        state["compute_status"] = self._default_compute_status(case)
        state["latest_damage_path"] = None
        state["latest_displacement_path"] = None
        state["latest_von_mises_path"] = None
        state["latest_vtk_path"] = ""
        state["visual_export_paths"] = {}
        state["history_index"].clear()
        state["saved_studies"].clear()
        state["saved_params"].clear()
        state["frame_sources"] = {}
        state["field_ranges"].clear()
        state["stress_sources"].clear()
        state["manifest"] = None
        state["manifest_path"] = None
        state["run_id"] = None
        state["run_dir"] = None
        state["runtime_params_path"] = None
        state["history_selection"]["Damage"] = None
        state["history_selection"]["Displacement"] = None
        state["history_selection"]["Von Mises"] = None
        state["history_selection"]["Summary Table"] = None
        state["history_selection"]["Comparison Curve"] = None
        state["history_selection"]["Visual Export"] = None

    def _invalidate_case_mesh_state(self, case_id: str, clear_log: bool):
        case = CASE_DEFINITIONS[case_id]
        state = self.case_states[case_id]
        state["mesh_ready"] = False
        state["mesh_artifact_path"] = None
        state["mesh_preview_path"] = None
        state["mesh_status"] = self._default_mesh_status(case)
        state["history_selection"]["Mesh"] = None
        self._clear_case_compute_outputs(case_id, clear_log=clear_log)

    def _start_worker(self, run_mode: str, params, case, run_profile: str, scan_cases):
        self.cleanup_runtime_params()
        if run_mode == "compute" and STOP_FLAG.exists():
            STOP_FLAG.unlink()

        self.active_run_id = make_run_id(case.case_id)
        self.active_run_profile = normalize_run_profile(run_profile, fallback=case.default_run_profile)
        self.active_run_dir = run_dir(case.case_id, self.active_run_id)
        self.active_native_output_dir = run_native_dir(case.case_id, self.active_run_id)
        self.active_native_output_dir.mkdir(parents=True, exist_ok=True)
        if run_mode == "compute" and case.protocol_case_name:
            self._seed_run_with_mesh_assets(case)
        if case.backend_mode == "protocol_julia":
            params_path = self.write_runtime_params(case, self._build_protocol_runtime_payload(case, params, run_mode, self.active_run_profile))
            self.worker = ProtocolJuliaWorker(case.case_id, case.protocol_case_name, params_path, run_mode)
        else:
            assert case.script_abspath is not None
            params_path = self.write_runtime_params(
                case,
                self._build_batch_runtime_payload(case, params, run_mode, self.active_run_profile, scan_cases),
            )
            self.worker = BatchJuliaWorker(case.case_id, case.script_abspath, params_path, run_mode)

        self.worker.setParent(self)
        self.worker.finished.connect(self.worker.deleteLater)
        self.worker.log_line.connect(self.append_log)
        self.worker.progress_update.connect(self.update_progress)
        self.worker.step_update.connect(self.update_step)
        self.worker.snapshot_update.connect(self.update_snapshot)
        self.worker.vtk_update.connect(self.update_vtk_path)
        self.worker.displacement_update.connect(self.update_displacement_path)
        self.worker.von_mises_update.connect(self.update_von_mises_path)
        self.worker.status_update.connect(self.set_status)
        self.worker.finished_state.connect(self.on_worker_finished)
        self._set_busy_state(run_mode, case.case_id)
        self.worker.start()

    def _solver_ready(self):
        if os.environ.get("PFF_MANAGED") != "1":
            return True
        if self._setup_process is None and desktop.solver_settings():
            return True
        self._setup_julia()
        return False

    def _setup_julia(self):
        if self.worker:
            self._show_toast("Wait for the current task to finish.", "warning")
            return
        if self._setup_process:
            self._setup_dialog.show()
            self._setup_dialog.raise_()
            return
        message = ("Mesh generation and computation require Julia 1.12. Setup checks for an existing copy "
                   "and downloads Julia if needed. You can browse saved results without it.")
        if os.environ.get("JULIA_PROJECT"):
            message += "\n\nSetup will check the packages in your JULIA_PROJECT without changing it."
        else:
            message += "\n\nSetup installs the project packages in your user environment."
        if QMessageBox.question(self, "Set up Julia?", message, QMessageBox.Yes | QMessageBox.Cancel,
                                QMessageBox.Cancel) != QMessageBox.Yes:
            return
        dialog = self._setup_dialog = QDialog(self)
        dialog.setWindowTitle("Julia setup")
        dialog.resize(550, 290)
        layout = QVBoxLayout(dialog)
        status = QLabel("Checking Julia and project packages…")
        layout.addWidget(status)
        details = QPlainTextEdit()
        details.setReadOnly(True)
        details.setFont(log_font())
        details.setMaximumBlockCount(300)
        layout.addWidget(details)
        controls = QHBoxLayout()
        controls.addStretch()
        retry = QPushButton("Retry")
        retry.hide()
        controls.addWidget(retry)
        cancel = QPushButton("Cancel")
        controls.addWidget(cancel)
        close = QPushButton("Hide")
        close.clicked.connect(dialog.close)
        controls.addWidget(close)
        layout.addLayout(controls)
        process = self._setup_process = QProcess(dialog)
        # Keep the download staging area owned by the GUI even if the installer is killed.
        staging = None
        if os.environ.get("PFF_HOME"):
            try:
                staging = tempfile.TemporaryDirectory(dir=desktop.home(), ignore_cleanup_errors=True)
            except (ValueError, OSError) as exc:
                self._setup_process = None
                dialog.deleteLater()
                QMessageBox.warning(self, "Julia setup", str(exc))
                return
            env = QtCore.QProcessEnvironment.systemEnvironment()
            env.insert("PFF_SETUP_TEMP", staging.name)
            process.setProcessEnvironment(env)
        process.setProcessChannelMode(QProcess.MergedChannels)
        process.setWorkingDirectory(str(REPO_ROOT))

        cancelled = False

        def stop_setup():
            nonlocal cancelled
            if self._setup_process is not process or cancelled:
                return
            cancelled = True
            cancel.setEnabled(False)
            status.setText("Cancelling Julia setup…")
            pid = process.processId()
            if not pid:
                process.started.connect(process.kill)
            elif os.name == "nt":
                taskkill = Path(os.environ["SystemRoot"]) / "System32" / "taskkill.exe"
                if not QProcess.startDetached(str(taskkill), ["/PID", str(pid), "/T", "/F"]):
                    process.kill()
                QTimer.singleShot(3000, lambda: process.kill() if self._setup_process is process else None)
            else:
                try:
                    os.killpg(pid, signal.SIGKILL)
                except ProcessLookupError:
                    # Setup may still be starting, before it creates its private session.
                    process.kill()

        self._cancel_setup = stop_setup
        cancel.clicked.connect(stop_setup)

        def output():
            while process.canReadLine():
                details.appendPlainText(bytes(process.readLine()).decode("utf-8", "replace").rstrip())

        def finished(code):
            if self._setup_process is not process:
                return
            output()
            tail = bytes(process.readAllStandardOutput()).decode("utf-8", "replace").strip()
            if tail:
                details.appendPlainText(tail)
            self._setup_process = None
            self._cancel_setup = None
            if staging:
                staging.cleanup()
            cancel.hide()
            success = not cancelled and code == 0 and bool(desktop.solver_settings())
            if cancelled:
                status.setText("Julia setup cancelled. Retry when ready.")
            elif success:
                status.setText("Julia is ready. Start the mesh or computation when needed.")
            else:
                status.setText("Setup failed. Check the details below and retry.")
            close.setText("Close")
            retry.setVisible(not success)
            dialog.setAttribute(Qt.WA_DeleteOnClose)
            if self._closing:
                dialog.close()
                self._finish_close()
            elif not success:
                dialog.show()
            elif not dialog.isVisible():
                self._show_toast("Julia is ready.", "success")
                dialog.deleteLater()

        def failed_to_start(error):
            if error == QProcess.FailedToStart:
                details.appendPlainText(process.errorString())
                finished(-1)

        retry.clicked.connect(dialog.close)
        retry.clicked.connect(self._setup_julia)
        process.readyReadStandardOutput.connect(output)
        process.errorOccurred.connect(failed_to_start)
        process.finished.connect(finished)
        dialog.show()
        process.start(sys.executable, ["-I", "-u", "-X", "utf8", str(GUI_DIR / "desktop.py"), "julia"])

    def start_mesh_generation(self):
        if self.worker is not None:
            return
        case = self._current_case_def()
        if not case.is_ready:
            QMessageBox.warning(self, "Planned Case", "This benchmark is listed but not integrated yet.")
            return
        if not case.mesh_stage_enabled:
            QMessageBox.warning(self, "Mesh Unavailable", "This benchmark builds its mesh during the compute stage.")
            return
        if not self._solver_ready():
            return
        try:
            params = self.collect_params()
            scan_cases = self._collect_scan_cases(case)
        except ValueError as exc:
            QMessageBox.critical(self, "Invalid Input", str(exc))
            return
        run_profile = self._current_state()["run_profile"]

        self._current_state()["log_lines"].clear()
        self._log_reset = True
        self._current_state()["mesh_status"] = "Generating mesh…"
        self.mesh_status_label.setText(self._current_state()["mesh_status"])
        self._show_outline(self.mesh_preview_label)
        self.preview_title.setText("Specimen outline")
        self._start_worker("mesh", params, case, run_profile, scan_cases)

    def start_run(self):
        if self.worker is not None:
            return
        case = self._current_case_def()
        state = self._current_state()
        if not case.is_ready:
            QMessageBox.warning(self, "Planned Case", "This benchmark is listed but not integrated yet.")
            return
        if case.mesh_stage_enabled and (not state["mesh_ready"] or state["mesh_artifact_path"] is None or self._study_mesh_changed()):
            QMessageBox.warning(self, "Mesh Required", "Generate mesh first before running compute.")
            return
        if not self._solver_ready():
            return
        try:
            params = self.collect_params()
            scan_cases = self._collect_scan_cases(case)
        except ValueError as exc:
            QMessageBox.critical(self, "Invalid Input", str(exc))
            return
        run_profile = self._current_state()["run_profile"]

        self._clear_case_compute_outputs(self.current_case, clear_log=True)
        self._apply_case_state_to_ui()
        state = self._current_state()
        state["compute_status"] = "Preparing simulation…"
        self.compute_status_label.setText(state["compute_status"])
        self._start_worker("compute", params, case, run_profile, scan_cases)

    def stop_run(self):
        if self.worker is None:
            return
        if self.active_run_mode == "mesh":
            self.cancel_mesh_button.setEnabled(False)
            self.set_status("Cancelling mesh…")
        self.worker.stop()
        self.stop_button.setEnabled(False)

    def refresh_postprocess_view(self, prefer_latest: bool, debounce=False):
        if self.tabs.currentIndex() != self.post_tab_index:
            self._dirty_views.add("post")
            return
        self._dirty_views.discard("post")
        if debounce:
            self._pending_postprocess_refresh = prefer_latest
            if not self._postprocess_refresh_timer.isActive():
                self._postprocess_refresh_timer.start(POSTPROCESS_REFRESH_DEBOUNCE_MS)
            return
        self._postprocess_refresh_timer.stop()
        self._pending_postprocess_refresh = None
        self._refresh_history_combo(prefer_latest=prefer_latest)
        self._render_postprocess_view(self._current_postprocess_view(), self.history_combo.currentData())

    def export_results(self):
        if self._save_worker or not self.export_results_button.isEnabled():
            return
        state = self._current_state()
        manifest = state["manifest"]
        if manifest is None:
            QMessageBox.warning(self, "No Results", "No result files are available to export for the current case.")
            return
        target = QFileDialog.getExistingDirectory(self, "Select Output Folder", str(REPO_ROOT))
        if not target:
            return
        worker = SaveResultsWorker(manifest, Path(target), self, imported=state.get("imported", False))
        self._save_worker = worker
        self._update_save_button()
        self._save_dialog = QProgressDialog("Copying result files…", "Cancel", 0, 100, self)
        self._save_dialog.setWindowTitle("Save Results")
        self._save_dialog.setAutoClose(False)
        self._save_dialog.setAutoReset(False)
        self._save_dialog.setValue(0)
        self._save_dialog.canceled.connect(worker.requestInterruption)
        worker.progress.connect(self._save_dialog.setValue)
        worker.finished.connect(self._save_finished)
        self._save_dialog.show()
        worker.start()

    def _save_finished(self):
        worker, self._save_worker = self._save_worker, None
        self._save_dialog.hide()
        self._save_dialog.deleteLater()
        worker.deleteLater()
        self._start_next_render()
        if self._closing:
            return
        if worker.error:
            QMessageBox.critical(self, "Save Failed", worker.error)
        elif worker.cancelled:
            self._show_toast("Save cancelled", "warning")
        else:
            QMessageBox.information(self, "Results Saved", f"Saved results to {worker.destination}.")

    def _build_manifest_after_run(self, case):
        manifest = self._build_manifest_from_disk(
            case,
            run_profile=self.active_run_profile,
            run_id=self.active_run_id,
            run_dir_path=self.active_run_dir,
            runtime_params_path=self.runtime_params_path,
        )
        if self.active_run_mode == "mesh":
            paths = [Path(p) for p in manifest.mesh_paths] if manifest else []
            meshes = {p.parent for p in paths if p.suffix == ".msh" and p.stat().st_size}
            previews = {p.parent for p in paths if p.suffix == ".png" and not QImageReader(str(p)).read().isNull()}
            expected = len(self.case_states[case.case_id]["scan_cases"]) or 1
            if len(meshes) != expected or previews != meshes:
                raise ValueError("Missing or unreadable mesh or preview. Generate the mesh again.")
        if manifest is None:
            return None, None
        archived_manifest = run_manifest_path(case.case_id, self.active_run_id)
        write_manifest(archived_manifest, manifest)
        write_manifest(latest_manifest_path(case.case_id), manifest)
        return archived_manifest, manifest

    def on_worker_finished(self, success: bool, case_id: str, run_mode: str, message: str):
        if run_mode == "compute" and STOP_FLAG.exists():
            STOP_FLAG.unlink()

        diagnostics = getattr(self.worker, "diagnostics", None)
        was_stopped = message == "Stopped by user." or bool(getattr(self.worker, "_stop_requested", False))
        case = CASE_DEFINITIONS[case_id]
        state = self.case_states[case_id]
        if was_stopped:
            message = "Mesh cancelled." if run_mode == "mesh" else "Stopped by user."
        elif success:
            try:
                manifest_path, manifest = self._build_manifest_after_run(case)
            except (OSError, ValueError) as exc:
                success, message = False, str(exc)
            else:
                if manifest is not None and manifest_path is not None:
                    if run_mode == "mesh":
                        self._clear_case_compute_outputs(case_id, clear_log=False)
                    self._apply_manifest_to_state(case_id, manifest_path, manifest)
                    self._start_visual_export_worker(case, manifest, manifest_path)
                if run_mode == "mesh":
                    n_cases = len(state["scan_cases"])
                    message = f"Ready\n{n_cases} meshes" if n_cases > 1 else "Ready" + getattr(self.worker, "mesh_count", "")
                else:
                    state["compute_completed"] = True
        if run_mode == "mesh":
            state["mesh_status"] = message if success or was_stopped else "Mesh failed"
        else:
            state["compute_status"] = message if success or was_stopped else "Computation failed"

        self.worker = None
        self.active_case_id = None
        self.active_run_mode = None
        self.active_run_id = None
        self.cleanup_runtime_params()

        if self.current_case == case_id:
            self._apply_case_state_to_ui()
            self._set_idle_state()

        if not success and not was_stopped:
            hint, details = (diagnostics or JuliaDiagnostics()).report(message)
            stage = "Mesh generation" if run_mode == "mesh" else "Computation"
            dialog = QMessageBox(QMessageBox.Critical, f"{stage} failed", "", QMessageBox.Close, self)
            dialog.setTextFormat(Qt.PlainText)
            dialog.setText(message)
            if hint:
                dialog.setInformativeText(hint)
            dialog.setDetailedText(details)
            copy_button = dialog.addButton("Copy Details", QMessageBox.ActionRole)
            report = "\n\n".join(part for part in (hint, details) if part)
            copy_button.clicked.connect(lambda: QApplication.clipboard().setText(report))
            dialog.exec_()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._position_toast()

    def _finish_close(self):
        if self._closing:
            QTimer.singleShot(0, self.close)

    def closeEvent(self, event):
        if self._setup_process:
            self._closing = True
            self._cancel_setup()
            event.ignore()
            return
        if self.worker is not None and self.worker.isRunning():
            self.stop_run()
            event.ignore()
            text = "Cancelling mesh…" if self.active_run_mode == "mesh" else "Stopping the solver…"
            self._show_toast(text, "warning")
            return
        self._closing = True
        self._edit_timer.stop()
        self._cancel_frame_request()
        self._postprocess_refresh_timer.stop()
        self._cancel_stress_job()
        if self._save_worker:
            self._save_worker.requestInterruption()
        self._spatial_queue.clear()
        if self._spatial_reader:
            self._spatial_reader.requestInterruption()
        if self._frame_reader or self._save_worker or self._render_worker or self.visual_export_workers or self._spatial_reader:
            self.centralWidget().setEnabled(False)
            self._show_toast("Finishing background tasks…", "warning")
            event.ignore()
            return
        self.cleanup_runtime_params()
        super().closeEvent(event)

    def _fit_screen(self, screen, initial=False):
        size = screen.availableGeometry().size() if screen else QSize(1360, 900)
        width, height = max(1, size.width() - 32), max(1, size.height() - 60)
        self.setMinimumSize(min(1080, width), min(700, height))
        if initial:
            self.resize(min(1280, width), min(800, height))
        elif not self.isMaximized() and not self.isFullScreen():
            self.resize(min(self.width(), width), min(self.height(), height))

    def _display_changed(self, screen):
        initial = self._display is None
        if self._display is not None:
            try:
                self._display.logicalDotsPerInchChanged.disconnect(self._refresh_dpi)
                self._display.availableGeometryChanged.disconnect(self._refresh_dpi)
            except (RuntimeError, TypeError):
                pass
        self._display = screen
        if screen:
            screen.logicalDotsPerInchChanged.connect(self._refresh_dpi)
            screen.availableGeometryChanged.connect(self._refresh_dpi)
        if not initial and self.isVisible():
            self._refresh_dpi()

    def _refresh_dpi(self, *_):
        self._fit_screen(self._display)
        for viewer in self._viewers:
            viewer._last_render_signature = None
            if viewer.isVisible():
                viewer._schedule_render_pixmap()

    def showEvent(self, event):
        super().showEvent(event)
        handle = self.windowHandle()
        if handle and self._display is None:
            handle.screenChanged.connect(self._display_changed)
            self._display_changed(handle.screen())
        self._position_toast()

    def on_tab_changed(self, index: int):
        if index != self.compute_tab_index:
            self._curve_refresh_timer.stop()
            self._set_progress_value(self._current_state()["progress"], animate=False)
        if self._stress_job:
            self._cancel_stress_job()
        if index != self.post_tab_index:
            self.stress_status.hide()
            self.stress_action.hide()
            if self._pending_postprocess_refresh is not None or self.postprocess_label._loading:
                self._dirty_views.add("post")
            self._cancel_frame_request()
            self._postprocess_refresh_timer.stop()
            self._pending_postprocess_refresh = None
        self._cancel_hidden_reads()
        self.inspector.setCurrentIndex(index)
        if index != self.post_tab_index:
            form = self.mesh_form if index == self.mesh_tab_index else self.compute_form
            if self._study_form is not form:
                self._study_form.removeWidget(self.scan_editor_box)
                form.insertWidget(0, self.scan_editor_box)
                self._study_form = form
                self.scan_editor_box.setVisible(bool(self._current_case_def().scan_editor_kind))
        self._sync_stages()
        self._sync_current_page()


def configure_qt():
    """Use logical coordinates and leave explicit Qt scaling preferences intact."""
    # Some Qt 5 wheels lose non-Latin characters in their embedded plugin path.
    plugins = Path(QtCore.__file__).parent / "Qt5" / "plugins"
    if plugins.is_dir() and str(plugins) not in QApplication.libraryPaths():
        QApplication.addLibraryPath(str(plugins))
    if "QT_ENABLE_HIGHDPI_SCALING" not in os.environ:
        QApplication.setAttribute(Qt.AA_EnableHighDpiScaling)
    QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps)
    if "QT_SCALE_FACTOR_ROUNDING_POLICY" not in os.environ:
        QApplication.setHighDpiScaleFactorRoundingPolicy(Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)


def main():
    configure_qt()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    app = QApplication(sys.argv)
    app_font = QFontDatabase.systemFont(QFontDatabase.GeneralFont)
    if sys.platform != "darwin":
        app_font.setFamilies([app_font.family(), data_family(), "DejaVu Sans"])
    app_font.setPixelSize(APP_FONT_SIZE)
    app.setFont(app_font)
    window = MainWindow()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
