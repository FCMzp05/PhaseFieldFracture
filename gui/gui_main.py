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
from pathlib import Path

import matplotlib as mpl
from PyQt5.QtCore import (
    QEasingCurve,
    QEvent,
    QFile,
    QDir,
    QPointF,
    QSize,
    QRectF,
    QPropertyAnimation,
    QThread,
    QTimer,
    Qt,
    pyqtSignal,
)
from PyQt5.QtGui import (
    QColor, QFontDatabase, QImage, QImageReader, QKeySequence, QPainter, QPainterPath, QPen, QPixmap, QPolygonF,
)
from PyQt5.QtWidgets import (
    QAction,
    QApplication,
    QComboBox,
    QFileDialog,
    QGridLayout,
    QButtonGroup,
    QSplitter,
    QStyle,
    QStyledItemDelegate,
    QHeaderView,
    QHBoxLayout,
    QLabel,
    QLineEdit,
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


GUI_DIR = Path(__file__).resolve().parent
REPO_ROOT = GUI_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from visual import export_visuals
from visual.gui_case_exporters import (
    _compute_protocol_von_mises,
    _triangulation,
    read_csv_table_cached,
    read_mesh_cached,
)

if __package__ in (None, ""):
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
    from run_manifest import RunManifest, dedupe_existing_paths, make_run_id, manifest_file_payloads, write_manifest
else:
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
    from .run_manifest import RunManifest, dedupe_existing_paths, make_run_id, manifest_file_payloads, write_manifest


RESULTS_DIR = GUI_DIR / "gui_results"
MANIFEST_DIR = RESULTS_DIR / "manifests"
RUNS_DIR = RESULTS_DIR / "runs"
VISUAL_EXPORT_DIR = RESULTS_DIR / "visual_exports"
STOP_FLAG = GUI_DIR / "gui_stop.flag"
TRANSIENT_CACHE_PREF_PATH = GUI_DIR / ".gui_cache_pref.json"
DEFAULT_PARAMS_PATH = GUI_DIR / "params_default.json"
PREFERRED_SERIF_FONT_FAMILY = "Times"
SERIF_FONT_FAMILY_CANDIDATES = (
    PREFERRED_SERIF_FONT_FAMILY,
    "Times New Roman",
    "Nimbus Roman No9 L",
    "TeX Gyre Termes",
    "Liberation Serif",
    "DejaVu Serif",
)
APP_FONT_FAMILY = PREFERRED_SERIF_FONT_FAMILY
APP_FONT_SIZE = 13
PLOT_FONT_SIZE = 16
ANIMATION_TOAST_STAY_MS = 2200
LIVE_CURVE_REFRESH_INTERVAL_MS = 120
POSTPROCESS_REFRESH_DEBOUNCE_MS = 16
JULIA_COMMAND = "julia"
DEFAULT_JULIA_THREADS = "2"
TOP_LEVEL_RESULT_PATTERNS = (
    "mesh_*.msh",
    "mesh_*.png",
    "F_u_curve*.csv",
    "F_u_curve*.png",
    "d_final*.png",
    "u_mag_final*.png",
    "u_mag_*.png",
    "von_mises_final*.png",
    "von_mises_*.png",
    "result*.vtu",
    "snap*.png",
)
CASE_HEADER_SUMMARIES = {
    "sent_tension": "Single-edge notched tension benchmark for elastic phase-field fracture under monotonic tensile loading.",
    "sens_shear": "Single-edge notched shear benchmark for elastic phase-field fracture under in-plane shear loading.",
    "tpb_fatigue": "Three-point bending fatigue benchmark for phase-field crack initiation and growth under cyclic loading.",
    "offset_double_notch_fatigue": "Offset double-notch fatigue benchmark for competing crack-path evolution under cyclic loading.",
    "fang_flat_grooved_scan": "Flat grooved scan benchmark for elasto-plastic phase-field fracture with geometry-parameter comparison.",
    "double_notched_monotonic": "Double-notched monotonic benchmark for elasto-plastic fracture response and crack-path competition.",
    "sent_elasto_plastic_fatigue": "Single-edge notched tension fatigue benchmark for elasto-plastic phase-field crack-growth assessment.",
    "ct_elasto_plastic_fatigue": "Compact tension fatigue benchmark for elasto-plastic phase-field crack-growth assessment.",
}
FIELD_PRESENTATION = {
    "W": ("Width W", "mm"), "H": ("Height H", "mm"), "a0": ("Pre-crack a₀", "mm"),
    "h_fine": ("Fine size", "mm"), "h_coarse": ("Coarse size", "mm"),
    "hfc": ("Notch tip size", "mm"), "hf": ("Refined size", "mm"), "h": ("Far-field size", "mm"),
    "h_band": ("Band size", "mm"), "BAND_MARGIN_Y": ("Band margin", "mm"),
    "E": ("Young’s modulus E", "MPa"), "E_mat": ("Young’s modulus E", "GPa"),
    "nu": ("Poisson ratio ν", ""), "nu_mat": ("Poisson ratio ν", ""),
    "sigma_y0": ("Yield stress σ<sub>y0</sub>", "MPa"),
    "H_hard": ("Hardening H", "MPa"), "n": ("Exponent n", ""),
    "Q_inf": ("Saturation Q<sub>∞</sub>", "MPa"), "b": ("Voce rate b", ""),
    "C": ("Backstress C", "MPa"), "gamma": ("Recovery γ", ""),
    "Gc": ("Toughness G<sub>c</sub>", "N/mm"), "GcI": ("Mode I G<sub>cI</sub>", "N/mm"),
    "GcII": ("Mode II G<sub>cII</sub>", "N/mm"),
    "l0": ("Length scale ℓ₀", "mm"), "ls": ("Length scale ℓ<sub>s</sub>", "mm"),
    "lc": ("Length scale ℓ<sub>c</sub>", "mm"), "eta_k": ("Residual stiffness η<sub>k</sub>", ""),
    "alpha_T": ("Threshold α<sub>T</sub>", "MPa"), "eta_plastic": ("Plastic weight β", ""),
    "N_steps_coarse": ("Coarse steps", ""), "du_coarse": ("Coarse Δu", "mm"),
    "du_fine": ("Fine Δu", "mm"), "du_shear": ("Shear Δu", "mm"),
    "u_end": ("End displacement", "mm"), "U_MAX": ("Peak displacement", "mm"),
    "u_total": ("Total displacement", "mm"), "u_max": ("Peak displacement", "mm"),
    "F_MAX_3D": ("Peak force per pin", "N"),
    "R_RATIO": ("Load ratio R", ""), "R_load": ("Load ratio R", ""), "R_LOAD": ("Load ratio R", ""),
    "snapshot_every": ("Snapshot every", "steps"),
    "N_CYCLES": ("Cycles", ""), "MAX_CYCLES": ("Max cycles", ""),
    "N_CYCLES_TOTAL": ("Total cycles", ""), "N_STEPS": ("Load steps", ""),
    "N_STEPS_PER_CYCLE": ("Steps per cycle", ""), "CYCLE_JUMP": ("Cycle jump ΔN", ""),
    "SAVE_CYCLE_INTERVAL": ("Save every", "cycles"), "SAVE_PNG_EVERY": ("Save PNG every", "cycles"),
    "ENABLE_PNG": ("PNG output", ""),
}

mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": list(SERIF_FONT_FAMILY_CANDIDATES),
        "font.size": PLOT_FONT_SIZE,
        "axes.titlesize": PLOT_FONT_SIZE,
        "axes.labelsize": PLOT_FONT_SIZE,
        "xtick.labelsize": PLOT_FONT_SIZE,
        "ytick.labelsize": PLOT_FONT_SIZE,
        "legend.fontsize": PLOT_FONT_SIZE,
        "xtick.direction": "in",
        "ytick.direction": "in",
    }
)


def resolve_qt_serif_font_family() -> str:
    available_families = {family.casefold(): family for family in QFontDatabase().families()}
    for family in SERIF_FONT_FAMILY_CANDIDATES:
        matched_family = available_families.get(family.casefold())
        if matched_family is not None:
            return matched_family
    return APP_FONT_FAMILY


def mesh_file_name(protocol_case_name: str) -> str:
    return f"mesh_{protocol_case_name}.msh"


def mesh_png_name(protocol_case_name: str) -> str:
    return f"mesh_{protocol_case_name}.png"


def curve_csv_name(protocol_case_name: str) -> str:
    return f"F_u_curve_{protocol_case_name}.csv"


def curve_png_name(protocol_case_name: str) -> str:
    return f"F_u_curve_{protocol_case_name}.png"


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


def extract_numeric_suffix(path_like: str | Path) -> int | None:
    match = re.search(r"(\d+)(?=\.[^.]+$)", Path(path_like).name)
    return int(match.group(1)) if match else None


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


def sorted_existing(paths):
    return [path for path in sorted(paths) if path.exists()]


def is_visual_export_view(view_name: str | None) -> bool:
    return (view_name or "") == "Visual Export"


def postprocess_view_display_name(case, view_name: str) -> str:
    if view_name == "Curve":
        if case.curve_kind == "force_displacement":
            return "Force-Displacement Curve"
        if case.curve_kind == "crack_growth":
            return "Crack Growth Curve"
        return "Curve"
    if view_name == "Visual Export":
        return "Results Summary"
    return view_name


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


def purge_transient_gui_results() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    for directory in (MANIFEST_DIR, RUNS_DIR, VISUAL_EXPORT_DIR):
        if directory.exists():
            shutil.rmtree(directory)

    for pattern in TOP_LEVEL_RESULT_PATTERNS:
        for path in RESULTS_DIR.glob(pattern):
            if path.is_file():
                path.unlink()

    if STOP_FLAG.exists():
        STOP_FLAG.unlink()


def load_transient_cache_preference() -> bool:
    if not TRANSIENT_CACHE_PREF_PATH.exists():
        return False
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


class MenuButton(QToolButton):
    def __init__(self):
        super().__init__()
        self.setFocusPolicy(Qt.StrongFocus)
        self.setPopupMode(QToolButton.InstantPopup)

    def paintEvent(self, event):
        super().paintEvent(event)
        draw_chevron(QPainter(self), self.width() - 11, self.height() / 2, True)


class PanelToggle(QToolButton):
    def __init__(self, label, right=False):
        super().__init__()
        self.right = right
        self.setFixedSize(32, 30)
        self.setCheckable(True)
        self.setChecked(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setObjectName("PanelToggle")
        self.setAccessibleName(label)
        self.setToolTip("Show or hide " + label.lower())

    def paintEvent(self, event):
        super().paintEvent(event)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.setPen(QPen(QColor("#424246"), 1.3))
        outline = QRectF(6.5, 7.5, 19, 15)
        if self.isChecked():
            painter.fillRect(QRectF(20 if self.right else 7, 8, 5, 14), QColor("#d4d4d9"))
        painter.drawRoundedRect(outline, 3, 3)
        x = 19.5 if self.right else 12.5
        painter.drawLine(QPointF(x, 8), QPointF(x, 22))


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
        painter.setBrush(QColor("#d6e6fa") if selected else
                         QColor("#e1e2e6") if option.state & QStyle.State_MouseOver else Qt.NoBrush)
        painter.drawRoundedRect(QRectF(r.adjusted(6, 1, -6, -1)), 6, 6)
        font = option.font
        if group:
            font.setPixelSize(12)
            font.setBold(True)
            draw_chevron(painter, r.left()+18, r.center().y()+4, self.parent().isExpanded(index))
        painter.setFont(font)
        painter.setPen(QColor("#5e5e65" if group else "#0057ae" if selected else "#1d1d1f"))
        rect = r.adjusted(31, 6 if group else 0, -10, 0)
        text = painter.fontMetrics().elidedText(index.data(), Qt.ElideRight, rect.width())
        painter.drawText(rect, Qt.AlignVCenter | Qt.AlignLeft, text)
        painter.restore()


class CurveCanvas(FigureCanvas):
    def __init__(self):
        self.figure = Figure(figsize=(5, 3), dpi=96, layout="constrained")
        self.axes = self.figure.add_subplot(111)
        self._x_label, self._y_label = CURVE_AXIS_LABELS["force_displacement"]
        super().__init__(self.figure)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.setMinimumHeight(150)
        self.axes.set_visible(False)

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
            for item in series:
                color = item.get("color") or ("#0066cc" if len(series) == 1 else None)
                ax.plot(item["x"], item["y"], linewidth=1.6, color=color, label=item.get("label", ""))
            ax.grid(True, color="#e7e7ec", linewidth=0.7)
            ax.set_axisbelow(True)
            for side, spine in ax.spines.items():
                spine.set_visible(side in ("bottom", "left"))
                spine.set_color("#a0a0a6")
            ax.tick_params(direction="out", colors="#55555b", labelsize=9, length=3)
            ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5))
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4))
            ax.ticklabel_format(useOffset=False, scilimits=(-3, 4))
            for axis in (ax.xaxis, ax.yaxis):
                axis.get_offset_text().set_fontsize(9)
            if any(item.get("label") for item in series):
                ax.legend(fontsize=9, frameon=False, loc="best")
        ax.set_xlabel(self._x_label, fontsize=10)
        ax.set_ylabel(self._y_label, fontsize=10)
        self.draw_idle()

class SpecimenOutline(QWidget):
    """Draw only the specimen outline before a real mesh is available."""

    def __init__(self, window):
        super().__init__()
        self.workbench = window
        self.setMinimumSize(220, 220)

    def paintEvent(self, event):
        case = self.workbench.current_case
        state = self.workbench.case_states[case]
        params = state["params"]
        row = self.workbench._scan_row() if self is self.workbench.compute_outline else next(iter(state["scan_cases"]), {})
        beam = case == "tpb_fatigue"
        offset = case == "offset_double_notch_fatigue"
        grooved = case == "fang_flat_grooved_scan"
        double = case == "double_notched_monotonic"
        compact = case == "ct_elasto_plastic_fatigue"
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), Qt.white)
        try:
            if compact:
                w, h = 50., 48.
            elif beam:
                w, h = 8., 2.
            elif grooved or offset:
                w, h = 18., 50.
            elif double:
                w, h = 10., 10.
            else:
                w, h = float(params.get("W", 1)), float(params.get("H", 1))
            a = float(params.get("a0", .5))
            r1, r2 = float(row.get("bl_radius_mm", 2.5)), float(row.get("tr_radius_mm", 2))
            yl, yr = float(row.get("y_left_mm", 25)), float(row.get("y_right_mm", 25))
            if not all(0 < v < 1e9 for v in (w, h, a, r1, r2, yl, yr)) or a >= w:
                raise ValueError
        except (TypeError, ValueError):
            p.drawText(self.rect(), Qt.AlignCenter, "Check the specimen dimensions.")
            p.end()
            return

        scale = min((self.width() - 148) / w, (self.height() - 140) / h)
        origin = QPointF((self.width() - scale*w) / 2 + 12, (self.height() + scale*h) / 2 - 16)

        def point(x, y):
            return origin + QPointF(x * scale, -y * scale)

        def dimension(start, end, label):
            p.save()
            p.translate(start)
            if start.x() == end.x():
                p.rotate(-90)
            length = max(abs(end.x()-start.x()), abs(end.y()-start.y()))
            p.setPen(QPen(QColor("#98989d"), 1.0))
            p.drawLine(QPointF(), QPointF(length, 0))
            for x in (0., length):
                p.drawLine(QPointF(x, -5), QPointF(x, 5))
            p.setPen(QColor("#545458"))
            p.drawText(QRectF(length/2-72, 5, 144, 24), Qt.AlignCenter, label)
            p.restore()

        body, cuts = QPainterPath(), QPainterPath()
        body.addRect(QRectF(point(0,h), point(w,0)))
        slits = []
        if double:
            cuts.addEllipse(point(0,0), r1*scale, r1*scale)
            cuts.addEllipse(point(w,h), r2*scale, r2*scale)
        elif grooved:
            for center in (point(0,30), point(18,20)):
                cuts.addEllipse(center, 2.5*scale, 2.5*scale)
        elif beam:
            cuts.addPolygon(QPolygonF([point(3.9,0), point(4,.4), point(4.1,0)]))
        elif compact:
            for y in (13,35):
                cuts.addEllipse(point(8,y), 5*scale, 5*scale)
            base = 14 - 1 / math.tan(math.radians(15))
            cuts.addPolygon(QPolygonF([point(0,23), point(base,23), point(14,24), point(base,25), point(0,25)]))
        elif offset:
            slits = [(point(0,yl), point(2.5,yl)), (point(w,yr), point(15.5,yr))]
        else:
            slits = [(point(0,h/2), point(a,h/2))]

        p.setBrush(QColor("#f8f9fb"))
        p.setPen(QPen(QColor("#525259"), 1.6))
        p.drawPath(body.subtracted(cuts))
        for start, end in slits:
            p.setPen(QPen(QColor("#1d1d1f"), 2.6))
            p.drawLine(start, end)
        if len(slits) == 1:
            start, end = slits[0]
            shift = QPointF(0, min(32, scale*h*.15))
            dimension(start + shift, end + shift, f"a₀ = {a:g} mm")
        dx, dy = QPointF(-45,0), QPointF(0,30)
        dimension(point(0,0)+dy, point(w,0)+dy, f"{w:g} mm")
        dimension(point(0,0)+dx, point(0,h)+dx, f"{h:g} mm")
        p.end()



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
    def paintEvent(self, event):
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
        self._loading = False

        layout = QVBoxLayout(self)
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

        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.setMinimumHeight(100)
        self.setFocusPolicy(Qt.StrongFocus)
        self._zoom_shortcuts = []
        if not self._fixed_fit:
            self._install_zoom_shortcuts()
        self._update_controls()

    def has_image(self) -> bool:
        return not self._base_pixmap.isNull()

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
        self._loading = False
        self._image_version = None
        self.image_label.setPixmap(QPixmap())
        self.image_label.setText(placeholder_text)
        self.image_label.adjustSize()
        self.image_label.unsetCursor()
        self._update_controls()

    def show_loading(self, message):
        self._loading = True
        self._last_render_signature = None
        self.image_label.setText(message)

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
        if not self._loading and self._image_version == version and self._image_group == group:
            return
        keep_view = group is not None and self._image_group == group and self._base_pixmap.size() == pixmap.size()
        self._loading = False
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
        view = self.scroll_area.maximumViewportSize()
        return min(max(1, view.width()-4) / self._base_pixmap.width(),
                   max(1, view.height()-4) / self._base_pixmap.height())

    def _render_pixmap(self):
        if not self.has_image() or self._loading:
            return
        scale = self._current_scale_factor()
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
            key = "⌘" if sys.platform == "darwin" else "Ctrl"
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
        if self._fit_to_view and self.has_image():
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
            command = shlex.join([JULIA_COMMAND, f"--project={REPO_ROOT}", "-e", "using Pkg; Pkg.instantiate()"])
            hint = ("Install the repository dependencies in a terminal using the same Julia depot, "
                    "then retry with JULIA_PROJECT set to this repository.\n\n" + command)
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
            self.status_update.emit(f"Rendering preview…{self.mesh_count}")
        elif line in ("DONE", "Mesh stage completed."):
            self.mesh_done = True

    def run(self):
        mesh = self.run_mode == "mesh"
        cmd = [JULIA_COMMAND, str(self.script_path), str(self.params_path)]
        if not mesh:
            self.status_update.emit(f"Launching {self.script_path.name}…")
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
                message = "Mesh generated." if mesh else "Run completed."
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
            self.status_update.emit("Solver finished.")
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


class StressHistoryWorker(QThread):
    indexed = pyqtSignal(object)
    frame_ready = pyqtSignal(object, int)
    status = pyqtSignal(object, str)

    def __init__(self, manifest, cache_dir, parent=None):
        super().__init__(parent)
        self.case_id = manifest.case_id
        self.run_id = manifest.run_id
        self.sources = tuple(map(Path, manifest.vtk_paths))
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

    def _stress_max(self):
        import numpy as np

        # Preserve the pooled 98th percentile without retaining every mesh or triangulation.
        with tempfile.TemporaryFile() as temp:
            for index in range(len(self.sources)):
                _, values = self._field(index)
                values = np.asarray(values, dtype=np.float64)
                values[np.isfinite(values) & (values > 10.0)].tofile(temp)
                if index % 10 == 0:
                    self.status.emit(self, f"Reading stress fields   {index + 1}/{len(self.sources)}")
            self._check()
            if not temp.tell():
                return 200.0
            temp.flush()
            data = np.memmap(temp, dtype=np.float64, mode="r+")
            percentile = float(np.percentile(data, 98.0, overwrite_input=True))
            del data
            return 200.0 * math.ceil(percentile / 200.0)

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
            key = (self.case_id, self.run_id, self.versions, self.runtime_version, self.young, self.poisson)
            directory = self.cache_dir / hashlib.sha256(repr(key).encode()).hexdigest()[:24]
            directory.mkdir(parents=True, exist_ok=True)
            self.paths = [directory / f"von_mises_{path.stem}.png" for path in self.sources]
            self.indexed.emit(self)
            pending = {i: None for i, path in enumerate(self.paths) if not path.is_file()}
            if not pending:
                return
            norm = mpl.colors.Normalize(0.0, self._stress_max())
            if self._versions() != (self.versions, self.runtime_version):
                raise ValueError("Stress inputs changed. Retry to refresh the figures.")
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

    def __init__(self, manifest, manifest_path, target, parent=None):
        super().__init__(parent)
        self.manifest = RunManifest.from_dict(manifest.to_dict())
        self.manifest_path = manifest_path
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
            for path in root.rglob("*"):
                self._check()
                rel = path.relative_to(root)
                if path.is_symlink():
                    raise ValueError(f"Cannot archive a symbolic link: {rel}")
                if path.is_dir():
                    directories.append(rel)
                else:
                    files[rel] = path
            for path in map(Path, manifest.exported_visual_paths.values()):
                files[Path("visual_exports") / path.name] = path
        else:
            sources = manifest_file_payloads(manifest)
            if self.manifest_path:
                sources.append(Path(self.manifest_path))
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
                    for name in files:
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
        screen = QApplication.primaryScreen()
        if screen is not None:
            area = screen.availableGeometry()
            self.resize(min(1360, area.width() - 40), min(860, area.height() - 60))
        else:
            self.resize(1280, 800)

        self.worker = None
        self.visual_export_workers: dict[tuple[str, str], VisualExportWorker] = {}
        self._render_worker = None
        self._save_worker = None
        self._stress_job = None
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
        self._syncing_selection = False
        self._syncing_run_profile = False
        self._syncing_scan_table = False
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
        self._curve_refresh_timer = QTimer(self)
        self._curve_refresh_timer.setSingleShot(True)
        self._curve_refresh_timer.timeout.connect(self._flush_live_curve_refresh)
        self._postprocess_refresh_timer = QTimer(self)
        self._postprocess_refresh_timer.setSingleShot(True)
        self._postprocess_refresh_timer.timeout.connect(self._flush_postprocess_refresh)
        self._pending_postprocess_refresh: dict[str, object] | None = None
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
        self.toast_label = self._build_toast_label(self.centralWidget())
        self._sync_transient_cache_button()
        self._sync_category_combo()
        self._refresh_case_combo(self.current_category, preferred_case_id=self.current_case)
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
            return format(value, ".15g")
        return str(value)

    def _clone_default_scan_cases(self, case_id: str):
        return [dict(row) for row in self.default_scan_cases.get(case_id, [])]

    def _run_profile_overrides_for_case(self, case_id: str):
        return self.run_profile_overrides.get(case_id, {})

    def _scan_columns_for_case(self, case_id: str):
        case = CASE_DEFINITIONS[case_id]
        return SCAN_EDITOR_SPECS.get(case.scan_editor_kind, ())

    def _default_scan_row(self, case_id: str, row_index: int):
        row = {}
        for column_index, column in enumerate(self._scan_columns_for_case(case_id)):
            if column.input_type == "str":
                row[column.key] = f"case_{row_index + 1}" if column_index == 0 else ""
            else:
                row[column.key] = "0"
        return row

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
            "history_index": {},
            "manifest_path": None,
            "manifest": None,
            "manifest_checked": False,
            "run_id": None,
            "run_dir": None,
            "runtime_params_path": None,
        }

    def _current_case_def(self):
        return CASE_DEFINITIONS[self.current_case]

    def _active_case_def(self):
        return CASE_DEFINITIONS[self.active_case_id or self.current_case]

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
        header.setFixedHeight(54)
        header.setObjectName("HeaderCard")
        top = QHBoxLayout(header)
        top.setContentsMargins(12, 9, 12, 9)
        top.setSpacing(12)

        self.navigator_toggle = PanelToggle("Case navigator")
        self.inspector_toggle = PanelToggle("Inspector", right=True)
        title_area = QHBoxLayout()
        title_area.setSpacing(8)
        title_area.addWidget(self.navigator_toggle)
        self.window_title_label = QLabel()
        self.window_title_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.window_title_label.setObjectName("WindowTitleLabel")
        title_area.addWidget(self.window_title_label, 1)
        self.case_picker = MenuButton()
        self.case_picker.setObjectName("CasePicker")
        self.case_picker.setAccessibleName("Choose a benchmark")
        self.case_picker.setToolTip("Choose a benchmark")
        self.case_picker.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
        self.case_picker.setMenu(QMenu(self.case_picker))
        title_area.addWidget(self.case_picker, 0, Qt.AlignLeft)
        top.addLayout(title_area, 1)

        self.stage_bar = QWidget()
        self.stage_bar.setObjectName("StageBar")
        self.stage_bar.setFixedHeight(34)
        segments = QHBoxLayout(self.stage_bar)
        segments.setContentsMargins(3, 3, 3, 3)
        segments.setSpacing(2)
        self.stages = QButtonGroup(self)
        for index, name in enumerate(("Mesh", "Compute", "Post-Process")):
            button = QPushButton(name)
            button.setCheckable(True)
            button.setFocusPolicy(Qt.StrongFocus)
            button.setObjectName("Stage")
            button.setFixedHeight(28)
            self.stages.addButton(button, index)
            segments.addWidget(button)
        top.addWidget(self.stage_bar, 0, Qt.AlignCenter)

        actions = QHBoxLayout()
        actions.setSpacing(6)
        actions.addStretch(1)
        self.more_button = MenuButton()
        self.more_button.setText("Settings")
        self.more_button.setObjectName("Settings")
        self.more_menu = QMenu(self.more_button)
        self.more_menu.setObjectName("HeaderMenu")
        self.keep_cache_action = QAction("Keep Temp Cache", self)
        self.keep_cache_action.setCheckable(True)
        self.keep_cache_action.toggled.connect(self.on_keep_cache_toggled)
        self.more_menu.addAction(self.keep_cache_action)
        self.more_button.setMenu(self.more_menu)
        actions.addWidget(self.more_button)
        actions.addWidget(self.inspector_toggle)
        top.addLayout(actions, 1)
        layout.addWidget(header)

        self.category_combo = QComboBox(self)
        self.case_combo = QComboBox(self)
        self.category_combo.hide()
        self.case_combo.hide()
        self.category_combo.currentIndexChanged.connect(self.on_category_combo_changed)
        self.case_combo.currentIndexChanged.connect(self.on_case_combo_changed)
        self.navigator = QTreeWidget()
        self.navigator.setHeaderHidden(True)
        self.navigator.setIndentation(0)
        self.navigator.setRootIsDecorated(False)
        self.navigator.setMouseTracking(True)
        self.navigator.setItemDelegate(CaseDelegate(self.navigator))
        self.navigator.setMinimumWidth(190)
        self.navigator.setMaximumWidth(310)
        self.navigator.setAccessibleName("Benchmarks")
        self.navigator.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.navigator.setExpandsOnDoubleClick(False)
        self.case_items = {}
        for category in CATEGORY_ORDER:
            group = QTreeWidgetItem(self.navigator, [CATEGORY_LABELS[category]])
            group.setFlags(Qt.ItemIsEnabled)
            menu = self.case_picker.menu().addMenu(CATEGORY_LABELS[category])
            for case in iter_cases_for_category(category):
                item = QTreeWidgetItem(group, [case.display_name])
                item.setData(0, Qt.UserRole, case.case_id)
                item.setToolTip(0, case.display_name + "\n" + self._case_header_summary(case))
                self.case_items[case.case_id] = item
                menu.addAction(case.display_name, lambda checked=False, row=item: self.navigator.setCurrentItem(row))
            group.setExpanded(True)
        self.navigator.itemClicked.connect(self._navigator_clicked)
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
        self.inspector.setMinimumWidth(316)
        self.inspector.setMaximumWidth(500)
        self.splitter = QSplitter(Qt.Horizontal)
        self.splitter.setHandleWidth(1)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.setOpaqueResize(False)
        self.splitter.addWidget(self.navigator)
        self.splitter.addWidget(self.tabs)
        self.splitter.addWidget(self.inspector)
        self.splitter.setStretchFactor(1, 1)
        self._nav_width, self._inspector_width = 236, 340
        self.splitter.splitterMoved.connect(self._remember_panel_sizes)
        self.navigator_toggle.toggled.connect(self._apply_responsive_layout)
        self.inspector_toggle.toggled.connect(self._apply_responsive_layout)
        layout.addWidget(self.splitter, 1)
        self.setCentralWidget(root)

    def _remember_panel_sizes(self, *_):
        left, center, right = self.splitter.sizes()
        if left:
            self._nav_width = left
        if right:
            self._inspector_width = right
        self._layout_canvas_tools(center)

    def _sync_stages(self):
        for index in range(self.tabs.count()):
            button = self.stages.button(index)
            button.setEnabled(self.tabs.isTabEnabled(index))
            button.setChecked(index == self.tabs.currentIndex())

    def _navigator_clicked(self, item, column):
        if item.childCount():
            item.setExpanded(not item.isExpanded())

    def _select_benchmark(self, item, previous):
        case_id = item.data(0, Qt.UserRole) if item else None
        if not case_id or case_id == self.current_case or self.active_run_mode is not None:
            return
        self.current_category = CASE_DEFINITIONS[case_id].category_id
        self._sync_category_combo()
        self._refresh_case_combo(self.current_category, preferred_case_id=case_id)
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
        heading = DisclosureButton(name)
        body = QWidget()
        rows = QVBoxLayout(body)
        rows.setContentsMargins(0, 0, 0, 0)
        rows.setSpacing(6)
        column.addWidget(heading)
        column.addWidget(body)
        heading.toggled.connect(body.setVisible)
        layout.addWidget(section)
        return section, rows

    def _input_row(self, rows, name, control, unit=None):
        row = QWidget()
        row.setFixedHeight(28)
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(8)
        label = QLabel(name)
        label.setFixedWidth(131)
        label.setBuddy(control)
        control.setAccessibleName(re.sub("<[^>]+>", "", name))
        line.addWidget(label)
        line.addWidget(control, 1)
        suffix = None
        if unit is not None:
            suffix = QLabel(unit)
            suffix.setObjectName("Unit")
            suffix.setFixedWidth(46)
            line.addWidget(suffix)
        rows.addWidget(row)
        return row, suffix

    def _build_fields(self, layout, groups, mesh=False):
        for title, fields in groups:
            section, rows = self._section(layout, "Steps and output" if title == "Smoke" else title)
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
                row.setToolTip(f"{field.label}\n{field.key}")
                self.inputs[field.key] = edit
                self.field_bindings[field.key] = (row, suffix)
                keys.append(field.key)
            self.section_bindings.append((section, keys))

    def _build_mesh_tab(self):
        self.mesh_inspector, form, self.mesh_left_scroll, bottom = self._inspector_panel("Mesh settings")
        self._build_fields(form, MESH_FIELD_SPECS, mesh=True)
        self.generate_mesh_button = QPushButton("Generate Mesh")
        self.generate_mesh_button.setProperty("variant", "primary")
        self.generate_mesh_button.clicked.connect(self.start_mesh_generation)
        self.cancel_mesh_button = QPushButton("Cancel")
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
            action.setFixedWidth(138)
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
        self.specimen_outline = SpecimenOutline(self)
        layout.addWidget(self.specimen_outline, 1)
        layout.addWidget(self.mesh_preview_label, 1)
        return page

    def _build_compute_tab(self):
        self.compute_inspector, form, self.compute_left_scroll, bottom = self._inspector_panel("Compute settings")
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

        self.scan_editor_box, scan_layout = self._section(form, "Parameter scan")
        self.scan_table = QTableWidget(0, 0)
        self.scan_table.verticalHeader().setVisible(False)
        self.scan_table.verticalHeader().setDefaultSectionSize(27)
        self.scan_table.horizontalHeader().setMinimumSectionSize(32)
        self.scan_table.setHorizontalScrollMode(QTableWidget.ScrollPerPixel)
        self.scan_table.setSelectionBehavior(QTableWidget.SelectRows)
        self.scan_table.setSelectionMode(QTableWidget.SingleSelection)
        self.scan_table.setShowGrid(False)
        self.scan_table.setWordWrap(False)
        self.scan_table.itemChanged.connect(self.on_scan_item_changed)
        self.scan_table.itemSelectionChanged.connect(self.on_scan_selection_changed)
        scan_layout.addWidget(self.scan_table)
        self.scan_title = QLineEdit()
        self.scan_title.setFixedHeight(28)
        self.scan_title.setPlaceholderText("Select a row")
        self.scan_title.textEdited.connect(self._edit_scan_title)
        self.scan_title_row, _ = self._input_row(scan_layout, "Case title", self.scan_title)
        scan_buttons = QHBoxLayout()
        scan_buttons.setSpacing(6)
        self.scan_add_button = QPushButton("Add")
        self.scan_remove_button = QPushButton("Remove")
        self.scan_reset_button = QPushButton("Reset")
        self.scan_add_button.clicked.connect(self.on_scan_add_row)
        self.scan_remove_button.clicked.connect(self.on_scan_remove_row)
        self.scan_reset_button.clicked.connect(self.on_scan_reset_default)
        for button in (self.scan_add_button, self.scan_remove_button, self.scan_reset_button):
            scan_buttons.addWidget(button)
        scan_layout.addLayout(scan_buttons)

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
        self.stop_button = QPushButton("Stop")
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
        self.compute_view_title = self._create_section_label("Mesh preview")
        self.compute_view_title.setFixedHeight(44)
        canvas_bar = QHBoxLayout()
        canvas_bar.addWidget(self.compute_view_title, 1)
        self.field_selector = PopupButton()
        self.field_selector.setAccessibleName("Live field")
        self.field_selector.addItems(["Damage", "von Mises stress"])
        self.field_selector.setFixedWidth(160)
        self.field_selector.currentIndexChanged.connect(self._sync_compute_canvas)
        canvas_bar.addWidget(self.field_selector)
        self.compute_mesh = self._create_image_viewer("Mesh preview")
        self.compute_zoom = self._zoom_tools(self.compute_mesh)
        canvas_bar.addWidget(self.compute_zoom)
        layout.addLayout(canvas_bar)
        self.compute_outline = SpecimenOutline(self)
        layout.addWidget(self.compute_outline, 1)
        layout.addWidget(self.compute_mesh, 1)

        self.compute_preview_row = QWidget()
        previews = QHBoxLayout(self.compute_preview_row)
        previews.setContentsMargins(0, 0, 0, 0)
        previews.setSpacing(12)
        self.compute_fields = []
        for title in ("Damage", "Effective von Mises stress"):
            panel = QWidget()
            column = QVBoxLayout(panel)
            column.setContentsMargins(0, 0, 0, 0)
            caption = self._create_control_label(title)
            caption.setAlignment(Qt.AlignCenter)
            column.addWidget(caption)
            viewer = self._create_image_viewer("", surface_variant="borderless", fixed_fit=True)
            column.addWidget(viewer, 1)
            previews.addWidget(panel, 1)
            self.compute_fields.append((panel, viewer, caption))
        self.compute_damage_card, self.damage_label, _ = self.compute_fields[0]
        self.compute_displacement_card, self.displacement_label, _ = self.compute_fields[1]
        layout.addWidget(self.compute_preview_row, 3)
        self.compute_curve_card = QWidget()
        curve = QVBoxLayout(self.compute_curve_card)
        curve.setContentsMargins(0, 0, 0, 0)
        curve.setSpacing(2)
        self.curve_toggle_button = DisclosureButton("Live curve")
        self.curve_toggle_button.toggled.connect(self.toggle_compute_curve_card)
        curve.addWidget(self.curve_toggle_button)
        self.curve_canvas = CurveCanvas()
        self.curve_surface = self.curve_canvas
        curve.addWidget(self.curve_canvas, 1)
        layout.addWidget(self.compute_curve_card, 2)

        self.log_toggle = DisclosureButton("Run log", expanded=False)
        self.log_box = QPlainTextEdit()
        self.log_box.setObjectName("LogPanel")
        self.log_box.setReadOnly(True)
        self.log_box.setMaximumBlockCount(500)
        self.log_box.setFixedHeight(100)
        self.log_box.hide()
        self.log_toggle.toggled.connect(self._toggle_log)
        layout.addWidget(self.log_toggle)
        layout.addWidget(self.log_box)
        for widget in (self.field_selector, self.compute_mesh, self.compute_zoom,
                       self.compute_preview_row, self.compute_curve_card):
            widget.hide()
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
            ("+", "Zoom in", viewer.zoom_in),
            ("Fit", "Fit to window", viewer.fit_to_view),
            ("100%", "Actual size", viewer.show_actual_size),
        ):
            button = QToolButton()
            button.setText(label)
            button.setObjectName("Zoom")
            button.setFixedSize(28 if len(label) == 1 else 38 if label == "Fit" else 48, 26)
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
        layout.setContentsMargins(16, 8, 16, 8)
        layout.setSpacing(6)
        self.postprocess_controls_layout = QGridLayout()
        controls = self.postprocess_controls_layout
        controls.setContentsMargins(0, 0, 0, 0)
        controls.setHorizontalSpacing(12)
        controls.setVerticalSpacing(6)
        self.postprocess_view_combo = PopupButton()
        self.postprocess_view_combo.setAccessibleName("Result view")
        self.postprocess_view_combo.setFixedWidth(180)
        self.postprocess_view_combo.currentTextChanged.connect(self.on_postprocess_view_changed)
        controls.addWidget(self.postprocess_view_combo, 0, 0)
        self.history_combo = PopupButton()
        self.history_combo.setAccessibleName("Result file or scan case")
        self.history_combo.currentIndexChanged.connect(self.on_history_changed)
        self.history_combo.hide()

        self.postprocess_timeline_stack = QWidget()
        timeline = QHBoxLayout(self.postprocess_timeline_stack)
        timeline.setContentsMargins(0, 0, 0, 0)
        timeline.setSpacing(8)
        self.postprocess_timeline_slider = QSlider(Qt.Horizontal)
        self.postprocess_timeline_slider.setRange(0, 0)
        self.postprocess_timeline_slider.setSingleStep(1)
        self.postprocess_timeline_slider.setAccessibleName("Result frame")
        self.postprocess_timeline_slider.setMinimumWidth(80)
        self.postprocess_timeline_slider.valueChanged.connect(self.on_postprocess_timeline_changed)
        self.postprocess_timeline_slider.sliderReleased.connect(self._flush_postprocess_refresh)
        self.postprocess_timeline_value_label = self._create_control_label("")
        self.postprocess_timeline_value_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        timeline.addWidget(self.postprocess_timeline_slider, 1)
        timeline.addWidget(self.postprocess_timeline_value_label, 1)
        self.postprocess_timeline_stack.hide()
        self.postprocess_choices = QWidget()
        choices = QHBoxLayout(self.postprocess_choices)
        choices.setContentsMargins(0, 0, 0, 0)
        choices.setSpacing(0)
        choices.addWidget(self.history_combo)
        choices.addWidget(self.postprocess_timeline_stack)
        controls.addWidget(self.postprocess_choices, 0, 1)
        controls.setColumnStretch(1, 1)
        self.postprocess_label = self._create_image_viewer("Choose a result")
        self.post_zoom = self._zoom_tools(self.postprocess_label)
        controls.addWidget(self.post_zoom, 0, 2)
        self.export_results_button = QPushButton("Save Results")
        self.export_results_button.setFixedHeight(28)
        self.export_results_button.clicked.connect(self.export_results)
        controls.addWidget(self.export_results_button, 0, 3)
        self._post_wrapped = False
        layout.addLayout(controls)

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
        metadata = QHBoxLayout()
        self.postprocess_detail_label = QLabel("")
        self.vtk_label = QLabel("")
        for label in (self.postprocess_detail_label, self.vtk_label):
            label.setObjectName("MetaCard")
            label.setTextInteractionFlags(Qt.TextSelectableByMouse)
            label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
            metadata.addWidget(label, 1)
        self.stress_status = self._create_control_label("")
        self.stress_status.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.stress_action = QPushButton("Cancel")
        self.stress_action.clicked.connect(self._stress_action_clicked)
        self.stress_status.hide()
        self.stress_action.hide()
        metadata.addWidget(self.stress_status, 2)
        metadata.addWidget(self.stress_action)
        self.vtk_label.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        layout.addLayout(metadata)
        return page

    def _build_toast_label(self, parent: QWidget):
        label = QLabel(parent)
        label.setObjectName("ToastLabel")
        label.setWordWrap(True)
        label.hide()
        return label

    def _create_image_viewer(self, text: str, *, surface_variant: str = "framed", fixed_fit: bool = False):
        return ImagePreviewWidget(text, surface_variant=surface_variant, fixed_fit=fixed_fit, caches=self._image_caches)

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
            QWidget#HeaderCard {background: #f5f5f7; border-bottom: 1px solid #d2d2d7;}
            QTabWidget, QTabBar {border: none; background: white;}
            QTreeWidget {
                background: #ececef; border: none; padding: 6px 2px; outline: none;
            }
            QSplitter::handle {background: #d2d2d7;}
            QSplitter::handle:hover {background: #0066cc;}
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
                color: #1d1d1f; background: white; selection-background-color: #d6e6fa;
                selection-color: #1d1d1f; border: 1px solid #d2d2d7; border-radius: 5px;
            }
            QLineEdit {padding: 0 7px;}
            QComboBox {padding: 0 24px 0 8px;}
            QComboBox::drop-down {width: 0; border: none;}
            QComboBox::down-arrow {image: none; width: 0; height: 0;}
            QComboBox QAbstractItemView {
                color: #1d1d1f; background: white; selection-background-color: #0066cc; selection-color: white;
            }
            QPlainTextEdit#LogPanel {font-size: 12px; padding: 4px; background: #f8f8fa;}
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
            QToolButton#PanelToggle {padding: 4px 6px;}
            QToolButton::menu-indicator {image: none; width: 0;}
            QToolButton#CasePicker, QToolButton#Settings {padding-right: 20px;}
            QToolButton#CasePicker {font-weight: 600; font-size: 14px;}
            QToolButton#Settings {color: #515157;}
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
                padding: 0 18px; border: 1px solid transparent; background: transparent;
                color: #45454b; font-weight: 500; border-radius: 6px;
            }
            QPushButton#Stage:hover {background: #eeeeef;}
            QPushButton#Stage:disabled {color: #83838b;}
            QPushButton#Stage:checked {
                color: #005cb8; background: white; font-weight: 600; border-color: #d4d4d9;
            }
            QPushButton#Stage:focus, QPushButton#Disclosure:focus, QToolButton:focus, QPushButton:focus,
            QLineEdit:focus, QComboBox:focus, QPlainTextEdit:focus, QTableWidget:focus {border-color: #0066cc;}
            QMenu {background: white; color: #1d1d1f; padding: 4px;}
            QMenu::item {padding: 5px 22px; border-radius: 4px;}
            QMenu::item:selected {background: #0066cc; color: white;}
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
        self._apply_responsive_layout()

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

    def _apply_responsive_layout(self):
        if not hasattr(self, "splitter"):
            return
        index = self.tabs.currentIndex()
        width = self.width()
        self._sync_stages()
        show_nav = self.navigator_toggle.isChecked() and width >= 1020
        self.navigator_toggle.setVisible(width >= 1020)
        self.navigator.setVisible(show_nav)
        self.case_picker.setVisible(not show_nav)
        self.window_title_label.setVisible(show_nav)
        self.inspector_toggle.setVisible(index != self.post_tab_index)
        show_inspector = index != self.post_tab_index and self.inspector_toggle.isChecked()
        if index != self.post_tab_index:
            self.inspector.setCurrentIndex(index)
        self.inspector.setVisible(show_inspector)
        left = min(self._nav_width, max(210, width-855)) if show_nav else 0
        right = min(self._inspector_width, max(316, width-left-440)) if show_inspector else 0
        center = max(260, width-left-right-int(bool(left))-int(bool(right)))
        self.splitter.setSizes([left, center, right])
        self._layout_canvas_tools(center)
        self._update_case_title()

    def _update_case_title(self):
        name = self._current_case_def().display_name
        self.window_title_label.setText(name)
        self.window_title_label.setToolTip(self._case_header_summary(self._current_case_def()))
        max_width = max(90, (self.width()-self.stage_bar.sizeHint().width())//2-96)
        self.case_picker.setText(self.case_picker.fontMetrics().elidedText(name, Qt.ElideRight, max_width))
        self.case_picker.setToolTip(name + "\nChoose a benchmark")

    def _layout_canvas_tools(self, center):
        if self.tabs.currentIndex() == self.compute_tab_index:
            self._sync_compute_canvas(center=center)
        if self.tabs.currentIndex() != self.post_tab_index:
            return
        has_choices = not self.history_combo.isHidden() or not self.postprocess_timeline_stack.isHidden()
        wrap = center < 850 and has_choices
        if wrap != self._post_wrapped:
            controls = self.postprocess_controls_layout
            controls.removeWidget(self.postprocess_choices)
            if wrap:
                controls.addWidget(self.postprocess_choices, 1, 0, 1, 4)
            else:
                controls.addWidget(self.postprocess_choices, 0, 1)
            self._post_wrapped = wrap

    def _scan_row(self):
        rows = self._current_state()["scan_cases"]
        index = max(0, self.scan_table.currentRow())
        return rows[index] if index < len(rows) else {}

    def _compute_mesh_path(self, state):
        if not self._current_case_def().scan_editor_kind:
            return state["mesh_preview_path"]
        row = self._scan_row()
        name = row.get("tag") or row.get("label")
        manifest = state["manifest"]
        if manifest and name:
            return next((Path(p) for p in manifest.mesh_paths
                         if p.endswith(".png") and Path(p).parent.name == name and Path(p).is_file()), None)

    def _sync_compute_canvas(self, *_, center=None):
        if self.tabs.currentIndex() != self.compute_tab_index:
            return
        state = self._current_state()
        has_curve = bool(state["curve_x"] and state["curve_y"])
        damage = self.damage_label.has_image()
        stress = self.displacement_label.has_image()
        fields = damage or stress
        waiting = not fields and (not has_curve or self._compute_curve_collapsed)
        mesh = self._compute_mesh_path(state) if waiting else None
        if mesh:
            self.compute_mesh.set_image(Path(mesh), "Mesh preview")
        has_mesh = bool(mesh and self.compute_mesh.has_image())
        self.compute_outline.setVisible(waiting and not has_mesh)
        self.compute_mesh.setVisible(waiting and has_mesh)
        self.compute_zoom.setVisible(waiting and has_mesh)
        self.compute_preview_row.setVisible(fields)
        width = self.tabs.width() if center is None else center
        switch = damage and stress and width < 620
        self.field_selector.setVisible(switch)
        for i, (panel, viewer, caption) in enumerate(self.compute_fields):
            panel.setVisible(viewer.has_image() and (not switch or i == self.field_selector.currentIndex()))
            caption.setVisible(damage and stress and not switch)
        if waiting:
            title = "Mesh preview" if has_mesh else "Specimen outline"
        elif damage and stress:
            title = "Live fields" if self.active_run_mode == "compute" else "Fields"
        elif fields:
            title = "Damage" if damage else "Effective von Mises stress"
        else:
            title = ""
        self.compute_view_title.setText(title)
        self.compute_view_title.setVisible(bool(title))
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
        hint = ("Mesh and compute files are kept between sessions." if enabled
                else "Temporary mesh and compute files are cleared when the app closes.")
        self.keep_cache_action.setToolTip(hint)
        self.more_menu.setToolTipsVisible(True)
        self.more_button.setToolTip("Settings\n" + hint)

    def on_keep_cache_toggled(self, checked: bool):
        self.keep_transient_results = bool(checked)
        write_transient_cache_preference(self.keep_transient_results)
        self._sync_transient_cache_button()
        self._show_toast(
            "Temporary cache retention enabled." if self.keep_transient_results else "Temporary cache retention disabled.",
            "success" if self.keep_transient_results else "warning",
        )

    def _sync_category_combo(self):
        self._syncing_selection = True
        self.category_combo.clear()
        for category_id in CATEGORY_ORDER:
            self.category_combo.addItem(CATEGORY_LABELS[category_id], category_id)
        index = self.category_combo.findData(self.current_category)
        if index >= 0:
            self.category_combo.setCurrentIndex(index)
        self._syncing_selection = False

    def _refresh_case_combo(self, category_id: str, preferred_case_id: str | None = None):
        self._syncing_selection = True
        self.case_combo.clear()
        cases = iter_cases_for_category(category_id)
        for case in cases:
            self.case_combo.addItem(case.display_name, case.case_id)
        target_case = preferred_case_id or first_case_for_category(category_id).case_id
        index = self.case_combo.findData(target_case)
        if index < 0 and self.case_combo.count():
            index = 0
        if index >= 0:
            self.case_combo.setCurrentIndex(index)
            self.current_case = self.case_combo.currentData()
        self._syncing_selection = False

    def _load_manifest_file(self, manifest_path: Path | None):
        if manifest_path is None or not manifest_path.exists():
            return None
        try:
            payload = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest = RunManifest.from_dict(payload)
        except (OSError, ValueError, TypeError, KeyError, AttributeError):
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
            self._apply_manifest_to_state(case_id, manifest_path, manifest)
            runtime = Path(manifest.runtime_params_path) if manifest.runtime_params_path else None
            saved = load_runtime_param_map(runtime)
            if saved:
                for key in state["params"].keys() & saved.keys():
                    state["params"][key] = self._format_value(saved[key])
                if case.protocol_case_name:
                    state["split"] = saved.get("split", "spectral")
                elif case.scan_editor_kind:
                    rows = json.loads(runtime.read_text(encoding="utf-8")).get("scan_cases", [])
                    if rows:
                        state["scan_cases"] = [{k: self._format_value(v) for k, v in row.items()} for row in rows]
            elif case.protocol_case_name:
                state["mesh_ready"] = False
                state["mesh_status"] = "Saved inputs unavailable. Regenerate this mesh before computing."
        else:
            state["manifest_checked"] = True

    def _load_manifests_from_disk(self):
        for case in CASE_REGISTRY:
            manifest_path, manifest = self._load_saved_manifest_for_case(case)
            if manifest is not None and manifest_path is not None:
                self._apply_manifest_to_state(case.case_id, manifest_path, manifest)
            else:
                self.case_states[case.case_id]["manifest_checked"] = True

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
        self.export_results_button.setEnabled(not busy and not preparing)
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
                self.refresh_postprocess_view(prefer_latest=True, animate=False)

    def _apply_manifest_to_state(self, case_id: str, manifest_path: Path, manifest: RunManifest):
        state = self.case_states[case_id]
        case = CASE_DEFINITIONS[case_id]
        state["history_index"].clear()
        state["manifest_path"] = manifest_path
        state["manifest"] = manifest
        state["manifest_checked"] = True
        state["run_profile"] = normalize_run_profile(manifest.run_profile, fallback="full")
        state["run_id"] = manifest.run_id
        state["run_dir"] = manifest.run_dir or None
        state["runtime_params_path"] = manifest.runtime_params_path or None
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
        if case.result_profile.startswith("protocol_") or has_displacement:
            views.append("Displacement")
        has_von_mises = bool(state["latest_von_mises_path"]) or bool(manifest and manifest.von_mises_paths)
        if case.result_profile.startswith("protocol_") and (has_von_mises or bool(manifest and manifest.vtk_paths)):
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
                x_values.append(float(row[x_index]))
                y_values.append(float(row[y_index]))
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
        manifest = self.case_states[case_id]["manifest"]
        native_output_dir = Path(manifest.native_output_dir) if manifest is not None and manifest.native_output_dir else None
        if native_output_dir is not None and path.parent != native_output_dir:
            return path.parent.name
        stem = path.stem
        for prefix in ("force_displacement_", "history_"):
            if stem.startswith(prefix):
                stem = stem[len(prefix):]
        return stem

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
        for path in self._comparison_curve_paths(case_id):
            x_values, y_values = self._load_xy_from_csv(path, x_column, y_column)
            if not x_values or not y_values:
                continue
            series.append(
                {
                    "x": x_values,
                    "y": y_values,
                    "label": self._series_label_for_path(case_id, path),
                }
            )
        return series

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
        self.postprocess_table.setHorizontalHeaderLabels(headers)
        for row_index, row in enumerate(body):
            for column_index, value in enumerate(row):
                self.postprocess_table.setItem(row_index, column_index, QTableWidgetItem(value))

    def _active_field_keys(self, case_id: str):
        return CASE_DEFINITIONS[case_id].editable_field_keys

    def _field_is_applicable(self, field_key: str, case_id: str) -> bool:
        return field_key in CASE_DEFINITIONS[case_id].editable_field_keys

    def _sync_visible_fields(self, animate_sections: bool = False):
        case = self._current_case_def()
        visible = set(case.editable_field_keys)
        for key, (row, unit) in self.field_bindings.items():
            row.setVisible(key in visible)
            if key == "Gc":
                text = "kN/mm" if case.category_id == "elastic_fatigue" else "N/mm"
                unit.setText(text)
                row.setToolTip(f"Fracture toughness ({text})\nGc")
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
        case = CASE_DEFINITIONS[case_id]
        columns = self._scan_columns_for_case(case_id)
        rows = self.case_states[case_id]["scan_cases"]
        self._syncing_scan_table = True
        self.scan_table.clear()
        self.scan_table.setRowCount(len(rows))
        self.scan_table.setColumnCount(len(columns))
        short = {"label": "Case", "tag": "Name", "h_ratio": "H/E",
                 "y_left_mm": "Left y (mm)", "y_right_mm": "Right y (mm)",
                 "bl_radius_mm": "r₁", "tr_radius_mm": "r₂", "u_total_mm": "u", "left_scale": "Ratio"}
        self.scan_table.setHorizontalHeaderLabels([short.get(c.key, c.label) for c in columns])
        double = case.scan_editor_kind == "double_notched_scan"
        self.scan_title_row.setVisible(double)
        header = self.scan_table.horizontalHeader()
        for col, column in enumerate(columns):
            self.scan_table.setColumnHidden(col, column.key == "title")
            self.scan_table.horizontalHeaderItem(col).setToolTip(column.label)
            mode = QHeaderView.ResizeToContents if double and col == 0 else QHeaderView.Stretch
            header.setSectionResizeMode(col, mode)
        for row_index, row in enumerate(rows):
            for column_index, column in enumerate(columns):
                item = QTableWidgetItem(row.get(column.key, ""))
                item.setToolTip(item.text())
                if column.input_type != "str":
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.scan_table.setItem(row_index, column_index, item)
        self.scan_table.setFixedHeight(32 + 28 * max(1, min(5, len(rows))))
        self._syncing_scan_table = False
        if rows:
            self.scan_table.selectRow(0)
        self.on_scan_selection_changed()

    def _edit_scan_title(self, text):
        row = self.scan_table.currentRow()
        if row >= 0 and self._current_case_def().scan_editor_kind == "double_notched_scan":
            self.scan_table.item(row, 1).setText(text)

    def _update_scan_editor_enabled_state(self):
        case = self._current_case_def()
        enabled = self.active_run_mode is None and case.is_ready and bool(case.scan_editor_kind)
        self.run_profile_box.setEnabled(self.active_run_mode is None and case.is_ready)
        self.run_profile_combo.setEnabled(self.active_run_mode is None and case.is_ready)
        self.scan_table.setEnabled(enabled)
        self.scan_title.setEnabled(enabled and self.scan_table.currentRow() >= 0)
        self.scan_add_button.setEnabled(enabled)
        self.scan_reset_button.setEnabled(enabled)
        self.scan_remove_button.setEnabled(enabled and self.scan_table.currentRow() >= 0)

    def _apply_case_params_to_inputs(self, case_id: str, animate_sections: bool = False):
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
        self._log_reset = self._log_reset or self._log_case != self.current_case
        self._postprocess_refresh_timer.stop()
        self._pending_postprocess_refresh = None
        self._curve_refresh_timer.stop()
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
            self._set_label_image(self.mesh_preview_label, self._current_state()["mesh_preview_path"], self._mesh_placeholder())
        elif page == self.compute_tab_index:
            if "fields" in self._dirty_views:
                self._refresh_compute_live_previews()
            if "curve" in self._dirty_views:
                self._flush_live_curve_refresh()
            self._flush_log()
        elif page == self.post_tab_index and "post" in self._dirty_views:
            self.refresh_postprocess_view(prefer_latest=False, animate=False)

    def _update_input_enabled_state(self):
        case = self._current_case_def()
        inputs_enabled = self.active_run_mode is None and case.is_ready
        self.case_picker.setEnabled(self.active_run_mode is None)
        self.navigator.setEnabled(self.active_run_mode is None)
        self.category_combo.setEnabled(self.active_run_mode is None)
        self.case_combo.setEnabled(self.active_run_mode is None)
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
            self.tabs.setTabEnabled(self.post_tab_index, mesh_ready)
            if not mesh_ready and self.tabs.currentIndex() != self.mesh_tab_index and self.active_run_mode is None:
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
        self.inspector_toggle.setEnabled(True)
        self.generate_mesh_button.show()
        self.cancel_mesh_button.hide()
        self.cancel_mesh_button.setEnabled(False)
        self.run_button.setEnabled(case.is_ready and (not case.mesh_stage_enabled or state["mesh_ready"]))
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
        if run_mode == "mesh":
            self.inspector_toggle.setChecked(True)
            self.inspector_toggle.setEnabled(False)
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(run_mode == "compute")
        if run_mode == "mesh":
            self.tabs.setTabEnabled(self.compute_tab_index, False)
        self.tabs.setTabEnabled(self.post_tab_index, False)
        self.tabs.setCurrentIndex(self.mesh_tab_index if run_mode == "mesh" else self.compute_tab_index)
        self._sync_stages()
        self._sync_compute_canvas()

    def _show_outline(self, visible):
        self.specimen_outline.setVisible(visible)
        self.mesh_preview_label.setVisible(not visible)
        scan = " (first case)" if self._current_state()["scan_cases"] else ""
        self.mesh_zoom.setVisible(not visible and self.mesh_preview_label.has_image())
        self.preview_title.setText("Specimen outline" + scan if visible else "Mesh preview")
        if visible:
            self.specimen_outline.update()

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

    def _set_label_image(self, label: ImagePreviewWidget, image_path: Path | None, placeholder: str, animate=False):
        label.set_image(image_path, placeholder)
        if label is self.mesh_preview_label:
            self._show_outline(not label.has_image())

    def _refresh_compute_live_previews(self):
        if self.tabs.currentIndex() != self.compute_tab_index:
            self._dirty_views.add("fields")
            return
        self._dirty_views.discard("fields")
        state = self._current_state()
        self._set_label_image(self.damage_label, state["latest_damage_path"], self._damage_placeholder(), animate=False)
        self._set_label_image(
            self.displacement_label,
            state["latest_von_mises_path"],
            "Run compute to view the Von Mises contour.",
            animate=False,
        )

        self._sync_compute_canvas()

    def _timeline_label_text(self, view_name: str, path: Path, frame_index: int, frame_count: int):
        step_value = extract_numeric_suffix(path)
        if view_name in {"Damage", "Displacement", "Von Mises"}:
            frame_label = f"Frame {frame_index + 1}/{frame_count}"
            if step_value is not None:
                return f"{frame_label} | Step {step_value}"
            return f"{frame_label} | {path.name}"
        if frame_count <= 1:
            return path.name
        return f"Item {frame_index + 1}/{frame_count} | {path.name}"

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
            text = self._timeline_label_text(view_name, path, index, count)
            self.postprocess_timeline_value_label.setText(text)
            self.postprocess_timeline_value_label.setToolTip(text)
        self.postprocess_timeline_stack.setVisible(visible)
        self.history_combo.setVisible(count > 1 and not visible)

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
                self.refresh_postprocess_view(False, animate=False, debounce=True)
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
        if version and self._image_caches[0].get(version) is None:
            self._request_frame(version, self._frame_token)

    def _show_history_image(self, view_name, path, placeholder):
        viewer = self.postprocess_label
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
        self.post_zoom.setVisible(self.postprocess_stack.currentWidget() is self.postprocess_label and self.postprocess_label.has_image())
        self._update_postprocess_meta_cards(view_name)
        self._layout_canvas_tools(self.tabs.width())

    def _visible_image_path(self, view_name: str):
        state = self._current_state()
        if view_name == "Mesh":
            path = self.history_combo.currentData()
            return (Path(path) if path else state["mesh_preview_path"]), self._mesh_placeholder()
        if view_name == "Damage":
            path = self.history_combo.currentData()
            return (Path(path), self._damage_placeholder()) if path else (state["latest_damage_path"], self._damage_placeholder())
        if view_name == "Displacement":
            path = self.history_combo.currentData()
            return (Path(path), self._displacement_placeholder()) if path else (state["latest_displacement_path"], self._displacement_placeholder())
        if view_name == "Von Mises":
            path = self.history_combo.currentData()
            if path:
                return Path(path), self._von_mises_placeholder()
            return None, self._von_mises_placeholder()
        if view_name == "Visual Export":
            path = self.history_combo.currentData()
            return (Path(path), self._visual_placeholder()) if path else (None, self._visual_placeholder())
        return None, "Post-process output will appear here."

    def _postprocess_detail_text(self, view_name: str, selected_path: str | None):
        if view_name == "Summary Table":
            return f"Summary Table: {Path(selected_path).name}" if selected_path else "Scan summary table will appear here."
        if view_name == "Comparison Curve":
            series = self._comparison_curve_series(self.current_case)
            if series:
                labels = ", ".join(item["label"] for item in series)
                return f"Comparison Curve: {len(series)} Series [{labels}]"
            return "Comparison curves will appear here."
        if view_name == "Visual Export" and selected_path:
            return f"Results Summary: {Path(selected_path).name}"
        if view_name == "Von Mises" and selected_path:
            return f"Von Mises: {Path(selected_path).name}"
        if selected_path:
            return f"{view_name}: {Path(selected_path).name}"
        placeholders = {
            "Mesh": self._mesh_placeholder(),
            "Damage": self._damage_placeholder(),
            "Displacement": self._displacement_placeholder(),
            "Von Mises": self._von_mises_placeholder(),
            "Curve": f"{postprocess_view_display_name(self._current_case_def(), 'Curve')} data will appear here.",
            "Summary Table": "Scan summary table will appear here.",
            "Comparison Curve": "Comparison curves will appear here.",
            "Visual Export": self._visual_placeholder(),
        }
        return placeholders.get(view_name, "Post-process output will appear here.")

    def _von_mises_cache_dir(self, case_id: str) -> Path | None:
        state = self.case_states[case_id]
        run_dir_value = state.get("run_dir")
        if not run_dir_value:
            return None
        return Path(run_dir_value) / "postprocess_cache" / "effective_von_mises"

    def _cancel_stress_job(self):
        worker, self._stress_job = self._stress_job, None
        if worker:
            self.case_states[worker.case_id]["history_index"].pop("Von Mises", None)
            if self._render_worker is worker:
                worker.requestInterruption()
            else:
                worker.deleteLater()
            self._dirty_views.add("post")
            self._update_save_button()
        self.stress_status.hide()
        self.stress_action.hide()

    def _stress_action_clicked(self):
        if self._stress_job:
            self._cancel_stress_job()
            self._stress_failure("Rendering cancelled")
        else:
            self._current_state()["history_index"].pop("Von Mises", None)
            self.refresh_postprocess_view(False, animate=False)

    def _stress_failure(self, message):
        self._cancel_frame_request()
        self._stress_version = None
        self.stress_action.setText("Retry")
        self.stress_action.show()
        self.stress_status.setText(message)
        self.stress_status.setToolTip(message)
        self.stress_status.show()
        self.postprocess_label.clear_image("Stress history unavailable")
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
        state["history_index"].pop("Von Mises", None)
        state["history_selection"]["Von Mises"] = str(worker.paths[worker.selected])
        self.refresh_postprocess_view(False, animate=False)

    def _stress_frame_ready(self, worker, index):
        if worker is self._stress_job and self.history_combo.currentIndex() == index:
            self.refresh_postprocess_view(False, animate=False)

    def _stress_finished(self, worker):
        self._stress_job = None
        if worker.error:
            self._current_state()["history_index"].pop("Von Mises", None)
            self._stress_failure(worker.error)
        else:
            self.stress_status.hide()
            self.stress_action.hide()
            if self.postprocess_label._loading and not self._frame_reader:
                self.refresh_postprocess_view(False, animate=False)

    def _ensure_von_mises_history(self, case_id: str):
        state = self.case_states[case_id]
        manifest = state["manifest"]
        cache_dir = self._von_mises_cache_dir(case_id)
        if not cache_dir or not manifest or not manifest.vtk_paths or self._closing:
            return []
        if case_id != self.current_case or not CASE_DEFINITIONS[case_id].result_profile.startswith("protocol_"):
            return []
        if self._stress_job:
            return self._stress_job.paths
        worker = StressHistoryWorker(manifest, cache_dir, self)
        selected = state["history_selection"].get("Von Mises")
        if selected:
            worker.selected = next((i for i, path in enumerate(worker.sources)
                                    if Path(selected).stem == "von_mises_" + path.stem), worker.selected)
        self._stress_job = worker
        self._stress_version = None
        self.stress_action.setText("Cancel")
        self.stress_action.show()
        self.stress_status.show()
        self._stress_status_changed(worker, "Preparing stress history…")
        worker.indexed.connect(self._stress_indexed)
        worker.frame_ready.connect(self._stress_frame_ready)
        worker.status.connect(self._stress_status_changed)
        self._start_next_render()
        return []

    def _history_paths_for_case(self, case_id: str, view_name: str):
        state = self.case_states[case_id]
        if view_name == "Mesh":
            if state["manifest"]:
                return [Path(p) for p in state["manifest"].mesh_paths if p.endswith(".png") and Path(p).is_file()]
            return [state["mesh_preview_path"]] if state["mesh_preview_path"] else []
        manifest = state["manifest"]
        if manifest is None:
            if view_name == "Visual Export":
                return [Path(path) for path in state["visual_export_paths"].values() if Path(path).exists()]
            return []
        if view_name == "Damage":
            paths = [Path(path) for path in manifest.snapshot_paths]
            final_damage = state["latest_damage_path"]
            if final_damage and final_damage not in paths:
                paths.append(final_damage)
            return [path for path in paths if path.exists()]
        if view_name == "Displacement":
            paths = [Path(path) for path in manifest.displacement_paths]
            latest_displacement = state["latest_displacement_path"]
            if latest_displacement and latest_displacement not in paths:
                paths.append(latest_displacement)
            return [path for path in paths if path.exists()]
        if view_name == "Von Mises":
            paths = [Path(path) for path in manifest.von_mises_paths]
            latest_von_mises = state["latest_von_mises_path"]
            if latest_von_mises and latest_von_mises not in paths:
                paths.append(latest_von_mises)
            existing_paths = [path for path in paths if path.exists()]
            if existing_paths and (len(existing_paths) == len(paths) or not manifest.vtk_paths):
                return existing_paths
            return self._ensure_von_mises_history(case_id)
        if view_name == "Curve":
            return [Path(path) for path in manifest.curve_csv_paths if Path(path).exists()]
        if view_name == "Summary Table":
            summary_csv = self._summary_csv_path(case_id)
            return [summary_csv] if summary_csv is not None else []
        if view_name == "Visual Export":
            return [Path(path) for path in state["visual_export_paths"].values() if Path(path).exists()]
        return []

    def _update_postprocess_meta_cards(self, view_name: str):
        latest_vtk = self._current_state()["latest_vtk_path"]
        show_vtk = bool(latest_vtk) and not is_visual_export_view(view_name)
        self.vtk_label.setVisible(show_vtk)
        if show_vtk and self.vtk_label.toolTip() != str(latest_vtk):
            self.vtk_label.setText(Path(latest_vtk).name)
            self.vtk_label.setToolTip(str(latest_vtk))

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
        self.curve_canvas.set_curve_kind(self._current_case_def().curve_kind)
        if state["curve_x"] or self.curve_canvas.axes.lines:
            self.curve_canvas.update_curve(state["curve_x"], state["curve_y"])
        self._sync_compute_canvas()

    def _schedule_postprocess_refresh(self, prefer_latest: bool, animate: bool):
        self._pending_postprocess_refresh = {"prefer_latest": prefer_latest, "animate": animate}
        if not self._postprocess_refresh_timer.isActive():
            self._postprocess_refresh_timer.start(POSTPROCESS_REFRESH_DEBOUNCE_MS)

    def _flush_postprocess_refresh(self):
        self._postprocess_refresh_timer.stop()
        pending = self._pending_postprocess_refresh
        self._pending_postprocess_refresh = None
        if pending is None:
            return
        self._execute_postprocess_refresh(
            prefer_latest=bool(pending["prefer_latest"]),
            animate=bool(pending["animate"]),
        )

    def _execute_postprocess_refresh(self, prefer_latest: bool, animate: bool):
        self._refresh_history_combo(prefer_latest=prefer_latest)
        view_name = self._current_postprocess_view()
        selected_path = self.history_combo.currentData()
        self._render_postprocess_view(view_name, selected_path)

    def _refresh_history_combo(self, prefer_latest: bool):
        view = self._current_postprocess_view()
        state = self._current_state()
        manifest = state["manifest"]
        source = getattr(manifest, {
            "Mesh": "mesh_paths", "Damage": "snapshot_paths", "Displacement": "displacement_paths",
            "Von Mises": "von_mises_paths", "Curve": "curve_csv_paths", "Summary Table": "curve_csv_paths",
        }.get(view, ""), ())
        version = (state["run_id"], id(manifest), id(source), len(source))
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
            combo.clear()
            by_case = state["scan_cases"] and view in {"Mesh", "Curve"}
            for path in paths:
                combo.addItem(path.parent.name if by_case else path.name, str(path))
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

    def on_category_combo_changed(self, _index: int):
        if self._syncing_selection:
            return
        category_id = self.category_combo.currentData()
        if not category_id or category_id == self.current_category:
            return
        self.current_category = category_id
        preferred_case = first_case_for_category(category_id).case_id
        self._refresh_case_combo(category_id, preferred_case_id=preferred_case)
        self.current_case = self.case_combo.currentData()
        self._apply_case_params_to_inputs(self.current_case)
        self._apply_case_state_to_ui()
        self._set_idle_state()

    def on_case_combo_changed(self, _index: int):
        if self._syncing_selection:
            return
        case_id = self.case_combo.currentData()
        if not case_id or case_id == self.current_case:
            return
        self.current_case = case_id
        self.current_category = CASE_DEFINITIONS[case_id].category_id
        self._apply_case_params_to_inputs(case_id)
        self._apply_case_state_to_ui()
        self._set_idle_state()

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
                self._set_label_image(self.mesh_preview_label, None, self._mesh_placeholder())
                self._update_tab_availability()
                self._sync_stages()
            self.specimen_outline.update()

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

    def on_split_changed(self, _index: int):
        if not self._syncing_run_profile:
            self._current_state()["split"] = self.split_combo.currentData()

    def on_scan_item_changed(self, item: QTableWidgetItem):
        if self._syncing_scan_table:
            return
        columns = self._scan_columns_for_case(self.current_case)
        if not columns:
            return
        row_index = item.row()
        column = columns[item.column()]
        rows = self._current_state()["scan_cases"]
        while row_index >= len(rows):
            rows.append(self._default_scan_row(self.current_case, len(rows)))
        rows[row_index][column.key] = item.text().strip()
        self.specimen_outline.update()
        self.compute_outline.update()
        self._sync_compute_canvas()

    def on_scan_selection_changed(self):
        if self._syncing_scan_table:
            return
        if self._current_case_def().scan_editor_kind == "double_notched_scan":
            item = self.scan_table.item(self.scan_table.currentRow(), 1)
            self.scan_title.setText(item.text() if item else "")
        self._update_scan_editor_enabled_state()
        if self._current_case_def().scan_editor_kind:
            self.compute_outline.update()
            self._sync_compute_canvas()

    def on_scan_add_row(self):
        case = self._current_case_def()
        if not case.scan_editor_kind:
            return
        rows = self._current_state()["scan_cases"]
        rows.append(self._default_scan_row(case.case_id, len(rows)))
        self._sync_scan_editor(case.case_id)
        last_row = self.scan_table.rowCount() - 1
        if last_row >= 0:
            self.scan_table.selectRow(last_row)

    def on_scan_remove_row(self):
        case = self._current_case_def()
        if not case.scan_editor_kind:
            return
        row_index = self.scan_table.currentRow()
        if row_index < 0:
            return
        rows = self._current_state()["scan_cases"]
        if 0 <= row_index < len(rows):
            del rows[row_index]
        self._sync_scan_editor(case.case_id)
        if self.scan_table.rowCount():
            self.scan_table.selectRow(min(row_index, self.scan_table.rowCount() - 1))

    def on_scan_reset_default(self):
        case = self._current_case_def()
        self._current_state()["scan_cases"] = self._clone_default_scan_cases(case.case_id)
        self._sync_scan_editor(case.case_id)

    def on_postprocess_view_changed(self, _view_name: str):
        if self._syncing_postprocess_view:
            return
        self._cancel_stress_job()
        self._stress_version = None
        self._current_state()["history_index"].pop(self._current_postprocess_view(), None)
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
            state["mesh_status"] = text
            if self.active_case_id == self.current_case:
                self.mesh_status_label.setText(text)
        else:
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
            self.refresh_postprocess_view(
                prefer_latest=True,
                animate=self.tabs.currentIndex() == self.post_tab_index,
                debounce=True,
            )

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
            self.refresh_postprocess_view(
                prefer_latest=True,
                animate=self.tabs.currentIndex() == self.post_tab_index,
                debounce=True,
            )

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
            self.refresh_postprocess_view(
                prefer_latest=True,
                animate=self.tabs.currentIndex() == self.post_tab_index,
                debounce=True,
            )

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
        self._show_outline(True)
        self._start_worker("mesh", params, case, run_profile, scan_cases)

    def start_run(self):
        case = self._current_case_def()
        state = self._current_state()
        if not case.is_ready:
            QMessageBox.warning(self, "Planned Case", "This benchmark is listed but not integrated yet.")
            return
        if case.mesh_stage_enabled and (not state["mesh_ready"] or state["mesh_artifact_path"] is None):
            QMessageBox.warning(self, "Mesh Required", "Generate mesh first before running compute.")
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
        state["compute_status"] = f"Starting {case.display_name} compute stage..."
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

    def refresh_postprocess_view(self, prefer_latest: bool, animate: bool = True, debounce: bool | None = None):
        if self.tabs.currentIndex() != self.post_tab_index:
            self._dirty_views.add("post")
            return
        self._dirty_views.discard("post")
        use_debounce = animate if debounce is None else debounce
        if use_debounce:
            self._schedule_postprocess_refresh(prefer_latest=prefer_latest, animate=animate)
            return
        self._postprocess_refresh_timer.stop()
        self._pending_postprocess_refresh = None
        self._execute_postprocess_refresh(prefer_latest=prefer_latest, animate=animate)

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
        worker = SaveResultsWorker(manifest, state["manifest_path"], Path(target), self)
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
        self._apply_responsive_layout()
        self._position_toast()

    def _finish_close(self):
        if self._closing:
            QTimer.singleShot(0, self.close)

    def closeEvent(self, event):
        if self.worker is not None and self.worker.isRunning():
            self.stop_run()
            event.ignore()
            text = "Cancelling mesh…" if self.active_run_mode == "mesh" else "Stopping the solver…"
            self._show_toast(text, "warning")
            return
        self._closing = True
        self._cancel_frame_request()
        self._postprocess_refresh_timer.stop()
        self._cancel_stress_job()
        if self._save_worker:
            self._save_worker.requestInterruption()
        if self._frame_reader or self._save_worker or self._render_worker or self.visual_export_workers:
            self.centralWidget().setEnabled(False)
            self._show_toast("Finishing background tasks…", "warning")
            event.ignore()
            return
        self.cleanup_runtime_params()
        if not self.keep_transient_results:
            purge_transient_gui_results()
        super().closeEvent(event)

    def showEvent(self, event):
        super().showEvent(event)
        self._position_toast()

    def on_tab_changed(self, index: int):
        if index != self.compute_tab_index:
            self._curve_refresh_timer.stop()
            self._set_progress_value(self._current_state()["progress"], animate=False)
        if index != self.post_tab_index:
            self._cancel_stress_job()
            if self._pending_postprocess_refresh is not None or self.postprocess_label._loading:
                self._dirty_views.add("post")
            self._cancel_frame_request()
            self._postprocess_refresh_timer.stop()
            self._pending_postprocess_refresh = None
        self._sync_current_page()
        self._apply_responsive_layout()


def main():
    if not load_transient_cache_preference():
        purge_transient_gui_results()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    app = QApplication(sys.argv)
    app_font = QFontDatabase.systemFont(QFontDatabase.GeneralFont)
    app_font.setPixelSize(APP_FONT_SIZE)
    app.setFont(app_font)
    window = MainWindow()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
