from __future__ import annotations

import json
import os
import re
from uuid import uuid4
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path, PureWindowsPath
from typing import Dict, Iterable, List


@dataclass
class RunManifest:
    category_id: str
    case_id: str
    run_id: str
    status: str
    backend_mode: str
    curve_kind: str
    run_profile: str
    source_script: str
    run_dir: str
    runtime_params_path: str
    native_output_dir: str
    mesh_paths: List[str] = field(default_factory=list)
    snapshot_paths: List[str] = field(default_factory=list)
    vtk_paths: List[str] = field(default_factory=list)
    curve_csv_paths: List[str] = field(default_factory=list)
    exported_visual_paths: Dict[str, str] = field(default_factory=dict)
    damage_paths: List[str] = field(default_factory=list)
    displacement_paths: List[str] = field(default_factory=list)
    von_mises_paths: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)

    @classmethod
    def from_dict(cls, payload: Dict[str, object]) -> "RunManifest":
        return cls(
            category_id=str(payload["category_id"]),
            case_id=str(payload["case_id"]),
            run_id=str(payload["run_id"]),
            status=str(payload["status"]),
            backend_mode=str(payload["backend_mode"]),
            curve_kind=str(payload["curve_kind"]),
            run_profile=str(payload.get("run_profile", "full")),
            source_script=str(payload.get("source_script", "")),
            run_dir=str(payload.get("run_dir", "")),
            runtime_params_path=str(payload.get("runtime_params_path", "")),
            native_output_dir=str(payload.get("native_output_dir", "")),
            mesh_paths=_string_list(payload.get("mesh_paths", [])),
            snapshot_paths=_string_list(payload.get("snapshot_paths", [])),
            vtk_paths=_string_list(payload.get("vtk_paths", [])),
            curve_csv_paths=_string_list(payload.get("curve_csv_paths", [])),
            exported_visual_paths={str(k): str(v) for k, v in dict(payload.get("exported_visual_paths", {})).items()},
            damage_paths=_string_list(payload.get("damage_paths", [])),
            displacement_paths=_string_list(payload.get("displacement_paths", [])),
            von_mises_paths=_string_list(payload.get("von_mises_paths", [])),
            notes=_string_list(payload.get("notes", [])),
        )


def _string_list(values: object) -> List[str]:
    if not isinstance(values, list):
        return []
    return [str(value) for value in values]


def make_run_id(case_id: str) -> str:
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    return f"{case_id}_{stamp}_{uuid4().hex[:10]}"


def write_manifest(path: Path, manifest: RunManifest) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    try:
        temp.write_text(json.dumps(manifest.to_dict(), indent=2, ensure_ascii=False), encoding="utf-8")
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def load_manifest(path: Path) -> RunManifest:
    payload = json.loads(path.read_text(encoding="utf-8"))
    return RunManifest.from_dict(payload)


def dedupe_existing_paths(paths: Iterable[Path]) -> List[str]:
    def order(path: Path):
        match = re.search(r"(?:^|_)(?:step|cycle|N)_?(\d+)(?:_|$)", path.stem)
        if not match:
            match = re.search(r"_(\d+)$", path.stem)
        step = int(match.group(1)) if match else -1
        return path.parent, "final" in path.stem.casefold().split("_"), step, path.name

    files = {path.resolve() for path in paths if path.is_file()}
    return [str(path) for path in sorted(files, key=order)]


def manifest_file_payloads(manifest: RunManifest) -> List[Path]:
    files: List[Path] = []
    if manifest.runtime_params_path:
        files.append(Path(manifest.runtime_params_path))
    for bucket in (
        manifest.mesh_paths,
        manifest.snapshot_paths,
        manifest.vtk_paths,
        manifest.curve_csv_paths,
        manifest.damage_paths,
        manifest.displacement_paths,
        manifest.von_mises_paths,
    ):
        files.extend(Path(path) for path in bucket)
    files.extend(Path(path) for path in manifest.exported_visual_paths.values())
    return [path for path in files if path.exists()]


def portable_manifest(manifest: RunManifest, *, flat=False) -> RunManifest:
    """Store paths relative to the copy, without changing the live run."""
    root = PureWindowsPath(manifest.run_dir or ".")

    def relative(raw):
        path = PureWindowsPath(raw)
        if flat:
            return path.name
        if path.anchor:
            path = path.relative_to(root)
        if path.anchor or ".." in path.parts:
            raise ValueError(f"Result outside the run folder: {raw}")
        return path.as_posix()

    data = manifest.to_dict()
    for name, values in data.items():
        if name.endswith("_paths") and isinstance(values, list):
            data[name] = [relative(value) for value in values]
    data["run_dir"] = "."
    data["native_output_dir"] = "." if flat else relative(manifest.native_output_dir or "native")
    if manifest.runtime_params_path:
        data["runtime_params_path"] = relative(manifest.runtime_params_path)
    data["source_script"] = PureWindowsPath(manifest.source_script).name
    data["exported_visual_paths"] = {
        key: ("" if flat else "visual_exports/") + PureWindowsPath(value).name
        for key, value in manifest.exported_visual_paths.items()
    }
    return RunManifest.from_dict(data)


def open_bundle(path: Path) -> RunManifest:
    """Rebase both legacy absolute manifests and portable copies onto their own folder."""
    root = path.parent.resolve()
    saved = load_manifest(path)
    manifest = portable_manifest(saved, flat=not saved.run_dir)

    def local(raw):
        target = (root / raw).resolve()
        if not target.is_relative_to(root):
            raise ValueError("A result points outside the selected folder.")
        return str(target)

    data = manifest.to_dict()
    data["run_dir"] = str(root)
    data["native_output_dir"] = local(manifest.native_output_dir)
    if manifest.runtime_params_path:
        data["runtime_params_path"] = local(manifest.runtime_params_path)
    for name, values in data.items():
        if name.endswith("_paths") and isinstance(values, list):
            data[name] = [local(value) for value in values]
    data["exported_visual_paths"] = {k: local(v) for k, v in manifest.exported_visual_paths.items()}
    resolved = RunManifest.from_dict(data)
    if not any(p.is_file() and str(p) != resolved.runtime_params_path
               for p in manifest_file_payloads(resolved)):
        raise ValueError("No results found. Select manifest.json inside a complete saved run.")
    return resolved
