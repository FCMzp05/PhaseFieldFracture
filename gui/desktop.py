"""Per-user desktop setup. The solver is provisioned only on request."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "Project.toml"
REQUIREMENTS = ROOT / "gui/requirements.txt"
JULIA_VERSION = "1.12.7"
# Archive paths and SHA-256 from https://julialang-s3.julialang.org/bin/versions.json.
JULIA_ARCHIVES = {
    ("Windows", "x86_64"): ("winnt/x64/1.12/julia-1.12.7-win64.zip",
                            "ff5c7eb354c2fcb48401114a5fbcfe8e60181f95d9af42b266f975265a5bad47"),
    ("Darwin", "arm64"): ("mac/aarch64/1.12/julia-1.12.7-macaarch64.tar.gz",
                          "af8fcedfb25b6b9c8c13d99695c38faa2d59bf0162b3f458c8b8b56f14c96919"),
    ("Darwin", "x86_64"): ("mac/x64/1.12/julia-1.12.7-mac64.tar.gz",
                           "a21a15c7b7d294a03482a3598b18cde48d37be86ac7a408e495e51fb3afe0157"),
    ("Linux", "x86_64"): ("linux/x64/1.12/julia-1.12.7-linux-x86_64.tar.gz",
                          "4e7e9e776634d24835250de67cde39b0d4af15bc432eb20697e6be6c28ea69e8"),
}
JULIA_BIN = "julia.exe" if os.name == "nt" else "julia"


def home():
    directory = Path(os.environ["PFF_HOME"])
    if not directory.is_absolute():
        raise ValueError("PFF_HOME must be an absolute path.")
    return directory


def solver_paths():
    # A release number alone does not change the required Julia packages.
    import tomllib

    spec = tomllib.loads(PROJECT.read_text(encoding="utf-8"))
    spec.pop("version", None)
    project_id = hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()[:16]
    private = home() / "projects" / project_id
    project = os.environ.get("JULIA_PROJECT") or str(private)
    depot = os.environ.get("JULIA_DEPOT_PATH") or str(home() / "depot") + os.pathsep
    return private, project, depot


def solver_settings():
    """Read the last successful check without starting Julia on normal launches."""
    if os.environ.get("PFF_MANAGED") != "1":
        return None
    folder, project, depot = solver_paths()
    try:
        info = json.loads((folder / "runtime.json").read_text(encoding="utf-8"))
        if (info["project"] == project and info["depot"] == depot
                and info["override"] == os.environ.get("PFF_JULIA")
                and Path(info["executable"]).is_file()
                and (project != str(folder) or (folder / "Manifest.toml").is_file())):
            return info
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def candidates():
    override = os.environ.get("PFF_JULIA")
    if override:
        yield Path(override).expanduser()
        return
    for name in ("julia", "julia-1.12"):
        command = shutil.which(name)
        if command:
            yield Path(command)
    yield Path.home() / ".juliaup" / "bin" / JULIA_BIN
    if sys.platform == "darwin":
        for apps in (Path("/Applications"), Path.home() / "Applications"):
            for bundle in apps.glob("Julia-1.12*.app"):
                yield bundle / "Contents/Resources/julia/bin/julia"
    elif os.name == "nt":
        programs = Path(os.environ["LOCALAPPDATA"]) / "Programs"
        yield from programs.glob("Julia-1.12*/bin/julia.exe")
    yield home() / f"julia-{JULIA_VERSION}" / "bin" / JULIA_BIN


def compatible(executable):
    if not executable.is_file():
        return False
    try:
        result = subprocess.run([str(executable), "--startup-file=no", "--version"],
                                capture_output=True, text=True, timeout=20, cwd=ROOT, check=False)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return result.returncode == 0 and bool(re.search(r"julia version 1\.12\.\d+\s*$", result.stdout))


def download_julia():
    machine = platform.machine().lower()
    target = (platform.system(), {"amd64": "x86_64", "aarch64": "arm64"}.get(machine, machine))
    if target not in JULIA_ARCHIVES:
        raise RuntimeError(f"No automatic Julia download for {target}. Set PFF_JULIA to Julia 1.12.")
    path, expected = JULIA_ARCHIVES[target]
    location = home() / f"julia-{JULIA_VERSION}"
    if location.exists():
        raise RuntimeError(f"Unable to start Julia in {location}. Set PFF_JULIA to a working executable.")
    with tempfile.TemporaryDirectory(dir=os.environ.get("PFF_SETUP_TEMP") or home()) as temp:
        archive = Path(temp) / Path(path).name
        url = "https://julialang-s3.julialang.org/bin/" + path
        print(f"Downloading Julia {JULIA_VERSION} from julialang.org…", flush=True)
        digest = hashlib.sha256()
        with urllib.request.urlopen(url, timeout=45) as response, archive.open("wb") as stream:
            size = int(response.headers.get("Content-Length", 0))
            total = 0
            while chunk := response.read(1024 * 1024):
                digest.update(chunk)
                stream.write(chunk)
                total += len(chunk)
                if total % (8 * 1024 * 1024) == 0:
                    progress = f"{total/size:.0%}" if size else f"{total//1048576} MiB"
                    print("Downloading Julia   " + progress, flush=True)
        if digest.hexdigest() != expected:
            raise ValueError("Julia checksum mismatch. Download discarded. Check the connection and retry.")
        print("Extracting the verified Julia archive…", flush=True)
        if archive.suffix == ".zip":
            with zipfile.ZipFile(archive) as package:
                package.extractall(temp)
        else:
            with tarfile.open(archive) as package:
                package.extractall(temp, filter="data")
        binaries = list(Path(temp).glob(f"*/bin/{JULIA_BIN}"))
        if len(binaries) != 1:
            raise RuntimeError("Unexpected archive structure. Set PFF_JULIA to the Julia 1.12 executable.")
        binaries[0].parents[1].rename(location)
    return location / "bin" / JULIA_BIN


def setup_solver():
    import tomllib

    private, project, depot = solver_paths()
    private.mkdir(parents=True, exist_ok=True)
    print("Looking for Julia 1.12…", flush=True)
    executable = next((p for p in dict.fromkeys(candidates()) if compatible(p)), None)
    if not executable:
        if os.environ.get("PFF_JULIA"):
            raise ValueError("PFF_JULIA must point to a working Julia 1.12 executable.")
        executable = download_julia()
        if not compatible(executable):
            raise RuntimeError(f"Could not start {executable}. Check system compatibility and permissions.")

    dependencies = tomllib.loads(PROJECT.read_text(encoding="utf-8"))["deps"]
    env = dict(os.environ, JULIA_PROJECT=project, JULIA_DEPOT_PATH=depot, JULIA_NUM_THREADS="1",
               JULIA_NUM_PRECOMPILE_TASKS="1", JULIA_PKG_PRECOMPILE_AUTO="0", OPENBLAS_NUM_THREADS="1")
    command = [str(executable), "--startup-file=no", "--history-file=no", f"--project={project}", "-e"]
    if project == str(private):
        shutil.copyfile(PROJECT, private / "Project.toml")
        print("Installing Julia packages in the workbench project…", flush=True)
        subprocess.run([*command, "using Pkg; Pkg.instantiate(; allow_autoprecomp=false)"],
                       env=env, cwd=ROOT, check=True)
    else:
        print("Checking your JULIA_PROJECT without changing it…", flush=True)
    check = ('missing = filter(n -> isnothing(Base.find_package(n)), ARGS); '
             'isempty(missing) || error("Missing packages: ", join(missing, ", "))')
    print("Checking Julia package paths…", flush=True)
    try:
        subprocess.run([*command, check, *dependencies], env=env, cwd=ROOT, check=True)
    except subprocess.CalledProcessError:
        if project != str(private):
            raise RuntimeError("Check packages in JULIA_PROJECT or unset it to use the workbench project.") from None
        raise
    info = {"executable": str(executable.absolute()), "project": project, "depot": depot,
            "override": os.environ.get("PFF_JULIA")}
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=private, delete=False) as output:
        json.dump(info, output)
    os.replace(output.name, private / "runtime.json")
    print("Julia is ready.", flush=True)


def launch():
    if sys.version_info[:2] != (3, 12) or sys.maxsize <= 2**32:
        raise RuntimeError("Use a 64-bit Python 3.12 environment.")
    if sys.prefix == sys.base_prefix or not (home() / "gui-312").samefile(sys.prefix):
        raise RuntimeError("Open the script for your platform in the launch folder.")
    python = [sys.executable, "-I", "-X", "utf8"]
    stamp = home() / "gui-312" / ".requirements"
    signature = hashlib.sha256(REQUIREMENTS.read_bytes()).hexdigest().encode("ascii")
    previous = stamp.read_bytes() if stamp.is_file() else None
    if previous != signature:
        if previous is not None:
            print("Desktop requirements changed. Updating the workbench environment…", flush=True)
            stamp.unlink()
        else:
            print("Installing desktop dependencies…", flush=True)
        pip = [*python, "-m", "pip", "--isolated", "--disable-pip-version-check"]
        subprocess.run([*pip, "install", "--only-binary=:all:", "-r", str(REQUIREMENTS)], check=True)
        subprocess.run([*pip, "check"], check=True)
        subprocess.run([*python, "-c", "from PyQt5 import QtWidgets; import matplotlib, meshio, numpy"], check=True)
        stamp.write_bytes(signature)
        print("Opening the workbench. Use Settings → Set up Julia before the first mesh.", flush=True)
    if sys.platform == "linux" and not any(os.environ.get(v) for v in ("DISPLAY", "WAYLAND_DISPLAY", "QT_QPA_PLATFORM")):
        raise RuntimeError("Open the workbench from a Linux desktop session with X11 or Wayland.")
    env = dict(os.environ, PFF_MANAGED="1")
    status = subprocess.call([*python, str(ROOT / "gui/gui_main.py")], cwd=ROOT, env=env)
    if status and sys.platform == "linux":
        print("For a Qt platform error, run QT_DEBUG_PLUGINS=1 bash launch/Linux.sh and check the XCB libraries.",
              file=sys.stderr)
    return status


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["julia"]:
            if os.name == "posix":
                os.setsid()
            setup_solver()
        elif len(sys.argv) == 1:
            sys.exit(launch())
        else:
            raise ValueError("Use the launcher for your platform in the launch folder.")
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError,
            tarfile.TarError, zipfile.BadZipFile) as exc:
        print(f"Setup failed: {exc}", file=sys.stderr)
        if sys.platform == "linux":
            print("For Qt or xcb errors, see docs/installation.md.", file=sys.stderr)
        sys.exit(1)
