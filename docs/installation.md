# Installation

[Quick start](../README.md#quick-start) · [Workbench](../README.md#using-the-workbench) · [Manual setup](#manual-setup) · [Troubleshooting](#troubleshooting)

## Download

Download the [v2.0.0 ZIP file](https://github.com/FCMzp05/PhaseFieldFracture/releases/download/v2.0.0/PhaseFieldFracture-v2.0.0.zip) and extract the entire folder to a writable location. Keep `launch/` alongside `gui/`, `visual/`, `BenchmarkCases_Organized/` and the [Julia project](../Project.toml).

## Desktop setup

Open the [launch folder](../launch/) and use the same file for setup and subsequent launches. The first launch requires a desktop session and an internet connection.

| Platform | In the `launch` folder |
| :-- | :-- |
| Windows x64 | Double-click `Windows.bat` |
| macOS, Apple silicon or Intel | Double-click `macOS.command` |
| Linux x86-64 with glibc | Open a terminal here and run `bash Linux.sh` |

The launcher creates a private Python 3.12 environment and installs the [desktop packages](../gui/requirements.txt). If Python 3.12 is unavailable, the launcher downloads it through [uv](https://docs.astral.sh/uv/guides/install-python/). The launcher checks each new uv or Julia archive against its SHA-256 digest before extraction.

After setup, the workbench opens directly. You can inspect saved results before installing Julia. If setup stops midway, run the same launcher again to retry.

### Set up Julia

Choose **Settings → Set up Julia** before generating a mesh or running a case. If the workbench cannot find Julia 1.12, it downloads an [official archive](https://julialang.org/downloads/oldreleases/) for your platform.

Setup copies `Project.toml` to a private project, installs the packages with `Pkg.instantiate()` and checks that Julia can locate each dependency. The first mesh or computation may take longer while Julia compiles code. After setup, start the task from **Mesh** or **Compute**.

### Files and preferences

The launchers use these per-user folders by default.

| System | Workbench environment |
| :-- | :-- |
| Windows | `%LOCALAPPDATA%\PhaseFieldFracture` |
| macOS | `~/Library/Application Support/PhaseFieldFracture` |
| Linux | `$XDG_DATA_HOME/PhaseFieldFracture` or `~/.local/share/PhaseFieldFracture` |

To choose another location, set `PFF_HOME` to an absolute path before opening the launcher. Run data stays in `gui/gui_results/` inside the source folder.

- Set `PFF_JULIA` to the full path of a Julia 1.12 executable to select a specific installation.
- If you set `JULIA_PROJECT`, setup checks that project without modifying it. Unset the variable to use the private project.
- Set `JULIA_DEPOT_PATH` to use an existing package depot in place of the workbench depot.
- Use `JULIA_NUM_THREADS` to change the solver thread count from its default of two.

After changing these variables, restart the workbench and choose **Set up Julia** to check the new settings.

## Manual setup

Run the commands for your platform from the repository root with a 64-bit Python 3.12 interpreter.

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r gui/requirements.txt
.\.venv\Scripts\python.exe gui\gui_main.py
```

If you have Python 3.12 on your path without the [Python launcher](https://docs.python.org/3.12/using/windows.html#python-launcher-for-windows), use `python -m venv .venv` instead.

### Linux and macOS

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r gui/requirements.txt
.venv/bin/python gui/gui_main.py
```

You can create the [virtual environment](https://docs.python.org/3.12/library/venv.html) with `python3` if it already selects Python 3.12.

### Linux with Conda

The [Conda environment](../gui/environment.yml) includes SciPy and pandas for the standalone plotting scripts.

```bash
conda env create -f gui/environment.yml
conda activate gui_envs
python gui/gui_main.py
```

### Julia for manual launches and scripts

Install [Julia 1.12](https://julialang.org/install/) separately and make `julia` available on your path. From the repository root, initialize the project once.

```bash
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

The manually launched GUI uses the repository project by default. Keep the generated `Manifest.toml` with your study to record the exact package versions. The [benchmark guide](benchmarks.md) lists the commands for all eight scripts.

## Updates

Before updating, use **Save Results** to copy the runs you want to keep. Extract the new ZIP into a separate folder and open its launcher. The launcher reuses the existing environment and updates the desktop packages when the requirements change. A version change alone leaves the Julia environment intact.

## Troubleshooting

- **Windows.** Extract the ZIP before opening a batch file. If setup stops, read the terminal message and rerun `launch\Windows.bat`. For a manual install, check `Get-Command julia` in PowerShell.
- **macOS.** If extraction removed the executable bit, run `bash launch/macOS.command` from the extracted folder in Terminal. Follow the system’s security prompts for downloaded software.
- **Linux.** Qt 5 needs [XCB runtime libraries](https://doc.qt.io/qt-5/linux-requirements.html) on X11. On Wayland, use a compatible platform plugin or XWayland. From the extracted folder, run `QT_DEBUG_PLUGINS=1 bash launch/Linux.sh` to identify missing libraries in the [Qt diagnostics](https://doc.qt.io/qt-5/deployment-plugins.html).
- **Python packages.** Check your network and the availability of binary wheels for your system. On Linux, the Conda environment offers another installation route.
- **Julia packages.** Select **Cancel** to stop setup or **Hide** to let it continue in the background. After cancellation or a failed installation, select **Retry** to check the environment again. If you manage Julia yourself, check the project and depot shown in the error details.
- **Saved results.** Turn off **Settings → Restore previous results** to start with default inputs. Files stay on disk. To open an earlier run, choose **Settings → Open Results** and select `manifest.json` in a saved folder or under `gui/gui_results/runs/<case>/<run_id>/`. Keep the folder together when moving it. Regenerate the mesh before computing with imported inputs.
