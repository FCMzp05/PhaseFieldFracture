# Installation

[Quick start](../README.md#quick-start) · [Workbench](../README.md#using-the-workbench) · [Manual setup](#manual-setup) · [Troubleshooting](#troubleshooting)

## Download

Download the [v2.0 source ZIP](https://github.com/FCMzp05/PhaseFieldFracture/releases/download/v2.0.0/PhaseFieldFracture-v2.0.0.zip) and extract it to a folder where you can save files. Keep the launchers, [Julia project](../Project.toml), `gui/`, `visual/` and `BenchmarkCases_Organized/` together.

## Desktop setup

The installer targets 64-bit Windows on x64, macOS on Apple silicon or Intel, and Linux on x86-64 with glibc. Run the installer from a desktop session with internet access.

| Platform | First launch | Later launches |
| :-- | :-- | :-- |
| Windows | Double-click `Install-Windows.bat` | Double-click `Start-Windows.bat` |
| macOS | Open `Install-macOS.command` | Open `Start-macOS.command` |
| Linux | Run `bash install-linux.sh` | Run `bash start-linux.sh` |

The installer uses Python 3.12 and creates a private environment for the [desktop packages](../requirements-gui.txt). If it cannot find a suitable Python, it uses [uv](https://docs.astral.sh/uv/guides/install-python/) to obtain one. A fresh download of uv or Julia must pass a SHA-256 check before extraction.

The workbench opens when setup finishes and reuses the same environment on subsequent launches. You can inspect saved runs without installing Julia.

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

To choose another location, set `PFF_HOME` to the same absolute path for both launchers. Run data stays in `gui/gui_results/` inside the source folder.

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
.\.venv\Scripts\python.exe -m pip install -r requirements-gui.txt
.\.venv\Scripts\python.exe gui\gui_main.py
```

If you have Python 3.12 on your path without the [Python launcher](https://docs.python.org/3.12/using/windows.html#python-launcher-for-windows), use `python -m venv .venv` instead.

### Linux and macOS

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-gui.txt
.venv/bin/python gui/gui_main.py
```

You can create the [virtual environment](https://docs.python.org/3.12/library/venv.html) with `python3` if it already selects Python 3.12.

### Linux with Conda

The [Conda environment](../environment.yml) includes SciPy and pandas for the standalone plotting scripts.

```bash
conda env create -f environment.yml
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

Before updating, use **Save Results** to copy the runs you want to keep. Extract the new source into a separate folder and run its installer once. The launcher can reuse the Julia packages when only the version number changes.

## Troubleshooting

- **Windows.** Extract the ZIP before opening a batch file. If setup stops, read the terminal message and rerun `Install-Windows.bat`. For a manual install, check `Get-Command julia` in PowerShell.
- **macOS.** If extraction removed the executable bit, run `bash Install-macOS.command` or `bash Start-macOS.command` in Terminal. Follow the system’s security prompts for downloaded software.
- **Linux.** Qt 5 needs [XCB runtime libraries](https://doc.qt.io/qt-5/linux-requirements.html) on X11. On Wayland, use a compatible platform plugin or XWayland. Run `QT_DEBUG_PLUGINS=1 bash start-linux.sh` to identify missing libraries in the [Qt diagnostics](https://doc.qt.io/qt-5/deployment-plugins.html).
- **Python packages.** Check your network and the availability of binary wheels for your system. On Linux, the Conda environment offers another installation route.
- **Julia packages.** Read the setup log and select **Retry**. If you manage Julia yourself, check the project and depot shown in the error details.
- **Saved results.** Leave **Keep previous results** enabled to reopen runs from the same source folder. Save a copy before turning it off.
