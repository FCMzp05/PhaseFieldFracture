<h1 align="center">PhaseFieldFracture</h1>

<p align="center"><strong>Phase-field fracture and fatigue in Julia</strong></p>

<p align="center">
  <a href="https://doi.org/10.1016/j.advengsoft.2026.104222">Paper</a> &nbsp;|&nbsp;
  <a href="#overview">Overview</a> &nbsp;|&nbsp;
  <a href="#highlights">Highlights</a> &nbsp;|&nbsp;
  <a href="#installation">Installation</a> &nbsp;|&nbsp;
  <a href="#benchmark-cases">Benchmarks</a> &nbsp;|&nbsp;
  <a href="#desktop-gui">Desktop GUI</a> &nbsp;|&nbsp;
  <a href="#output-files">Outputs</a> &nbsp;|&nbsp;
  <a href="#citation">Citation</a>
</p>

## Overview

This repository contains the Julia implementation of [*From brittle fracture to elastoplastic fatigue: An open-source phase field framework in Julia*](https://doi.org/10.1016/j.advengsoft.2026.104222) by Peng Zhang, Dazhi Zhao and Keke Tang, published in *Advances in Engineering Software* **220** (2026), 104222.

Eight plane-strain benchmarks cover crack initiation and growth under monotonic and cyclic loading. Run each case directly in Julia or use the desktop GUI to inspect the geometry, adjust parameters and compare results.

## Highlights

- **Fracture models.** Compare the Amor and Miehe energy splits in tension and shear, and explore how isotropic hardening changes the response of ductile specimens.
- **Fatigue crack growth.** Track crack coalescence in offset notches, resolve individual loading cycles in a notched plate or use cycle jumps for a compact-tension specimen.
- **From geometry to results.** Each script generates its mesh with Gmsh, solves the finite element problem with Gridap and exports CSV histories and ParaView snapshots.

## Installation

Install Julia 1.12 separately and make sure `julia` is on your `PATH`. Run the following commands to install the dependencies listed in [Project.toml](Project.toml).

```bash
git clone https://github.com/FCMzp05/PhaseFieldFracture.git
cd PhaseFieldFracture
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

Keep the generated `Manifest.toml` to preserve the exact package versions for a study.

## Benchmark cases

Run any command below from the repository root. Each script uses its own default parameters and writes to the indicated directory. Archive earlier results before rerunning a case in the same directory.

### Elastic fracture

Both scripts compare the Amor volumetric–deviatoric split with the Miehe spectral split.

| Case | Default experiment | Output directory |
| --- | --- | --- |
| [SENT tension](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl) (§4.1.1) | AT2 tension with a displacement increment of 8 × 10⁻⁶ mm | `results_ElasticFracture_SENT_Tension/` |
| [SENS shear](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl) (§4.1.2) | AT2 shear with vertical restraint on the left edge | `results_ElasticFracture_SENS_Shear/` |

```bash
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl
```

```bash
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl
```

### Plastic fracture

| Case | Default experiment | Output directory |
| --- | --- | --- |
| [Double-notched specimen](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl) (§4.2.1) | Biaxial loading at left-to-top displacement ratios of 1.0 and 0.7 | `results_PlasticFracture_DoubleNotched/` |
| [Flat-grooved specimen](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl) (§4.2.2) | Linear hardening at fixed Young’s modulus with H/E = 0.1, 0.2 and 0.5 | `results_PlasticFracture_FlatGrooved/` |

```bash
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl
```

```bash
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl
```

### Elastic fatigue

| Case | Default experiment | Output directory |
| --- | --- | --- |
| [Three-point bending](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl) (§4.3.1) | 400 cycles at R = 0 | `results_ElasticFatigue_TPB_AT1/` |
| [Offset double notch](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl) (§4.3.2) | Offsets of 0, 4 and 8 mm over 400 cycles at R = 0.1, with snapshots every 20 cycles | `results_ElasticFatigue_OffsetDoubleNotch/` |

```bash
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl
```

```bash
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl
```

### Elastoplastic fatigue

| Case | Default experiment | Output directory |
| --- | --- | --- |
| [Compact tension](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl) (§4.4.1) | GH4169 at 550 °C with Voce and Armstrong–Frederick hardening, β = 0 and ΔN = 100 | `results_PlasticFatigue_CT/` |
| [SENT fatigue](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl) (§4.4.2) | Power-law hardening, β = 1 and ΔN = 1 for up to 800 cycles | `results_PlasticFatigue_SENT/` |

```bash
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl
```

```bash
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl
```

## Desktop GUI

The [PyQt5 application](gui/gui_main.py) uses Matplotlib to display meshes, fields and curves for all [eight cases](gui/case_registry.py). Complete the Julia installation first.

**Linux** · Use the supplied [Conda environment](environment.yml).

```bash
conda env create -f environment.yml
conda activate gui_envs
python gui/gui_main.py
```

**macOS** · Install the GUI dependencies in a Python virtual environment.

```bash
python -m pip install PyQt5 matplotlib meshio numpy scipy pandas
python gui/gui_main.py
```

1. **Mesh** — Select a case, inspect the specimen dimensions and generate the mesh.
2. **Compute** — Choose **Preview** for a shorter loading history or **Full** for the benchmark defaults. For elastic fracture, select one energy split per run.
3. **Post-process** — Browse saved fields, inspect curves and compare parameter scans.

Each run stores its inputs and results in `gui/gui_results/runs/<case_id>/<run_id>/`. The files `runtime_params.json` and `manifest.json` record the settings and output paths. Export results you want to keep before disabling **Keep Temp Cache**.

The GUI defaults to the repository project and two Julia threads. Set `JULIA_PROJECT`, `JULIA_DEPOT_PATH` or `JULIA_NUM_THREADS` to customize the Julia environment.

## Output files

### CSV histories

| Benchmark | Files | Quantities |
| --- | --- | --- |
| Elastic fracture | `F_u_curve_<split-tag>.csv` | Displacement in mm and reaction force in N and kN for each energy split |
| Plastic fracture | `scan_summary.csv`, `force_displacement*.csv` | Peak force and force–displacement curves for each loading or hardening ratio |
| Three-point bending | `AT1/history.csv` | Applied displacement, load, crack extension and fatigue history |
| Offset double notch | `scan_summary.csv`, per-geometry `history.csv` | Crack coalescence, left and right crack extensions and projected gap |
| Elastoplastic fatigue | `cycle_summary.csv` | Cycle count and crack extension from the initial notch |

For the **double-notched specimen**, `F_kN` is the signed top reaction, `F_left_x_kN` is the horizontal reaction on the left edge and `F_generalized_kN` is the force conjugate to the prescribed top displacement.

For **compact tension**, the script shortens a jump when needed to land on the Fig. 13 snapshot cycles (4,000, 8,000, 12,000 and 16,000). The `actual_jump` column records the increment used for fatigue accumulation. With a nominal stride of 300, the sequence around the first snapshot is 3,900 → 4,000 → 4,300. The script linearly interpolates `cycle_failure` on the interval where the crack tip reaches 36 mm and leaves the field blank elsewhere.

### ParaView fields

Open a `.vtu` snapshot in ParaView and apply **Warp by Vector** using `u` to display the deformed specimen. The benchmarks export the fields in Table A.2 that apply to each model. Some snapshots also include the aliases `uh` for `u`, `Fdeg` for `falpha` and `alphabar` for `alpha_bar`.

| Field | Meaning |
| --- | --- |
| `d` | Damage, from 0 (intact) to 1 (broken) |
| `u` | Displacement vector in mm |
| `sigmaeq` | Effective von Mises stress, including the out-of-plane stress |
| `epspeq` | Equivalent plastic strain |
| `psip` | Integral of the isotropic yield stress over equivalent plastic strain |
| `alpha_bar` | Accumulated fatigue history |
| `falpha` | Fatigue degradation factor |
| `d_at_load` | Damage held fixed during an elastoplastic fatigue cycle, before the end-of-cycle update to `d` |

## Model and unit conventions

The elastic fatigue cases use AT1 with intact fraction `s = 1 - d`. Use `d` to compare damage across cases. The elastoplastic fatigue cases couple AT2 with J₂ plasticity. In the compact-tension model, the Armstrong–Frederick modulus multiplies the plastic strain rate directly (§2.4.2).

Fatigue history accumulates positive changes in the instantaneous driving force over a representative cycle. The cycle-jump scheme multiplies this increment by the actual jump size.

| Cases | Length | Force | Stress | Fracture toughness |
| --- | --- | --- | --- | --- |
| Elastic fatigue | mm | kN | GPa | kN/mm |
| All other cases | mm | N | MPa | N/mm |

Both elastic fatigue scripts interpret the numerical value for fracture toughness in Table 7 as **5 × 10⁻⁴ kN/mm (0.5 N/mm)**.

## Citation

If you use this repository, please cite:

```bibtex
@article{zhang2026phasefield,
  title   = {From brittle fracture to elastoplastic fatigue: An open-source phase field framework in {Julia}},
  author  = {Zhang, Peng and Zhao, Dazhi and Tang, Keke},
  journal = {Advances in Engineering Software},
  volume  = {220},
  pages   = {104222},
  year    = {2026},
  doi     = {10.1016/j.advengsoft.2026.104222}
}
```
