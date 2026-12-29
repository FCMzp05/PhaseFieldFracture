<div align="center">

# PhaseFieldFracture

**Phase-field fracture and fatigue in Julia**

[Paper](https://doi.org/10.1016/j.advengsoft.2026.104222) · [Run a benchmark](#run-a-benchmark) · [Eight cases](#eight-cases) · [Desktop GUI](#desktop-gui) · [Outputs](#outputs) · [Citation](#citation)

</div>

This repository accompanies [Zhang, Zhao and Tang (2026)](https://doi.org/10.1016/j.advengsoft.2026.104222). The eight plane-strain examples cover brittle fracture, ductile fracture, elastic fatigue and elastoplastic fatigue. Each script builds its geometry with Gmsh, solves the problem with Gridap and writes CSV histories and ParaView snapshots. Python is optional.

> **Reproducibility.** This revision changes several boundary conditions, material updates, fatigue histories and reported quantities. The revised curves and lifetimes have not been validated against the published figures. The [earlier public source](https://github.com/FCMzp05/PhaseFieldFracture/tree/d3028daec952ddac4bf7176eb0c21b24da02ae3c) is available for comparison. Record the commit, Julia environment and inputs with each run.

## Run a benchmark

Install Julia separately and make sure the `julia` executable is on `PATH`. [Project.toml](Project.toml) sets the Julia compatibility range to `1.12`. The Python environment in `environment.yml` does not install Julia. Check `julia --version` before running these commands. The public repository name is `PhaseFieldFracture`, without the `.jl` suffix printed in Appendix A.2.

```bash
git clone https://github.com/FCMzp05/PhaseFieldFracture.git
cd PhaseFieldFracture
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

From the repository root, the compact-tension example in Appendix A.5 runs with

```bash
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl
```

This launches the full GH4169 benchmark, which can be computationally expensive. No GUI, parameter file or pre-generated mesh is required. Choose a different entry point below to run another case. Use a separate Julia process for each script. Archive prior outputs before rerunning a case because its default output directory is reused.

This repository ships package compatibility ranges without a Julia lockfile. Different installations can resolve different compatible versions. Save the resolved `Manifest.toml` with a study if exact dependency versions matter. Gridap supplies the VTU writer through WriteVTK. The six batch scripts also read optional GUI settings through the distributed [runtime helper](BenchmarkCases_Organized/_gui_runtime_override.jl).

## Eight cases

The paths below follow Appendix A.3. Each output directory is relative to the repository root.

| Paper | Julia entry point | Default experiment | Output directory |
| --- | --- | --- | --- |
| 4.1.1 | [ElasticFracture_SENT_Tension.jl](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl) | AT2 tension, Amor and Miehe, Δu = 8 × 10⁻⁶ mm | `results_ElasticFracture_SENT_Tension/` |
| 4.1.2 | [ElasticFracture_SENS_Shear.jl](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl) | AT2 shear, vertical restraint on the left edge | `results_ElasticFracture_SENS_Shear/` |
| 4.2.1 | [PlasticFracture_DoubleNotched.jl](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl) | J2, left-to-top displacement ratios 1 and 0.7 | `results_PlasticFracture_DoubleNotched/` |
| 4.2.2 | [PlasticFracture_FlatGrooved.jl](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl) | Linear hardening, H/E = 0.1, 0.2, 0.5 | `results_PlasticFracture_FlatGrooved/` |
| 4.3.1 | [ElasticFatigue_TPB_AT1.jl](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl) | Three-point bending, AT1, R = 0, 400 cycles | `results_ElasticFatigue_TPB_AT1/` |
| 4.3.2 | [ElasticFatigue_OffsetDoubleNotch.jl](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl) | AT1, offsets 0, 4 and 8 mm, R = 0.1, snapshot every 20 cycles | `results_ElasticFatigue_OffsetDoubleNotch/` |
| 4.4.2 | [PlasticFatigue_SENT.jl](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl) | Power-law J2, β = 1, ΔN = 1, up to 800 cycles | `results_PlasticFatigue_SENT/` |
| 4.4.1 | [PlasticFatigue_CT.jl](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl) | GH4169 at 550 °C, Voce and Armstrong–Frederick, β = 0, ΔN = 100 | `results_PlasticFatigue_CT/` |

### Commands from the repository root

Choose one line for the case you want to run. Each command starts a full benchmark.

```bash
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl
```

## Desktop GUI

The optional [PyQt5 application](gui/gui_main.py) uses the [case registry](gui/case_registry.py) and Matplotlib. The supplied Conda file targets Linux and still includes Linux system packages. Its installation has not been tested on other platforms. Keep Julia on `PATH` and instantiate the Julia project first.

```bash
conda env create -f environment.yml
conda activate gui_envs
python gui/gui_main.py
```

The desktop window was checked on macOS. End-to-end simulations on macOS and Windows are unverified. For a Python virtual environment on macOS, install `PyQt5`, `matplotlib`, `meshio`, `numpy`, `scipy` and `pandas`, then use the same Python entry point. The GUI respects explicit `JULIA_PROJECT`, `JULIA_DEPOT_PATH` and `JULIA_NUM_THREADS` settings. It defaults to the repository project and two Julia threads.

1. **Mesh** — Select a specimen, check the dimensions and generate the mesh. The initial outline is a drawing of the geometry.
2. **Compute** — Check the run profile and the actual parameter values before starting. Short profiles reduce the load history. Select the full profile for the benchmark defaults. For elastic fracture, select one split per GUI run. The command-line scripts run both.
3. **Post-process** — Review saved frames, curves and scan comparisons. Each GUI run has its own `gui/gui_results/runs/<case_id>/<run_id>/` directory with `runtime_params.json` and `manifest.json`. Save important results before turning temporary cache retention off.

The two elastic fracture cases use [gui_solver.jl](gui/gui_solver.jl) for live updates. The remaining six cases use the Julia scripts above. The GUI is designed for inspection and demonstrations. For a research run, preserve the exact input script and its environment.

## Outputs

Open `.vtu` files in ParaView and choose **Warp by Vector** with `u` for deformed views. These names follow Table A.2 where the corresponding physics is active. Older aliases such as `uh`, `Fdeg` and `alphabar` remain available in the cases that used them.

| Field | Meaning |
| --- | --- |
| `d`, `u` | Damage from 0 (intact) to 1 (broken), and displacement in mm |
| `sigmaeq` | Effective von Mises stress before degradation, including the out-of-plane stress |
| `epspeq`, `psip` | Equivalent plastic strain and the integral of isotropic yield stress over that strain |
| `alpha_bar`, `falpha` | Accumulated fatigue history and the fatigue reduction factor |
| `d_at_load` | Damage held fixed during the representative cycle in the two plastic fatigue cases. The field `d` includes the subsequent phase update. |

- **Elastic fracture** writes `F_u_curve_<split-tag>.csv` with displacement in mm and reaction in N and kN.
- **Ductile fracture** writes `scan_summary.csv` and per-case `force_displacement*.csv`. For double-notched loading, `F_kN` is the signed top reaction. `F_left_x_kN` is the horizontal reaction and `F_generalized_kN` is conjugate to the prescribed top displacement.
- **Elastic fatigue** writes `AT1/history.csv` for bending and per-geometry `history.csv` for the offset scan. The latter reports the projected gap separately from connected crack coalescence.
- **Plastic fatigue** writes `cycle_summary.csv`. Crack extension is measured from the initial notch. CT shortens a jump at 4,000, 8,000, 12,000 and 16,000 cycles when necessary to save the exact Fig. 13 states. This changes the integration schedule for strides such as 300 and can change the predicted life. Early failure ends the run without fabricating later frames. CT reports the actual jump size and interpolates `cycle_failure` only when the tip crosses 36 mm. A blank value means the threshold was not crossed on that interval.

### Model and unit conventions

Lengths are in mm. The two elastic fatigue scripts use kN and GPa, so their numerical toughness `5e-4` is **kN/mm** (0.5 N/mm). Table 7 labels this value N/mm. The implementation retains the original numerical convention pending clarification. Other cases use N, MPa and N/mm.

The AT1 cases evolve the intact fraction `s = 1 - d`. For cross-case analysis always use `d`. Plastic fatigue retains the AT2 equations in the public scripts. The CT update uses the coefficient convention in Section 2.4.2, with the kinematic modulus multiplying the plastic strain rate directly. Fatigue history accumulates positive changes of the instantaneous driving force over a representative cycle. Only the accumulated increment is multiplied by the actual jump size.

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
