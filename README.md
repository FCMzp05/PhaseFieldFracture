<h1 align="center">From brittle fracture to elastoplastic fatigue: An open-source phase field framework in Julia</h1>

PhaseFieldFracture uses Gridap to simulate crack initiation and growth in elastic and elastoplastic solids under monotonic and cyclic loading. You can run eight benchmarks in the desktop workbench or directly from Julia scripts.

<p align="center">
  <a href="https://doi.org/10.1016/j.advengsoft.2026.104222">Paper</a> |
  <a href="https://github.com/FCMzp05/PhaseFieldFracture/releases/download/v2.0.0/PhaseFieldFracture-v2.0.0.zip">Download</a> |
  <a href="#quick-start">Quick Start</a> |
  <a href="#benchmarks">Benchmarks</a> |
  <a href="#citation">Citation</a>
</p>

## News 🎉

> **30 Dec 2026**
>
> [Version 2.0.0](https://github.com/FCMzp05/PhaseFieldFracture/releases/tag/v2.0.0) is now available! Better visualization, faster solvers, and more robust fracture and fatigue simulations.

https://github.com/user-attachments/assets/4e81a2df-aa5b-4fd9-9d43-6c5248382d15

<p align="center">
  <em>Damage evolution and force–displacement response of a double-notched specimen under biaxial loading.</em><br>
  <a href="https://github.com/FCMzp05/PhaseFieldFracture/releases/download/v2.0.0/workbench-demo.mp4">Download MP4</a>
</p>

## Overview

![Double-notch specimen, mesh, damage field and top reaction versus displacement](docs/assets/workflow.svg)

The [double-notch example](docs/benchmarks.md#double-notch) uses a 0.15 mm demonstration mesh and 24 load steps. The default fine mesh size is 0.01 mm.

## Quick start

Extract the [ZIP file](https://github.com/FCMzp05/PhaseFieldFracture/releases/download/v2.0.0/PhaseFieldFracture-v2.0.0.zip) to a writable folder. Open `launch` and run the file for your platform.

| Platform | Launcher |
| :-- | :-- |
| Windows x64 | Double-click `Windows.bat` |
| macOS, Apple silicon or Intel | Double-click `macOS.command` |
| Linux x86-64 with glibc | Run `bash Linux.sh` |

The first launch sets up Python and opens the workbench. Open the same file to start the workbench again.

Choose **Settings → Set up Julia** before generating your first mesh. You can browse saved results during setup.

See the [setup guide](docs/installation.md) for system requirements, manual setup, Conda and troubleshooting.

## Using the workbench

Select **Plastic Fracture → Double notch** to compare the two biaxial loading conditions. Both impose a vertical displacement of 0.40 mm at the top edge.

| Study | Left displacement magnitude | Left-to-top ratio |
| :-- | --: | --: |
| Equal biaxial | 0.40 mm | 1.00 |
| Unequal biaxial | 0.28 mm | 0.70 |

1. In **Mesh**, check both notch radii and select **Generate Mesh**.
2. In **Compute**, choose **Preview** for two steps or **Full** for up to 400 steps, then select **Run**.
3. In **Post-Process**, move through the damage history and open **Compare curves** to inspect the top reactions.

Use **Fit** to restore the full view and **Save Results** to copy the run to another folder. To reopen it on this or another computer, choose **Settings → Open Results** and select the saved folder’s `manifest.json`.

## Benchmarks

All eight panels show damage on the same Turbo scale, from 0 for intact material to 1 for fully fractured material. The [gallery settings](docs/benchmarks.md#gallery-data) identify the saved frames and explain where they differ from the default runs.

![Eight damage fields showing crack paths under monotonic and cyclic loading, including a diagonal crack between grooves and two approaching cracks in the aligned plate](docs/assets/benchmarks.png)

| Benchmark | Physical problem | Frame shown | Paper |
| :-- | :-- | :-- | :-- |
| [SENT Tension](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl) | Crack growth under tension | 0.008 mm, spectral split | Fig. 4 |
| [SENS Shear](BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl) | Crack deflection under shear | 0.020 mm, spectral split | Fig. 5 |
| [Double notch](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl) | Biaxial loading of a ductile plate | Step 24, displacement ratio 0.70 | Fig. 6 |
| [Flat grooved](BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl) | Effect of isotropic hardening on fracture | Step 95, 0.190 mm, H/E = 0.10 | Figs. 7–9 |
| [Three-point bending](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl) | Fatigue crack growth in a notched beam | Cycle 1,500 | Fig. 11 |
| [Offset notches](BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl) | Growth of two opposing fatigue cracks | Aligned, cycle 217 | Fig. 12 |
| [CT Fatigue](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl) | Cyclic loading of GH4169 at 550 °C | Cycle 16,000, gallery run | Fig. 13 |
| [SENT Fatigue](BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl) | Crack extension under cyclic plastic deformation | Cycle 598 | Figs. 14–15 |

The CT gallery run uses 100 cycles per block and reaches 14.52 mm of crack extension. Its integrated peak load is **49.68 kN per pin**. The [default CT model](docs/benchmarks.md#ct-fatigue) applies 25 kN per pin. See the [gallery settings and data](docs/benchmarks.md#ct-gallery-run) for the difference.

## Computational framework

| Component | Method |
| :-- | :-- |
| Finite elements | Gridap discretizes the plane-strain equations on triangular meshes generated by Gmsh. |
| Fracture | The two elastic fatigue benchmarks use AT1 and the other six use AT2. |
| Energy split | The elastic fracture cases compare the Amor volumetric–deviatoric split with the Miehe spectral split. |
| Plasticity | The J₂ models use linear, power-law or combined Voce and Armstrong–Frederick hardening. |
| Fatigue | The fatigue history reduces fracture resistance as loading accumulates. The CT model uses cycle jumps. |
| Solver | Staggered iterations alternate between the displacement and phase fields. |
| Desktop | PyQt5 displays the mesh, field histories and response curves. |

## Running Julia scripts

With Julia 1.12 on your path, run the following commands to build the SENT mesh and solve the tensile test.

```bash
git clone https://github.com/FCMzp05/PhaseFieldFracture.git
cd PhaseFieldFracture
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl
```

## Results and units

The workbench stores each run in a separate directory. For example, the three-point bending mesh stage creates these files.

```text
gui/gui_results/runs/tpb_fatigue/<run_id>/
├── runtime_params.json
├── manifest.json
└── native/
    ├── BeamWithNotchSymThreePtBending.msh
    └── mesh.png
```

A computation also writes `AT1/history.csv`, `AT1/cycle_*.vtu`, `AT1/damage_final.png`, `a_N_curve.png` and `F_u_curve.png` under its own `native/` directory.

| File | Contents |
| :-- | :-- |
| `.msh` | Gmsh nodes, elements and boundary groups |
| `.csv` | Load histories, crack extension or study summaries |
| `.vtu` | Spatial fields for the workbench and ParaView |
| `.png` | Mesh previews, field plots and curves |
| `.json` | Run settings and paths to saved results |

| Benchmarks | Length | Force | Stress |
| :-- | :-- | :-- | :-- |
| Elastic fatigue | mm | kN | GPa |
| All other cases | mm | N | MPa |

The elastic fatigue benchmarks use a fracture energy of 0.5 N/mm. Some CSV files also report forces in kN, as indicated by the column names.

## Citation

If you use PhaseFieldFracture in your research, please cite the [paper](https://doi.org/10.1016/j.advengsoft.2026.104222).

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

## License

PhaseFieldFracture is licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`).
