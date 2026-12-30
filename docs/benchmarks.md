# Benchmark guide

[Workbench](../README.md#using-the-workbench) · [Installation](installation.md) · [Paper](https://doi.org/10.1016/j.advengsoft.2026.104222) · [Fields and units](#fields-and-units)

Run each command from the repository root after [initializing the Julia project](installation.md#julia-for-manual-launches-and-scripts). Each script builds its own mesh and runs with the defaults listed below. Copy earlier results before repeating a run in the same output directory.

The commands use the script paths in Appendix A.3 and the project environment in Appendix A.5. The workbench keeps its runs separately under `gui/gui_results/runs/`.

## Gallery data

The [gallery](../README.md#benchmarks) preserves each specimen’s aspect ratio and uses a common damage scale from 0 to 1. The table describes the frames shown. The sections below give the default script settings.

| Case | Frame shown | Loading and mesh details |
| :-- | :-- | :-- |
| SENT Tension | Top displacement 0.008 mm | Spectral split |
| SENS Shear | Horizontal displacement 0.020 mm | Spectral split |
| Double notch | Step 24 | Top displacement 0.40 mm, left-to-top displacement ratio 0.70, demonstration mesh with `h_fine = 0.15` mm |
| Flat grooved | Step 95, top displacement 0.190 mm | H/E = 0.10, displacement increment 0.002 mm, preview mesh with `h_fine = 0.25` mm |
| Three-point bending | Cycle 1,500 | Peak displacement 0.0125 mm, R = 0, `hf = 0.006` mm, `hfc = 0.0003` mm at the notch tip |
| Offset notches | Cycle 217, aligned | Both tips start at y = 25 mm. Peak displacement 0.05 mm, R = 0.10, `h_band = 0.05` mm |
| [CT Fatigue](#ct-gallery-run) | Cycle 16,000 | Integrated peak force 49.68 kN per pin, R = 0.10, 20 load steps per representative cycle, fixed jump of 100 cycles, `h_fine = 0.2` mm |
| SENT Fatigue | Cycle 598 | Peak displacement 0.001 mm, R = 0 |

The flat-grooved, bending, aligned-notch and CT panels were computed with a separate local implementation using linear triangular elements. The bending run continued beyond the default 400 cycles. By cycle 1,500 the crack had grown 1.129 mm from the initial notch. In the aligned plate, the horizontal gap fell from 13.00 to 3.05 mm. The cracks were still separate at cycle 217. Both measurements use nodes with damage d ≥ 0.95 connected to the initial notch tips.

### CT gallery run

[Crack growth history (CSV)](assets/ct-fatigue.csv) · [Damage fields (VTU)](assets/ct-fatigue.vtu)

The gallery shows a separate calculation using the loading and damage conventions of the [original CT script](https://github.com/FCMzp05/PhaseFieldFracture/blob/b93569355b63f1f9d0ffbd73a3e38cda07f35223/BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl). It illustrates the crack path. It does not validate fatigue life under the 25 kN load stated in Section 4.4.1.

The original script divides the nominal force of 25 kN by the 25 mm thickness and the half-circumference of a 5 mm radius pin. Applying that traction around the full 31.21445 mm meshed perimeter gives **49.68 kN per pin**. The [default script](#ct-fatigue) normalizes by the full mesh perimeter and gives 25 kN per pin.

The gallery calculation uses the Table 8 material values, a 14 mm initial notch, 0.4 mm length scale and 22,924 linear triangles. It uses the archived frozen flow direction, a residual stiffness of 0.0001 and a maximum of ten Picard iterations per load substep, stopping early for unchanged plastic strains. A second horizontal restraint eliminates rigid rotation. The phase field is updated at each load level. The fatigue factor is `(alpha_T / (alpha_bar + alpha_T))^2`, and the phase-field driving term includes plastic work. The default model uses thresholded degradation and elastic driving.

The CSV reports the furthest node with damage at least 0.5 connected to the notch through damaged mesh edges. Extension is measured from the initial tip. In ParaView, select the following point fields on a fixed scale from 0 to 1.

| Cycle | Field | Crack extension (mm) |
| ---: | :--- | ---: |
| 4,000 | `d_04000` | 0.523 |
| 8,000 | `d_08000` | 2.567 |
| 12,000 | `d_12000` | 5.858 |
| 16,000 | `d` | 14.519 |

## Elastic fracture

Both specimens measure 1 × 1 mm and have a 0.5 mm initial crack. The material has an elastic modulus of 210,000 MPa. The AT2 parameters are `Gc` = 2.7 N/mm and `l0` = 0.015 mm.

Each script compares the Amor and Miehe splits on the same mesh. The two splits have distinct file tags, `amor_eta1em10` and `spectral_eta1em10`. In the workbench, select one split for each run.

### SENT Tension

[Script](../BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl) · Section 4.1.1 · Fig. 4

```bash
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENT_Tension.jl
```

In both loading stages, the top displacement increases by 8 × 10⁻⁶ mm per step up to 0.008 mm.

The directory `results_ElasticFracture_SENT_Tension/` contains `mesh_SENT.msh`, `F_u_curve_<tag>.csv` and field snapshots. The CSV records vertical displacement and reaction force.

### SENS Shear

[Script](../BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl) · Section 4.1.2 · Fig. 5

```bash
julia --project=. BenchmarkCases_Organized/ElasticFracture/ElasticFracture_SENS_Shear.jl
```

The top edge moves horizontally in 0.00002 mm increments up to 0.020 mm, while the left edge restrains vertical motion.

The directory `results_ElasticFracture_SENS_Shear/` contains `mesh_SENS.msh`, `F_u_curve_<tag>.csv` and field snapshots. Both elastic fracture scripts report the reaction in N and kN.

## Plastic fracture

### Double notch

[Script](../BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl) · Section 4.2.1 · Fig. 6

```bash
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_DoubleNotched.jl
```

The 10 × 10 mm plate has notch radii of 2.5 mm and 2.0 mm. The default fine mesh size is 0.01 mm for a 0.03 mm phase-field length. Over at most 400 steps, the top edge moves 0.40 mm vertically. The left edge moves 0.40 mm or 0.28 mm horizontally.

The fine region extends 2 mm from each notch arc. Along the ligament, the half-width tapers from 2.05 mm near the roots to 1.30 mm at midspan. The taper starts 2.3 mm from the nearer root and ends at 3.7 mm. Outside this region the default target size increases to 0.025, 0.06, 0.15 and 0.45 mm at offsets of 0.3, 0.8, 1.5 and 3 mm.

Within each scan, cases with matching radii and mesh sizes reuse the mesh and preview. Each case retains its own files and starts with independent material and damage states.

The workflow diagram and gallery use the same 24-step demonstration with 6,438 triangles. The response curve shows the vertical reaction at the top edge (`F_kN`). The column `F_generalized_kN` also accounts for the work of the horizontal load.

In `results_PlasticFracture_DoubleNotched/`, `paper/` and `load_bias/` correspond to displacement ratios of 1.00 and 0.70. Each folder contains `force_displacement.csv`, while `scan_summary.csv` compares both studies.

- `F_kN` records the signed top reaction.
- `F_left_x_kN` records the horizontal reaction on the left edge.
- `F_generalized_kN` gives the force conjugate to the prescribed top displacement.

### Flat grooved

[Script](../BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl) · Section 4.2.2 · Figs. 7–9

```bash
julia --project=. BenchmarkCases_Organized/PlasticFracture/PlasticFracture_FlatGrooved.jl
```

The three studies use hardening ratios H/E of 0.10, 0.20 and 0.50 at a fixed Young’s modulus of 71,480 MPa. The prescribed displacement reaches 0.30 mm over at most 1,000 steps.

In `results_PlasticFracture_FlatGrooved/`, the folders `H01E/`, `H02E/` and `H05E/` contain the corresponding `force_displacement_<label>.csv` files. The file `scan_summary.csv` lists peak forces and final damage.

## Elastic fatigue

The elastic fatigue benchmarks use a fracture energy of 0.5 N/mm. Both use AT1 with an elastic modulus of 20.8 GPa. Each cycle adds positive increments of the driving force to the fatigue history.

### Three-point bending

[Script](../BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl) · Section 4.3.1 · Fig. 11

```bash
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_TPB_AT1.jl
```

The 8 × 2 mm notched beam undergoes cyclic bending at a load ratio of zero. Each cycle reaches a peak displacement of 0.0125 mm. The default loading history spans 400 cycles with 10 steps per cycle.

The directory `results_ElasticFatigue_TPB_AT1/` contains the mesh and two response plots. The folder `AT1/` contains `history.csv`, `cycle_*.vtu` and `damage_final.png`. The history records the load, displacement, crack tip, crack extension and fatigue variables.

The workbench shows displacement and equivalent stress at peak load when the VTU contains `u_peak` and `sigmaeq_peak`. The matching strain and damage fields are `epsi_peak` and `d_peak`. The original fields `u`, `uh`, `epsi`, `sigmaeq` and `d` describe the end of the cycle. At zero load ratio the elastic specimen unloads to zero stress.

In `history.csv`, `crack_surface_mm` and its legacy alias `frac_energy` give the integrated AT1 crack density in mm. The column `fracture_dissipation_kN_mm_per_mm` accumulates the change in crack density weighted by the local fracture energy at each damage update, per unit thickness.

### Offset notches

[Script](../BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl) · Section 4.3.2 · Fig. 12

```bash
julia --project=. BenchmarkCases_Organized/ElasticFatigue/ElasticFatigue_OffsetDoubleNotch.jl
```

The 18 × 50 mm plate has two notches with vertical offsets of 0, 4 or 8 mm. Each study applies up to 400 cycles at a load ratio of 0.10 and a peak displacement of 0.05 mm.

The directory `results_ElasticFatigue_OffsetDoubleNotch/` contains `scan_summary.csv` and the folders `aligned/`, `offset_mid/` and `offset_large/`. Each `history.csv` tracks both crack extensions and the projected gap. The script saves snapshots every 20 cycles and at selected stages of crack growth.

## Elastoplastic fatigue

### CT Fatigue

[Script](../BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl) · Section 4.4.1 · Fig. 13

```bash
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_CT.jl
```

The compact-tension model combines Voce and Armstrong–Frederick hardening for GH4169 at 550 °C. The maximum pin force is 25 kN and the load ratio is 0.10. The default jump spans 100 cycles, with a limit of 60,000 cycles.

The script shortens a jump to reach cycles 4,000, 8,000, 12,000 and 16,000. The model multiplies the fatigue increment for one cycle by the actual jump size. For example, a nominal jump of 300 advances from 3,900 to 4,000 and then to 4,300.

The directory `results_PlasticFatigue_CT/` contains `cycle_summary.csv`, `result_cycle*.vtu` and `result_final.vtu`. The column `actual_jump` records how many cycles each row represents. The script interpolates `cycle_failure` when the crack tip reaches 36 mm and leaves the other entries blank.

### SENT Fatigue

[Script](../BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl) · Section 4.4.2 · Figs. 14–15

```bash
julia --project=. BenchmarkCases_Organized/PlasticFatigue/PlasticFatigue_SENT.jl
```

The single-edge specimen follows a power-law hardening model under cyclic tension. The maximum displacement is 0.001 mm and the load ratio is zero. The script resolves up to 800 cycles with 20 steps per cycle.

The directory `results_PlasticFatigue_SENT/` contains `cycle_summary.csv`, `crack_growth.png` and field snapshots. The column `delta_a_mm` measures crack extension from the initial tip.

## Fields and units

Both elastic fatigue cases use mm, kN and GPa, while the other six use mm, N and MPa. Column names identify forces that the scripts convert to kN.

Open a VTU snapshot in ParaView and select **Warp by Vector** with `u` to display the deformed specimen. Each file contains the fields relevant to its model.

| Field | Meaning |
| :-- | :-- |
| `d` | Damage, from 0 for intact material to 1 for fully fractured material |
| `u` | Displacement vector in mm |
| `sigmaeq` | Effective von Mises stress including the out-of-plane stress |
| `epspeq` | Equivalent plastic strain |
| `psip` | Integral of the isotropic yield stress over equivalent plastic strain |
| `alpha_bar` | Accumulated fatigue history |
| `falpha` | Fatigue degradation factor |
| `d_at_load` | Damage held fixed during loading before the end-of-cycle update |

Some snapshots also use `uh` for `u`, `Fdeg` for `falpha` or `alphabar` for `alpha_bar`. Use `d` to compare damage across cases because the elastic fatigue models use `s = 1 - d` for the intact fraction.
