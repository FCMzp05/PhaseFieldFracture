# Flat-grooved specimen after Fang et al. (2019), Zhang et al. (2026), Table 6.
# The scan changes H = (H/E) E at fixed E. Lengths in mm, stress in MPa and Gc in N/mm.

using Gmsh: gmsh
using Gridap
using Gridap.Geometry
using Gridap.Geometry: get_cell_coordinates
using Gridap.TensorValues
using Gridap.CellData
using Gridap.FESpaces
using Gridap.Algebra
using GridapGmsh
using LinearAlgebra
using Statistics
using Printf
using DelimitedFiles
ENV["GKSwstype"] = "100"
using Plots
gr(show=false)

const PLOT_FONT_FAMILY = "Times"
default(
    fontfamily=PLOT_FONT_FAMILY,
    titlefontfamily=PLOT_FONT_FAMILY,
    guidefontfamily=PLOT_FONT_FAMILY,
    tickfontfamily=PLOT_FONT_FAMILY,
    legend_font_family=PLOT_FONT_FAMILY,
    tick_direction=:in,
)

include(joinpath(@__DIR__, "..", "_gui_runtime_override.jl"))
using .GuiRuntimeOverride

const GUI_RUNTIME = load_runtime_override(ARGS, "fang_flat_grooved_scan")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Specimen geometry in mm.
const W = 18.0
const H_specimen = 50.0
const r_notch = 2.5

const LEFT_NOTCH_X = 0.0
const LEFT_NOTCH_Y = 30.0
const RIGHT_NOTCH_X = W
const RIGHT_NOTCH_Y = 20.0

# Plane-strain J2 plasticity. Stress and hardening moduli are in MPa.
struct MaterialData
    E::Float64
    ν::Float64
    G::Float64
    λ::Float64
    σy0::Float64
    H_hard::Float64
end

function create_material(; H_ratio::Float64=0.1)
    E = get_float(GUI_PARAMS, "E", 71_480.0)
    ν = get_float(GUI_PARAMS, "nu", 0.3)
    G = E / (2 * (1 + ν))
    λ = E * ν / ((1 + ν) * (1 - 2 * ν))
    σy0 = get_float(GUI_PARAMS, "sigma_y0", 345.0)
    H_hard = H_ratio * E
    return MaterialData(E, ν, G, λ, σy0, H_hard)
end

# AT2 regularisation length (mm) and toughness (N/mm).
const lc = get_float(GUI_PARAMS, "lc", 0.2)
const Gc = get_float(GUI_PARAMS, "Gc", 9.31)
const η_stab = 1e-10
const THICKNESS = 1.0

const u_total = get_float(GUI_PARAMS, "u_total", 0.30)
const N_STEPS = get_int(GUI_PARAMS, "N_STEPS", 1000)
const Δu = u_total / N_STEPS
const STOP_REACTION_KN = 0.1
const STOP_AFTER_STEPS = 2

const max_stagger = 1000
const stagger_tol = 1e-3

const h_fine = get_float(GUI_PARAMS, "h_fine", lc / 3)
const h_coarse = get_float(GUI_PARAMS, "h_coarse", 3.0)

const BASE_OUTPUT_DIR = runtime_output_dir(GUI_RUNTIME, "results_PlasticFracture_FlatGrooved")
struct HisoScanCase
    label::String
    H_ratio::Float64
end

const HISO_SCAN_DEFAULT = (
    HisoScanCase("H01E", 0.1),
    HisoScanCase("H02E", 0.2),
    HisoScanCase("H05E", 0.5),
)

function load_hiso_scan_cases()
    raw_cases = get(GUI_RUNTIME, "scan_cases", nothing)
    raw_cases === nothing && return collect(HISO_SCAN_DEFAULT)
    raw_cases isa AbstractVector || error("scan_cases must be an array of objects")
    isempty(raw_cases) && error("scan_cases must contain at least one case")
    cases = HisoScanCase[]
    for (index, raw_case) in enumerate(raw_cases)
        raw_case isa Dict{String,Any} || error("scan_cases[$index] must be an object")
        label = String(strip(get_string(raw_case, "label", "")))
        isempty(label) && error("scan_cases[$index].label cannot be empty")
        H_ratio = get_float(raw_case, "h_ratio", NaN)
        isfinite(H_ratio) || error("scan_cases[$index].h_ratio must be finite")
        push!(cases, HisoScanCase(label, H_ratio))
    end
    return cases
end

const HISO_SCAN = load_hiso_scan_cases()
const SNAPSHOT_DAMAGE_LEVELS = [0.20, 0.60, 0.90, 0.99]

function elastic_stiffness_plane_strain(mat::MaterialData)
    λ, μ = mat.λ, mat.G
    C1111 = λ + 2μ
    C1122 = λ
    C1212 = μ
    return SymFourthOrderTensorValue(
        C1111, 0.0, C1122,
        0.0, C1212, 0.0,
        C1122, 0.0, C1111
    )
end

const ε = symmetric_gradient

mutable struct PlasticStateData
    εp::SymTensorValue{2,Float64,3}
    εp33::Float64
    εp_eq::Float64
end

PlasticStateData() = PlasticStateData(SymTensorValue{2,Float64}(0.0, 0.0, 0.0), 0.0, 0.0)

function copy_plastic_state(ps::PlasticStateData)
    return PlasticStateData(ps.εp, ps.εp33, ps.εp_eq)
end

function yield_stress(εp_eq::Float64, mat::MaterialData)
    return mat.σy0 + mat.H_hard * εp_eq
end

# Integral of the yield stress over equivalent plastic strain, as used in Eq. (27).
function plastic_strain_energy(εp_eq::Float64, mat::MaterialData)
    return mat.σy0 * εp_eq + 0.5 * mat.H_hard * εp_eq^2
end

# The scalar J2 increment is Δp = (q_trial − κ_n)/(3G + H) in effective stress space.
function return_mapping!(
    ε_total::SymTensorValue{2,Float64,3},
    plastic::PlasticStateData,
    mat::MaterialData,
    s_phasefield::Float64;
    update_state::Bool = true
)
    g_s = (1 - s_phasefield)^2 + η_stab
    λ = mat.λ
    μ = mat.G
    EG3 = 3.0 * μ

    εe11 = ε_total[1,1] - plastic.εp[1,1]
    εe22 = ε_total[2,2] - plastic.εp[2,2]
    εe12 = ε_total[1,2] - plastic.εp[1,2]
    εe33 = -plastic.εp33

    trεe = εe11 + εe22 + εe33
    σ11_0 = λ * trεe + 2μ * εe11
    σ22_0 = λ * trεe + 2μ * εe22
    σ33_0 = λ * trεe + 2μ * εe33
    σ12_0 = 2μ * εe12

    p = (σ11_0 + σ22_0 + σ33_0) / 3.0
    s11 = σ11_0 - p
    s22 = σ22_0 - p
    s33 = σ33_0 - p
    s12 = σ12_0
    σ_eq = sqrt(max(1.5 * (s11^2 + s22^2 + s33^2 + 2.0 * s12^2), 0.0))

    σy = yield_stress(plastic.εp_eq, mat)

    if σ_eq <= σy || σ_eq < 1e-10
        SSE = (σ11_0 * εe11 + σ22_0 * εe22 + σ33_0 * εe33 + 2.0 * σ12_0 * εe12) / 2.0
        return g_s * SymTensorValue{2,Float64}(σ11_0, σ12_0, σ22_0), SSE
    end

    DEQPL = (σ_eq - σy) / (EG3 + mat.H_hard)
    SYIELD = yield_stress(plastic.εp_eq + DEQPL, mat)
    inv_σ = 1.0 / σ_eq
    flow11 = s11 * inv_σ
    flow22 = s22 * inv_σ
    flow33 = s33 * inv_σ
    flow12 = s12 * inv_σ

    σ11_new = flow11 * SYIELD + p
    σ22_new = flow22 * SYIELD + p
    σ33_new = flow33 * SYIELD + p
    σ12_new = flow12 * SYIELD

    Δεp11 = 1.5 * flow11 * DEQPL
    Δεp22 = 1.5 * flow22 * DEQPL
    Δεp33 = 1.5 * flow33 * DEQPL
    Δεp12 = 1.5 * flow12 * DEQPL

    εe11_new = εe11 - Δεp11
    εe22_new = εe22 - Δεp22
    εe33_new = εe33 - Δεp33
    εe12_new = εe12 - Δεp12

    SSE = (σ11_new * εe11_new + σ22_new * εe22_new +
           σ33_new * εe33_new + 2.0 * σ12_new * εe12_new) / 2.0

    if update_state
        plastic.εp = plastic.εp + SymTensorValue{2,Float64}(Δεp11, Δεp12, Δεp22)
        plastic.εp33 = plastic.εp33 + Δεp33
        plastic.εp_eq = plastic.εp_eq + DEQPL
    end

    return g_s * SymTensorValue{2,Float64}(σ11_new, σ12_new, σ22_new), SSE
end

function create_mesh(output_dir::String)
    println("\nGenerating the Fang (2019) flat-grooved mesh...")
    println("  Geometry: W=$(W)mm × H=$(H_specimen)mm, r=$(r_notch)mm")
    println("  Mesh: h_fine=$(h_fine)mm, h_coarse=$(h_coarse)mm")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("Fang2019_flat_grooved")

    pt = 1
    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, h_coarse, pt); pt_BL = pt; pt += 1
    gmsh.model.geo.addPoint(W, 0.0, 0.0, h_coarse, pt); pt_BR = pt; pt += 1

    y_right_notch_bottom = RIGHT_NOTCH_Y - r_notch
    y_right_notch_top = RIGHT_NOTCH_Y + r_notch
    gmsh.model.geo.addPoint(W, y_right_notch_bottom, 0.0, h_fine, pt); pt_R_NB = pt; pt += 1
    gmsh.model.geo.addPoint(W, RIGHT_NOTCH_Y, 0.0, h_fine, pt); pt_R_NC = pt; pt += 1
    gmsh.model.geo.addPoint(W, y_right_notch_top, 0.0, h_fine, pt); pt_R_NT = pt; pt += 1
    gmsh.model.geo.addPoint(W - r_notch, RIGHT_NOTCH_Y, 0.0, h_fine, pt); pt_R_NL = pt; pt += 1

    gmsh.model.geo.addPoint(W, H_specimen, 0.0, h_coarse, pt); pt_TR = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, H_specimen, 0.0, h_coarse, pt); pt_TL = pt; pt += 1

    y_left_notch_bottom = LEFT_NOTCH_Y - r_notch
    y_left_notch_top = LEFT_NOTCH_Y + r_notch
    gmsh.model.geo.addPoint(0.0, y_left_notch_top, 0.0, h_fine, pt); pt_L_NT = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, LEFT_NOTCH_Y, 0.0, h_fine, pt); pt_L_NC = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, y_left_notch_bottom, 0.0, h_fine, pt); pt_L_NB = pt; pt += 1
    gmsh.model.geo.addPoint(r_notch, LEFT_NOTCH_Y, 0.0, h_fine, pt); pt_L_NR = pt; pt += 1

    line = 1
    gmsh.model.geo.addLine(pt_BL, pt_BR, line); line_bottom = line; line += 1
    gmsh.model.geo.addLine(pt_BR, pt_R_NB, line); line_right_lower = line; line += 1
    gmsh.model.geo.addCircleArc(pt_R_NB, pt_R_NC, pt_R_NL, line); line_right_arc1 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_R_NL, pt_R_NC, pt_R_NT, line); line_right_arc2 = line; line += 1
    gmsh.model.geo.addLine(pt_R_NT, pt_TR, line); line_right_upper = line; line += 1
    gmsh.model.geo.addLine(pt_TR, pt_TL, line); line_top = line; line += 1
    gmsh.model.geo.addLine(pt_TL, pt_L_NT, line); line_left_upper = line; line += 1
    gmsh.model.geo.addCircleArc(pt_L_NT, pt_L_NC, pt_L_NR, line); line_left_arc1 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_L_NR, pt_L_NC, pt_L_NB, line); line_left_arc2 = line; line += 1
    gmsh.model.geo.addLine(pt_L_NB, pt_BL, line); line_left_lower = line; line += 1
    gmsh.model.geo.addLine(pt_L_NR, pt_R_NL, line); line_crack_path = line; line += 1

    outer_loop = [
        line_bottom,
        line_right_lower, line_right_arc1, line_right_arc2, line_right_upper,
        line_top,
        line_left_upper, line_left_arc1, line_left_arc2, line_left_lower
    ]
    gmsh.model.geo.addCurveLoop(outer_loop, 1)
    gmsh.model.geo.addPlaneSurface([1], 1)

    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [line_bottom], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [line_top], 2)
    gmsh.model.setPhysicalName(1, 2, "top")

    gmsh.model.mesh.field.add("Distance", 1)
    gmsh.model.mesh.field.setNumbers(1, "CurvesList", [
        line_crack_path,
        line_left_arc1, line_left_arc2,
        line_right_arc1, line_right_arc2
    ])
    gmsh.model.mesh.field.setNumber(1, "Sampling", 300)

    gmsh.model.mesh.field.add("Threshold", 2)
    gmsh.model.mesh.field.setNumber(2, "InField", 1)
    gmsh.model.mesh.field.setNumber(2, "LcMin", h_fine)
    gmsh.model.mesh.field.setNumber(2, "LcMax", h_coarse)
    gmsh.model.mesh.field.setNumber(2, "DistMin", 3.0)
    gmsh.model.mesh.field.setNumber(2, "DistMax", 12.0)

    gmsh.model.mesh.field.setAsBackgroundMesh(2)
    gmsh.model.mesh.generate(2)

    num_nodes = length(gmsh.model.mesh.getNodes()[1])
    elem_types, elem_tags, _ = gmsh.model.mesh.getElements(2)
    n_tri = 0
    for (etype, tags) in zip(elem_types, elem_tags)
        if etype == 2
            n_tri += length(tags)
        end
    end
    println("  Nodes: $(num_nodes)")
    println("  Triangles: $(n_tri)")
    println("  h_fine = $(h_fine) mm")
    println("  refinement = slanted band + notch arcs")

    mesh_file = joinpath(output_dir, "mesh.msh")
    gmsh.write(mesh_file)
    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATED", n_tri)
    gmsh.finalize()
    return mesh_file
end

# Plane strain constrains total ε33, not the plastic or elastic parts.
@inline function amor_energy(e, λ, G, e33=0.0)
    t = e[1,1] + e[2,2] + e33
    m = t / 3
    dev2 = (e[1,1]-m)^2 + (e[2,2]-m)^2 + (e33-m)^2 + 2 * e[1,2]^2
    return (λ + 2G/3) * max(t, 0.0)^2 / 2 + G * dev2
end

# Table A.2 uses effective stress. The hydrostatic part cancels in Eq. (21).
@inline function effective_mises(e, G, e33=0.0)
    x, y = e[1,1], e[2,2]
    return G * sqrt(2 * ((x-y)^2 + (y-e33)^2 + (e33-x)^2 + 6*e[1,2]^2))
end

@inline function plastic_eigenstress(C, λ, state)
    a = λ * state.εp33
    return (C ⊙ state.εp) + SymTensorValue{2,Float64}(a, 0.0, a)
end

# For prescribed displacements proportional to one scalar load and no
# tractions, u / load is a valid virtual displacement of unit amplitude.
function conjugate_force(uh, stress, load, dΩ)
    load > 0 || throw(ArgumentError("Expected a positive displacement"))
    force = sum(∫(stress ⊙ symmetric_gradient(uh)) * dΩ) / load
    isfinite(force) || error("Non-finite reaction")
    return force
end

function ductile_increment(replay, dh, states, history, mat, C, V_d, U_d, Ω, dΩ, points)
    committed_d = dh
    trial_H = similar(history)
    function drive!(uh, trial)
        strains = evaluate(symmetric_gradient(uh), points)
        for i in eachindex(trial)
            ps = trial[i]
            elastic = strains[i][1] - ps.εp
            ψplus = amor_energy(elastic, mat.λ, mat.G, -ps.εp33)
            trial_H[i] = max(history[i], ψplus + plastic_strain_energy(ps.εp_eq, mat))
        end
        return CellField(trial_H, Ω)
    end

    # Each staggered trial replays the same physical increment, including
    # its substeps. Only the final plastic state is committed.
    for iteration in 1:max_stagger
        trial = copy_plastic_state.(states)
        uh = replay(dh, trial)
        H = drive!(uh, trial)
        next = solve_phase_field(committed_d, H, V_d, U_d, dΩ)
        values = get_free_dof_values(next)
        err = norm(values - get_free_dof_values(dh)) / max(norm(values), eps())
        dh = next
        if err < stagger_tol
            accepted = copy_plastic_state.(states)
            uh = replay(dh, accepted)
            H = drive!(uh, accepted)
            eigenstress = CellField([plastic_eigenstress(C, mat.λ, ps) for ps in accepted], Ω)
            weight = (d -> (1-d)^2 + η_stab) ∘ dh
            stress = weight * ((C ⊙ symmetric_gradient(uh)) - eigenstress)
            copyto!(states, accepted)
            copyto!(history, trial_H)
            return uh, dh, H, stress
        end
    end
    error("Ductile staggered solve did not converge after $max_stagger iterations")
end

function compute_elastoplastic_stress!(
    uh, dh, plastic_states::Vector{PlasticStateData},
    mat::MaterialData, Ω, update::Bool;
    cell_points=nothing
)
    nc = num_cells(Ω)
    if cell_points === nothing
        quad = CellQuadrature(Ω, 2)
        cell_points = get_cell_points(quad)
    end
    εh = ε(uh)
    ε_qp = evaluate(εh, cell_points)
    d_qp = evaluate(dh, cell_points)

    σ_vals = Vector{SymTensorValue{2,Float64,3}}(undef, nc)
    sse_vals = zeros(nc)
    for i in 1:nc
        ε_cell = ε_qp[i][1]
        d_cell = clamp(d_qp[i][1], 0.0, 1.0)
        σ_vals[i], sse_vals[i] = return_mapping!(ε_cell, plastic_states[i], mat, d_cell, update_state=update)
    end
    return σ_vals, sse_vals
end

function solve_displacement(
    dh, plastic_states::Vector{PlasticStateData},
    mat::MaterialData, C_tensor,
    u_val::Float64, V_u, dΩ, Ω,
    uh_prev, u_prev::Float64;
    cell_points_cache=nothing
)
    g_d(d) = (1 - d)^2 + η_stab
    nc = num_cells(Ω)
    plastic_work = [copy_plastic_state(ps) for ps in plastic_states]

    Δu_step = u_val - u_prev
    n_sub = max(1, ceil(Int, abs(Δu_step) / 0.002))
    uh = uh_prev

    for sub in 1:n_sub
        u_cur = u_prev + Δu_step * sub / n_sub
        u_bottom(x) = VectorValue(0.0, 0.0)
        u_top(x) = VectorValue(0.0, u_cur)
        U_u_cur = TrialFESpace(V_u, [u_bottom, u_top])

        plastic_sub_start = [copy_plastic_state(ps) for ps in plastic_work]

        for picard in 1:1000
            u_old = copy(get_free_dof_values(uh))

            σp_vals = Vector{SymTensorValue{2,Float64,3}}(undef, nc)
            for i in 1:nc
                σp_vals[i] = plastic_eigenstress(C_tensor, mat.λ, plastic_work[i])
            end
            σp_field = CellField(σp_vals, Ω)

            a(u, v) = ∫((g_d ∘ dh) * (C_tensor ⊙ ε(u)) ⊙ ε(v)) * dΩ
            l(v) = ∫((g_d ∘ dh) * σp_field ⊙ ε(v)) * dΩ

            op = AffineFEOperator(a, l, U_u_cur, V_u)
            uh = solve(op)

            for i in 1:nc
                plastic_work[i].εp = plastic_sub_start[i].εp
                plastic_work[i].εp33 = plastic_sub_start[i].εp33
                plastic_work[i].εp_eq = plastic_sub_start[i].εp_eq
            end
            compute_elastoplastic_stress!(uh, dh, plastic_work, mat, Ω, true,
                                          cell_points=cell_points_cache)

            u_change = norm(get_free_dof_values(uh) - u_old) / (norm(get_free_dof_values(uh)) + 1e-10)
            u_change < 1e-5 && break
            picard == 1000 && error("Plastic equilibrium failed at displacement $u_cur")
        end
    end

    for i in 1:nc
        plastic_states[i].εp = plastic_work[i].εp
        plastic_states[i].εp33 = plastic_work[i].εp33
        plastic_states[i].εp_eq = plastic_work[i].εp_eq
    end
    return uh
end

function solve_phase_field(dh_prev, H_field, V_d, U_d, dΩ)
    a(d, φ) = ∫(
        (Gc / lc + 2.0 * H_field) * d * φ +
        Gc * lc * ∇(d) ⋅ ∇(φ)
    ) * dΩ
    b(φ) = ∫(2.0 * H_field * φ) * dΩ

    op = AffineFEOperator(a, b, U_d, V_d)
    dh_solved = solve(op)

    d_new = get_free_dof_values(dh_solved)
    d_old = get_free_dof_values(dh_prev)
    for i in eachindex(d_new)
        isfinite(d_new[i]) || error("Non-finite damage at degree of freedom $i")
        d_new[i] = clamp(max(d_new[i], d_old[i]), 0.0, 1.0)
    end
    return FEFunction(U_d, d_new)
end

function plot_mesh_png(Ω, output_dir)
    cell_coords = get_cell_coordinates(Ω)
    nc = num_cells(Ω)

    p = plot(aspect_ratio=:equal, size=(500, 800), dpi=200,
             xlabel="x (mm)", ylabel="y (mm)",
             title="Fang 2019 mesh ($(nc) elements)",
             legend=false, grid=false, framestyle=:box,
             xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
             tick_direction=:in, foreground_color_axis=:black,
             foreground_color_border=:black, foreground_color_guide=:black)

    xs, ys = mesh_outline_xy(cell_coords)
    plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.15, label=false)
    savefig(p, joinpath(output_dir, "geometry_mesh.png"))
    closeall()
end

function plot_cell_scalar_png(cell_coords, cell_values::Vector{Float64};
    title::String, out_file::String, cmap=:jet, dpi::Int=150,
    vmin::Union{Nothing,Float64}=nothing, vmax::Union{Nothing,Float64}=nothing)

    cmin = isnothing(vmin) ? minimum(cell_values) : vmin
    cmax = isnothing(vmax) ? maximum(cell_values) : vmax
    if !(cmax > cmin)
        cmax = cmin + 1e-12
    end

    p = plot(aspect_ratio=:equal, size=(500, 800), dpi=dpi,
             xlabel="x (mm)", ylabel="y (mm)", title=title, legend=false)
    grad = cgrad(cmap)

    for i in eachindex(cell_coords)
        verts = cell_coords[i]
        xs = [v[1] for v in verts]
        ys = [v[2] for v in verts]
        val = isfinite(cell_values[i]) ? cell_values[i] : cmin
        t = clamp((val - cmin) / (cmax - cmin), 0.0, 1.0)
        plot!(p, Shape(xs, ys), fillcolor=grad[t], linecolor=:transparent, linewidth=0.0, label="")
    end
    savefig(p, out_file)
    closeall()
end

function save_snapshot(
    tag::String,
    uh,
    dh,
    plastic_states,
    mat,
    H_prev,
    Ω,
    cell_points_cache,
    cell_coords,
    output_dir
)
    d_qp = evaluate(dh, cell_points_cache)
    d_vals = [clamp(mean(d_qp[i]), 0.0, 1.0) for i in eachindex(d_qp)]
    epspeq_vals = [ps.εp_eq for ps in plastic_states]
    strains = evaluate(ε(uh), cell_points_cache)
    vm = [effective_mises(strains[i][1] - ps.εp, mat.G, -ps.εp33)
          for (i, ps) in enumerate(plastic_states)]
    energy = [plastic_strain_energy(p, mat) for p in epspeq_vals]

    plot_cell_scalar_png(
        cell_coords, d_vals,
        title="Damage d | $(tag)",
        out_file=joinpath(output_dir, "damage_$(tag).png"),
        cmap=:jet, dpi=150, vmin=0.0, vmax=1.0
    )

    writevtk(
        Ω,
        joinpath(output_dir, "result_$(tag)"),
        cellfields=[
            "d" => dh,
            "u" => uh,
            "epspeq" => CellField(epspeq_vals, Ω),
            "psip" => CellField(energy, Ω),
            "sigmaeq" => CellField(vm, Ω),
            "H" => H_prev
        ],
        nsubcells=4
    )
end

function plot_force_displacement_single(u_hist, f_hist, output_dir, scan_case::HisoScanCase)
    p = plot(
        u_hist, f_hist,
        linewidth=2.2,
        color=:blue,
        xlabel="Displacement u (mm)",
        ylabel="Force (kN)",
        title="Fang 2019 flat grooved specimen | $(scan_case.label)",
        legend=false,
        grid=true
    )
    savefig(p, joinpath(output_dir, "F_u_curve_flat_grooved_$(scan_case.label).png"))
    closeall()
end

function plot_force_displacement_comparison(curves, output_dir)
    p = plot(
        xlabel="Displacement u (mm)",
        ylabel="Force (kN)",
        title="Fang 2019 flat grooved specimen | H scan",
        grid=true,
        size=(850, 620),
        dpi=220,
        legend=:bottomright
    )

    colors = [:blue, :red, :green, :orange, :black]
    for (i, curve) in enumerate(curves)
        plot!(p, curve.u_hist, curve.f_hist,
              linewidth=2.1,
              color=colors[mod1(i, length(colors))],
              label=curve.label)
    end
    savefig(p, joinpath(output_dir, "F_u_curve_scan.png"))
    closeall()
end

function run_single_case(scan_case::HisoScanCase)
    H_ratio = scan_case.H_ratio
    mat = create_material(H_ratio=H_ratio)
    C_tensor = elastic_stiffness_plane_strain(mat)

    case_dir = joinpath(BASE_OUTPUT_DIR, scan_case.label)
    mkpath(case_dir)

    println("\n" * "=" ^ 80)
    println("Fang 2019 flat grooved specimen | $(scan_case.label)")
    println("=" ^ 80)
    println("  E = $(mat.E/1e3) GPa, ν = $(mat.ν), σy = $(mat.σy0) MPa")
    println("  H = $(mat.H_hard) MPa ($(H_ratio)E)")
    println("  Gc = $(Gc) N/mm, lc = $(lc) mm")
    println("  Plane strain, Amor, AT2, k=$(η_stab)")
    println("=" ^ 80)

    run_t0 = time()

    mesh_file = create_mesh(case_dir)
    model = GmshDiscreteModel(mesh_file)
    writevtk(model, joinpath(case_dir, "mesh"))

    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)

    plot_mesh_png(Ω, case_dir)

    order = 1

    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    # The bottom grip is fixed. The top grip permits lateral contraction.
    V_u = TestFESpace(model, reffe_u, conformity=:H1,
                      dirichlet_tags=["bottom", "top"],
                      dirichlet_masks=[(true, true), (false, true)])

    reffe_d = ReferenceFE(lagrangian, Float64, order)
    V_d = TestFESpace(model, reffe_d, conformity=:H1)
    U_d = TrialFESpace(V_d)

    quad_cache = CellQuadrature(Ω, 2)
    cell_points_cache = get_cell_points(quad_cache)

    nc = num_cells(Ω)
    println("  Elements: $(nc)")

    plastic_states = [PlasticStateData() for _ in 1:nc]
    history = zeros(nc)
    H_prev = CellField(history, Ω)

    dh = interpolate_everywhere(x -> 0.0, U_d)
    u_bottom_init(x) = VectorValue(0.0, 0.0)
    u_top_init(x) = VectorValue(0.0, 0.0)
    U_u_init = TrialFESpace(V_u, [u_bottom_init, u_top_init])
    uh = zero(U_u_init)

    disp_history = Float64[]
    force_history = Float64[]
    dmax_history = Float64[]
    epspeq_history = Float64[]
    time_history = Float64[]
    cell_coords = get_cell_coordinates(Ω)

    u_prev = 0.0
    peak_force_kN = -Inf
    reaction_stop_trigger_step::Union{Nothing,Int} = nothing
    snapshot_done = falses(length(SNAPSHOT_DAMAGE_LEVELS))

    println("\nStarting monotonic tension...")

    for step in 1:N_STEPS
        u_val = step * Δu

        uh, dh, H_prev, stress = ductile_increment(dh, plastic_states, history, mat, C_tensor,
                                                    V_d, U_d, Ω, dΩ, cell_points_cache) do d, trial
            solve_displacement(d, trial, mat, C_tensor, u_val, V_u, dΩ, Ω, uh, u_prev;
                               cell_points_cache=cell_points_cache)
        end
        F_y_kN = THICKNESS * conjugate_force(uh, stress, u_val, dΩ) / 1000
        d_max = maximum(get_free_dof_values(dh))
        epspeq_max = maximum(ps.εp_eq for ps in plastic_states)
        elapsed_s = time() - run_t0

        push!(disp_history, u_val)
        push!(force_history, F_y_kN)
        push!(dmax_history, d_max)
        push!(epspeq_history, epspeq_max)
        push!(time_history, elapsed_s)

        peak_force_kN = max(peak_force_kN, F_y_kN)

        if step % 10 == 0 || step <= 5
            @printf("  step %4d/%d | u = %.4f mm | F = %.3f kN | d_max = %.4f | εp_max = %.6f\n",
                    step, N_STEPS, u_val, F_y_kN, d_max, epspeq_max)
        end

        for (i, threshold) in enumerate(SNAPSHOT_DAMAGE_LEVELS)
            if !snapshot_done[i] && d_max >= threshold
                tag = @sprintf("d%03d_step%04d", round(Int, 100 * threshold), step)
                save_snapshot(tag, uh, dh, plastic_states, mat, H_prev, Ω,
                              cell_points_cache, cell_coords, case_dir)
                snapshot_done[i] = true
            end
        end

        u_prev = u_val

        if isnothing(reaction_stop_trigger_step)
            if peak_force_kN > STOP_REACTION_KN && F_y_kN <= STOP_REACTION_KN
                reaction_stop_trigger_step = step
                @printf("  Reaction fell to %.3f kN at step %d. Stopping after %d more steps.\n",
                        STOP_REACTION_KN, step, STOP_AFTER_STEPS)
            end
        elseif step >= reaction_stop_trigger_step + STOP_AFTER_STEPS
            @printf("  Completed %d steps after the threshold. Stopping at step %d.\n",
                    STOP_AFTER_STEPS, step)
            break
        end
    end

    csv_file = joinpath(case_dir, "force_displacement_$(scan_case.label).csv")
    open(csv_file, "w") do io
        println(io, "step,time_s,u_mm,F_kN,d_max,epspeq_max")
        for i in eachindex(disp_history)
            @printf(io, "%d,%.8f,%.8f,%.8f,%.8f,%.8f\n",
                    i, time_history[i], disp_history[i], force_history[i], dmax_history[i], epspeq_history[i])
        end
    end

    plot_force_displacement_single(disp_history, force_history, case_dir, scan_case)
    save_snapshot("final", uh, dh, plastic_states, mat, H_prev, Ω,
                  cell_points_cache, cell_coords, case_dir)

    runtime_s = time() - run_t0

    return (
        label = scan_case.label,
        H_ratio = H_ratio,
        runtime_s = runtime_s,
        n_steps = length(disp_history),
        u_final = isempty(disp_history) ? 0.0 : disp_history[end],
        f_peak = isempty(force_history) ? 0.0 : maximum(force_history),
        d_final = isempty(dmax_history) ? 0.0 : dmax_history[end],
        u_hist = copy(disp_history),
        f_hist = copy(force_history),
    )
end

function run_simulation()
    mkpath(BASE_OUTPUT_DIR)
    rows = NamedTuple[]
    for scan_case in HISO_SCAN
        push!(rows, run_single_case(scan_case))
    end

    summary_csv = joinpath(BASE_OUTPUT_DIR, "scan_summary.csv")
    open(summary_csv, "w") do io
        println(io, "label,H_ratio,runtime_s,n_steps,u_final_mm,f_peak_kN,d_final")
        for row in rows
            @printf(io, "%s,%.2f,%.8f,%d,%.8f,%.8f,%.8f\n",
                    row.label, row.H_ratio, row.runtime_s, row.n_steps, row.u_final, row.f_peak, row.d_final)
        end
    end

    plot_force_displacement_comparison(rows, BASE_OUTPUT_DIR)
    println("\nScan summary saved: $(summary_csv)")
end

function build_mesh_assets_only()
    mkpath(BASE_OUTPUT_DIR)
    println("=" ^ 80)
    println("Fang 2019 flat grooved specimen | mesh stage")
    println("=" ^ 80)
    for scan_case in HISO_SCAN
        case_dir = joinpath(BASE_OUTPUT_DIR, scan_case.label)
        mkpath(case_dir)
        mesh_progress("GENERATING", scan_case.label)
        mesh_file = create_mesh(case_dir)
        model = GmshDiscreteModel(mesh_file)
        Ω = Triangulation(model)
        writevtk(model, joinpath(case_dir, "mesh"))
        mesh_progress("RENDERING")
        plot_mesh_png(Ω, case_dir)
        println("  mesh ready: $(scan_case.label)")
    end
end

function main()
    if GUI_RUN_MODE == "mesh"
        build_mesh_assets_only()
        println("Mesh stage completed.")
        flush(stdout)
        return
    end
    run_simulation()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
