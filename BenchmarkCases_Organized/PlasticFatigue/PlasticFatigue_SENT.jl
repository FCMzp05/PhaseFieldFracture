# Power-law J2 fatigue after Li et al. (2025), Fig. 9(a).
# Zhang et al. (2026), Table 9. Units are mm, N and MPa.

using Gmsh: gmsh
using Gridap
using Gridap.Geometry
using Gridap.Geometry: get_node_coordinates, get_cell_coordinates
using Gridap.TensorValues
using Gridap.CellData
using Gridap.FESpaces
using Gridap.Algebra
using GridapGmsh
using LinearAlgebra
using Statistics
using Printf
using Plots
gr()
using DelimitedFiles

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

const GUI_RUNTIME = load_runtime_override(ARGS, "sent_elasto_plastic_fatigue")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Geometry in mm.
const W = 1.0
const H = 1.0
const a0 = 0.5

# Material parameters in MPa. The out-of-plane stress participates in J2 yielding.
struct MaterialData
    E::Float64
    ν::Float64
    G::Float64
    λ::Float64
    σy0::Float64
    n::Float64
end

function create_material()
    E = get_float(GUI_PARAMS, "E", 210000.0)
    ν = get_float(GUI_PARAMS, "nu", 0.3)
    G = E / (2 * (1 + ν))
    λ = E * ν / ((1 + ν) * (1 - 2 * ν))
    σy0 = get_float(GUI_PARAMS, "sigma_y0", 440.0)
    n = get_float(GUI_PARAMS, "n", 0.1)
    return MaterialData(E, ν, G, λ, σy0, n)
end

const mat = create_material()

# AT2 parameters in mm and N/mm. The fatigue threshold is in MPa.
const l0 = get_float(GUI_PARAMS, "l0", 0.02)
const Gc = get_float(GUI_PARAMS, "Gc", 2.7)
const αT = get_float(GUI_PARAMS, "alpha_T", 11.25)
const η_stab = 1e-10

const η_plastic = get_float(GUI_PARAMS, "eta_plastic", 1.0)

const u_max = get_float(GUI_PARAMS, "u_max", 0.001)
const R_load = get_float(GUI_PARAMS, "R_load", 0.0)
const u_min = R_load * u_max

const N_CYCLES = get_int(GUI_PARAMS, "N_CYCLES", 800)
const N_STEPS_PER_CYCLE = get_int(GUI_PARAMS, "N_STEPS_PER_CYCLE", 20)

const ENABLE_PNG = get_bool(GUI_PARAMS, "ENABLE_PNG", false)
const SAVE_PNG_EVERY = get_int(GUI_PARAMS, "SAVE_PNG_EVERY", 10)
const PNG_DPI = 110
const PLOT_CELL_EDGES = false
const FORCE_GC_EVERY = 20
const SAVE_PROGRESS_VTK = true
const VTK_A_LEVELS = [0.02, 0.10, 0.20, 0.30]

const h_fine = get_float(GUI_PARAMS, "h_fine", 0.005)
const h_coarse = get_float(GUI_PARAMS, "h_coarse", 0.05)
h_fine < a0 && h_fine <= h_coarse || error("Invalid SENT mesh sizes")
const OUTPUT_DIR = runtime_output_dir(GUI_RUNTIME, "results_PlasticFatigue_SENT")
const TIP_X_BACK = 3.0 * l0
const TIP_X_FRONT = 1.0 * l0
const TIP_Y_HALF = 3.0 * l0
const WAKE_X_BACK = 10.0 * l0
const AHEAD_X_FRONT = 5.0 * l0
const AHEAD_ALPHA_FRONT = 2.0 * l0
const EPSP_ACTIVE_THRESH = 1e-4
const EPSP_ZONE_THRESH = 1e-2

# Start from an equilibrated minimum. Count the peak and the return to minimum once.
function cycle_levels(peak, ratio, steps)
    isfinite(peak) && peak > 0 && 0 <= ratio < 1 ||
        throw(ArgumentError("Expected a positive peak and 0 ≤ R < 1"))
    steps >= 2 && iseven(steps) ||
        throw(ArgumentError("The cycle needs an even number of substeps ≥ 2"))
    up = range(peak*ratio, peak; length=steps÷2+1)
    return vcat(up[2:end], up[end-1:-1:1])
end

@inline function fatigue_factor(α, threshold)
    isfinite(α) && α >= 0 && isfinite(threshold) && threshold > 0 ||
        throw(DomainError((α,threshold), "Invalid fatigue history or threshold"))
    α <= threshold ? 1.0 : (2threshold / (α + threshold))^2
end

# Gridap writes the returned states into the leading arguments of update_state!.
# All state fields must refer to the very same quadrature points.
function fatigue_state(dΩ)
    points = get_cell_points(dΩ)
    (;points, previous=CellState(0.0,points), increment=CellState(0.0,points),
      accumulated=CellState(0.0,points), factor=CellState(1.0,points))
end

# Eqs. (28)–(31). Preload sets the reference without adding to the cycle range.
function observe_fatigue!(history, instant; preload=false)
    function observe(previous,increment,current)
        change = preload ? 0.0 : max(current-previous,0.0)
        return true, current, increment + change
    end
    update_state!(observe,history.previous,history.increment,instant)
end

function commit_cycle!(history, jump, threshold)
    jump > 0 || throw(ArgumentError("Cycle jump must be positive"))
    function commit(accumulated,increment,factor)
        total = accumulated + jump * increment
        return true, total, 0.0, fatigue_factor(total,threshold)
    end
    update_state!(commit,history.accumulated,history.increment,history.factor)
end

# Map scalar P1 DOF ids to physical points through the cell-local numbering.
# The four fatigue problems impose no Dirichlet data on the phase field.
function crack_graph(Ω, V)
    cells = get_cell_dof_ids(V)
    coords = get_cell_coordinates(Ω)
    n = num_free_dofs(V)
    xy = Vector{NTuple{2,Float64}}(undef,n)
    neighbours = [Int[] for _ in 1:n]
    for c in eachindex(cells)
        ids, points = cells[c], coords[c]
        length(ids) == length(points) == 3 || error("Expected scalar P1 triangles")
        for (node,point) in zip(ids,points)
            xy[node] = (point[1],point[2])
            for other in ids
                node == other || push!(neighbours[node],other)
            end
        end
    end
    foreach(unique!,neighbours)
    return (;xy,neighbours)
end

function notch_node(graph, x, y)
    id = argmin(i->hypot(graph.xy[i][1]-x,graph.xy[i][2]-y),eachindex(graph.xy))
    point = graph.xy[id]
    hypot(point[1]-x,point[2]-y) < 1e-7 || error("No mesh node at the notch tip")
    id
end

# Follow only thresholded nodes connected to the initial notch through P1 edges.
function connected_front(graph,damage,root,threshold; axis=1, direction=1)
    seen = falses(length(damage))
    damage[root] >= threshold || return graph.xy[root],seen
    seen[root] = true
    queue = [root]
    front = root
    for i in queue
        if direction * (graph.xy[i][axis] - graph.xy[front][axis]) > 0
            front = i
        end
        for j in graph.neighbours[i]
            if !seen[j] && damage[j] >= threshold
                push!(queue,j)
                seen[j] = true
            end
        end
    end
    return graph.xy[front],seen
end

function elastic_stiffness()
    C1111 = mat.E * (1 - mat.ν) / ((1 + mat.ν) * (1 - 2 * mat.ν))
    C1122 = mat.E * mat.ν / ((1 + mat.ν) * (1 - 2 * mat.ν))
    C1212 = mat.E / (2 * (1 + mat.ν))

    return SymFourthOrderTensorValue(
        C1111, 0.0, C1122,
        0.0, C1212, 0.0,
        C1122, 0.0, C1111
    )
end

const C_tensor = elastic_stiffness()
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

function yield_stress(εp_eq::Float64)
    return mat.σy0 * (1 + (mat.E / mat.σy0) * εp_eq)^mat.n
end

function plastic_strain_energy(εp_eq::Float64)
    if abs(εp_eq) < 1e-12
        return 0.0
    end

    if abs(mat.n + 1) < 1e-10
        @warn "Hardening exponent n is close to -1, using linear approximation"
        return mat.σy0 * εp_eq
    end

    term = (1 + (mat.E / mat.σy0) * εp_eq)^(mat.n + 1)
    return (mat.σy0^2 / mat.E) * (term - 1) / (mat.n + 1)
end

@inline function elastic_stress_components_plane_strain(
    ε_total::SymTensorValue{2,Float64,3},
    plastic::PlasticStateData
)
    εe11 = ε_total[1,1] - plastic.εp[1,1]
    εe22 = ε_total[2,2] - plastic.εp[2,2]
    εe12 = ε_total[1,2] - plastic.εp[1,2]
    εe33 = -plastic.εp33
    trεe = εe11 + εe22 + εe33

    σ11 = 2.0 * mat.G * εe11 + mat.λ * trεe
    σ22 = 2.0 * mat.G * εe22 + mat.λ * trεe
    σ33 = 2.0 * mat.G * εe33 + mat.λ * trεe
    σ12 = 2.0 * mat.G * εe12

    return σ11, σ22, σ33, σ12
end

@inline function von_mises_eq_3d(σ11, σ22, σ33, σ12)
    p = (σ11 + σ22 + σ33) / 3.0
    s11 = σ11 - p
    s22 = σ22 - p
    s33 = σ33 - p
    s12 = σ12
    σ_eq = sqrt(1.5 * (s11^2 + s22^2 + s33^2 + 2.0 * s12^2))
    return σ_eq, s11, s22, s33, s12
end

function return_mapping!(
    ε_total::SymTensorValue{2,Float64,3},
    plastic::PlasticStateData,
    s_phasefield::Float64;
    update_state::Bool = true
)
    σ11_trial, σ22_trial, σ33_trial, σ12_trial =
        elastic_stress_components_plane_strain(ε_total, plastic)

    σ_eq_trial, s11, s22, s33, s12 = von_mises_eq_3d(σ11_trial, σ22_trial, σ33_trial, σ12_trial)

    σy = yield_stress(plastic.εp_eq)

    g_s = (1 - s_phasefield)^2 + η_stab

    f_trial = σ_eq_trial - σy

    if f_trial <= 0.0 || σ_eq_trial < 1e-10
        return g_s * SymTensorValue{2,Float64}(σ11_trial, σ12_trial, σ22_trial)
    end

    # With N = 3s/(2q), N:N = 3/2 and the plastic multiplier equals Δp.
    Δγ = 0.0
    tol = 1e-9 * mat.σy0

    for iter in 1:50
        εp_eq_new = plastic.εp_eq + Δγ
        σy_new = yield_stress(εp_eq_new)
        σ_eq_new = σ_eq_trial - 3.0 * mat.G * Δγ

        residual = σ_eq_new - σy_new

        if abs(residual) < tol
            inv = (σ_eq_trial > 1e-12) ? (1.0 / σ_eq_trial) : 0.0
            Δεp11 = 1.5 * Δγ * s11 * inv
            Δεp22 = 1.5 * Δγ * s22 * inv
            Δεp33 = 1.5 * Δγ * s33 * inv
            Δεp12 = 1.5 * Δγ * s12 * inv

            if update_state
                plastic.εp = plastic.εp + SymTensorValue{2,Float64}(Δεp11, Δεp12, Δεp22)
                plastic.εp33 = plastic.εp33 + Δεp33
                plastic.εp_eq = εp_eq_new
            end

            plastic_tmp = update_state ? plastic : PlasticStateData(
                plastic.εp + SymTensorValue{2,Float64}(Δεp11, Δεp12, Δεp22),
                plastic.εp33 + Δεp33,
                εp_eq_new
            )
            σ11, σ22, σ33, σ12 = elastic_stress_components_plane_strain(ε_total, plastic_tmp)
            return g_s * SymTensorValue{2,Float64}(σ11, σ12, σ22)
        end

        term = (1 + (mat.E / mat.σy0) * εp_eq_new)
        dσy_dα = term > 1e-10 ? mat.n * mat.E * term^(mat.n - 1) : 0.0
        dR_dΔγ = -3.0 * mat.G - dσy_dα

        if abs(dR_dΔγ) < 1e-15
            @warn "Singular Jacobian in return mapping"
            break
        end

        Δγ = max(Δγ - residual / dR_dΔγ, 0.0)
    end

    error("Power-law return mapping did not converge")
end

# Plane strain gives εe33 = −εp33 in the three-dimensional Amor split.
function tensile_elastic_strain_energy(
    ε_total::SymTensorValue{2,Float64,3},
    plastic::PlasticStateData
)
    εe11 = ε_total[1,1] - plastic.εp[1,1]
    εe22 = ε_total[2,2] - plastic.εp[2,2]
    εe12 = ε_total[1,2] - plastic.εp[1,2]
    εe33 = -plastic.εp33

    trεe = εe11 + εe22 + εe33
    tr_pos = max(trεe, 0.0)
    K = mat.λ + (2.0 / 3.0) * mat.G

    m = trεe / 3.0
    dev11 = εe11 - m
    dev22 = εe22 - m
    dev33 = εe33 - m
    dev12 = εe12
    dev_norm2 = dev11^2 + dev22^2 + dev33^2 + 2.0 * dev12^2

    return 0.5 * K * tr_pos^2 + mat.G * dev_norm2
end

function fatigue_degradation(α::Real)
    return fatigue_factor(α,αT)
end

phase_field_degradation(s::Real) = (1 - s)^2 + η_stab

function compute_DWEP_regions(
    plastic_states::Vector{PlasticStateData},
    s_cell_vals::Vector{Float64},
    cell_centers,
    x_tip::Float64
)
    Φ_total = 0.0
    Φ_tip = 0.0
    Φ_wake = 0.0
    Φ_ahead = 0.0
    y_crack = H / 2.0
    for i in eachindex(plastic_states)
        s_i = clamp(s_cell_vals[i], 0.0, 1.0)
        weight = max(1.0 - phase_field_degradation(s_i), 0.0)
        contrib = weight * plastic_states[i].εp_eq
        Φ_total += contrib

        cx, cy = cell_centers[i][1], cell_centers[i][2]
        abs(cy - y_crack) > TIP_Y_HALF && continue
        if x_tip - l0 <= cx <= x_tip + 3.0 * l0
            Φ_tip += contrib
        end
        if x_tip - WAKE_X_BACK <= cx < x_tip - l0
            Φ_wake += contrib
        end
        if x_tip <= cx <= x_tip + AHEAD_X_FRONT
            Φ_ahead += contrib
        end
    end
    return Φ_total, Φ_tip, Φ_wake, Φ_ahead
end

function update_cycle_plastic_increment!(
    Δψp_last_array::Vector{Float64},
    ψp_state_prev_array::Vector{Float64},
    plastic_states::Vector{PlasticStateData}
)
    for i in eachindex(plastic_states)
        ψp_now = plastic_strain_energy(plastic_states[i].εp_eq)
        Δψp_last_array[i] = max(ψp_now - ψp_state_prev_array[i], 0.0)
        ψp_state_prev_array[i] = ψp_now
    end
end

function compute_tip_metrics_incremental(
    uh_field, plastic_states::Vector{PlasticStateData}, Δψp_last_array::Vector{Float64},
    cell_centers, x_tip::Float64, cell_points_cache, n_cells::Int
)
    ε_at_qp = evaluate(ε(uh_field), cell_points_cache)
    ψe_sum = 0.0
    Δψp_sum = 0.0
    n_tip = 0
    y_crack = H / 2.0
    for i in 1:n_cells
        cx, cy = cell_centers[i][1], cell_centers[i][2]
        in_tip_zone = (cx >= x_tip - TIP_X_BACK) &&
                      (cx <= x_tip + TIP_X_FRONT) &&
                      (abs(cy - y_crack) <= TIP_Y_HALF)
        !in_tip_zone && continue
        n_tip += 1
        ψe_cell = 0.0
        for q in 1:length(ε_at_qp[i])
            ψe_cell = max(ψe_cell, tensile_elastic_strain_energy(ε_at_qp[i][q], plastic_states[i]))
        end
        ψe_sum += ψe_cell
        Δψp_sum += Δψp_last_array[i]
    end
    n_tip == 0 && return (0.0, 0.0, 1.0, 0)
    ψe_tip_mean = ψe_sum / n_tip
    Δψp_tip_mean = Δψp_sum / n_tip
    χe = ψe_tip_mean / (ψe_tip_mean + Δψp_tip_mean + 1e-12)
    return (ψe_tip_mean, Δψp_tip_mean, χe, n_tip)
end

function compute_tip_metrics_cumulative(
    uh_field, plastic_states::Vector{PlasticStateData},
    cell_centers, x_tip::Float64, cell_points_cache, n_cells::Int
)
    ε_at_qp = evaluate(ε(uh_field), cell_points_cache)
    ψe_sum = 0.0
    ψp_sum = 0.0
    n_tip = 0
    y_crack = H / 2.0
    for i in 1:n_cells
        cx, cy = cell_centers[i][1], cell_centers[i][2]
        in_tip_zone = (cx >= x_tip - TIP_X_BACK) &&
                      (cx <= x_tip + TIP_X_FRONT) &&
                      (abs(cy - y_crack) <= TIP_Y_HALF)
        !in_tip_zone && continue
        n_tip += 1
        ψe_cell = 0.0
        for q in 1:length(ε_at_qp[i])
            ψe_cell = max(ψe_cell, tensile_elastic_strain_energy(ε_at_qp[i][q], plastic_states[i]))
        end
        ψe_sum += ψe_cell
        ψp_sum += plastic_strain_energy(plastic_states[i].εp_eq)
    end
    n_tip == 0 && return (0.0, 0.0, 1.0, 0)
    ψe_tip_mean = ψe_sum / n_tip
    ψp_tip_mean = ψp_sum / n_tip
    χe = ψe_tip_mean / (ψe_tip_mean + ψp_tip_mean + 1e-12)
    return (ψe_tip_mean, ψp_tip_mean, χe, n_tip)
end

function compute_alpha_bar_ahead_metrics(ᾱ_array::Vector{Float64}, cell_centers, x_tip::Float64)
    vals = Float64[]
    y_crack = H / 2.0
    for i in eachindex(ᾱ_array)
        cx, cy = cell_centers[i][1], cell_centers[i][2]
        if x_tip <= cx <= x_tip + AHEAD_ALPHA_FRONT && abs(cy - y_crack) <= TIP_Y_HALF
            push!(vals, ᾱ_array[i])
        end
    end
    isempty(vals) && return (0.0, 0.0, 0)
    return (mean(vals), maximum(vals), length(vals))
end

function compute_plastic_zone_metrics(
    plastic_states::Vector{PlasticStateData},
    εp_eq_before_cycle::Vector{Float64},
    cell_centers,
    x_tip::Float64
)
    y_crack = H / 2.0
    n_plastic_active = 0
    r_p_estimate = 0.0
    for i in eachindex(plastic_states)
        Δεp_eq = plastic_states[i].εp_eq - εp_eq_before_cycle[i]
        if Δεp_eq > EPSP_ACTIVE_THRESH
            n_plastic_active += 1
        end
        if plastic_states[i].εp_eq > EPSP_ZONE_THRESH
            cx, cy = cell_centers[i][1], cell_centers[i][2]
            r_p_estimate = max(r_p_estimate, hypot(cx - x_tip, cy - y_crack))
        end
    end
    return n_plastic_active, r_p_estimate
end

function compute_damage_metrics(sh, s_cell_vals::Vector{Float64}, cell_centers, cell_points_cache)
    y_crack = H / 2.0
    ∇s_at_qp = evaluate(∇(sh), cell_points_cache)
    max_grad_s = 0.0
    for cell_grads in ∇s_at_qp
        for g in cell_grads
            max_grad_s = max(max_grad_s, norm(g))
        end
    end
    xs_midband = Float64[]
    n_cells_s_above_01 = 0
    for i in eachindex(s_cell_vals)
        s_i = s_cell_vals[i]
        s_i > 0.1 && (n_cells_s_above_01 += 1)
        cx, cy = cell_centers[i][1], cell_centers[i][2]
        if 0.1 < s_i < 0.9 && abs(cy - y_crack) <= TIP_Y_HALF
            push!(xs_midband, cx)
        end
    end
    damage_zone_width = isempty(xs_midband) ? 0.0 : (maximum(xs_midband) - minimum(xs_midband))
    return max_grad_s, damage_zone_width, n_cells_s_above_01
end

function linear_fit_slope(x::Vector{Float64}, y::Vector{Float64})
    length(x) < 2 && return 0.0
    x̄ = mean(x)
    ȳ = mean(y)
    denom = sum((xi - x̄)^2 for xi in x)
    denom <= 1e-30 && return 0.0
    return sum((x[i] - x̄) * (y[i] - ȳ) for i in eachindex(x)) / denom
end

function project_to_fe_space(q, V_proj, dΩ)
    a(u, v) = ∫(u * v) * dΩ
    b(v) = ∫(v * q) * dΩ
    op = AffineFEOperator(a, b, V_proj, V_proj)
    return solve(op)
end

function create_mesh()
    println("\nGenerating the pre-cracked SENT mesh...")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("SENT")

    y_crack = H / 2.0
    CH = h_fine

    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, h_coarse, 1)
    gmsh.model.geo.addPoint(W, 0.0, 0.0, h_coarse, 2)
    gmsh.model.geo.addPoint(W, H/2, 0.0, h_coarse, 22)
    gmsh.model.geo.addPoint(W, H, 0.0, h_coarse, 3)
    gmsh.model.geo.addPoint(0.0, H, 0.0, h_coarse, 4)
    gmsh.model.geo.addPoint(0.0, y_crack + 0.5*CH, 0.0, h_coarse, 5)
    gmsh.model.geo.addPoint(a0 - CH, y_crack + 0.5*CH, 0.0, h_fine, 6)
    gmsh.model.geo.addPoint(a0, y_crack, 0.0, h_fine, 7)
    gmsh.model.geo.addPoint(a0 - CH, y_crack - 0.5*CH, 0.0, h_fine, 8)
    gmsh.model.geo.addPoint(0.0, y_crack - 0.5*CH, 0.0, h_coarse, 9)

    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 22, 11)
    gmsh.model.geo.addLine(22, 3, 2)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 5, 4)
    gmsh.model.geo.addLine(5, 6, 5)
    gmsh.model.geo.addLine(6, 7, 6)
    gmsh.model.geo.addLine(7, 8, 7)
    gmsh.model.geo.addLine(8, 9, 8)
    gmsh.model.geo.addLine(9, 1, 9)

    gmsh.model.geo.addCurveLoop([1, 11, 2, 3, 4, 5, 6, 7, 8, 9], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)

    gmsh.model.geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [1], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [3], 2)
    gmsh.model.setPhysicalName(1, 2, "top")

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn", h_fine)
    gmsh.model.mesh.field.setNumber(1, "VOut", h_coarse)
    gmsh.model.mesh.field.setNumber(1, "XMin", a0 - 0.1)
    gmsh.model.mesh.field.setNumber(1, "XMax", W)
    gmsh.model.mesh.field.setNumber(1, "YMin", y_crack - 0.15)
    gmsh.model.mesh.field.setNumber(1, "YMax", y_crack + 0.15)

    gmsh.model.mesh.field.setAsBackgroundMesh(1)
    gmsh.model.mesh.generate(2)

    mesh_file = joinpath(OUTPUT_DIR, "mesh.msh")
    gmsh.write(mesh_file)

    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    println("  Mesh nodes: $(n_nodes)")
    println("  Crack band: h=$(h_fine)mm, far field: h=$(h_coarse)mm")

    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATED", length(gmsh.model.mesh.getElementsByType(2)[1]))
    gmsh.finalize()
    return mesh_file
end

function plot_mesh(model)
    try
        Ω = Triangulation(model)
        cell_coords = get_cell_coordinates(Ω)

        p = plot(aspect_ratio=:equal, size=(700, 700), dpi=300,
                xlabel="x (mm)", ylabel="y (mm)", legend=false, grid=false,
                title="SENT Mesh ($(num_cells(Ω)) elements)", framestyle=:box,
                xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
                tick_direction=:in, foreground_color_axis=:black,
                foreground_color_border=:black, foreground_color_guide=:black)

        xs, ys = mesh_outline_xy(cell_coords)
        plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.3, label=false)
        savefig(p, joinpath(OUTPUT_DIR, "mesh.png"))
        println("  Mesh plot saved: mesh.png")
    catch e
        GUI_RUN_MODE == "mesh" && rethrow()
        @warn "Mesh plot failed: $e"
    end
end

function plot_cell_scalar_png(cell_coords, cell_values::Vector{Float64};
                              title::String, out_file::String, dpi::Int=120,
                              cmap=:jet, vmin::Union{Nothing,Float64}=nothing,
                              vmax::Union{Nothing,Float64}=nothing)
    vmin_use = isnothing(vmin) ? minimum(cell_values) : vmin
    vmax_use = isnothing(vmax) ? maximum(cell_values) : vmax
    denom = max(vmax_use - vmin_use, 1e-12)
    grad = cgrad(cmap)

    p = plot(
        aspect_ratio=:equal,
        size=(700, 700),
        dpi=dpi,
        xlabel="x (mm)",
        ylabel="y (mm)",
        title=title,
        legend=false
    )

    n_cells_plot = length(cell_coords)
    for i_cell in 1:n_cells_plot
        verts = cell_coords[i_cell]
        xs = [v[1] for v in verts]
        ys = [v[2] for v in verts]
        ξ = clamp((cell_values[i_cell] - vmin_use) / denom, 0.0, 1.0)
        color = grad[ξ]

        plot!(p, Shape(xs, ys),
              fillcolor=color,
              linecolor=:transparent,
              linealpha=0.0,
              linewidth=0.0,
              label="")
    end

    savefig(p, out_file)
    closeall()
end

function compute_stress!(uh, sh, plastic_states, Ω, cell_points, update_state)
    εh = ε(uh)
    ε_at_qp = evaluate(εh, cell_points)
    s_at_qp = evaluate(sh, cell_points)

    n_cells = num_cells(Ω)
    σ_values = Vector{SymTensorValue{2,Float64,3}}(undef, n_cells)

    for i in 1:n_cells
        ε_cell = ε_at_qp[i][1]
        s_cell = clamp(s_at_qp[i][1], 0.0, 1.0)
        σ_values[i] = return_mapping!(ε_cell, plastic_states[i], s_cell,
                                      update_state=update_state)
    end

    return σ_values
end

function solve_displacement(sh, plastic_states, u_val, V_u, dΩ, Ω,
                           uh_prev, u_prev, cell_points)
    g_s(s) = (1 - s)^2 + η_stab
    n_cells = num_cells(Ω)
    plastic_work = [copy_plastic_state(ps) for ps in plastic_states]

    Δu = u_val - u_prev
    n_substeps = max(1, ceil(Int, abs(Δu) / (u_max / 10)))
    uh = uh_prev

    for substep in 1:n_substeps
        applied = u_prev + Δu * substep / n_substeps
        U_u = TrialFESpace(V_u, [x -> VectorValue(0.0,0.0), x -> VectorValue(0.0,applied)])
        plastic_start = [copy_plastic_state(ps) for ps in plastic_work]

        for picard in 1:1000
            u_old = copy(get_free_dof_values(uh))

            σp_vals = Vector{SymTensorValue{2,Float64,3}}(undef, n_cells)
            for i in 1:n_cells
                σp_in = C_tensor ⊙ plastic_work[i].εp
                add = mat.λ * plastic_work[i].εp33
                σp_vals[i] = σp_in + SymTensorValue{2,Float64}(add, 0.0, add)
            end
            σp_field = CellField(σp_vals, Ω)

            a(u, v) = ∫((g_s ∘ sh) * (C_tensor ⊙ ε(u)) ⊙ ε(v)) * dΩ
            l(v) = ∫((g_s ∘ sh) * σp_field ⊙ ε(v)) * dΩ

            op = AffineFEOperator(a, l, U_u, V_u)
            uh = solve(op)

            for i in 1:n_cells
                plastic_work[i].εp = plastic_start[i].εp
                plastic_work[i].εp33 = plastic_start[i].εp33
                plastic_work[i].εp_eq = plastic_start[i].εp_eq
            end
            compute_stress!(uh, sh, plastic_work, Ω, cell_points, true)

            u_change = norm(get_free_dof_values(uh) - u_old) /
                      (norm(get_free_dof_values(uh)) + 1e-10)
            u_change < 1e-4 && break
            picard == 1000 && error("Plastic equilibrium failed at displacement $applied")
        end
    end

    for i in 1:n_cells
        plastic_states[i].εp = plastic_work[i].εp
        plastic_states[i].εp33 = plastic_work[i].εp33
        plastic_states[i].εp_eq = plastic_work[i].εp_eq
    end

    return uh
end

function solve_phase_field(sh_prev, H_field, f_dg, V_s, U_s, dΩ)
    P = H_field

    a(s, ϕ) = ∫(
        (2.0 * P + (f_dg * Gc / l0)) * s * ϕ +
        f_dg * Gc * l0 * ∇(s) ⋅ ∇(ϕ)
    ) * dΩ

    b(ϕ) = ∫(2.0 * P * ϕ) * dΩ

    op = AffineFEOperator(a, b, U_s, V_s)
    sh_solved = solve(op)

    s_new = get_free_dof_values(sh_solved)
    s_old = get_free_dof_values(sh_prev)

    for i in 1:length(s_new)
        isfinite(s_new[i]) || error("Non-finite damage at degree of freedom $i")
        s_new[i] = clamp(max(s_new[i], s_old[i]), 0.0, 1.0)
    end

    return FEFunction(U_s, s_new)
end

function run_simulation()
    mkpath(OUTPUT_DIR)

    println("\n" * "="^80)
    println("Elastoplastic SENT fatigue crack growth")
    println("  H = max{ψe+ + βψp}, β=$(η_plastic)")
    println("Material parameters (Table 9):")
    println("  E = $(mat.E/1e3) GPa")
    println("  ν = $(mat.ν)")
    println("  σy0 = $(mat.σy0) MPa")
    println("  n = $(mat.n)")
    println("Phase-field parameters:")
    println("  l0 = $(l0) mm")
    println("  Gc = $(Gc) N/mm")
    println("  αT = $(αT) N/mm²")
    println("Loading:")
    println("  u_max = $(u_max) mm")
    println("  R = $(R_load)")
    println("="^80)

    mesh_file = create_mesh()
    model = GmshDiscreteModel(mesh_file)
    writevtk(model, joinpath(OUTPUT_DIR, "mesh"))
    plot_mesh(model)

    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)

    order = 1

    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    V_u = TestFESpace(model, reffe_u, conformity=:H1,
                      dirichlet_tags=["bottom", "top"],
                      dirichlet_masks=[(true, true), (false, true)])

    U_u = TrialFESpace(V_u)

    reffe_s = ReferenceFE(lagrangian, Float64, order)
    V_s = TestFESpace(model, reffe_s, conformity=:H1)
    U_s = TrialFESpace(V_s)

    reffe_L2 = ReferenceFE(lagrangian, Float64, order)
    V_L2 = FESpace(model, reffe_L2, conformity=:L2)

    quad_cache = CellQuadrature(Ω, 2)
    cell_points_cache = get_cell_points(quad_cache)

    n_cells = num_cells(Ω)
    println("\nElements: $(n_cells)")

    plastic_states = [PlasticStateData() for _ in 1:n_cells]
    H_prev = CellState(0.0,dΩ)
    history = fatigue_state(dΩ)
    graph = crack_graph(Ω,V_s)
    root = notch_node(graph,a0,H/2)
    N_CYCLES > 0 && SAVE_PNG_EVERY > 0 || error("Invalid cycle or snapshot count")
    levels = cycle_levels(u_max,R_load,N_STEPS_PER_CYCLE)
    ψp_state_prev_array = zeros(Float64, n_cells)
    Δψp_last_array = zeros(Float64, n_cells)

    sh = interpolate_everywhere(x -> 0.0, U_s)
    uh = zero(U_u)

    println("Initial state: d=0, ᾱ=0")

    cycle_history = Int[]
    crack_history = Float64[]
    time_history = Float64[]
    prev_phi_dwep = 0.0
    prev_phi_tip = 0.0
    prev_alpha_bar_max = 0.0
    prev_crack_length = 0.0
    recent_N = Float64[]
    recent_alpha_bar_max = Float64[]
    run_t0 = time()
    next_vtk_idx = 1

    khf_csv_path = joinpath(OUTPUT_DIR, "khf_data.csv")
    khf_io = open(khf_csv_path, "w")
    println(khf_io, "N,time_s,a,",
            "alpha_max,alpha_mean,alpha_var,alpha_tip_mean,",
            "psip_max,psip_mean,psip_var,psip_tip_mean,",
            "psie_max,psie_mean,psie_var,psie_tip_mean,",
            "d_max,d_mean,d_tip_mean")

    diag_csv_path = joinpath(OUTPUT_DIR, "diagnostics.csv")
    diag_io = open(diag_csv_path, "w")
    println(diag_io,
            "N,time_s,ΔN,alpha_bar_max,s_max,alpha_p_max,f,x_tip,delta_a," *
            "phi_dwep,phi_tip,phi_wake,phi_ahead," *
            "delta_phi_block,delta_phi_per_cycle_proxy," *
            "delta_alpha_block,delta_alpha_per_cycle_proxy," *
            "delta_a_block,delta_a_per_cycle_proxy," *
            "phi_tip_rate,alpha_bar_rate_linfit," *
            "psie_tip_peak_mean,psie_tip_unload_mean,psie_peak_unload_ratio," *
            "dpsip_tip_mean,psip_tip_mean,chi_e_peak,chi_e_unload,chi_e_peak_cum,chi_e_unload_cum,n_tip," *
            "alpha_bar_tip_ahead_mean,alpha_bar_tip_ahead_max,n_ahead_alpha_cells," *
            "n_plastic_active,r_p_estimate,max_grad_s,damage_zone_width,n_cells_s_above_01")

    current_cycle = 0
    u_prev = 0.0

    println("\nStarting fatigue cycles...")
    cell_coords = get_cell_coordinates(Ω)

    cell_centers = [sum(cell_coords[i]) / length(cell_coords[i]) for i in 1:n_cells]
    ψ_elastic = zeros(n_cells)
    ψ_total = zeros(n_cells)
    plot_max_epspeq = 1e-8
    plot_max_psip = 1e-8
    plot_max_sigmaeq = 1e-8
    plot_max_alphabar = 1e-8

    while current_cycle < N_CYCLES
        current_cycle += 1

        if current_cycle % 10 == 0 || current_cycle <= 5
            println("\nCycle N=$(current_cycle)")
        end

        uh_peak = uh
        peak_states = copy_plastic_state.(plastic_states)
        εp_eq_before_cycle = [ps.εp_eq for ps in plastic_states]
        loaded_damage = sh
        for j in 0:length(levels)
            u_val = j == 0 ? last(levels) : levels[j]
            uh = solve_displacement(loaded_damage,plastic_states,u_val,V_u,dΩ,Ω,uh,u_prev,cell_points_cache)
            u_prev = u_val
            if j == length(levels) ÷ 2
                uh_peak = uh
                peak_states = copy_plastic_state.(plastic_states)
            end
            strains = evaluate(ε(uh),cell_points_cache)
            for i in 1:n_cells
                ps = plastic_states[i]
                ψ_elastic[i] = tensile_elastic_strain_energy(strains[i][1],ps)
                ψ_total[i] = ψ_elastic[i] + η_plastic * plastic_strain_energy(ps.εp_eq)
            end
            drive = CellField(ψ_total,Ω)
            update_state!((old,value)->(true,max(old,value)),H_prev,drive)
            g = (d -> (1-d)^2 + η_stab) ∘ loaded_damage
            observe_fatigue!(history,g*drive;preload=j==0)
        end
        commit_cycle!(history,1,αT)
        H_field = project_to_fe_space(H_prev,V_L2,dΩ)
        f_field = project_to_fe_space(history.factor,V_L2,dΩ)
        # Keep the damage used for equilibrium alongside the end-of-cycle update.
        sh = solve_phase_field(loaded_damage,H_field,f_field,V_s,U_s,dΩ)
        α_values = evaluate(history.accumulated,history.points)
        ᾱ_accumulated = [mean(values) for values in α_values]
        f_values = [mean(values) for values in evaluate(history.factor,history.points)]

        max_εp_eq = maximum([ps.εp_eq for ps in plastic_states])
        max_s = maximum(get_free_dof_values(sh))
        max_ᾱ = maximum(maximum,α_values)

        εh_end = ε(uh)
        ε_at_qp_end = evaluate(εh_end, cell_points_cache)
        max_σ_eq = 0.0
        stress_end = zeros(n_cells)
        for i in 1:n_cells
            ε_cell = ε_at_qp_end[i][1]
            σ11, σ22, σ33, σ12 = elastic_stress_components_plane_strain(ε_cell, plastic_states[i])
            σ_eq, _, _, _, _ = von_mises_eq_3d(σ11, σ22, σ33, σ12)
            stress_end[i] = σ_eq
            max_σ_eq = max(max_σ_eq, σ_eq)
        end

        tip,_ = connected_front(graph,get_free_dof_values(sh),root,0.5)
        a_current = tip[1]
        Δa = a_current - a0
        update_cycle_plastic_increment!(Δψp_last_array, ψp_state_prev_array, plastic_states)
        elapsed_s = time() - run_t0

        push!(cycle_history, current_cycle)
        push!(crack_history, Δa)
        push!(time_history, elapsed_s)

        tip_x_lo = a_current - 3*l0
        tip_x_hi = a_current + l0
        tip_y_c  = H / 2.0
        tip_mask = [
            let cx = cell_centers[i][1], cy = cell_centers[i][2]
                tip_x_lo <= cx <= tip_x_hi && abs(cy - tip_y_c) <= 3*l0
            end
            for i in 1:n_cells
        ]

        ψp_vals_now = [plastic_strain_energy(plastic_states[i].εp_eq) for i in 1:n_cells]
        α_all  = ᾱ_accumulated
        ψp_all = ψp_vals_now
        ψe_all = copy(ψ_elastic)

        s_at_qp_now = evaluate(sh, cell_points_cache)
        d_all = [sum(clamp(v, 0.0, 1.0) for v in s_at_qp_now[i]) / max(length(s_at_qp_now[i]), 1)
                 for i in 1:n_cells]

        α_tip  = α_all[tip_mask]
        ψp_tip = ψp_all[tip_mask]
        ψe_tip = ψe_all[tip_mask]
        d_tip  = d_all[tip_mask]

        α_max   = maximum(α_all)
        α_mean  = sum(α_all) / n_cells
        α_var   = sum((x - α_mean)^2 for x in α_all) / n_cells
        α_tmean = isempty(α_tip)  ? 0.0 : sum(α_tip)  / length(α_tip)

        ψp_max   = maximum(ψp_all)
        ψp_mean  = sum(ψp_all) / n_cells
        ψp_var   = sum((x - ψp_mean)^2 for x in ψp_all) / n_cells
        ψp_tmean = isempty(ψp_tip) ? 0.0 : sum(ψp_tip) / length(ψp_tip)

        ψe_max   = maximum(ψe_all)
        ψe_mean  = sum(ψe_all) / n_cells
        ψe_var   = sum((x - ψe_mean)^2 for x in ψe_all) / n_cells
        ψe_tmean = isempty(ψe_tip) ? 0.0 : sum(ψe_tip) / length(ψe_tip)

        d_max   = maximum(d_all)
        d_mean  = sum(d_all) / n_cells
        d_tmean = isempty(d_tip) ? 0.0 : sum(d_tip) / length(d_tip)

        Φ_dwep, Φ_tip, Φ_wake, Φ_ahead = compute_DWEP_regions(
            plastic_states, d_all, cell_centers, a_current
        )
        ΔΦ_block = Φ_dwep - prev_phi_dwep
        ΔΦ_tip_block = Φ_tip - prev_phi_tip
        ΔΦ_per_cycle_proxy = ΔΦ_block
        Δᾱ_block = max_ᾱ - prev_alpha_bar_max
        Δᾱ_per_cycle_proxy = Δᾱ_block
        Δa_block = Δa - prev_crack_length
        Δa_per_cycle_proxy = Δa_block
        ψe_tip_peak_mean, Δψp_tip_mean, χe_peak, n_tip = compute_tip_metrics_incremental(
            uh_peak, peak_states, Δψp_last_array, cell_centers, a_current, cell_points_cache, n_cells
        )
        ψe_tip_unload_mean, _, χe_unload, _ = compute_tip_metrics_incremental(
            uh, plastic_states, Δψp_last_array, cell_centers, a_current, cell_points_cache, n_cells
        )
        _, ψp_tip_mean, χe_peak_cum, _ = compute_tip_metrics_cumulative(
            uh_peak, peak_states, cell_centers, a_current, cell_points_cache, n_cells
        )
        _, _, χe_unload_cum, _ = compute_tip_metrics_cumulative(
            uh, plastic_states, cell_centers, a_current, cell_points_cache, n_cells
        )
        ψe_peak_unload_ratio = ψe_tip_peak_mean / max(ψe_tip_unload_mean, 1e-12)
        ᾱ_tip_ahead_mean, ᾱ_tip_ahead_max, n_ahead_alpha_cells = compute_alpha_bar_ahead_metrics(
            ᾱ_accumulated, cell_centers, a_current
        )
        n_plastic_active, r_p_estimate = compute_plastic_zone_metrics(
            plastic_states, εp_eq_before_cycle, cell_centers, a_current
        )
        max_grad_s, damage_zone_width, n_cells_s_above_01 = compute_damage_metrics(
            sh, d_all, cell_centers, cell_points_cache
        )
        push!(recent_N, current_cycle)
        push!(recent_alpha_bar_max, max_ᾱ)
        length(recent_N) > 5 && (popfirst!(recent_N); popfirst!(recent_alpha_bar_max))
        alpha_bar_rate_linfit = linear_fit_slope(recent_N, recent_alpha_bar_max)
        phi_tip_rate = Φ_tip > 1e-30 ? (ΔΦ_tip_block / max(Φ_tip, 1e-30)) : 0.0

        @printf(khf_io, "%d,%.6f,%.6f,",  current_cycle, elapsed_s, a_current)
        @printf(khf_io, "%.6e,%.6e,%.6e,%.6e,",  α_max,  α_mean,  α_var,  α_tmean)
        @printf(khf_io, "%.6e,%.6e,%.6e,%.6e,",  ψp_max, ψp_mean, ψp_var, ψp_tmean)
        @printf(khf_io, "%.6e,%.6e,%.6e,%.6e,",  ψe_max, ψe_mean, ψe_var, ψe_tmean)
        @printf(khf_io, "%.6e,%.6e,%.6e\n",       d_max,  d_mean,  d_tmean)
        @printf(diag_io, "%d,%.6f,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6f,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f,%d,%.6f,%.6f,%d,%d,%.6f,%.6e,%.6f,%d\n",
                current_cycle, elapsed_s, 1, max_ᾱ, max_s, max_εp_eq, fatigue_degradation(max_ᾱ),
                a_current, Δa,
                Φ_dwep, Φ_tip, Φ_wake, Φ_ahead,
                ΔΦ_block, ΔΦ_per_cycle_proxy,
                Δᾱ_block, Δᾱ_per_cycle_proxy,
                Δa_block, Δa_per_cycle_proxy,
                phi_tip_rate, alpha_bar_rate_linfit,
                ψe_tip_peak_mean, ψe_tip_unload_mean, ψe_peak_unload_ratio,
                Δψp_tip_mean, ψp_tip_mean, χe_peak, χe_unload, χe_peak_cum, χe_unload_cum, n_tip,
                ᾱ_tip_ahead_mean, ᾱ_tip_ahead_max, n_ahead_alpha_cells,
                n_plastic_active, r_p_estimate, max_grad_s, damage_zone_width, n_cells_s_above_01)
        prev_phi_dwep = Φ_dwep
        prev_phi_tip = Φ_tip
        prev_alpha_bar_max = max_ᾱ
        prev_crack_length = Δa

        while SAVE_PROGRESS_VTK && next_vtk_idx <= length(VTK_A_LEVELS) && Δa >= VTK_A_LEVELS[next_vtk_idx]
            cycle_str = lpad(current_cycle, 6, '0')
            εp_eq_vals_vtk = [ps.εp_eq for ps in plastic_states]
            αbar_field_vtk = CellField(ᾱ_accumulated, Ω)
            εp_eq_field_vtk = CellField(εp_eq_vals_vtk, Ω)
            writevtk(Ω, joinpath(OUTPUT_DIR, "result_a$(round(Int,1000*VTK_A_LEVELS[next_vtk_idx]))_N$(cycle_str)"),
                     cellfields=[
                         "d"=>sh,
                         "u"=>uh, "d_at_load"=>loaded_damage,
                         "u_peak"=>uh_peak,
                         "epspeq_peak"=>CellField([ps.εp_eq for ps in peak_states],Ω),
                         "sigmaeq"=>CellField(stress_end,Ω),
                         "falpha"=>CellField(f_values,Ω),
                         "psip"=>CellField(ψp_vals_now,Ω),
                         "epspeq"=>εp_eq_field_vtk,
                         "alpha_bar"=>αbar_field_vtk,
                         "history"=>H_field
                     ],
                     nsubcells=4)
            next_vtk_idx += 1
        end

        if current_cycle % 10 == 0 || current_cycle <= 5
            σy_current = yield_stress(max_εp_eq)
            @printf("  εp_eq=%.6f, σeq=%.1f, σy=%.1f, s=%.4f, ᾱ=%.2f, Δa=%.5fmm\n",
                    max_εp_eq, max_σ_eq, σy_current, max_s, max_ᾱ, Δa)
        end

        needs_png = ENABLE_PNG && (current_cycle % SAVE_PNG_EVERY == 0)
        finished = Δa >= 0.4 || current_cycle == N_CYCLES
        needs_vtk = current_cycle == 1 || current_cycle % 10 == 0 || finished

        if needs_png || needs_vtk
            cycle_str = lpad(current_cycle, 6, '0')

            s_cell_vals = d_all
            εp_eq_vals = [ps.εp_eq for ps in plastic_states]
            ψp_vals = ψp_vals_now
            σeq_vals = stress_end

            plot_max_epspeq = max(plot_max_epspeq, maximum(εp_eq_vals))
            plot_max_psip = max(plot_max_psip, maximum(ψp_vals))
            plot_max_sigmaeq = max(plot_max_sigmaeq, maximum(σeq_vals))
            plot_max_alphabar = max(plot_max_alphabar, maximum(ᾱ_accumulated))

            if needs_png
                try
                    plot_cell_scalar_png(
                        cell_coords, s_cell_vals,
                        title="Damage s | N=$(current_cycle), Δa=$(round(Δa, digits=3))mm",
                        out_file=joinpath(OUTPUT_DIR, "damage_N$(cycle_str).png"),
                        dpi=PNG_DPI, cmap=:jet, vmin=0.0, vmax=1.0
                    )
                    plot_cell_scalar_png(
                        cell_coords, εp_eq_vals,
                        title="Equivalent Plastic Strain εp_eq | N=$(current_cycle)",
                        out_file=joinpath(OUTPUT_DIR, "epspeq_N$(cycle_str).png"),
                        dpi=PNG_DPI, cmap=:plasma, vmin=0.0, vmax=plot_max_epspeq
                    )
                    plot_cell_scalar_png(
                        cell_coords, ψp_vals,
                        title="Plastic Strain Energy ψp | N=$(current_cycle)",
                        out_file=joinpath(OUTPUT_DIR, "psip_N$(cycle_str).png"),
                        dpi=PNG_DPI, cmap=:viridis, vmin=0.0, vmax=plot_max_psip
                    )
                    plot_cell_scalar_png(
                        cell_coords, σeq_vals,
                        title="Von Mises Stress σeq | N=$(current_cycle)",
                        out_file=joinpath(OUTPUT_DIR, "sigmaeq_N$(cycle_str).png"),
                        dpi=PNG_DPI, cmap=:magma, vmin=0.0, vmax=plot_max_sigmaeq
                    )
                    plot_cell_scalar_png(
                        cell_coords, ᾱ_accumulated,
                        title="Fatigue History ᾱ | N=$(current_cycle)",
                        out_file=joinpath(OUTPUT_DIR, "alphabar_N$(cycle_str).png"),
                        dpi=PNG_DPI, cmap=:inferno, vmin=0.0, vmax=plot_max_alphabar
                    )
                catch e
                    @warn "PNG export failed: $e"
                end
            end

            if needs_vtk
                εp_eq_field = CellField(εp_eq_vals, Ω)
                ψp_field = CellField(ψp_vals, Ω)
                σeq_field = CellField(σeq_vals, Ω)
                αbar_field = CellField(ᾱ_accumulated, Ω)
                s_cell_field = CellField(s_cell_vals, Ω)

                writevtk(Ω, joinpath(OUTPUT_DIR, "result_N$(cycle_str)"),
                         cellfields=[
                             "d"=>sh,
                             "u"=>uh, "d_at_load"=>loaded_damage,
                             "u_peak"=>uh_peak,
                             "epspeq_peak"=>CellField([ps.εp_eq for ps in peak_states],Ω),
                             "falpha"=>CellField(f_values,Ω),
                             "s_cell"=>s_cell_field,
                             "epspeq"=>εp_eq_field,
                             "psip"=>ψp_field,
                             "sigmaeq"=>σeq_field,
                             "alpha_bar"=>αbar_field
                         ],
                         nsubcells=4)
            end
        end

        if current_cycle % FORCE_GC_EVERY == 0
            GC.gc(false)
        end

        if Δa >= 0.4
            println("\nStopping at the prescribed crack extension.")
            break
        end
    end

    close(khf_io)
    close(diag_io)
    println("  KHF data saved: $khf_csv_path")
    println("  Diagnostics saved: $diag_csv_path")
    open(joinpath(OUTPUT_DIR, "cycle_summary.csv"), "w") do io
        println(io, "N,time_s,delta_a_mm")
        for i in eachindex(cycle_history)
            @printf(io, "%d,%.8f,%.8f\n", cycle_history[i], time_history[i], crack_history[i])
        end
    end

    println("\n" * "="^80)
    println("Run completed: N=$(current_cycle) cycles")
    if length(crack_history) > 0
        Δa_final = crack_history[end]
        println("Final crack extension: Δa=$(round(Δa_final, digits=4)) mm")
    end
    println("="^80)

    return cycle_history, crack_history, time_history
end

function build_mesh_assets_only()
    mkpath(OUTPUT_DIR)
    mesh_progress("GENERATING")
    mesh_file = create_mesh()
    model = GmshDiscreteModel(mesh_file)
    writevtk(model, joinpath(OUTPUT_DIR, "mesh"))
    mesh_progress("RENDERING")
    plot_mesh(model)
    println("Mesh stage completed.")
    flush(stdout)
end

function plot_results(cycles, lengths, time_history)
    if length(cycles) == 0
        @warn "No data to plot"
        return
    end

    p = plot(cycles, lengths,
            xlabel="Number of cycles N",
            ylabel="Crack extension Δa (mm)",
            title="SENT fatigue crack growth",
            label="Simulation",
            linewidth=2,
            linecolor=:blue,
            marker=:circle,
            markersize=2,
            grid=true,
            size=(800, 600),
            dpi=300)

    savefig(p, joinpath(OUTPUT_DIR, "crack_growth.png"))
    writedlm(joinpath(OUTPUT_DIR, "data.csv"), hcat(cycles, time_history, lengths), ',')
    println("\nResults saved:")
    println("  - Crack growth curve: crack_growth.png")
    println("  - Data file: data.csv")
end

function main()
    println("\n" * "="^80)
    println("Elastoplastic SENT fatigue")
    println("="^80)

    if GUI_RUN_MODE == "mesh"
        build_mesh_assets_only()
        return
    end
    cycles, lengths, time_history = run_simulation()
    plot_results(cycles, lengths, time_history)
end

main()
