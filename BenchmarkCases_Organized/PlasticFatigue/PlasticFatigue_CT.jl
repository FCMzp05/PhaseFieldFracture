# Isothermal GH4169 compact tension after Xie et al. (2023), Eng. Fract. Mech.
# 282, 109176, §4.2. Zhang et al. (2026), Table 8. Units are mm, N and MPa.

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
using DelimitedFiles
ENV["GKSwstype"] = "100"
using Plots
gr(show = false)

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

const GUI_RUNTIME = load_runtime_override(ARGS, "ct_elasto_plastic_fatigue")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Geometry in mm.
const W_CT = 50.0
const H_CT = 48.0
const THICKNESS = 25.0

const PIN_RADIUS = 5.0
const PIN1_X = 8.0
const PIN1_Y = 13.0
const PIN2_X = 8.0
const PIN2_Y = 35.0

const Y_CENTER = 24.0
const V_TIP_X = 14.0
const V_TIP_Y = Y_CENTER
const V_ANGLE = 30.0
const V_BASE_WIDTH = 2.0

const V_HALF_WIDTH = V_BASE_WIDTH / 2.0
const V_HALF_ANGLE_RAD = deg2rad(V_ANGLE / 2.0)
const V_DEPTH = V_HALF_WIDTH / tan(V_HALF_ANGLE_RAD)
const RECT_LENGTH = V_TIP_X - V_DEPTH

# Material parameters in MPa. The out-of-plane stress participates in J2 yielding.
struct MaterialData
    E::Float64
    ν::Float64
    G::Float64
    λ::Float64
    σy0::Float64
    Q∞::Float64
    b::Float64
    C::Float64
    γ::Float64
end

# GH4169 at 550 °C. The JSON keys retain the GUI names for saved runs.
const E = get_float(GUI_PARAMS, "E", 161_000.0)
const nu = get_float(GUI_PARAMS, "nu", 0.3)
const sigma_y0 = get_float(GUI_PARAMS, "sigma_y0", 900.0)
const Q_inf = get_float(GUI_PARAMS, "Q_inf", 80.0)
const b_voce = get_float(GUI_PARAMS, "b", 5.0)
const C_AF = get_float(GUI_PARAMS, "C", 12_000.0)
const gamma_AF = get_float(GUI_PARAMS, "gamma", 80.0)

function create_material()
    G = E / (2 * (1 + nu))
    λ = E * nu / ((1 + nu) * (1 - 2nu))
    return MaterialData(E, nu, G, λ, sigma_y0, Q_inf, b_voce, C_AF, gamma_AF)
end
const mat = create_material()

# AT2 toughness in N/mm, length in mm and fatigue threshold in MPa.
const Gc = get_float(GUI_PARAMS, "Gc", 47.5)
const GcI = get_float(GUI_PARAMS, "GcI", Gc)
const GcII = get_float(GUI_PARAMS, "GcII", Gc)
const l0 = get_float(GUI_PARAMS, "l0", 0.4)
const alpha_T = get_float(GUI_PARAMS, "alpha_T", 5000.0)
const beta_TQ = 0.0
const CYCLE_JUMP = get_int(GUI_PARAMS, "CYCLE_JUMP", 100)
const N_TOTAL = get_int(GUI_PARAMS, "N_CYCLES_TOTAL", 60_000)
const η_stab = 1e-10

# F_MAX_3D is the resultant on one pin. Divide by thickness for the 2D weak form.
const F_MAX_3D = get_float(GUI_PARAMS, "F_MAX_3D", 25_000.0)
const F_MAX = F_MAX_3D / THICKNESS
const R_LOAD = get_float(GUI_PARAMS, "R_LOAD", 0.1)

const N_STEPS_PER_CYCLE = get_int(GUI_PARAMS, "N_STEPS_PER_CYCLE", 20)

const h_coarse = get_float(GUI_PARAMS, "h_coarse", 2.0)
const h_fine = get_float(GUI_PARAMS, "h_fine", l0/3)
h_fine <= h_coarse || error("h_fine cannot exceed h_coarse")
const OUTPUT_DIR = runtime_output_dir(GUI_RUNTIME, "results_PlasticFatigue_CT")
const STOP_CRACK_X = 36.0
const FIG13_CYCLES = (4000, 8000, 12000, 16000)
const VTK_CRACK_FRACTIONS = [0.10, 0.30, 0.60, 0.90]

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

function elastic_stiffness_2D(m::MaterialData)
    E, ν = m.E, m.ν
    C1111 = E * (1 - ν) / ((1 + ν) * (1 - 2ν))
    C1122 = E * ν / ((1 + ν) * (1 - 2ν))
    C1212 = E / (2 * (1 + ν))
    return SymFourthOrderTensorValue(
        C1111, 0.0, C1122,
        0.0, C1212, 0.0,
        C1122, 0.0, C1111
    )
end

const C_tensor = elastic_stiffness_2D(mat)
const ε = symmetric_gradient

mutable struct PlasticStateData
    εp::SymTensorValue{2,Float64,3}
    εp33::Float64
    εp_eq::Float64
    α::SymTensorValue{2,Float64,3}
    α33::Float64
end

PlasticStateData() = PlasticStateData(
    SymTensorValue{2,Float64}(0.0, 0.0, 0.0), 0.0, 0.0,
    SymTensorValue{2,Float64}(0.0, 0.0, 0.0), 0.0
)

function copy_plastic_state(ps::PlasticStateData)
    return PlasticStateData(ps.εp, ps.εp33, ps.εp_eq, ps.α, ps.α33)
end

function yield_stress(εp_eq::Float64)
    return mat.σy0 + mat.Q∞ * (1.0 - exp(-mat.b * εp_eq))
end

function dσY_dεp(εp_eq::Float64)
    return mat.Q∞ * mat.b * exp(-mat.b * εp_eq)
end

function plastic_strain_energy(εp_eq::Float64)
    abs(εp_eq) < 1e-12 && return 0.0
    mat.b == 0 && return mat.σy0 * εp_eq
    return mat.σy0 * εp_eq +
           mat.Q∞ * (εp_eq + expm1(-mat.b * εp_eq) / mat.b)
end

@inline function elastic_stress_plane_strain(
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
    σeq = sqrt(max(0.0, 1.5 * (s11^2 + s22^2 + s33^2 + 2.0 * s12^2)))
    return σeq, s11, s22, s33, s12
end

function return_mapping_chaboche!(
    ε_total::SymTensorValue{2,Float64,3},
    plastic::PlasticStateData,
    s_phasefield::Float64;
    update_state::Bool = true
)
    σ11_tr, σ22_tr, σ33_tr, σ12_tr = elastic_stress_plane_strain(ε_total, plastic)
    σeq_tr, s11, s22, s33, s12 = von_mises_eq_3d(σ11_tr, σ22_tr, σ33_tr, σ12_tr)
    degradation = (1.0 - s_phasefield)^2 + η_stab

    α11_n = plastic.α[1,1]
    α22_n = plastic.α[2,2]
    α12_n = plastic.α[1,2]
    α33_n = plastic.α33
    ξ11 = s11 - α11_n
    ξ22 = s22 - α22_n
    ξ12 = s12 - α12_n
    ξ33 = s33 - α33_n
    ξ_eq = sqrt(max(0.0, 1.5 * (ξ11^2 + ξ22^2 + ξ33^2 + 2.0 * ξ12^2)))
    σy = yield_stress(plastic.εp_eq)
    f_trial = ξ_eq - σy
    if f_trial <= 0.0 || ξ_eq < 1e-12
        return degradation * SymTensorValue{2,Float64}(σ11_tr, σ12_tr, σ22_tr)
    end

    # Backward Euler for Ẋ = C ε̇p − γ X ṗ (Zhang et al., §2.4.2).
    # The return direction varies as the previous backstress relaxes.
    function consistency(dp)
        b = 1 + mat.γ*dp
        x11, x22 = s11 - α11_n/b, s22 - α22_n/b
        x33, x12 = s33 - α33_n/b, s12 - α12_n/b
        q = sqrt(1.5*(x11^2 + x22^2 + x33^2 + 2*x12^2))
        scale = q > 0 ? 1.5/q : 0.0
        n = (scale*x11, scale*x22, scale*x33, scale*x12)
        nX = n[1]*α11_n + n[2]*α22_n + n[3]*α33_n + 2*n[4]*α12_n
        r = q - (3*mat.G + 1.5*mat.C/b)*dp - yield_stress(plastic.εp_eq+dp)
        dr = (mat.γ*nX - 1.5*mat.C)/b^2 - 3*mat.G - dσY_dεp(plastic.εp_eq+dp)
        return r, dr, n
    end
    Xeq = sqrt(1.5*(α11_n^2 + α22_n^2 + α33_n^2 + 2*α12_n^2))
    lo, hi = 0.0, (σeq_tr + Xeq)/(3*mat.G)
    Δγ = f_trial / (3*mat.G + 1.5*mat.C + dσY_dεp(plastic.εp_eq))
    tol = 1e-12 * max(ξ_eq,mat.σy0)
    for iter in 1:60
        r, dr, _ = consistency(Δγ)
        abs(r) <= tol && break
        iter == 60 && error("Chaboche return mapping failed: residual $r MPa")
        r > 0 ? (lo=Δγ) : (hi=Δγ)
        next = Δγ - r/dr
        Δγ = lo < next < hi ? next : (lo+hi)/2
    end
    _, _, normal = consistency(Δγ)
    n11, n22, n33, n12 = normal
    kin_coeff = mat.C

    denom_γ = 1.0 + mat.γ * Δγ
    εp_eq_new = plastic.εp_eq + Δγ
    Δεp11 = Δγ * n11
    Δεp22 = Δγ * n22
    Δεp33 = Δγ * n33
    Δεp12 = Δγ * n12
    α11_new = (α11_n + kin_coeff * n11 * Δγ) / denom_γ
    α22_new = (α22_n + kin_coeff * n22 * Δγ) / denom_γ
    α33_new = (α33_n + kin_coeff * n33 * Δγ) / denom_γ
    α12_new = (α12_n + kin_coeff * n12 * Δγ) / denom_γ

    if update_state
        plastic.εp = plastic.εp + SymTensorValue{2,Float64}(Δεp11, Δεp12, Δεp22)
        plastic.εp33 += Δεp33
        plastic.εp_eq = εp_eq_new
        plastic.α = SymTensorValue{2,Float64}(α11_new, α12_new, α22_new)
        plastic.α33 = α33_new
        σ11, σ22, σ33, σ12 = elastic_stress_plane_strain(ε_total, plastic)
    else
        plastic_tmp = PlasticStateData(
            plastic.εp + SymTensorValue{2,Float64}(Δεp11, Δεp12, Δεp22),
            plastic.εp33 + Δεp33, εp_eq_new,
            SymTensorValue{2,Float64}(α11_new, α12_new, α22_new), α33_new
        )
        σ11, σ22, σ33, σ12 = elastic_stress_plane_strain(ε_total, plastic_tmp)
    end
    return degradation * SymTensorValue{2,Float64}(σ11, σ12, σ22)
end

function principal_strains_2D(ε::SymTensorValue{2,Float64,3})
    ε11, ε12, ε22 = ε[1,1], ε[1,2], ε[2,2]
    trace_ε = ε11 + ε22
    det_ε = ε11 * ε22 - ε12^2
    discriminant = sqrt(max(0.0, (trace_ε/2)^2 - det_ε))
    ε1 = trace_ε/2 + discriminant
    ε2 = trace_ε/2 - discriminant
    return ε1, ε2
end

macaulay_bracket(x::Real) = max(x, 0.0)

function spectral_parts(e,e33)
    e1,e2 = principal_strains_2D(e)
    ψI = 0.5*mat.λ*macaulay_bracket(e1+e2+e33)^2
    ψII = mat.G*(macaulay_bracket(e1)^2 + macaulay_bracket(e2)^2 + macaulay_bracket(e33)^2)
    return ψI,ψII
end

function phase_field_degradation(s::Real)
    return (1.0 - s)^2 + η_stab
end

function project_to_fe_space(q, V_proj, dΩ)
    a(u, v) = ∫(u * v) * dΩ
    b(v) = ∫(v * q) * dΩ
    op = AffineFEOperator(a, b, V_proj, V_proj)
    return solve(op)
end

function create_CT_mesh(h_fine_local::Float64, h_coarse_local::Float64; output_dir::String = OUTPUT_DIR)
    println("\nGenerating the CT mesh (Xie geometry)...")
    W, H = W_CT, H_CT
    pin_r = PIN_RADIUS
    pin1_x, pin1_y = PIN1_X, PIN1_Y
    pin2_x, pin2_y = PIN2_X, PIN2_Y
    v_tip_x, v_tip_y = V_TIP_X, V_TIP_Y
    rect_len, rect_half_w = RECT_LENGTH, V_HALF_WIDTH

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("CT_Xie_Chaboche")

    pt = 1
    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, h_coarse_local, pt); pt_LB = pt; pt += 1
    gmsh.model.geo.addPoint(W, 0.0, 0.0, h_coarse_local, pt); pt_RB = pt; pt += 1
    gmsh.model.geo.addPoint(W, H, 0.0, h_coarse_local, pt); pt_RT = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, H, 0.0, h_coarse_local, pt); pt_LT = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, v_tip_y + rect_half_w, 0.0, h_fine_local, pt); pt_rect_UL = pt; pt += 1
    gmsh.model.geo.addPoint(rect_len, v_tip_y + rect_half_w, 0.0, h_fine_local, pt); pt_rect_UR = pt; pt += 1
    gmsh.model.geo.addPoint(rect_len, v_tip_y - rect_half_w, 0.0, h_fine_local, pt); pt_rect_LR = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, v_tip_y - rect_half_w, 0.0, h_fine_local, pt); pt_rect_LL = pt; pt += 1
    gmsh.model.geo.addPoint(v_tip_x, v_tip_y, 0.0, h_fine_local, pt); pt_v_tip = pt; pt += 1
    gmsh.model.geo.addPoint(pin1_x, pin1_y, 0.0, h_coarse_local, pt); pt_pin1_C = pt; pt += 1
    gmsh.model.geo.addPoint(pin1_x + pin_r, pin1_y, 0.0, h_coarse_local, pt); pt_pin1_E = pt; pt += 1
    gmsh.model.geo.addPoint(pin1_x, pin1_y + pin_r, 0.0, h_coarse_local, pt); pt_pin1_N = pt; pt += 1
    gmsh.model.geo.addPoint(pin1_x - pin_r, pin1_y, 0.0, h_coarse_local, pt); pt_pin1_W = pt; pt += 1
    gmsh.model.geo.addPoint(pin1_x, pin1_y - pin_r, 0.0, h_coarse_local, pt); pt_pin1_S = pt; pt += 1
    gmsh.model.geo.addPoint(pin2_x, pin2_y, 0.0, h_coarse_local, pt); pt_pin2_C = pt; pt += 1
    gmsh.model.geo.addPoint(pin2_x + pin_r, pin2_y, 0.0, h_coarse_local, pt); pt_pin2_E = pt; pt += 1
    gmsh.model.geo.addPoint(pin2_x, pin2_y + pin_r, 0.0, h_coarse_local, pt); pt_pin2_N = pt; pt += 1
    gmsh.model.geo.addPoint(pin2_x - pin_r, pin2_y, 0.0, h_coarse_local, pt); pt_pin2_W = pt; pt += 1
    gmsh.model.geo.addPoint(pin2_x, pin2_y - pin_r, 0.0, h_coarse_local, pt); pt_pin2_S = pt; pt += 1

    line = 1
    gmsh.model.geo.addLine(pt_LB, pt_RB, line); line_bottom = line; line += 1
    gmsh.model.geo.addLine(pt_RB, pt_RT, line); line_right = line; line += 1
    gmsh.model.geo.addLine(pt_RT, pt_LT, line); line_top = line; line += 1
    gmsh.model.geo.addLine(pt_LT, pt_rect_UL, line); line_left_upper = line; line += 1
    gmsh.model.geo.addLine(pt_rect_UL, pt_rect_UR, line); line_notch_top = line; line += 1
    gmsh.model.geo.addLine(pt_rect_UR, pt_v_tip, line); line_v_upper = line; line += 1
    gmsh.model.geo.addLine(pt_v_tip, pt_rect_LR, line); line_v_lower = line; line += 1
    gmsh.model.geo.addLine(pt_rect_LR, pt_rect_LL, line); line_notch_bottom = line; line += 1
    gmsh.model.geo.addLine(pt_rect_LL, pt_LB, line); line_left_lower = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin1_E, pt_pin1_C, pt_pin1_N, line); line_p1_1 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin1_N, pt_pin1_C, pt_pin1_W, line); line_p1_2 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin1_W, pt_pin1_C, pt_pin1_S, line); line_p1_3 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin1_S, pt_pin1_C, pt_pin1_E, line); line_p1_4 = line; line += 1
    line_pin1 = [line_p1_1, line_p1_2, line_p1_3, line_p1_4]
    gmsh.model.geo.addCircleArc(pt_pin2_E, pt_pin2_C, pt_pin2_N, line); line_p2_1 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin2_N, pt_pin2_C, pt_pin2_W, line); line_p2_2 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin2_W, pt_pin2_C, pt_pin2_S, line); line_p2_3 = line; line += 1
    gmsh.model.geo.addCircleArc(pt_pin2_S, pt_pin2_C, pt_pin2_E, line); line_p2_4 = line; line += 1
    line_pin2 = [line_p2_1, line_p2_2, line_p2_3, line_p2_4]

    outer_loop = [line_bottom, line_right, line_top, line_left_upper,
                  line_notch_top, line_v_upper, line_v_lower, line_notch_bottom, line_left_lower]
    gmsh.model.geo.addCurveLoop(outer_loop, 1)
    gmsh.model.geo.addCurveLoop(line_pin1, 2)
    gmsh.model.geo.addCurveLoop(line_pin2, 3)
    gmsh.model.geo.addPlaneSurface([1, 2, 3], 1)
    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, line_pin2, 1)
    gmsh.model.setPhysicalName(1, 1, "pin_upper")
    gmsh.model.addPhysicalGroup(1, line_pin1, 2)
    gmsh.model.setPhysicalName(1, 2, "pin_lower")
    gmsh.model.addPhysicalGroup(0, [pt_RB], 3)
    gmsh.model.setPhysicalName(0, 3, "fixed_point")
    gmsh.model.addPhysicalGroup(0, [pt_RT], 4)
    gmsh.model.setPhysicalName(0, 4, "roller")

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn", h_fine_local)
    gmsh.model.mesh.field.setNumber(1, "VOut", h_coarse_local)
    gmsh.model.mesh.field.setNumber(1, "XMin", v_tip_x - 2.0)
    gmsh.model.mesh.field.setNumber(1, "XMax", W)
    gmsh.model.mesh.field.setNumber(1, "YMin", v_tip_y - 5.0)
    gmsh.model.mesh.field.setNumber(1, "YMax", v_tip_y + 5.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(1)
    gmsh.model.mesh.generate(2)

    mesh_file = joinpath(output_dir, "CT_mesh.msh")
    gmsh.write(mesh_file)
    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATED", length(gmsh.model.mesh.getElementsByType(2)[1]))
    gmsh.finalize()
    println("  Mesh saved: $(mesh_file)")
    return mesh_file
end

function plot_mesh(mesh_file::String; output_dir::String = OUTPUT_DIR)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(mesh_file)
    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    node_map = Dict{Int,Tuple{Float64,Float64}}()
    for i in eachindex(node_tags)
        j = 3 * (i - 1)
        node_map[Int(node_tags[i])] = (node_coords[j+1], node_coords[j+2])
    end
    tri_nodes = gmsh.model.mesh.getElementsByType(2)[2]
    p = plot(aspect_ratio = :equal, size = (900, 700), dpi = 220,
             xlabel = "x (mm)", ylabel = "y (mm)", legend = false, grid = false,
             title = "CT mesh", framestyle = :box, xmirror = false, ymirror = false,
             guidefontsize = 15, tickfontsize = 8, tick_direction = :in,
             foreground_color_axis = :black, foreground_color_border = :black,
             foreground_color_guide = :black)
    triangles = ((node_map[Int(tri_nodes[k])] for k in i:(i + 2)) for i in 1:3:length(tri_nodes))
    xs, ys = mesh_outline_xy(triangles)
    plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.12, label=false)
    savefig(p, joinpath(output_dir, "mesh_CT.png"))
    gmsh.finalize()
end

function save_cell_scalar_png(cell_coords, vals::Vector{Float64};
                              output_file::String,
                              title_str::String,
                              clims = (0.0, 1.0),
                              cbar_title = "")
    grad = cgrad(:jet)
    vmin, vmax = clims
    p = plot(aspect_ratio = :equal, size = (900, 700), dpi = 220,
             xlabel = "x (mm)", ylabel = "y (mm)", title = title_str,
             legend = false, grid = false, framestyle = :box)
    denom = max(vmax - vmin, 1e-12)
    for i in eachindex(cell_coords)
        xs = [v[1] for v in cell_coords[i]]
        ys = [v[2] for v in cell_coords[i]]
        ξ = clamp((vals[i] - vmin) / denom, 0.0, 1.0)
        plot!(p, Shape(xs, ys), fillcolor = grad[ξ], linecolor = :transparent, linewidth = 0.0, label = "")
    end
    heatmap!(p, [NaN NaN; NaN NaN], c = :jet, clims = clims, colorbar_title = cbar_title)
    savefig(p, output_file)
end

function compute_elastoplastic_stress!(uh, sh, plastic_states::Vector{PlasticStateData}, Ω; cell_points = nothing, update_state::Bool = true)
    n_cells = num_cells(Ω)
    cell_points === nothing && (cell_points = get_cell_points(CellQuadrature(Ω, 2)))
    εh = ε(uh)
    ε_at_qp = evaluate(εh, cell_points)
    s_at_qp = evaluate(sh, cell_points)
    σ_values = Vector{SymTensorValue{2,Float64,3}}(undef, n_cells)
    for i in 1:n_cells
        ε_cell = ε_at_qp[i][1]
        s_cell = clamp(s_at_qp[i][1], 0.0, 1.0)
        σ_values[i] = return_mapping_chaboche!(ε_cell, plastic_states[i], s_cell; update_state = update_state)
    end
    return σ_values
end

function solve_displacement_step_picard(
    sh, plastic_states::Vector{PlasticStateData},
    t_val::Float64, V_u, U_u, dΩ, dΓ_upper, dΓ_lower, lengths, Ω,
    uh_prev, t_prev::Float64 = 0.0;
    cell_points_cache = nothing
)
    g_s(s) = (1.0 - s)^2 + η_stab
    n_cells = num_cells(Ω)
    plastic_work = [copy_plastic_state(ps) for ps in plastic_states]
    Δt = t_val - t_prev
    n_substeps = max(1, ceil(Int, abs(Δt) / 50.0))
    uh = uh_prev

    for substep in 1:n_substeps
        t_current = t_prev + Δt * substep / n_substeps
        t_upper_func(x) = VectorValue(0.0, +t_current/lengths[1])
        t_lower_func(x) = VectorValue(0.0, -t_current/lengths[2])
        plastic_substep_start = [copy_plastic_state(ps) for ps in plastic_work]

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
            l(v) = ∫(t_upper_func ⋅ v) * dΓ_upper + ∫(t_lower_func ⋅ v) * dΓ_lower +
                   ∫((g_s ∘ sh) * σp_field ⊙ ε(v)) * dΩ
            op = AffineFEOperator(a, l, U_u, V_u)
            uh = solve(op)

            for i in 1:n_cells
                plastic_work[i].εp   = plastic_substep_start[i].εp
                plastic_work[i].εp33  = plastic_substep_start[i].εp33
                plastic_work[i].εp_eq = plastic_substep_start[i].εp_eq
                plastic_work[i].α    = plastic_substep_start[i].α
                plastic_work[i].α33  = plastic_substep_start[i].α33
            end
            compute_elastoplastic_stress!(uh, sh, plastic_work, Ω; cell_points = cell_points_cache, update_state = true)
            Δrel = norm(get_free_dof_values(uh) - u_old) / (norm(get_free_dof_values(uh)) + 1e-10)
            Δrel < 1e-3 && break
            picard == 1000 && error("CT equilibrium failed at $t_current N/mm")
        end
    end
    for i in 1:n_cells
        plastic_states[i].εp   = plastic_work[i].εp
        plastic_states[i].εp33 = plastic_work[i].εp33
        plastic_states[i].εp_eq = plastic_work[i].εp_eq
        plastic_states[i].α    = plastic_work[i].α
        plastic_states[i].α33  = plastic_work[i].α33
    end
    return uh
end

function solve_phase_field(sh_prev, D, f_dg, V_s, U_s, dΩ)
    a(s, ϕ) = ∫((f_dg / l0) * s * ϕ + f_dg * l0 * ∇(s) ⋅ ∇(ϕ) + 2.0 * D * s * ϕ) * dΩ
    b(ϕ) = ∫(2.0 * D * ϕ) * dΩ
    op = AffineFEOperator(a, b, U_s, V_s)
    sh_solved = solve(op)
    s_vals_new = get_free_dof_values(sh_solved)
    s_vals_old = get_free_dof_values(sh_prev)
    for i in 1:length(s_vals_new)
        isfinite(s_vals_new[i]) || error("Non-finite CT damage at degree of freedom $i")
        s_vals_new[i] = max(s_vals_new[i], s_vals_old[i])
        s_vals_new[i] = clamp(s_vals_new[i], 0.0, 1.0)
    end
    return FEFunction(U_s, s_vals_new)
end

# Land on the Fig. 13 cycles so each snapshot represents an actual state.
function next_cycle_jump(current, total, stride)
    stop = total
    for target in FIG13_CYCLES
        if target > current
            stop = min(stop, target)
            break
        end
    end
    return min(stride, stop - current)
end

function run_simulation(;
    output_dir::String = OUTPUT_DIR,
    h_fine_case::Float64 = h_fine,
    h_coarse_case::Float64 = h_coarse,
    stop_crack_x::Float64 = STOP_CRACK_X
)
    mkpath(output_dir)
    println("\n" * "="^80)
    println("Isothermal CT fatigue with Chaboche hardening (Xie et al., Fig. 9)")
    println("="^80)
    @printf("Material: E=%.0f GPa, ν=%.2f, σy0=%.0f MPa\n", mat.E/1e3, mat.ν, mat.σy0)
    @printf("Chaboche: Q∞=%.0f, b=%.2f, C=%.0f, γ=%.0f\n", mat.Q∞, mat.b, mat.C, mat.γ)
    @printf("Phase field: l0=%.2f, GcI=%.1f, GcII=%.1f, alpha_T=%.0f\n", l0, GcI, GcII, alpha_T)
    @printf("Loading: F_max=%.0f kN, R=%.2f\n", F_MAX_3D/1e3, R_LOAD)
    println("="^80)

    mesh_file = create_CT_mesh(h_fine_case, h_coarse_case; output_dir = output_dir)
    plot_mesh(mesh_file; output_dir = output_dir)
    model = GmshDiscreteModel(mesh_file)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    Γ_upper = BoundaryTriangulation(model, tags = "pin_upper")
    dΓ_upper = Measure(Γ_upper, 2)
    Γ_lower = BoundaryTriangulation(model, tags = "pin_lower")
    dΓ_lower = Measure(Γ_lower, 2)

    order = 1
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    # The second horizontal restraint removes rigid rotation about the fixed point.
    V_u = TestFESpace(model, reffe_u, conformity = :H1, dirichlet_tags = ["fixed_point","roller"], dirichlet_masks = [(true,true),(true,false)])
    U_u = TrialFESpace(V_u, [x -> VectorValue(0.0,0.0),x -> VectorValue(0.0,0.0)])
    reffe_s = ReferenceFE(lagrangian, Float64, order)
    V_s = TestFESpace(model, reffe_s, conformity = :H1)
    U_s = TrialFESpace(V_s)
    reffe_dg0 = ReferenceFE(lagrangian, Float64, 0)
    V_dg0 = FESpace(model, reffe_dg0, conformity = :L2)
    reffe_L2 = ReferenceFE(lagrangian, Float64, order)
    V_L2 = FESpace(model, reffe_L2, conformity = :L2)
    quad_cache = CellQuadrature(Ω, 2)
    cell_points_cache = get_cell_points(quad_cache)
    n_cells = num_cells(Ω)
    println("  Elements: $(n_cells)")

    plastic_states = [PlasticStateData() for _ in 1:n_cells]
    HI, HII, H = zeros(n_cells), zeros(n_cells), zeros(n_cells)
    history = fatigue_state(dΩ)
    sh = interpolate_everywhere(x -> 0.0, U_s)
    uh = zero(U_u)

    cycle_history = Int[]
    time_history = Float64[]
    crack_length_history = Float64[]
    tip_x_history = Float64[]
    smax_history = Float64[]
    alphap_history = Float64[]
    alphabar_history = Float64[]
    fatigue_history = Float64[]
    run_t0 = time()
    target_da = stop_crack_x - V_TIP_X
    saved_vtu = falses(length(VTK_CRACK_FRACTIONS))

    levels = cycle_levels(F_MAX,R_LOAD,N_STEPS_PER_CYCLE)
    CYCLE_JUMP > 0 && N_TOTAL > 0 || error("Cycle counts must be positive")
    GcI == GcII || beta_TQ == 0 || error("Separate mode toughness requires elastic driving")
    stop_crack_x > V_TIP_X || error("Target crack length must exceed the initial length")
    lengths = (sum(∫(1.0) * dΓ_upper),sum(∫(1.0) * dΓ_lower))
    all(>(0),lengths) || error("Missing CT pin boundary")
    graph = crack_graph(Ω,V_s)
    root = notch_node(graph,V_TIP_X,V_TIP_Y)
    current_cycle = 0
    t_prev = 0.0
    loaded_damage = sh
    drive = zeros(n_cells)

    function snapshot(tag)
        strain = evaluate(ε(uh),cell_points_cache)
        vm = [first(von_mises_eq_3d(elastic_stress_plane_strain(strain[i][1],plastic_states[i])...))
              for i in 1:n_cells]
        p = [ps.εp_eq for ps in plastic_states]
        αfield = project_to_fe_space(history.accumulated,V_dg0,dΩ)
        ffield = project_to_fe_space(history.factor,V_dg0,dΩ)
        writevtk(Ω,joinpath(output_dir,tag),cellfields=[
            "u"=>uh, "s"=>sh, "d"=>sh, "d_at_load"=>loaded_damage,
            "HI"=>CellField(HI,Ω), "HII"=>CellField(HII,Ω), "H"=>CellField(H,Ω),
            "epspeq"=>CellField(p,Ω), "psip"=>CellField(plastic_strain_energy.(p),Ω),
            "sigmaeq"=>CellField(vm,Ω), "alphabar"=>αfield, "alpha_bar"=>αfield,
            "falpha"=>ffield], nsubcells=4)
    end

    while current_cycle < N_TOTAL
        actual_jump = next_cycle_jump(current_cycle, N_TOTAL, CYCLE_JUMP)
        loaded_damage = sh
        for j in 0:length(levels)
            # Equilibrate the minimum load at current damage before measuring the range.
            t_val = j == 0 ? last(levels) : levels[j]
            uh = solve_displacement_step_picard(sh,plastic_states,t_val,V_u,U_u,dΩ,
                dΓ_upper,dΓ_lower,lengths,Ω,uh,t_prev;cell_points_cache)
            t_prev = t_val
            strains = evaluate(ε(uh),cell_points_cache)
            for i in 1:n_cells
                ps = plastic_states[i]
                e = strains[i][1] - ps.εp
                ψI,ψII = spectral_parts(e,-ps.εp33)
                drive[i] = ψI + ψII
            if beta_TQ != 0
                drive[i] += beta_TQ * plastic_strain_energy(ps.εp_eq)
            end
                H[i] = max(H[i],drive[i])
                HI[i] = max(HI[i],ψI)
                HII[i] = max(HII[i],ψII)
            end
            observe_fatigue!(history,(phase_field_degradation ∘ sh)*CellField(drive,Ω);preload=j==0)
        end
        commit_cycle!(history,actual_jump,alpha_T)
        factor = project_to_fe_space(history.factor,V_L2,dΩ)
        # Table 8 specifies a single toughness. Separate histories apply only to
        # custom data with distinct mode-I and mode-II fracture energies.
        driving = GcI == GcII ? H ./ GcI : HI ./ GcI .+ HII ./ GcII
        sh = solve_phase_field(loaded_damage,CellField(driving,Ω),factor,V_s,U_s,dΩ)
        current_cycle += actual_jump
        ᾱ_max = maximum(maximum,evaluate(history.accumulated,history.points))
        max_α = maximum(ps.εp_eq for ps in plastic_states)
        s_max = maximum(get_free_dof_values(sh))
        f_min = fatigue_factor(ᾱ_max,alpha_T)
        tip,_ = connected_front(graph,get_free_dof_values(sh),root,0.5)
        x_tip = tip[1]
        crack_length = x_tip - V_TIP_X
        @printf("  N=%d  Δa=%.5f mm  max(d)=%.5f  min(f)=%.5f\n",
                current_cycle,crack_length,s_max,f_min)

        push!(cycle_history, current_cycle)
        push!(time_history, time() - run_t0)
        push!(crack_length_history, crack_length)
        push!(tip_x_history, x_tip)
        push!(smax_history, s_max)
        push!(alphap_history, max_α)
        push!(alphabar_history, ᾱ_max)
        push!(fatigue_history, f_min)
        @printf("  Crack length a=%.3f mm  Δa=%.3f mm\n", x_tip, crack_length)

        if current_cycle in FIG13_CYCLES
            snapshot(@sprintf("result_cycle%05d",current_cycle))
        end
        for i in eachindex(VTK_CRACK_FRACTIONS)
            if !saved_vtu[i] && crack_length >= VTK_CRACK_FRACTIONS[i] * target_da
                tag = @sprintf("result_da%02d_cycle%05d", round(Int, 100 * VTK_CRACK_FRACTIONS[i]), current_cycle)
                snapshot(tag)
                saved_vtu[i] = true
            end
        end

        if x_tip >= stop_crack_x
            println("\n  Crack tip reached the stopping threshold.")
            break
        end
    end

    snapshot("result_final")
    sh_qp = evaluate(sh, cell_points_cache)
    s_cell = [mean(sh_qp[i]) for i in eachindex(sh_qp)]
    save_cell_scalar_png(
        get_cell_coordinates(Ω), s_cell;
        output_file = joinpath(output_dir, "damage_final.png"),
        title_str = "CT Chaboche isothermal final damage",
        clims = (0.0, 1.0),
        cbar_title = "d"
    )

    println("\n" * "="^80)
    println("Run completed  N=$(current_cycle)")
    if !isempty(crack_length_history)
        println("  Final Δa=$(round(crack_length_history[end], digits=3)) mm")
    end
    println("="^80)
    return cycle_history, time_history, crack_length_history, tip_x_history,
           smax_history, alphap_history, alphabar_history, fatigue_history
end

function plot_results(cycles, times, lengths, tip_x, smax_hist, alphap_hist, alphabar_hist, fatigue_hist; output_dir = OUTPUT_DIR)
    isempty(cycles) && (println("No data to plot"); return)
    p1 = plot(cycles, lengths, xlabel = "N (cycles)", ylabel = "Crack extension Δa (mm)",
              title = "CT Chaboche isothermal", legend = false, linewidth = 2.5,
              marker = :circle, markersize = 3, grid = true, size = (800, 600), dpi = 300)
    png_file = joinpath(output_dir, "crack_growth.png")
    savefig(p1, png_file)
    println("  Plot saved: $(png_file)")
    data_file = joinpath(output_dir, "cycle_summary.csv")
    open(data_file, "w") do io
        println(io, "cycle,time_s,delta_a_mm,tip_x_mm,s_max,alpha_p_max,alphabar_max,fatigue_f,actual_jump,cycle_failure")
        for i in eachindex(cycles)
            start = i == 1 ? 0 : cycles[i-1]
            a0 = i == 1 ? V_TIP_X : tip_x[i-1]
            jump = cycles[i] - start
            life = a0 < STOP_CRACK_X <= tip_x[i] ?
                start + jump*(STOP_CRACK_X-a0)/(tip_x[i]-a0) : ""
            println(io,join((cycles[i],times[i],lengths[i],tip_x[i],smax_hist[i],alphap_hist[i],
                             alphabar_hist[i],fatigue_hist[i],jump,life),','))
        end
    end
    println("  Data saved: $(data_file)")
end

function build_mesh_assets_only()
    mkpath(OUTPUT_DIR)
    mesh_progress("GENERATING")
    mesh_file = create_CT_mesh(h_fine, h_coarse; output_dir = OUTPUT_DIR)
    mesh_progress("RENDERING")
    plot_mesh(mesh_file; output_dir = OUTPUT_DIR)
    println("Mesh stage completed.")
    flush(stdout)
end

function main()
    mkpath(OUTPUT_DIR)
    if GUI_RUN_MODE == "mesh"
        build_mesh_assets_only()
        return
    end
    cycles, times, lengths, tip_x, smax_hist, alphap_hist, alphabar_hist, fatigue_hist = run_simulation()
    plot_results(cycles, times, lengths, tip_x, smax_hist, alphap_hist, alphabar_hist, fatigue_hist)
end

main()
