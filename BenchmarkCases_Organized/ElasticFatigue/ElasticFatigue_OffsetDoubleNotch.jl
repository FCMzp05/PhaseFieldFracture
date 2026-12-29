#!/usr/bin/env julia
# Offset double-notch fatigue with the Mandal AT1 model, Zhang et al. (2026), §4.3.2.
# Lengths in mm, stresses in GPa and Gc in kN/mm.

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

const GUI_RUNTIME = load_runtime_override(ARGS, "offset_double_notch_fatigue")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Plate and notch dimensions in mm.
const W = 18.0
const H = 50.0
const A_LEFT = 2.5
const A_RIGHT = 2.5
const OFFSET_CASES_DEFAULT = [
    ("aligned", 25.0, 25.0),
    ("offset_mid", 27.0, 23.0),
    ("offset_large", 29.0, 21.0),
]

function load_offset_cases()
    raw_cases = get(GUI_RUNTIME, "scan_cases", nothing)
    raw_cases === nothing && return [(label, y_left, y_right) for (label, y_left, y_right) in OFFSET_CASES_DEFAULT]
    raw_cases isa AbstractVector || error("scan_cases must be an array of objects")
    isempty(raw_cases) && error("scan_cases must contain at least one case")
    cases = Tuple{String,Float64,Float64}[]
    for (index, raw_case) in enumerate(raw_cases)
        raw_case isa Dict{String,Any} || error("scan_cases[$index] must be an object")
        label = String(strip(get_string(raw_case, "label", "")))
        isempty(label) && error("scan_cases[$index].label cannot be empty")
        y_left = get_float(raw_case, "y_left_mm", NaN)
        y_right = get_float(raw_case, "y_right_mm", NaN)
        isfinite(y_left) || error("scan_cases[$index].y_left_mm must be finite")
        isfinite(y_right) || error("scan_cases[$index].y_right_mm must be finite")
        push!(cases, (label, y_left, y_right))
    end
    return cases
end

const OFFSET_CASES = load_offset_cases()

# Elastic constants and AT1 fracture parameters in the kN–mm system.
const E_mat = get_float(GUI_PARAMS, "E_mat", 20.8)
const ν_mat = get_float(GUI_PARAMS, "nu_mat", 0.30)
const Gc = get_float(GUI_PARAMS, "Gc", 5e-4)
const ls = get_float(GUI_PARAMS, "ls", 0.10)
const l0 = ls

# Mandal strength calibration and fatigue threshold. The initial history is zero.
const σc = 0.2
const m = 3 * E_mat * Gc / (4 * ls * σc^2)
const ψ_Crit = σc^2 / (2 * E_mat)
const kf = 0.5
const αT = ψ_Crit / kf

const U_MAX = get_float(GUI_PARAMS, "U_MAX", 0.05)
const R_RATIO = get_float(GUI_PARAMS, "R_RATIO", 0.10)
const MAX_CYCLES = get_int(GUI_PARAMS, "MAX_CYCLES", 400)
const N_STEPS_PER_CYCLE = get_int(GUI_PARAMS, "N_STEPS_PER_CYCLE", 8)

const h_coarse = get_float(GUI_PARAMS, "h_coarse", 3.0)
const h_band = get_float(GUI_PARAMS, "h_band", ls/2)
h_band <= h_coarse || error("h_band cannot exceed h_coarse")
const PRECRACK_HALF_WIDTH = 0.5 * h_band
const REFINE_XMIN = 0.0
const REFINE_XMAX = W
const BAND_MARGIN_Y = get_float(GUI_PARAMS, "BAND_MARGIN_Y", 3.0)
const OUTPUT_DIR = runtime_output_dir(GUI_RUNTIME, "results_ElasticFatigue_OffsetDoubleNotch")
const D_CRACK = 0.95
const STAGNATION_WINDOW = 20
const STAGNATION_GAP_TOL = 0.02
const VTK_BRIDGE_LEVELS = [0.20, 0.50, 0.80, 1.00]
const PNG_DPI = 180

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

# The AT1 unknown s = 1 − d equals one in intact material.
const η_residual = 1e-10
const shear_modulus = E_mat / (2*(1+ν_mat))
const lame_first = E_mat*ν_mat / ((1+ν_mat)*(1-2ν_mat))
const C_mat = SymFourthOrderTensorValue(
    lame_first + 2shear_modulus, 0.0, lame_first,
    0.0, shear_modulus, 0.0,
    lame_first, 0.0, lame_first + 2shear_modulus)

function phase_degradation(s)
    s^2 / (m/2 + (1-m/2)*s^2) + η_residual
end

function mandal_derivative(s)
    m*s / (m/2 + (1-m/2)*s^2)^2
end

function mandal_curvature(s)
    b = m/2
    a = 1-b
    m * (b - 3a*s^2) / (b+a*s^2)^3
end

@inline sigmaeq(e) = effective_mises(e, shear_modulus)

function elastic_fatigue_displacement(s, trial, test, dΩ)
    a(u,v) = ∫((phase_degradation ∘ s) *
        ((C_mat ⊙ symmetric_gradient(u)) ⊙ symmetric_gradient(v))) * dΩ
    b(v) = ∫(VectorValue(0.0,0.0) ⋅ v) * dΩ
    solve(AffineFEOperator(a,b,trial,test))
end

@inline elastic_fatigue_energy(e) = amor_energy(e,lame_first,shear_modulus)

function observe_elastic!(H, history, s, u; preload=false)
    energy = elastic_fatigue_energy ∘ symmetric_gradient(u)
    update_state!((old,value)->(true,max(old,value)),H,energy)
    observe_fatigue!(history,(phase_degradation ∘ s)*energy;preload)
end

# Constrained Newton solve of Eq. (16) with the rational Mandal g.
# The local and gradient terms both carry f. Intact material at low
# energy stays on the upper bound, without an artificial history floor.
function solve_at1(previous, H, f, V, U, dΩ)
    upper = get_free_dof_values(previous)
    x = copy(upper)
    for iteration in 1:80
        current = FEFunction(U,x)
        gp = mandal_derivative ∘ current
        gpp = mandal_curvature ∘ current
        a(s,q) = ∫((3Gc*ls/4)*f*(∇(s) ⋅ ∇(q)) + gpp*H*s*q) * dΩ
        b(q) = ∫(((3Gc/(8ls))*f + (gpp*current-gp)*H)*q) * dΩ
        op = AffineFEOperator(a,b,U,V)
        A, rhs = get_matrix(op), get_vector(op)
        residual = A*x - rhs
        scale = diag(A)
        all(isfinite,residual) && all(>(0),scale) ||
            error("Invalid AT1 tangent or residual. Check material parameters.")
        projected = clamp.(x .- residual ./ scale,0.0,upper)
        maximum(abs,projected-x) < 1e-9 && return current
        free = findall(i->(x[i]>0 || residual[i]<0) &&
                          (x[i]<upper[i] || residual[i]>0),eachindex(x))
        step = A[free,free] \ residual[free]
        x[free] .= clamp.(x[free] .- step,0.0,upper[free])
    end
    error("AT1 phase solve did not converge")
end

function project_field(q, model, dΩ, order)
    reffe = ReferenceFE(lagrangian, Float64, order)
    V = FESpace(model, reffe, conformity=:L2)
    a(u,v) = ∫(u*v) * dΩ
    b(v) = ∫(v*q) * dΩ
    solve(AffineFEOperator(a,b,V,V))
end

function create_mesh(case_dir::String, y_left::Float64, y_right::Float64)
    mkpath(case_dir)
    mesh_file = joinpath(case_dir, "mesh_offset_double_notch.msh")
    if isfile(mesh_file)
        println("\nReusing offset double-notch fatigue mesh...")
        return mesh_file
    end

    println("\nCreating offset double-notch fatigue mesh...")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("OffsetDoubleNotchFatigue")

    ch = PRECRACK_HALF_WIDTH
    all(y -> ch < y < H-ch, (y_left,y_right)) || error("Notches must lie inside the plate")
    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, h_coarse, 1)
    gmsh.model.geo.addPoint(W, 0.0, 0.0, h_coarse, 2)
    gmsh.model.geo.addPoint(W, y_right - ch, 0.0, h_coarse, 3)
    gmsh.model.geo.addPoint(W - A_RIGHT, y_right - ch, 0.0, h_band, 4)
    gmsh.model.geo.addPoint(W - A_RIGHT, y_right,      0.0, h_band, 5)
    gmsh.model.geo.addPoint(W - A_RIGHT, y_right + ch, 0.0, h_band, 6)
    gmsh.model.geo.addPoint(W, y_right + ch, 0.0, h_coarse, 7)
    gmsh.model.geo.addPoint(W, H, 0.0, h_coarse, 8)
    gmsh.model.geo.addPoint(0.0, H, 0.0, h_coarse, 9)
    gmsh.model.geo.addPoint(0.0, y_left + ch, 0.0, h_coarse, 10)
    gmsh.model.geo.addPoint(A_LEFT, y_left + ch, 0.0, h_band, 11)
    gmsh.model.geo.addPoint(A_LEFT, y_left,      0.0, h_band, 12)
    gmsh.model.geo.addPoint(A_LEFT, y_left - ch, 0.0, h_band, 13)
    gmsh.model.geo.addPoint(0.0, y_left - ch, 0.0, h_coarse, 14)

    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 3, 2)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 5, 4)
    gmsh.model.geo.addLine(5, 6, 5)
    gmsh.model.geo.addLine(6, 7, 6)
    gmsh.model.geo.addLine(7, 8, 7)
    gmsh.model.geo.addLine(8, 9, 8)
    gmsh.model.geo.addLine(9, 10, 9)
    gmsh.model.geo.addLine(10, 11, 10)
    gmsh.model.geo.addLine(11, 12, 11)
    gmsh.model.geo.addLine(12, 13, 12)
    gmsh.model.geo.addLine(13, 14, 13)
    gmsh.model.geo.addLine(14, 1, 14)

    gmsh.model.geo.addCurveLoop([1,2,3,4,5,6,7,8,9,10,11,12,13,14], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)

    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [1], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [8], 2)
    gmsh.model.setPhysicalName(1, 2, "top")
    gmsh.model.addPhysicalGroup(0, [1], 3)
    gmsh.model.setPhysicalName(0, 3, "left_anchor")

    root_left_x = A_LEFT
    root_left_y = y_left
    root_right_x = W - A_RIGHT
    root_right_y = y_right
    y_band_min = max(0.0, min(y_left, y_right) - BAND_MARGIN_Y)
    y_band_max = min(H, max(y_left, y_right) + BAND_MARGIN_Y)

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn", h_band)
    gmsh.model.mesh.field.setNumber(1, "VOut", h_coarse)
    gmsh.model.mesh.field.setNumber(1, "XMin", REFINE_XMIN)
    gmsh.model.mesh.field.setNumber(1, "XMax", REFINE_XMAX)
    gmsh.model.mesh.field.setNumber(1, "YMin", y_band_min)
    gmsh.model.mesh.field.setNumber(1, "YMax", y_band_max)
    gmsh.model.mesh.field.setNumber(1, "Thickness", 0.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(1)

    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombineAll", 0)
    gmsh.option.setNumber("Mesh.Smoothing", 2)
    gmsh.model.mesh.generate(2)

    gmsh.write(mesh_file)

    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    n_trias = length(gmsh.model.mesh.getElementsByType(2)[1])
    println("  nodes = $(n_nodes)")
    println("  triangles = $(n_trias)")
    @printf("  h_band = %.5f mm, h_coarse = %.3f mm\n", h_band, h_coarse)
    @printf("  notch roots: left(%.2f, %.2f), right(%.2f, %.2f)\n",
            root_left_x, root_left_y, root_right_x, root_right_y)
    @printf("  refine band: x ∈ [%.1f, %.1f], y ∈ [%.1f, %.1f]\n",
            REFINE_XMIN, REFINE_XMAX, y_band_min, y_band_max)
    println("  refinement = full-span horizontal band covering both precracks")

    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATED", n_trias)
    gmsh.finalize()
    return mesh_file
end

function save_mesh_plot(cell_coords, out_file)
    p = plot(aspect_ratio=:equal, size=(560, 1080), dpi=PNG_DPI,
             xlabel="x (mm)", ylabel="y (mm)", title="Offset double-notch mesh",
             legend=false, grid=false, framestyle=:box,
             xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
             tick_direction=:in, foreground_color_axis=:black,
             foreground_color_border=:black, foreground_color_guide=:black)
    xs, ys = mesh_outline_xy(cell_coords)
    plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.2, label=false)
    savefig(p, out_file)
    closeall()
end

function save_damage_plot(cell_coords, d_vals::Vector{Float64}; title_str, out_file)
    grad = cgrad(:jet)
    p = plot(aspect_ratio=:equal, size=(560, 1080), dpi=PNG_DPI,
             xlabel="x (mm)", ylabel="y (mm)", title=title_str,
             legend=false, colorbar=true, grid=false, framestyle=:box,
             xlims=(0.0, W), ylims=(0.0, H))
    for i in eachindex(cell_coords)
        xs = [v[1] for v in cell_coords[i]]
        ys = [v[2] for v in cell_coords[i]]
        ξ = clamp(d_vals[i], 0.0, 1.0)
        plot!(p, Shape(xs, ys), fillcolor=grad[ξ],
              linecolor=:transparent, linewidth=0.0, label="")
    end
    savefig(p, out_file)
    closeall()
end

@inline left_extension(x_left_tip) = max(0.0, x_left_tip - A_LEFT)
@inline right_extension(x_right_tip) = max(0.0, (W - A_RIGHT) - x_right_tip)
@inline ligament_gap(x_left_tip, x_right_tip) = max(0.0, x_right_tip - x_left_tip)

Base.@kwdef mutable struct RunResult
    case_label::String = ""
    y_left::Float64 = 0.0
    y_right::Float64 = 0.0
    cycles::Vector{Float64} = Float64[]
    time_hist::Vector{Float64} = Float64[]
    gap_hist::Vector{Float64} = Float64[]
    left_hist::Vector{Float64} = Float64[]
    right_hist::Vector{Float64} = Float64[]
    dmax_hist::Vector{Float64} = Float64[]
    alpha_hist::Vector{Float64} = Float64[]
    fmin_hist::Vector{Float64} = Float64[]
    cycle_coalescence::Union{Nothing,Float64} = nothing
    cycle_stagnation::Union{Nothing,Float64} = nothing
    runtime_s::Float64 = 0.0
end

function run_all()
    mkpath(OUTPUT_DIR)
    println("=" ^ 78)
    println("Offset double-notch brittle fatigue | notch-offset scan")
    println("=" ^ 78)
    @printf("  E = %.3g GPa, nu = %.2f, Gc = %.6g kN/mm, l0 = %.4f mm\n", E_mat, ν_mat, Gc, l0)
    @printf("  alphaT = %.6f GPa, R = %.2f\n", αT, R_RATIO)
    @printf("  Umax = %.4f mm\n", U_MAX)
    println("  offset cases = $(map(x -> x[1], OFFSET_CASES))")
    println("  cycles <= $(MAX_CYCLES), substeps/cycle = $(N_STEPS_PER_CYCLE)")
    all_results = RunResult[]

    for (case_label, y_left, y_right) in OFFSET_CASES
        case_tag = case_label
        case_dir = joinpath(OUTPUT_DIR, case_tag)
        mkpath(case_dir)

        mesh_file = create_mesh(case_dir, y_left, y_right)
        model = GmshDiscreteModel(mesh_file)
        Ω = Triangulation(model)
        dΩ = Measure(Ω, 2)

        order = 1
        reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
        reffe_d = ReferenceFE(lagrangian, Float64, order)
        V_u = TestFESpace(model, reffe_u, conformity=:H1,
                          dirichlet_tags=["bottom", "top", "left_anchor"],
                          dirichlet_masks=[(false, true), (false, true), (true, true)])
        V_d = TestFESpace(model, reffe_d, conformity=:H1)
        U_d = TrialFESpace(V_d)
        cell_coords = get_cell_coordinates(Ω)
        quad_cache = CellQuadrature(Ω, 2)
        cell_pts = get_cell_points(quad_cache)

        save_mesh_plot(cell_coords, joinpath(case_dir, "mesh.png"))

        println("\n" * "-" ^ 78)
        @printf("Running case: %s | y_left = %.2f, y_right = %.2f\n", case_label, y_left, y_right)
        println("-" ^ 78)

        sh = interpolate_everywhere(x -> 1.0, U_d)
        graph = crack_graph(Ω,V_d)
        left = notch_node(graph,A_LEFT,y_left)
        right = notch_node(graph,W-A_RIGHT,y_right)
        Hplus = CellState(0.0,dΩ)
        history = fatigue_state(dΩ)
        result = RunResult(case_label=case_label, y_left=y_left, y_right=y_right)
        run_t0 = time()
        next_vtk_idx = 1
        levels = cycle_levels(U_MAX,R_RATIO,N_STEPS_PER_CYCLE)
        fixed(x) = VectorValue(0.0,0.0)
        function displacement(s,load)
            top(x) = VectorValue(0.0,load)
            U_u = TrialFESpace(V_u,[fixed,top,fixed])
            elastic_fatigue_displacement(s,U_u,V_u,dΩ)
        end
        function snapshot(name, u, s)
            α = project_field(history.accumulated,model,dΩ,0)
            f = project_field(history.factor,model,dΩ,0)
            Hfield = project_field(Hplus,model,dΩ,0)
            writevtk(Ω,joinpath(case_dir,name),
                     cellfields=["d"=>1.0-s,"u"=>u,"H"=>Hfield,"sigmaeq"=>sigmaeq ∘ symmetric_gradient(u),
                                 "alpha_bar"=>α,"alpha"=>α,"falpha"=>f],nsubcells=4)
        end

        MAX_CYCLES > 0 || error("MAX_CYCLES must be positive")
        gap0 = ligament_gap(A_LEFT,W-A_RIGHT)
        uh_last = displacement(sh,last(levels))
        for cycle in 1:MAX_CYCLES
            observe_elastic!(Hplus,history,sh,uh_last;preload=true)
            for u_val in levels
                uh = displacement(sh,u_val)
                observe_elastic!(Hplus,history,sh,uh)
            end
            commit_cycle!(history,1,αT)
            factor = project_field(history.factor,model,dΩ,order)
            driving = project_field(Hplus,model,dΩ,order)
            sh = solve_at1(sh,driving,factor,V_d,U_d,dΩ)
            uh_last = displacement(sh,last(levels))
            damage = 1 .- get_free_dof_values(sh)
            # Overlapping x projections alone do not establish crack coalescence.
            left_tip,seen = connected_front(graph,damage,left,D_CRACK)
            right_tip,_ = connected_front(graph,damage,right,D_CRACK;direction=-1)
            gap_now = ligament_gap(left_tip[1],right_tip[1])
            a_left = left_extension(left_tip[1])
            a_right = right_extension(right_tip[1])
            dmax_now = maximum(damage)
            alpha_max = maximum(maximum,evaluate(history.accumulated,history.points))
            f_min = fatigue_factor(alpha_max,αT)
            if seen[right] && isnothing(result.cycle_coalescence)
                result.cycle_coalescence = cycle
            end

            push!(result.cycles, cycle)
            push!(result.time_hist, time() - run_t0)
            push!(result.gap_hist, gap_now)
            push!(result.left_hist, a_left)
            push!(result.right_hist, a_right)
            push!(result.dmax_hist, dmax_now)
            push!(result.alpha_hist, alpha_max)
            push!(result.fmin_hist, f_min)

            if cycle <= 5 || cycle % 50 == 0 || gap_now < gap0
                @printf("  cycle %4d | aL = %.4f mm | aR = %.4f mm | gap = %.4f mm | d_max = %.4f | f_min = %.4f\n",
                        cycle, a_left, a_right, gap_now, dmax_now, f_min)
            end

            bridge_progress = clamp((gap0 - gap_now) / max(gap0, 1e-12), 0.0, 1.0)
            if cycle % 20 == 0
                snapshot(@sprintf("result_cycle%04d",cycle), uh_last, sh)
            end
            while next_vtk_idx <= length(VTK_BRIDGE_LEVELS) &&
                  bridge_progress >= VTK_BRIDGE_LEVELS[next_vtk_idx]
                tag = @sprintf("result_bridge%02d_cycle%04d",
                               round(Int,100*VTK_BRIDGE_LEVELS[next_vtk_idx]),cycle)
                snapshot(tag,uh_last,sh)
                next_vtk_idx += 1
            end
            if cycle >= STAGNATION_WINDOW && dmax_now >= 0.999 && f_min <= 1e-6 &&
               isnothing(result.cycle_stagnation) && isnothing(result.cycle_coalescence)
                recent_gaps = @view result.gap_hist[end-STAGNATION_WINDOW+1:end]
                if maximum(recent_gaps)-minimum(recent_gaps) <= STAGNATION_GAP_TOL
                    result.cycle_stagnation = cycle
                end
            end
        end

        result.runtime_s = time() - run_t0

        open(joinpath(case_dir, "history.csv"), "w") do io
            println(io, "cycle,time_s,left_extension_mm,right_extension_mm,gap_mm,d_max,alpha_max,f_min")
            for i in eachindex(result.cycles)
                @printf(io, "%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n",
                        round(Int, result.cycles[i]), result.time_hist[i], result.left_hist[i],
                        result.right_hist[i], result.gap_hist[i], result.dmax_hist[i],
                        result.alpha_hist[i], result.fmin_hist[i])
            end
        end

        if uh_last !== nothing
            snapshot("result_final",uh_last,sh)
            s_qp_final = evaluate(sh, cell_pts)
            d_cell_final = [1.0 - mean(s_qp_final[i]) for i in 1:length(s_qp_final)]
            save_damage_plot(
                cell_coords, d_cell_final;
                title_str=@sprintf("Final damage | %s", case_label),
                out_file=joinpath(case_dir, "damage_final.png")
            )
        end

        push!(all_results, result)
    end

    open(joinpath(OUTPUT_DIR, "scan_summary.csv"), "w") do io
        println(io, "case_label,y_left_mm,y_right_mm,cycle_coalescence,cycle_stagnation,runtime_s")
        for res in all_results
            cyc = isnothing(res.cycle_coalescence) ? -1.0 : res.cycle_coalescence
            cyc_stag = isnothing(res.cycle_stagnation) ? -1.0 : res.cycle_stagnation
            @printf(io, "%s,%.8f,%.8f,%.0f,%.0f,%.8f\n",
                    res.case_label, res.y_left, res.y_right, cyc, cyc_stag, res.runtime_s)
        end
    end
end

function build_mesh_assets_only()
    mkpath(OUTPUT_DIR)
    println("=" ^ 78)
    println("Offset double-notch brittle fatigue | mesh stage")
    println("=" ^ 78)
    for (case_label, y_left, y_right) in OFFSET_CASES
        case_dir = joinpath(OUTPUT_DIR, case_label)
        mkpath(case_dir)
        mesh_progress("GENERATING", case_label)
        mesh_file = create_mesh(case_dir, y_left, y_right)
        model = GmshDiscreteModel(mesh_file)
        Ω = Triangulation(model)
        dΩ = Measure(Ω, 2)
        cell_coords = get_cell_coordinates(Ω)
        mesh_progress("RENDERING")
        save_mesh_plot(cell_coords, joinpath(case_dir, "mesh.png"))
        println("  mesh ready: $(case_label)")
    end
end

function main()
    if GUI_RUN_MODE == "mesh"
        build_mesh_assets_only()
        println("Mesh stage completed.")
        flush(stdout)
        return
    end
    run_all()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
