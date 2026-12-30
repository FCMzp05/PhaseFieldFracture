# Double-notched specimen after Ambati et al. (2015), §5.5.
# Zhang et al. (2026), Table 5. Lengths in mm, stress in MPa and Gc in N/mm.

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

include(joinpath(@__DIR__, "..", "_displacement_space.jl"))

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

const GUI_RUNTIME = load_runtime_override(ARGS, "double_notched_monotonic")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Specimen geometry in mm.
const W = 10.0
const H_specimen = 10.0
const BL_NOTCH_CX = 0.0
const BL_NOTCH_CY = 0.0
const TR_NOTCH_CX = W
const TR_NOTCH_CY = H_specimen

struct GeometryCase
    tag::String
    title::String
    bl_radius::Float64
    tr_radius::Float64
    u_total::Float64
    left_scale::Float64
end

const CASES_DEFAULT = [
    GeometryCase("paper", "Paper baseline", 2.5, 2.0, 0.40, 1.00),
    GeometryCase("load_bias", "Load-biased case", 2.5, 2.0, 0.40, 0.70),
]

function load_geometry_cases()
    raw_cases = get(GUI_RUNTIME, "scan_cases", nothing)
    raw_cases === nothing && return collect(CASES_DEFAULT)
    raw_cases isa AbstractVector || error("scan_cases must be an array of objects")
    isempty(raw_cases) && error("scan_cases must contain at least one case")
    cases = GeometryCase[]
    for (index, raw_case) in enumerate(raw_cases)
        raw_case isa Dict{String,Any} || error("scan_cases[$index] must be an object")
        tag = String(strip(get_string(raw_case, "tag", "")))
        title = strip(get_string(raw_case, "title", ""))
        isempty(tag) && error("scan_cases[$index].tag cannot be empty")
        isempty(title) && error("scan_cases[$index].title cannot be empty")
        bl_radius = get_float(raw_case, "bl_radius_mm", NaN)
        tr_radius = get_float(raw_case, "tr_radius_mm", NaN)
        u_total = get_float(raw_case, "u_total_mm", NaN)
        left_scale = get_float(raw_case, "left_scale", NaN)
        isfinite(bl_radius) || error("scan_cases[$index].bl_radius_mm must be finite")
        isfinite(tr_radius) || error("scan_cases[$index].tr_radius_mm must be finite")
        isfinite(u_total) || error("scan_cases[$index].u_total_mm must be finite")
        isfinite(left_scale) || error("scan_cases[$index].left_scale must be finite")
        bl_radius < W && tr_radius < W && bl_radius+tr_radius < hypot(W,H_specimen) ||
            error("Notches must fit inside the specimen and leave a ligament")
        push!(cases, GeometryCase(tag, title, bl_radius, tr_radius, u_total, left_scale))
    end
    return cases
end

const CASES = load_geometry_cases()

# Plane-strain J2 plasticity. Stress and hardening moduli are in MPa.
struct MaterialData
    E::Float64
    ν::Float64
    G::Float64
    λ::Float64
    σy0::Float64
    H_hard::Float64
end

function create_material()
    E = get_float(GUI_PARAMS, "E", 180_140.0)
    ν = get_float(GUI_PARAMS, "nu", 0.280)
    G = E / (2.0 * (1.0 + ν))
    K = E / (3.0 * (1.0 - 2.0 * ν))
    λ = K - 2.0 * G / 3.0
    σy0 = get_float(GUI_PARAMS, "sigma_y0", 443.0)
    H_hard = get_float(GUI_PARAMS, "H_hard", 300.0)
    return MaterialData(E, ν, G, λ, σy0, H_hard)
end

# AT2 regularisation length (mm) and toughness (N/mm).
const lc = get_float(GUI_PARAMS, "lc", 0.03)
const Gc = get_float(GUI_PARAMS, "Gc", 20.9)
const η_stab = 1e-10
const THICKNESS = 1.0

const N_STEPS = get_int(GUI_PARAMS, "N_STEPS", 400)

const STOP_FORCE_RATIO = 0.05
const STOP_AFTER_STEPS = 6

const max_stagger = 1000
const stagger_tol = 1e-3

# Resolve the phase-field length with three elements along the diagonal.
const h_fine = get_float(GUI_PARAMS, "h_fine", lc / 3)
const h_coarse = get_float(GUI_PARAMS, "h_coarse", 0.45)

const OUTPUT_DIR = runtime_output_dir(GUI_RUNTIME, "results_PlasticFracture_DoubleNotched")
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

function copy_plastic_state!(dest, src)
    dest.εp = src.εp
    dest.εp33 = src.εp33
    dest.εp_eq = src.εp_eq
end

include(joinpath(@__DIR__, "..", "_plastic_picard.jl"))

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
    d_phasefield::Float64;
    update_state::Bool = true
)
    g_d = (1 - d_phasefield)^2 + η_stab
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
        return g_d * SymTensorValue{2,Float64}(σ11_0, σ12_0, σ22_0), SSE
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

    return g_d * SymTensorValue{2,Float64}(σ11_new, σ12_new, σ22_new), SSE
end

# Coordinates are in mm. The two quarter circles and the finite ligament
# share a size field, independent of the applied displacement ratio.
function refinement_gap(bl, tr)
    # Signed distance along the diagonal from the nearer ligament endpoint.
    t = "Min((x+y)/Sqrt(2)-$bl,($W-x+$H_specimen-y)/Sqrt(2)-$tr)"
    half_width = "(2.05-0.75*Min(1,Max(0,($t-2.3)/1.4)))"
    diagonal = "Sqrt((x-y)^2/2+Max(0,-($t))^2)"
    arcs = "Min(Sqrt(x^2+y^2)-$bl,Sqrt(($W-x)^2+($H_specimen-y)^2)-$tr)"
    return "Min($arcs-2.0,$diagonal-$half_width)"
end

function graded_size(gap, fine, coarse)
    0 < fine <= coarse || error("Expected 0 < h_fine ≤ h_coarse")
    # Piecewise linear growth from the edge of the fine region. Scale the
    # intermediate sizes with the user's limits (0.01 to 0.45 by default).
    ramp(a, b) = "Min(1,Max(0,($gap-$a)/$(b-a)))"
    growth = "0.015*$(ramp(0.0,0.3))+0.035*$(ramp(0.3,0.8))+" *
             "0.09*$(ramp(0.8,1.5))+0.30*$(ramp(1.5,3.0))"
    return "$fine+$(coarse-fine)*($growth)/0.44"
end

function create_mesh(case_dir::String, geom::GeometryCase)
    bl_radius = geom.bl_radius
    tr_radius = geom.tr_radius
    bl_intersection = bl_radius
    tr_intersection = H_specimen - tr_radius

    println("\nCreating double-notched monotonic mesh...")
    println("  W = $(W) mm, H = $(H_specimen) mm")
    println("  notch centers = ($(BL_NOTCH_CX), $(BL_NOTCH_CY)) and ($(TR_NOTCH_CX), $(TR_NOTCH_CY))")
    println("  radii = $(bl_radius) mm / $(tr_radius) mm")
    println("  h_fine = $(h_fine) mm, h_coarse = $(h_coarse) mm")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("Ductile_double_notched")

    pt = 1
    gmsh.model.geo.addPoint(bl_intersection, 0.0, 0.0, h_fine, pt); p_BB = pt; pt += 1
    gmsh.model.geo.addPoint(W, 0.0, 0.0, h_coarse, pt); p_BR = pt; pt += 1
    gmsh.model.geo.addPoint(W, tr_intersection, 0.0, h_fine, pt); p_RR = pt; pt += 1
    gmsh.model.geo.addPoint(W, H_specimen, 0.0, h_coarse, pt); p_TR = pt; pt += 1
    gmsh.model.geo.addPoint(tr_intersection, H_specimen, 0.0, h_fine, pt); p_TT = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, H_specimen, 0.0, h_coarse, pt); p_TL = pt; pt += 1
    gmsh.model.geo.addPoint(0.0, bl_intersection, 0.0, h_fine, pt); p_LL = pt; pt += 1

    gmsh.model.geo.addPoint(BL_NOTCH_CX, BL_NOTCH_CY, 0.0, h_fine, pt); p_CBL = pt; pt += 1
    gmsh.model.geo.addPoint(TR_NOTCH_CX, TR_NOTCH_CY, 0.0, h_fine, pt); p_CTR = pt; pt += 1

    line = 1
    gmsh.model.geo.addLine(p_BB, p_BR, line); line_bottom = line; line += 1
    gmsh.model.geo.addLine(p_BR, p_RR, line); line_right = line; line += 1
    gmsh.model.geo.addCircleArc(p_RR, p_CTR, p_TT, line); line_arc_tr = line; line += 1
    gmsh.model.geo.addLine(p_TT, p_TL, line); line_top = line; line += 1
    gmsh.model.geo.addLine(p_TL, p_LL, line); line_left = line; line += 1
    gmsh.model.geo.addCircleArc(p_LL, p_CBL, p_BB, line); line_arc_bl = line; line += 1

    gmsh.model.geo.addCurveLoop([
        line_bottom,
        line_right,
        line_arc_tr,
        line_top,
        line_left,
        line_arc_bl
    ], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)

    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")

    gmsh.model.addPhysicalGroup(1, [line_bottom], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [line_right], 2)
    gmsh.model.setPhysicalName(1, 2, "right")
    gmsh.model.addPhysicalGroup(1, [line_top], 3)
    gmsh.model.setPhysicalName(1, 3, "top")
    gmsh.model.addPhysicalGroup(1, [line_left], 4)
    gmsh.model.setPhysicalName(1, 4, "left")
    gmsh.model.addPhysicalGroup(0, [p_TL], 5)
    gmsh.model.setPhysicalName(0, 5, "loaded_corner")

    # The background field controls both the boundary and the interior.
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    field = gmsh.model.mesh.field
    # A nested MathEval field can stall Gmsh during boundary integration.
    # Inline the signed gap so that sizing requires a single field evaluation.
    gap = "(" * refinement_gap(bl_radius, tr_radius) * ")"
    field.add("MathEval", 1)
    field.setString(1, "F", graded_size(gap, h_fine, h_coarse))
    field.setAsBackgroundMesh(1)

    gmsh.model.mesh.generate(2)

    num_nodes = length(gmsh.model.mesh.getNodes()[1])
    elem_types, elem_tags, _ = gmsh.model.mesh.getElements(2)
    n_tri = 0
    for (etype, tags) in zip(elem_types, elem_tags)
        if etype == 2
            n_tri += length(tags)
        end
    end

    println("  nodes = $(num_nodes)")
    println("  triangles = $(n_tri)")
    println("  diagonal refinement band + quarter-circle notch arcs")

    mesh_file = joinpath(case_dir, "mesh_double_notched.msh")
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

include(joinpath(@__DIR__, "..", "_ductile_increment.jl"))

function solve_displacement(system, mat, u_val, geom, uh_prev, u_prev)
    Δu_step = u_val - u_prev
    n_sub = max(1, ceil(Int, abs(Δu_step) / 0.001))
    uh = uh_prev

    for sub in 1:n_sub
        u_cur = u_prev + Δu_step * sub / n_sub
        u_bottom(x) = VectorValue(0.0, 0.0)
        u_right(x) = VectorValue(0.0, 0.0)
        u_top(x) = VectorValue(0.0, u_cur)
        u_left(x) = VectorValue(-geom.left_scale * u_cur, 0.0)
        u_corner(x) = VectorValue(-geom.left_scale * u_cur, u_cur)
        U_u_cur = TrialFESpace(system.V, [u_bottom, u_right, u_top, u_left, u_corner])

        load = displacement_rhs(system, U_u_cur)
        uh = picard_substep!(system, U_u_cur, load, uh, 1e-5,
                             "Plastic equilibrium failed at displacement $u_cur") do e, ps, d
            return_mapping!(e, ps, mat, d)
        end
    end
    return uh
end

function plot_mesh_png(Ω, output_dir)
    cell_coords = get_cell_coordinates(Ω)
    nc = num_cells(Ω)

    p = plot(aspect_ratio=:equal, size=(650, 650), dpi=220,
             xlabel="x (mm)", ylabel="y (mm)",
             title="Double-notched ductile specimen mesh ($(nc) elements)",
             legend=false, grid=false, framestyle=:box,
             xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
             tick_direction=:in, foreground_color_axis=:black,
             foreground_color_border=:black, foreground_color_guide=:black)

    xs, ys = mesh_outline_xy(cell_coords)
    plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.15, label=false)
    savefig(p, joinpath(output_dir, "mesh_double_notched.png"))
    closeall()
end

function plot_cell_scalar_png(cell_coords, cell_values::Vector{Float64};
    title::String, out_file::String, cmap=:jet, dpi::Int=180,
    vmin::Union{Nothing,Float64}=nothing, vmax::Union{Nothing,Float64}=nothing)

    cmin = isnothing(vmin) ? minimum(cell_values) : vmin
    cmax = isnothing(vmax) ? maximum(cell_values) : vmax
    if !(cmax > cmin)
        cmax = cmin + 1e-12
    end

    p = plot(aspect_ratio=:equal, size=(650, 650), dpi=dpi,
             xlabel="x (mm)", ylabel="y (mm)", title=title, legend=false)
    grad = cgrad(cmap)

    xs, ys = mesh_outline_xy(cell_coords)
    colors = map(eachindex(cell_coords)) do i
        val = isfinite(cell_values[i]) ? cell_values[i] : cmin
        grad[clamp((val - cmin) / (cmax - cmin), 0.0, 1.0)]
    end
    plot!(p, xs, ys; seriestype=:shape, fillcolor=colors,
          linecolor=:transparent, linewidth=0.0, label=false)
    savefig(p, out_file)
    closeall()
end

function plot_force_displacement(u_hist, f_hist, output_dir)
    p = plot(
        u_hist, f_hist,
        linewidth=2.2,
        color=:blue,
        xlabel="Displacement u (mm)",
        ylabel="Reaction force (kN)",
        title="Double-notched ductile specimen | load-displacement",
        legend=false,
        grid=true,
        size=(700, 500),
        dpi=220
    )
    savefig(p, joinpath(output_dir, "F_u_curve_double_notched.png"))
    closeall()
end

# Only mesh artifacts are shared within a scan. Each solve builds its own
# finite-element spaces and constitutive state from its local mesh file.
function prepare_mesh(case_dir, geom, cache)
    mkpath(case_dir)
    key = (geom.bl_radius, geom.tr_radius, h_fine, h_coarse)
    if haskey(cache, key)
        println("Reusing double-notch mesh for $(geom.tag)")
        for source in cache[key]
            target = joinpath(case_dir, basename(source))
            source == target || cp(source, target; force=true)
        end
        return GUI_RUN_MODE == "mesh" ? nothing : GmshDiscreteModel(joinpath(case_dir, "mesh_double_notched.msh"))
    end

    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATING", geom.tag)
    mesh_file = create_mesh(case_dir, geom)
    model = GmshDiscreteModel(mesh_file)
    vtk_files = writevtk(model, joinpath(case_dir, "mesh"))
    GUI_RUN_MODE == "mesh" && mesh_progress("RENDERING")
    plot_mesh_png(Triangulation(model), case_dir)
    cache[key] = [mesh_file, joinpath(case_dir, "mesh_double_notched.png")]
    append!(cache[key], Iterators.flatten(vtk_files))
    return model
end

function run_case(geom::GeometryCase, cache)
    case_tag = geom.tag
    case_dir = joinpath(OUTPUT_DIR, case_tag)
    model = prepare_mesh(case_dir, geom, cache)

    mat = create_material()
    C_tensor = elastic_stiffness_plane_strain(mat)
    Δu = geom.u_total / N_STEPS

    println("\n" * "=" ^ 78)
    println("Ductile double-notched specimen | $(geom.title)")
    println("=" ^ 78)
    @printf("  E = %.1f MPa, ν = %.4f\n", mat.E, mat.ν)
    @printf("  G = %.1f MPa, K = %.1f MPa\n", mat.G, mat.λ + 2.0 * mat.G / 3.0)
    @printf("  σy = %.1f MPa, H = %.1f MPa (paper)\n", mat.σy0, mat.H_hard)
    @printf("  Gc = %.3f MPa·mm, l = %.4f mm\n", Gc, lc)
    @printf("  u_total = %.4f mm, Δu = %.3e mm, steps = %d\n", geom.u_total, Δu, N_STEPS)
    @printf("  notch radii = %.2f / %.2f mm\n", geom.bl_radius, geom.tr_radius)
    @printf("  loading scales: top = 1.00u, left = %.2fu\n", geom.left_scale)
    println("=" ^ 78)

    run_t0 = time()

    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)

    order = 1

    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    # The shared upper-left corner follows both prescribed displacement components.
    V_u = displacement_space(model, reffe_u;
        dirichlet_tags=["bottom", "right", "top", "left", "loaded_corner"],
        dirichlet_masks=[(true, true), (true, true), (false, true), (true, false), (true, true)])

    reffe_d = ReferenceFE(lagrangian, Float64, order)
    V_d = TestFESpace(model, reffe_d, conformity=:H1)
    U_d = TrialFESpace(V_d)

    quad_cache = CellQuadrature(Ω, 2)
    cell_points_cache = get_cell_points(quad_cache)

    nc = num_cells(Ω)
    println("\n  cells = $(nc)")

    plastic_states = [PlasticStateData() for _ in 1:nc]
    buffers = picard_buffers(plastic_states, C_tensor, mat.λ, V_u, dΩ, Ω, cell_points_cache)
    history = zeros(nc)
    H_prev = CellField(history, Ω)

    dh = interpolate_everywhere(x -> 0.0, U_d)
    fixed(x) = VectorValue(0.0, 0.0)
    top_y(x) = VectorValue(0.0, 1.0)
    left_x(x) = VectorValue(1.0, 0.0)
    uh = zero(TrialFESpace(V_u, fill(fixed, 5)))
    v_top = zero(TrialFESpace(V_u, [fixed, fixed, top_y, fixed, top_y]))
    v_left = zero(TrialFESpace(V_u, [fixed, fixed, fixed, left_x, left_x]))
    left_history = Float64[]

    disp_history = Float64[]
    force_history = Float64[]
    dmax_history = Float64[]
    epspeq_history = Float64[]
    time_history = Float64[]
    cell_coords = get_cell_coordinates(Ω)

    u_prev = 0.0
    peak_force_kN = -Inf
    stop_trigger_step::Union{Nothing,Int} = nothing
    save_snapshot = ductile_snapshots(buffers, plastic_states, mat, case_dir) do tag, d_vals, epspeq_vals
        plot_cell_scalar_png(
            cell_coords, d_vals,
            title="Damage d | $(tag)",
            out_file=joinpath(case_dir, "damage_$(tag).png"),
            cmap=:jet, dpi=180, vmin=0.0, vmax=1.0
        )

        plot_cell_scalar_png(
            cell_coords, epspeq_vals,
            title="Equivalent plastic strain | $(tag)",
            out_file=joinpath(case_dir, "epspeq_$(tag).png"),
            cmap=:jet, dpi=180, vmin=0.0, vmax=max(maximum(epspeq_vals), 1e-6)
        )
    end
    snapshot_done = falses(length(SNAPSHOT_DAMAGE_LEVELS))

    println("\nStarting monotonic displacement loading...")

    for step in 1:N_STEPS
        u_val = step * Δu

        uh, dh, H_prev, stress = ductile_increment(dh, plastic_states, history, mat,
                                                    V_d, U_d, buffers) do system
            solve_displacement(system, mat, u_val, geom, uh, u_prev)
        end
        # Unit virtual displacements isolate the two signed grip reactions.
        F_y_kN = THICKNESS * sum(∫(stress ⊙ ε(v_top)) * dΩ) / 1000
        F_x_kN = THICKNESS * sum(∫(stress ⊙ ε(v_left)) * dΩ) / 1000
        all(isfinite, (F_y_kN, F_x_kN)) || error("Non-finite boundary reaction")
        push!(left_history, F_x_kN)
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
            @printf("  step %4d/%d | u = %.5f mm | F = %.4f kN | d_max = %.4f | epspeq_max = %.5f\n",
                    step, N_STEPS, u_val, F_y_kN, d_max, epspeq_max)
        end

        for (i, threshold) in enumerate(SNAPSHOT_DAMAGE_LEVELS)
            if !snapshot_done[i] && d_max >= threshold
                tag = @sprintf("d%03d_step%04d", round(Int, 100 * threshold), step)
                save_snapshot(step, tag, uh, dh, H_prev)
                snapshot_done[i] = true
            end
        end

        if isnothing(stop_trigger_step)
            if peak_force_kN > 1e-8 && d_max >= 0.99 && F_y_kN <= STOP_FORCE_RATIO * peak_force_kN
                stop_trigger_step = step
                @printf("  reaction dropped below %.1f%% of peak at step %d; stopping after %d more steps\n",
                        100 * STOP_FORCE_RATIO, step, STOP_AFTER_STEPS)
            end
        elseif step >= stop_trigger_step + STOP_AFTER_STEPS
            println("  post-peak tail completed, stopping.")
            u_prev = u_val
            break
        end

        u_prev = u_val
    end

    csv_file = joinpath(case_dir, "force_displacement.csv")
    open(csv_file, "w") do io
        println(io, "step,time_s,u_mm,F_kN,d_max,epspeq_max,F_left_x_kN,F_generalized_kN")
        for i in eachindex(disp_history)
            println(io, join((i, time_history[i], disp_history[i], force_history[i], dmax_history[i],
                              epspeq_history[i], left_history[i],
                              force_history[i] - geom.left_scale * left_history[i]), ','))
        end
    end

    plot_force_displacement(disp_history, force_history, case_dir)
    save_snapshot(length(disp_history), "final", uh, dh, H_prev)

    println("\nOutputs saved to: $(case_dir)")
    return (
        case_tag = geom.tag,
        H_hard = mat.H_hard,
        runtime_s = time() - run_t0,
        f_peak = isempty(force_history) ? 0.0 : maximum(force_history),
        d_final = isempty(dmax_history) ? 0.0 : dmax_history[end],
        epspeq_final = isempty(epspeq_history) ? 0.0 : epspeq_history[end],
        n_steps = length(disp_history),
        bl_radius = geom.bl_radius,
        tr_radius = geom.tr_radius,
        u_total = geom.u_total,
        left_scale = geom.left_scale,
    )
end

function run_simulation()
    mkpath(OUTPUT_DIR)
    rows = NamedTuple[]
    cache = Dict{NTuple{4,Float64},Vector{String}}()
    for geom in CASES
        push!(rows, run_case(geom, cache))
    end

    summary_csv = joinpath(OUTPUT_DIR, "scan_summary.csv")
    open(summary_csv, "w") do io
        println(io, "case_tag,H_hard_MPa,bl_radius_mm,tr_radius_mm,u_total_mm,left_scale,runtime_s,n_steps,f_peak_kN,d_final,epspeq_final")
        for row in rows
            @printf(io, "%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.8f,%d,%.8f,%.8f,%.8f\n",
                    row.case_tag, row.H_hard, row.bl_radius, row.tr_radius, row.u_total, row.left_scale, row.runtime_s, row.n_steps,
                    row.f_peak, row.d_final, row.epspeq_final)
        end
    end
    println("\nScan summary saved: $(summary_csv)")
end

function build_mesh_assets_only()
    mkpath(OUTPUT_DIR)
    println("=" ^ 78)
    println("Ductile double-notched specimen | mesh stage")
    println("=" ^ 78)
    cache = Dict{NTuple{4,Float64},Vector{String}}()
    for geom in CASES
        prepare_mesh(joinpath(OUTPUT_DIR, geom.tag), geom, cache)
        println("  mesh ready: $(geom.tag)")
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
