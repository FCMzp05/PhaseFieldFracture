# Elastic GUI driver. Keep the AT2 equations and boundary masks aligned with Appendix A.3.

using Gmsh: gmsh
using Gridap
using Gridap.Geometry
using Gridap.TensorValues
using Gridap.CellData
using Gridap.FESpaces
using Gridap.Algebra
using GridapGmsh
using LinearAlgebra
using Printf
import JSON
ENV["GKSwstype"] = "100"
using Plots
gr(show=false)

include(joinpath(@__DIR__, "..", "BenchmarkCases_Organized", "_displacement_space.jl"))

const PLOT_FONT_FAMILY = "Times"
default(
    fontfamily=PLOT_FONT_FAMILY,
    titlefontfamily=PLOT_FONT_FAMILY,
    guidefontfamily=PLOT_FONT_FAMILY,
    tickfontfamily=PLOT_FONT_FAMILY,
    legend_font_family=PLOT_FONT_FAMILY,
    tick_direction=:in,
)

const CASE_SENT = "SENT"
const CASE_SENS = "SENS"

const GUI_DIR = @__DIR__
const DEFAULT_OUTPUT_DIR = joinpath(GUI_DIR, "gui_results")
const LIVE_PREVIEW_RENDERER = joinpath(GUI_DIR, "live_preview_renderer.py")
OUTPUT_DIR = DEFAULT_OUTPUT_DIR
const STOP_FLAG_PATH = joinpath(GUI_DIR, "gui_stop.flag")
const PNG_DPI = 140
const PNG_NX = 220
const PNG_NY = 220
const SAVE_VTK = true
const ENABLE_PNG = true
const F_STOP_TOL = 1.0e-3
const VTK_ONSET_LEVEL = 0.999
const VTK_FORCE_DROP_LEVELS = (0.75, 0.50, 0.25)
const REFINE_XMAX_SENT = 1.00
const REFINE_YMIN_SENT = 0.35
const REFINE_YMAX_SENT = 0.65
const REFINE_XMAX_SENS = 1.00
const REFINE_YMIN_SENS = 0.00
const REFINE_YMAX_SENS = 1.0

abstract type AbstractCaseParams end

struct SentParams <: AbstractCaseParams
    W::Float64
    H::Float64
    a0::Float64
    E::Float64
    nu::Float64
    Gc::Float64
    l0::Float64
    eta_k::Float64
    h_fine::Float64
    h_coarse::Float64
    N_steps_coarse::Int
    du_coarse::Float64
    du_fine::Float64
    u_end::Float64
    snapshot_every::Int
end

struct SensParams <: AbstractCaseParams
    W::Float64
    H::Float64
    a0::Float64
    E::Float64
    nu::Float64
    Gc::Float64
    l0::Float64
    eta_k::Float64
    h_fine::Float64
    h_coarse::Float64
    du_shear::Float64
    u_end::Float64
    snapshot_every::Int
end

const CaseParams = Union{SentParams,SensParams}

struct RunConfig
    case_name::String
    run_mode::String
    run_id::String
    run_dir::String
    output_dir::String
    mesh_file::String
    python_executable::String
    params::CaseParams
    split::Symbol
end

case_name(::SentParams) = CASE_SENT
case_name(::SensParams) = CASE_SENS

@inline y_notch(params::CaseParams) = 0.5 * params.H
@inline ch_precrack(params::CaseParams) = 0.5 * params.h_fine
@inline lambda_mat(params::CaseParams) = params.E * params.nu / ((1 + params.nu) * (1 - 2 * params.nu))
@inline shear_mat(params::CaseParams) = params.E / (2 * (1 + params.nu))

mesh_msh_name(name::String) = "mesh_$(name).msh"
mesh_png_name(name::String) = "mesh_$(name).png"
curve_csv_name(name::String) = "F_u_curve_$(name).csv"
curve_png_name(name::String) = "F_u_curve_$(name).png"
damage_final_name(name::String) = "d_final_$(name).png"
displacement_final_name(name::String) = "u_mag_final_$(name).png"
displacement_snapshot_name(name::String, step::Int) = @sprintf("u_mag_%s_%04d.png", name, step)
von_mises_final_name(name::String) = "von_mises_final_$(name).png"
von_mises_snapshot_name(name::String, step::Int) = @sprintf("von_mises_%s_%04d.png", name, step)
snapshot_name(name::String, step::Int) = @sprintf("snap_%s_%04d.png", name, step)
vtk_prefix(name::String) = "result_$(name)_"
vtk_filename(name::String, suffix::String) = vtk_prefix(name) * suffix

function emit_line(msg::AbstractString)
    println(msg)
    flush(stdout)
end

emit_info(msg::AbstractString) = emit_line("INFO " * msg)
emit_error(msg::AbstractString) = emit_line("ERROR " * msg)

function configure_runtime_parallelism()
    target_blas_threads = max(1, min(Threads.nthreads(), Sys.CPU_THREADS))
    BLAS.set_num_threads(target_blas_threads)
    emit_info(@sprintf(
        "Julia runtime: compute_threads=%d blas_threads=%d cpu_threads=%d",
        Threads.nthreads(),
        BLAS.get_num_threads(),
        Sys.CPU_THREADS,
    ))
end

function parse_flat_json(path::String)
    data = JSON.parsefile(path; dicttype=Dict{String,Any})
    data isa AbstractDict || error("Expected a JSON object")
    if haskey(data, "common") && haskey(data, "cases")
        selected = uppercase(get(data, "case_name", CASE_SENT))
        data = merge(data["common"], data["cases"][selected], Dict("case_name"=>selected, "run_mode"=>"mesh"))
    end
    return Dict{String,String}(k=>string(v) for (k,v) in data)
end

function require_key(data::Dict{String,String}, key::String)
    haskey(data, key) || error("Missing key in params file: " * key)
    return data[key]
end

function parse_sent_params(data::Dict{String,String})
    return SentParams(
        parse(Float64, require_key(data, "W")),
        parse(Float64, require_key(data, "H")),
        parse(Float64, require_key(data, "a0")),
        parse(Float64, require_key(data, "E")),
        parse(Float64, require_key(data, "nu")),
        parse(Float64, require_key(data, "Gc")),
        parse(Float64, require_key(data, "l0")),
        parse(Float64, require_key(data, "eta_k")),
        parse(Float64, require_key(data, "h_fine")),
        parse(Float64, require_key(data, "h_coarse")),
        parse(Int, require_key(data, "N_steps_coarse")),
        parse(Float64, require_key(data, "du_coarse")),
        parse(Float64, require_key(data, "du_fine")),
        parse(Float64, require_key(data, "u_end")),
        parse(Int, require_key(data, "snapshot_every")),
    )
end

function parse_sens_params(data::Dict{String,String})
    return SensParams(
        parse(Float64, require_key(data, "W")),
        parse(Float64, require_key(data, "H")),
        parse(Float64, require_key(data, "a0")),
        parse(Float64, require_key(data, "E")),
        parse(Float64, require_key(data, "nu")),
        parse(Float64, require_key(data, "Gc")),
        parse(Float64, require_key(data, "l0")),
        parse(Float64, require_key(data, "eta_k")),
        parse(Float64, require_key(data, "h_fine")),
        parse(Float64, require_key(data, "h_coarse")),
        parse(Float64, require_key(data, "du_shear")),
        parse(Float64, require_key(data, "u_end")),
        parse(Int, require_key(data, "snapshot_every")),
    )
end

function parse_params(path::String)
    data = parse_flat_json(path)
    selected_case = uppercase(get(data, "case_name", CASE_SENT))
    params = if selected_case == CASE_SENT
        parse_sent_params(data)
    elseif selected_case == CASE_SENS
        parse_sens_params(data)
    else
        error("Unsupported case_name: " * selected_case)
    end
    run_mode = get(data, "run_mode", "compute")
    run_id = get(data, "run_id", "")
    run_dir = get(data, "run_dir", "")
    output_dir = get(data, "output_dir", DEFAULT_OUTPUT_DIR)
    mesh_file = get(data, "mesh_file", "")
    python_executable = get(data, "python_executable", "python3")
    energy_split = Symbol(lowercase(get(data, "split", "amor")))
    energy_split in (:amor, :spectral) || error("Unknown energy split")
    return RunConfig(selected_case, run_mode, run_id, run_dir, output_dir, mesh_file, python_executable, params, energy_split)
end

function validate_common_params(params::CaseParams)
    params.W > 0 || error("W must be > 0")
    params.H > 0 || error("H must be > 0")
    0.0 < params.a0 < params.W || error("a0 must be in (0, W)")
    params.eta_k >= 0 || error("eta_k must be nonnegative")
    params.h_fine < params.H || error("Notch width must be smaller than H")
    params.E > 0 || error("E must be > 0")
    -1.0 < params.nu < 0.5 || error("nu must be in (-1, 0.5)")
    params.Gc > 0 || error("Gc must be > 0")
    params.l0 > 0 || error("l0 must be > 0")
    params.h_fine > 0 || error("h_fine must be > 0")
    params.h_coarse > 0 || error("h_coarse must be > 0")
    params.snapshot_every >= 1 || error("snapshot_every must be >= 1")
    params.h_fine <= params.h_coarse || error("h_fine should be <= h_coarse")
    return nothing
end

function validate_params(params::SentParams)
    validate_common_params(params)
    params.N_steps_coarse >= 0 || error("N_steps_coarse must be >= 0")
    params.du_coarse > 0 || error("du_coarse must be > 0")
    params.du_fine > 0 || error("du_fine must be > 0")
    params.u_end > 0 || error("u_end must be > 0")
    return nothing
end

function validate_params(params::SensParams)
    validate_common_params(params)
    params.du_shear > 0 || error("du_shear must be > 0")
    params.u_end > 0 || error("u_end must be > 0")
    return nothing
end

function clear_case_outputs(selected_case::String; mesh::Bool=false, compute::Bool=false)
    mkpath(OUTPUT_DIR)
    if !mesh && isfile(STOP_FLAG_PATH)
        rm(STOP_FLAG_PATH; force=true)
    end
    for name in readdir(OUTPUT_DIR)
        path = joinpath(OUTPUT_DIR, name)
        isfile(path) || continue
        if mesh && (name == mesh_msh_name(selected_case) || name == mesh_png_name(selected_case))
            rm(path; force=true)
            continue
        end
        if !compute
            continue
        end
        if startswith(name, "snap_$(selected_case)_") ||
           startswith(name, "u_mag_$(selected_case)_") ||
           startswith(name, vtk_prefix(selected_case)) ||
           name == curve_csv_name(selected_case) ||
           name == curve_png_name(selected_case) ||
           name == damage_final_name(selected_case) ||
           name == displacement_final_name(selected_case)
            rm(path; force=true)
        end
    end
end

prepare_mesh_output_dir(selected_case::String) = clear_case_outputs(selected_case; mesh=true, compute=true)
prepare_compute_output_dir(selected_case::String) = clear_case_outputs(selected_case; compute=true)

function init_live_csv(selected_case::String)
    csv_path = joinpath(OUTPUT_DIR, curve_csv_name(selected_case))
    open(csv_path, "w") do io
        println(io, "step,time_s,u_mm,F_N,F_kN")
    end
    return csv_path
end

function append_csv_row(csv_path::String, step::Int, time_s::Float64, u_mm::Float64, f_n::Float64, f_kn::Float64)
    open(csv_path, "a") do io
        @printf(io, "%d,%.6f,%.12e,%.12e,%.12e\n", step, time_s, u_mm, f_n, f_kn)
    end
end

maybe_stopped() = isfile(STOP_FLAG_PATH)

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

function elastic_fields(d, u, history, G)
    q(e) = effective_mises(e, G)
    return ["d"=>d, "u"=>u, "uh"=>u, "H"=>history, "sigmaeq"=>q ∘ symmetric_gradient(u)]
end

# For prescribed displacements proportional to one scalar load and no
# tractions, u / load is a valid virtual displacement of unit amplitude.
function conjugate_force(uh, stress, load, dΩ)
    load > 0 || throw(ArgumentError("Expected a positive displacement"))
    force = sum(∫(stress ⊙ symmetric_gradient(uh)) * dΩ) / load
    isfinite(force) || error("Non-finite reaction")
    return force
end

function monotone_loads(limit, increment; coarse_steps=0, coarse_increment=increment)
    limit > 0 && increment > 0 && coarse_increment > 0 && coarse_steps >= 0 ||
        throw(ArgumentError("Invalid displacement schedule"))
    n = min(coarse_steps, ceil(Int,limit / coarse_increment))
    loads = [min(i * coarse_increment,limit) for i in 1:n]
    start = isempty(loads) ? 0.0 : last(loads)
    extra = max(0, ceil(Int,(limit-start)/increment))
    append!(loads, (min(start + i*increment,limit) for i in 1:extra))
    if length(loads) > 1 && abs(loads[end-1]-limit) <= 8eps(float(limit))
        pop!(loads)
    end
    loads[end] = limit
    return loads
end

@inline function elastic_drive(e, λ, G, split)
    split == :amor && return amor_energy(e, λ, G)
    split == :spectral || error("Unknown energy split: $split")
    mean = (e[1,1] + e[2,2]) / 2
    radius = hypot((e[1,1] - e[2,2]) / 2, e[1,2])
    return λ/2 * max(2mean, 0.0)^2 +
           G * (max(mean + radius, 0.0)^2 + max(mean - radius, 0.0)^2)
end

function elastic_increment(dh, history, U_u, V_u, U_d, V_d, Ω, dΩ, points, C,
                           load, λ, G, gc, ell, eta, split; stopped=()->false)
    degradation(z) = (1 - z)^2 + eta
    function equilibrium(d)
        g = degradation ∘ d
        a(u,v) = ∫(g * ((C ⊙ symmetric_gradient(u)) ⊙ symmetric_gradient(v))) * dΩ
        b(v) = ∫(VectorValue(0.0,0.0) ⋅ v) * dΩ
        solve(AffineFEOperator(a,b,U_u,V_u))
    end
    # P1 triangles have constant strain. Hold the committed history fixed
    # during the staggered solve, then update it at equilibrium.
    trial_history = similar(history)
    function driving!(u)
        strains = evaluate(symmetric_gradient(u),points)
        for i in eachindex(history)
            trial_history[i] = max(history[i],elastic_drive(strains[i][1],λ,G,split))
        end
        CellField(trial_history,Ω)
    end
    lower = get_free_dof_values(dh)
    previous_u = nothing
    for iteration in 1:2500
        stopped() && return nothing
        uh = equilibrium(dh)
        H = driving!(uh)
        a(d,q) = ∫((gc/ell + 2H)*d*q + gc*ell*(∇(d) ⋅ ∇(q))) * dΩ
        b(q) = ∫(2H*q) * dΩ
        candidate = solve(AffineFEOperator(a,b,U_d,V_d))
        values = get_free_dof_values(candidate)
        all(isfinite,values) || error("Non-finite phase field at displacement $load")
        values .= clamp.(values,lower,1.0)
        u = get_free_dof_values(uh)
        du = isnothing(previous_u) ? Inf : norm(u-previous_u)/max(norm(u),eps())
        dd = norm(values-get_free_dof_values(dh))/max(norm(values),eps())
        dh = FEFunction(U_d,values)
        if max(du,dd) < 1e-3
            uh = equilibrium(dh)
            H = driving!(uh)
            stress = (degradation ∘ dh) * (C ⊙ symmetric_gradient(uh))
            reaction = conjugate_force(uh,stress,load,dΩ)
            copyto!(history,trial_history)
            return uh,dh,H,reaction
        end
        previous_u = u
    end
    error("Staggered solve did not converge at displacement $load mm")
end

function elastic_stiffness(λ_val::Float64, G_val::Float64)
    return SymFourthOrderTensorValue(
        λ_val + 2G_val, 0.0, λ_val,
        0.0, G_val, 0.0,
        λ_val, 0.0, λ_val + 2G_val
    )
end

function create_mesh(params::SentParams)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("SENT_tension_gui")

    CH = ch_precrack(params)
    notch_y = y_notch(params)

    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, params.h_coarse, 1)
    gmsh.model.geo.addPoint(params.W, 0.0, 0.0, params.h_coarse, 2)
    gmsh.model.geo.addPoint(params.W, notch_y, 0.0, params.h_coarse, 10)
    gmsh.model.geo.addPoint(params.W, params.H, 0.0, params.h_coarse, 3)
    gmsh.model.geo.addPoint(0.0, params.H, 0.0, params.h_coarse, 4)
    gmsh.model.geo.addPoint(0.0, notch_y + CH, 0.0, params.h_coarse, 5)
    gmsh.model.geo.addPoint(params.a0, notch_y + CH, 0.0, params.h_fine, 6)
    gmsh.model.geo.addPoint(params.a0, notch_y, 0.0, params.h_fine, 7)
    gmsh.model.geo.addPoint(params.a0, notch_y - CH, 0.0, params.h_fine, 8)
    gmsh.model.geo.addPoint(0.0, notch_y - CH, 0.0, params.h_coarse, 9)

    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 10, 2)
    gmsh.model.geo.addLine(10, 3, 10)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 5, 4)
    gmsh.model.geo.addLine(5, 6, 5)
    gmsh.model.geo.addLine(6, 7, 6)
    gmsh.model.geo.addLine(7, 8, 7)
    gmsh.model.geo.addLine(8, 9, 8)
    gmsh.model.geo.addLine(9, 1, 9)

    gmsh.model.geo.addCurveLoop([1, 2, 10, 3, 4, 5, 6, 7, 8, 9], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)
    gmsh.model.geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [1], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [3], 2)
    gmsh.model.setPhysicalName(1, 2, "top")

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn", params.h_fine)
    gmsh.model.mesh.field.setNumber(1, "VOut", params.h_coarse)
    gmsh.model.mesh.field.setNumber(1, "XMin", max(0.0, params.a0 - 0.05 * params.W))
    gmsh.model.mesh.field.setNumber(1, "XMax", REFINE_XMAX_SENT * params.W)
    gmsh.model.mesh.field.setNumber(1, "YMin", REFINE_YMIN_SENT * params.H)
    gmsh.model.mesh.field.setNumber(1, "YMax", REFINE_YMAX_SENT * params.H)
    gmsh.model.mesh.field.setAsBackgroundMesh(1)

    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombineAll", 0)
    gmsh.option.setNumber("Mesh.Smoothing", 2)

    gmsh.model.mesh.generate(2)
    mesh_file = joinpath(OUTPUT_DIR, mesh_msh_name(CASE_SENT))
    gmsh.write(mesh_file)
    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    n_quads = length(gmsh.model.mesh.getElementsByType(3)[1])
    n_trias = length(gmsh.model.mesh.getElementsByType(2)[1])
    gmsh.finalize()

    emit_info(@sprintf("%s mesh generated: nodes=%d trias=%d quads=%d", CASE_SENT, n_nodes, n_trias, n_quads))
    emit_line("MESH GENERATED $(n_trias + n_quads)")
    return mesh_file
end

function create_mesh(params::SensParams)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("SENS_shear_gui")

    CH = ch_precrack(params)
    notch_y = y_notch(params)

    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, params.h_coarse, 1)
    gmsh.model.geo.addPoint(params.W, 0.0, 0.0, params.h_coarse, 2)
    gmsh.model.geo.addPoint(params.W, notch_y, 0.0, params.h_coarse, 10)
    gmsh.model.geo.addPoint(params.W, params.H, 0.0, params.h_coarse, 3)
    gmsh.model.geo.addPoint(0.0, params.H, 0.0, params.h_coarse, 4)
    gmsh.model.geo.addPoint(0.0, notch_y + CH, 0.0, params.h_coarse, 5)
    gmsh.model.geo.addPoint(params.a0, notch_y + CH, 0.0, params.h_fine, 6)
    gmsh.model.geo.addPoint(params.a0, notch_y, 0.0, params.h_fine, 7)
    gmsh.model.geo.addPoint(params.a0, notch_y - CH, 0.0, params.h_fine, 8)
    gmsh.model.geo.addPoint(0.0, notch_y - CH, 0.0, params.h_coarse, 9)

    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 10, 2)
    gmsh.model.geo.addLine(10, 3, 10)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 5, 4)
    gmsh.model.geo.addLine(5, 6, 5)
    gmsh.model.geo.addLine(6, 7, 6)
    gmsh.model.geo.addLine(7, 8, 7)
    gmsh.model.geo.addLine(8, 9, 8)
    gmsh.model.geo.addLine(9, 1, 9)

    gmsh.model.geo.addCurveLoop([1, 2, 10, 3, 4, 5, 6, 7, 8, 9], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)
    gmsh.model.geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [1], 1)
    gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [3], 2)
    gmsh.model.setPhysicalName(1, 2, "top")
    gmsh.model.addPhysicalGroup(1, [4, 9], 3)
    gmsh.model.setPhysicalName(1, 3, "left")

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn", params.h_fine)
    gmsh.model.mesh.field.setNumber(1, "VOut", params.h_coarse)
    gmsh.model.mesh.field.setNumber(1, "XMin", max(0.0, params.a0 - 0.01 * params.W))
    gmsh.model.mesh.field.setNumber(1, "XMax", REFINE_XMAX_SENS * params.W)
    gmsh.model.mesh.field.setNumber(1, "YMin", REFINE_YMIN_SENS)
    gmsh.model.mesh.field.setNumber(1, "YMax", REFINE_YMAX_SENS * params.H)
    gmsh.model.mesh.field.setAsBackgroundMesh(1)

    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombineAll", 0)
    gmsh.option.setNumber("Mesh.Smoothing", 2)

    gmsh.model.mesh.generate(2)
    mesh_file = joinpath(OUTPUT_DIR, mesh_msh_name(CASE_SENS))
    gmsh.write(mesh_file)
    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    n_quads = length(gmsh.model.mesh.getElementsByType(3)[1])
    n_trias = length(gmsh.model.mesh.getElementsByType(2)[1])
    gmsh.finalize()

    emit_info(@sprintf("%s mesh generated: nodes=%d trias=%d quads=%d", CASE_SENS, n_nodes, n_trias, n_quads))
    emit_line("MESH GENERATED $(n_trias + n_quads)")
    return mesh_file
end

function plot_mesh(mesh_file::String, out_file::String)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(mesh_file)

    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    node_map = Dict{Int,Tuple{Float64,Float64}}()
    for i in eachindex(node_tags)
        j = 3 * (i - 1)
        node_map[Int(node_tags[i])] = (node_coords[j + 1], node_coords[j + 2])
    end

    quad_nodes = gmsh.model.mesh.getElementsByType(3)[2]
    tri_nodes = gmsh.model.mesh.getElementsByType(2)[2]
    p = plot(aspect_ratio=:equal, size=(700, 700), dpi=200,
             xlabel="x (mm)", ylabel="y (mm)", legend=false, grid=false,
             title="", framestyle=:box, xmirror=false, ymirror=false,
             guidefontsize=15, tickfontsize=8, tick_direction=:in,
             foreground_color_axis=:black, foreground_color_border=:black,
             foreground_color_guide=:black)

    # Separate closed outlines with NaN so each element type needs only one plot series.
    for (nodes, corners, width) in ((quad_nodes, 4, 0.35), (tri_nodes, 3, 0.25))
        isempty(nodes) && continue
        xs = Vector{Float64}(undef, (length(nodes) ÷ corners) * (corners + 2))
        ys = similar(xs)
        i = 1
        for start in 1:corners:length(nodes)
            for k in start:(start + corners - 1)
                xs[i], ys[i] = node_map[Int(nodes[k])]
                i += 1
            end
            xs[i], ys[i] = xs[i - corners], ys[i - corners]
            xs[i + 1], ys[i + 1] = NaN, NaN
            i += 2
        end
        plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=width, label=false)
    end

    savefig(p, out_file)
    gmsh.finalize()
    emit_info("Mesh preview saved: " * abspath(out_file))
end

function plot_scalar_field(params::CaseParams, field; out_file::String, dpi::Int=PNG_DPI, cmap=:jet, vmin=0.0, vmax=1.0, nx::Int=PNG_NX, ny::Int=PNG_NY)
    xs = collect(range(0.0, params.W, length=nx))
    ys = collect(range(0.0, params.H, length=ny))
    z = fill(NaN, ny, nx)
    notch_y = y_notch(params)
    for (j, y) in enumerate(ys)
        for (i, x) in enumerate(xs)
            val = try
                field(Gridap.Geometry.Point(x, y))
            catch
                NaN
            end
            z[j, i] = isfinite(val) ? clamp(val, vmin, vmax) : NaN
        end
    end
    p = heatmap(xs, ys, z;
                aspect_ratio=:equal, size=(820, 700), dpi=dpi,
                xlabel="x (mm)", ylabel="y (mm)", title="",
                color=cgrad(cmap), clims=(vmin, vmax), colorbar=true,
                legend=false, grid=false, framestyle=:box,
                xlims=(0.0, params.W), ylims=(0.0, params.H))
    plot!(p, [0.0, params.a0], [notch_y, notch_y], color=:white, linewidth=1.2, label=false)
    savefig(p, out_file)
end

function plot_displacement_magnitude(params::CaseParams, uh, out_file::String)
    u_mag(x) = norm(uh(x))
    xs = collect(range(0.0, params.W, length=PNG_NX))
    ys = collect(range(0.0, params.H, length=PNG_NY))
    vmax = 0.0
    for y in ys, x in xs
        val = try
            u_mag(Gridap.Geometry.Point(x, y))
        catch
            NaN
        end
        if isfinite(val)
            vmax = max(vmax, val)
        end
    end
    vmax = max(vmax, 1.0e-12)
    plot_scalar_field(params, u_mag;
                      out_file=out_file,
                      cmap=:viridis,
                      vmin=0.0,
                      vmax=vmax)
end

function write_curve_plot(u_history, F_kN_history, selected_case::String; color=:royalblue)
    p_fu = plot(u_history .* 1e3, F_kN_history,
                xlabel="Displacement u (x10^-3 mm)", ylabel="Reaction F (kN)",
                title="",
                linewidth=2, color=color, legend=false,
                size=(800, 500), dpi=150, grid=true, framestyle=:box)
    out_file = joinpath(OUTPUT_DIR, curve_png_name(selected_case))
    savefig(p_fu, out_file)
    return out_file
end

function write_paraview_vtk(trian, filebase; cellfields)
    writevtk(trian, filebase; nsubcells=1, cellfields=cellfields)
end

const PREVIEW_PROCESS = Ref{Union{Nothing,Base.Process}}(nothing)
const PREVIEW_FALLBACK = Ref(false)
struct PreviewCancelled <: Exception end

function stop_preview_process!(proc; force=false)
    if !force && process_running(proc)
        close(proc.in)
        timedwait(() -> process_exited(proc), 1.0; pollint=0.02)
    end
    if process_running(proc)
        kill(proc, Base.SIGKILL)
    end
    wait(proc)
    close(proc)
end

function close_preview_session!(; force=false)
    proc = PREVIEW_PROCESS[]
    PREVIEW_PROCESS[] = nothing
    isnothing(proc) || stop_preview_process!(proc; force=force)
end

function wait_preview(ready)
    status = timedwait(() -> ready() || maybe_stopped(), 120.0; pollint=0.025)
    maybe_stopped() && throw(PreviewCancelled())
    status == :timed_out && error("Timed out waiting for the preview renderer")
end

function run_preview_command(args::Vector{String})
    maybe_stopped() && throw(PreviewCancelled())
    if !PREVIEW_FALLBACK[]
        reply = try
            if isnothing(PREVIEW_PROCESS[])
                PREVIEW_PROCESS[] = open(Cmd([args[1], args[2], "--serve"]), "r+")
            end
            proc = PREVIEW_PROCESS[]
            request = @async begin
                println(proc, JSON.json(args[3:end]))
                flush(proc)
                readline(proc)
            end
            wait_preview(() -> istaskdone(request))
            fetch(request)
        catch err
            close_preview_session!(force=true)
            (err isa PreviewCancelled || err isa InterruptException) && rethrow()
            ""
        end
        reply == "OK" && return
        startswith(reply, "ERROR ") && error("Preview renderer: " * reply[7:end])
        close_preview_session!(force=true)
        PREVIEW_FALLBACK[] = true
        emit_info("Preview worker unavailable. Using the single-frame command.")
    end
    proc = run(Cmd(args); wait=false)
    try
        wait_preview(() -> process_exited(proc))
        success(proc) || error("Preview command failed with exit code $(proc.exitcode)")
    finally
        process_running(proc) && kill(proc, Base.SIGKILL)
        wait(proc)
    end
end

function render_live_previews(
    vtu_path::String;
    damage_output::Union{Nothing,String}=nothing,
    displacement_output::Union{Nothing,String}=nothing,
    von_mises_output::Union{Nothing,String}=nothing,
    python_executable::String,
    params::CaseParams,
)
    isfile(LIVE_PREVIEW_RENDERER) || error("Preview renderer not found: " * LIVE_PREVIEW_RENDERER)
    args = String[
        python_executable,
        LIVE_PREVIEW_RENDERER,
        "--input",
        vtu_path,
        "--young-modulus",
        string(params.E),
        "--poisson-ratio",
        string(params.nu),
    ]
    # Publish all requested files only after the renderer has finished reading the temporary VTU.
    mktempdir(dirname(vtu_path)) do staging
        targets = Pair{String,String}[]
        for (name, path) in (("damage", damage_output), ("displacement", displacement_output),
                             ("von-mises", von_mises_output))
            isnothing(path) && continue
            staged = joinpath(staging, name * ".png")
            push!(targets, staged => path)
            append!(args, ["--$(name)-output", staged])
        end
        run_preview_command(args)
        all(pair -> isfile(first(pair)) && filesize(first(pair)) > 0, targets) ||
            error("The preview renderer did not produce all requested images")
        for (staged, path) in targets
            Base.Filesystem.rename(staged, path)
        end
    end
end

function write_live_previews(
    Ω,
    dh,
    uh,
    H_fe;
    damage_output::Union{Nothing,String}=nothing,
    displacement_output::Union{Nothing,String}=nothing,
    von_mises_output::Union{Nothing,String}=nothing,
    python_executable::String,
    params::CaseParams,
)
    primary_output = something(damage_output, displacement_output, von_mises_output, "")
    primary_output != "" || error("At least one live preview output path must be provided.")
    temp_base = endswith(primary_output, ".png") ? replace(primary_output, r"\.png$" => "_preview_tmp") : primary_output * "_preview_tmp"
    temp_vtu = temp_base * ".vtu"
    try
        write_paraview_vtk(Ω, temp_base, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
        render_live_previews(
            temp_vtu;
            damage_output=damage_output,
            displacement_output=displacement_output,
            von_mises_output=von_mises_output,
            python_executable=python_executable,
            params=params,
        )
    finally
        if isfile(temp_vtu)
            rm(temp_vtu; force=true)
        end
    end
end

function run_mesh_stage(params::CaseParams)
    selected_case = case_name(params)
    validate_params(params)
    prepare_mesh_output_dir(selected_case)

    emit_info("Starting $(selected_case) mesh stage")
    emit_line("MESH GENERATING")
    mesh_file = create_mesh(params)
    if ENABLE_PNG
        emit_line("MESH RENDERING")
        mesh_png = joinpath(OUTPUT_DIR, mesh_png_name(selected_case))
        plot_mesh(mesh_file, mesh_png)
        emit_line("SNAPSHOT " * abspath(mesh_png))
    end

    emit_line("DONE")
end

function run_compute_stage(params::SentParams, mesh_file::String, python_executable::String, split::Symbol=:amor)
    validate_params(params)
    prepare_compute_output_dir(CASE_SENT)
    csv_path = init_live_csv(CASE_SENT)

    λ_val = lambda_mat(params)
    G_val = shear_mat(params)
    C_elastic = elastic_stiffness(λ_val, G_val)

    isfile(mesh_file) || error("mesh_file does not exist: " * mesh_file)

    emit_info("Starting $(CASE_SENT) compute stage")
    emit_info(@sprintf("E=%.3f nu=%.5f Gc=%.5f l0=%.5f", params.E, params.nu, params.Gc, params.l0))

    model = GmshDiscreteModel(mesh_file)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    n_cells = num_cells(Ω)
    emit_info("Grid cells: $(n_cells)")

    order = 1
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    reffe_d = ReferenceFE(lagrangian, Float64, order)

    V_u = displacement_space(model, reffe_u;
        dirichlet_tags=["bottom", "top"],
        dirichlet_masks=[(true, true), (true, true)])
    V_d = TestFESpace(model, reffe_d, conformity=:H1)
    U_d = TrialFESpace(V_d)

    dh = interpolate_everywhere(x -> 0.0, U_d)
    H_vals = zeros(n_cells)
    H_fe = CellField(H_vals, Ω)
    quad_cache = CellQuadrature(Ω, 2)
    cell_pts = get_cell_points(quad_cache)

    u_history = Float64[]
    F_kN_history = Float64[]

    loads = monotone_loads(params.u_end, params.du_fine; coarse_steps=params.N_steps_coarse, coarse_increment=params.du_coarse)
    total_est_steps = length(loads)
    previous_frame = peak_frame = before_peak = nothing
    peak_force = -Inf
    next_vtk_level = 1
    crack_started = false
    F_onset = 0.0
    uh = nothing
    run_t0 = time()

    emit_info("Solver loop entered")

    for (step,u_current) in enumerate(loads)
        if maybe_stopped()
            emit_info("Stopped by user")
            emit_line("DONE")
            return
        end
        u_bc_bottom(x) = VectorValue(0.0, 0.0)
        u_bc_top(x) = VectorValue(0.0, u_current)
        U_u = TrialFESpace(V_u, [u_bc_bottom, u_bc_top])

        solution = elastic_increment(dh, H_vals, U_u, V_u, U_d, V_d, Ω, dΩ, cell_pts,
            C_elastic, u_current, λ_val, G_val, params.Gc, params.l0, params.eta_k, split;
            stopped=maybe_stopped)
        if isnothing(solution)
            emit_info("Stopped by user")
            emit_line("DONE")
            return
        end
        uh, dh, H_fe, F_axis = solution
        if SAVE_VTK
            frame = (;step, uh, dh, H_fe)
            if F_axis > peak_force
                peak_force = F_axis
                before_peak, peak_frame = previous_frame, frame
            end
            previous_frame = frame
        end
        F_kN = F_axis * 1e-3
        d_max = maximum(get_free_dof_values(dh))
        time_s = time() - run_t0

        push!(u_history, u_current)
        push!(F_kN_history, F_kN)
        append_csv_row(csv_path, step, time_s, u_current, F_axis, F_kN)

        emit_line(@sprintf("STEP %d U %.12e F %.12e DMAX %.12e", step, u_current, F_axis, d_max))
        emit_line(@sprintf("PROGRESS %.2f", min(100.0, 100 * step / total_est_steps)))

        if SAVE_VTK && !crack_started && d_max >= VTK_ONSET_LEVEL
            crack_started = true
            F_onset = max(F_axis, F_STOP_TOL)
            fname = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENT, @sprintf("onset_step%04d", step)))
            write_paraview_vtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
            emit_line("VTK " * abspath(fname * ".vtu"))
        end

        while SAVE_VTK && crack_started && next_vtk_level <= length(VTK_FORCE_DROP_LEVELS) &&
              F_axis <= VTK_FORCE_DROP_LEVELS[next_vtk_level] * F_onset
            target_ratio = VTK_FORCE_DROP_LEVELS[next_vtk_level]
            fname = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENT, @sprintf("drop%02d_step%04d", round(Int, 100 * target_ratio), step)))
            write_paraview_vtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
            emit_line("VTK " * abspath(fname * ".vtu"))
            next_vtk_level += 1
        end

        if ENABLE_PNG && (step == 1 || step % params.snapshot_every == 0 || u_current >= params.u_end)
            png_path = joinpath(OUTPUT_DIR, snapshot_name(CASE_SENT, step))
            displacement_png_path = joinpath(OUTPUT_DIR, displacement_snapshot_name(CASE_SENT, step))
            von_mises_png_path = joinpath(OUTPUT_DIR, von_mises_snapshot_name(CASE_SENT, step))
            write_live_previews(
                Ω,
                dh,
                uh,
                H_fe;
                damage_output=png_path,
                displacement_output=displacement_png_path,
                von_mises_output=von_mises_png_path,
                python_executable=python_executable,
                params=params,
            )
            emit_line("SNAPSHOT " * abspath(png_path))
            emit_line("DISPLACEMENT " * abspath(displacement_png_path))
            emit_line("VON_MISES " * abspath(von_mises_png_path))
            write_curve_plot(u_history, F_kN_history, CASE_SENT; color=:royalblue)
        end

        if step > 1 && F_axis <= F_STOP_TOL
            emit_info(@sprintf("Reaction force reached stop tolerance at step %d", step))
            break
        end
    end

    if SAVE_VTK && uh !== nothing
        for (tag, frame) in (("prepeak",before_peak),("peak",peak_frame))
            isnothing(frame) && continue
            name = vtk_filename(case_name(params), @sprintf("%s_step%06d",tag,frame.step))
            write_paraview_vtk(Ω,joinpath(OUTPUT_DIR,name);
                cellfields=elastic_fields(frame.dh, frame.uh, frame.H_fe, G_val))
        end
        final_vtu = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENT, "final"))
        write_paraview_vtk(Ω, final_vtu, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
        emit_line("VTK " * abspath(final_vtu * ".vtu"))
    end

    final_png = joinpath(OUTPUT_DIR, damage_final_name(CASE_SENT))
    displacement_png = joinpath(OUTPUT_DIR, displacement_final_name(CASE_SENT))
    von_mises_png = joinpath(OUTPUT_DIR, von_mises_final_name(CASE_SENT))
    write_live_previews(
        Ω,
        dh,
        uh,
        H_fe;
        damage_output=final_png,
        displacement_output=displacement_png,
        von_mises_output=von_mises_png,
        python_executable=python_executable,
        params=params,
    )
    emit_line("SNAPSHOT " * abspath(final_png))
    emit_line("DISPLACEMENT " * abspath(displacement_png))
    emit_line("VON_MISES " * abspath(von_mises_png))

    write_curve_plot(u_history, F_kN_history, CASE_SENT; color=:royalblue)
    emit_info("F-u CSV saved to " * abspath(csv_path))
    emit_line("DONE")
end

function run_compute_stage(params::SensParams, mesh_file::String, python_executable::String, split::Symbol=:amor)
    validate_params(params)
    prepare_compute_output_dir(CASE_SENS)
    csv_path = init_live_csv(CASE_SENS)

    λ_val = lambda_mat(params)
    G_val = shear_mat(params)
    C_elastic = elastic_stiffness(λ_val, G_val)

    isfile(mesh_file) || error("mesh_file does not exist: " * mesh_file)

    emit_info("Starting $(CASE_SENS) compute stage")
    emit_info(@sprintf("E=%.3f nu=%.5f Gc=%.5f l0=%.5f", params.E, params.nu, params.Gc, params.l0))

    model = GmshDiscreteModel(mesh_file)
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    n_cells = num_cells(Ω)
    emit_info("Grid cells: $(n_cells)")

    order = 1
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    reffe_d = ReferenceFE(lagrangian, Float64, order)

    V_u = displacement_space(model, reffe_u;
        dirichlet_tags=["bottom", "top", "left"],
        dirichlet_masks=[(true, true), (true, true), (false, true)])
    V_d = TestFESpace(model, reffe_d, conformity=:H1)
    U_d = TrialFESpace(V_d)

    dh = interpolate_everywhere(x -> 0.0, U_d)
    H_vals = zeros(n_cells)
    H_fe = CellField(H_vals, Ω)
    quad_cache = CellQuadrature(Ω, 2)
    cell_pts = get_cell_points(quad_cache)

    u_history = Float64[]
    F_kN_history = Float64[]

    loads = monotone_loads(params.u_end, params.du_shear)
    total_est_steps = length(loads)
    previous_frame = peak_frame = before_peak = nothing
    peak_force = -Inf
    next_vtk_level = 1
    crack_started = false
    F_onset = 0.0
    uh = nothing
    run_t0 = time()

    emit_info("Solver loop entered")

    for (step,u_current) in enumerate(loads)
        if maybe_stopped()
            emit_info("Stopped by user")
            emit_line("DONE")
            return
        end
        u_bc_bottom(x) = VectorValue(0.0, 0.0)
        u_bc_top(x) = VectorValue(u_current, 0.0)
        u_bc_left(x) = VectorValue(0.0, 0.0)
        U_u = TrialFESpace(V_u, [u_bc_bottom, u_bc_top, u_bc_left])

        solution = elastic_increment(dh, H_vals, U_u, V_u, U_d, V_d, Ω, dΩ, cell_pts,
            C_elastic, u_current, λ_val, G_val, params.Gc, params.l0, params.eta_k, split;
            stopped=maybe_stopped)
        if isnothing(solution)
            emit_info("Stopped by user")
            emit_line("DONE")
            return
        end
        uh, dh, H_fe, F_axis = solution
        if SAVE_VTK
            frame = (;step, uh, dh, H_fe)
            if F_axis > peak_force
                peak_force = F_axis
                before_peak, peak_frame = previous_frame, frame
            end
            previous_frame = frame
        end
        F_kN = F_axis * 1e-3
        d_max = maximum(get_free_dof_values(dh))
        time_s = time() - run_t0

        push!(u_history, u_current)
        push!(F_kN_history, F_kN)
        append_csv_row(csv_path, step, time_s, u_current, F_axis, F_kN)

        emit_line(@sprintf("STEP %d U %.12e F %.12e DMAX %.12e", step, u_current, F_axis, d_max))
        emit_line(@sprintf("PROGRESS %.2f", min(100.0, 100 * step / total_est_steps)))

        if SAVE_VTK && !crack_started && d_max >= VTK_ONSET_LEVEL
            crack_started = true
            F_onset = max(F_axis, F_STOP_TOL)
            fname = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENS, @sprintf("onset_step%04d", step)))
            write_paraview_vtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
            emit_line("VTK " * abspath(fname * ".vtu"))
        end

        while SAVE_VTK && crack_started && next_vtk_level <= length(VTK_FORCE_DROP_LEVELS) &&
              F_axis <= VTK_FORCE_DROP_LEVELS[next_vtk_level] * F_onset
            target_ratio = VTK_FORCE_DROP_LEVELS[next_vtk_level]
            fname = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENS, @sprintf("drop%02d_step%04d", round(Int, 100 * target_ratio), step)))
            write_paraview_vtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
            emit_line("VTK " * abspath(fname * ".vtu"))
            next_vtk_level += 1
        end

        if ENABLE_PNG && (step == 1 || step % params.snapshot_every == 0 || u_current >= params.u_end)
            png_path = joinpath(OUTPUT_DIR, snapshot_name(CASE_SENS, step))
            displacement_png_path = joinpath(OUTPUT_DIR, displacement_snapshot_name(CASE_SENS, step))
            von_mises_png_path = joinpath(OUTPUT_DIR, von_mises_snapshot_name(CASE_SENS, step))
            write_live_previews(
                Ω,
                dh,
                uh,
                H_fe;
                damage_output=png_path,
                displacement_output=displacement_png_path,
                von_mises_output=von_mises_png_path,
                python_executable=python_executable,
                params=params,
            )
            emit_line("SNAPSHOT " * abspath(png_path))
            emit_line("DISPLACEMENT " * abspath(displacement_png_path))
            emit_line("VON_MISES " * abspath(von_mises_png_path))
            write_curve_plot(u_history, F_kN_history, CASE_SENS; color=:firebrick)
        end

        if step > 1 && F_axis <= F_STOP_TOL
            emit_info(@sprintf("Reaction force reached stop tolerance at step %d", step))
            break
        end
    end

    if SAVE_VTK && uh !== nothing
        for (tag, frame) in (("prepeak",before_peak),("peak",peak_frame))
            isnothing(frame) && continue
            name = vtk_filename(case_name(params), @sprintf("%s_step%06d",tag,frame.step))
            write_paraview_vtk(Ω,joinpath(OUTPUT_DIR,name);
                cellfields=elastic_fields(frame.dh, frame.uh, frame.H_fe, G_val))
        end
        final_vtu = joinpath(OUTPUT_DIR, vtk_filename(CASE_SENS, "final"))
        write_paraview_vtk(Ω, final_vtu, cellfields=elastic_fields(dh, uh, H_fe, shear_mat(params)))
        emit_line("VTK " * abspath(final_vtu * ".vtu"))
    end

    final_png = joinpath(OUTPUT_DIR, damage_final_name(CASE_SENS))
    displacement_png = joinpath(OUTPUT_DIR, displacement_final_name(CASE_SENS))
    von_mises_png = joinpath(OUTPUT_DIR, von_mises_final_name(CASE_SENS))
    write_live_previews(
        Ω,
        dh,
        uh,
        H_fe;
        damage_output=final_png,
        displacement_output=displacement_png,
        von_mises_output=von_mises_png,
        python_executable=python_executable,
        params=params,
    )
    emit_line("SNAPSHOT " * abspath(final_png))
    emit_line("DISPLACEMENT " * abspath(displacement_png))
    emit_line("VON_MISES " * abspath(von_mises_png))

    write_curve_plot(u_history, F_kN_history, CASE_SENS; color=:firebrick)
    emit_info("F-u CSV saved to " * abspath(csv_path))
    emit_line("DONE")
end

function main()
    length(ARGS) == 1 || error("Usage: julia --project=. gui/gui_solver.jl RUN_CONFIG.json")
    params_path = abspath(ARGS[1])
    configure_runtime_parallelism()
    config = parse_params(params_path)
    global OUTPUT_DIR = abspath(config.output_dir)
    mkpath(OUTPUT_DIR)
    if config.run_mode == "mesh"
        run_mesh_stage(config.params)
    elseif config.run_mode == "compute"
        PREVIEW_FALLBACK[] = false
        try
            run_compute_stage(config.params, config.mesh_file, config.python_executable, config.split)
        catch err
            err isa PreviewCancelled || rethrow()
            emit_info("Stopped by user")
            emit_line("DONE")
        finally
            close_preview_session!()
        end
    else
        error("Unsupported run_mode: " * config.run_mode)
    end
end

try
    main()
catch err
    emit_error(sprint(showerror, err))
    for line in split(sprint(Base.show_backtrace, catch_backtrace()), '\n')
        isempty(line) || emit_info(line)
    end
    exit(1)
end
