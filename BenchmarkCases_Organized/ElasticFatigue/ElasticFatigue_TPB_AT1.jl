#!/usr/bin/env julia
# Three-point bending with the Mandal AT1 model, Zhang et al. (2026), §4.3.1.
# Adapted from kf05_Fatigue_AT1_LengthScaleInsens_ThreePointBending(g(s)2)-ls0.06.ipynb.
# Lengths in mm, stresses in GPa and Gc in kN/mm.

using GridapGmsh
using Gridap
using Gridap.Geometry
using Gridap.TensorValues
using Gridap.Arrays
using Gridap.ReferenceFEs
using Statistics
using Plots
using LinearAlgebra
using DelimitedFiles
using Printf
using Gmsh: gmsh

ENV["GKSwstype"] = "100"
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

const GUI_RUNTIME = load_runtime_override(ARGS, "tpb_fatigue")
const GUI_PARAMS = runtime_params(GUI_RUNTIME)
const GUI_RUN_MODE = get_string(GUI_RUNTIME, "run_mode", "compute")

# Beam and loading patch dimensions in mm.
const L = 8.0
const LL = 0.475 * L
const LR = 0.525 * L
const H = 2.0
const CH = 0.4
const CW = 0.2

const hfc = get_float(GUI_PARAMS, "hfc", 0.03 / 100)
const hf = get_float(GUI_PARAMS, "hf", 0.03 / 5)
const h = get_float(GUI_PARAMS, "h", 50 * hf)
hfc <= hf <= h || error("Expected hfc ≤ hf ≤ h")

# Elastic constants and AT1 fracture parameters in the kN–mm system.
const E_mat = get_float(GUI_PARAMS, "E_mat", 20.8)
const ν_mat = get_float(GUI_PARAMS, "nu_mat", 0.3)
const Gc = get_float(GUI_PARAMS, "Gc", 5e-4)
const ls = get_float(GUI_PARAMS, "ls", 0.06)

# Mandal strength calibration and fatigue threshold. The initial history is zero.
const σc = 0.2
const m = 3 * E_mat * Gc / (4 * ls * σc^2)
const ψ_Crit = σc^2 / (2 * E_mat)
const kf = 0.5
const αT = ψ_Crit / kf

const T_TOTAL = 1.0
const N_CYCLES = get_int(GUI_PARAMS, "N_CYCLES", 400)
const N_STEPS_PER_CYCLE = get_int(GUI_PARAMS, "N_STEPS_PER_CYCLE", 10)
const DAMAGE_TOL = 0.05
const U_MAX = get_float(GUI_PARAMS, "U_MAX", 0.025 / 2)
const R_CASES = [0.0]
const OUTPUT_ROOT = runtime_output_dir(GUI_RUNTIME, "results_ElasticFatigue_TPB_AT1")
const SAVE_CYCLE_INTERVAL = get_int(GUI_PARAMS, "SAVE_CYCLE_INTERVAL", 40)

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

# For prescribed displacements proportional to one scalar load and no
# tractions, u / load is a valid virtual displacement of unit amplitude.
function conjugate_force(uh, stress, load, dΩ)
    load > 0 || throw(ArgumentError("Expected a positive displacement"))
    force = sum(∫(stress ⊙ symmetric_gradient(uh)) * dΩ) / load
    isfinite(force) || error("Non-finite reaction")
    return force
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

function create_mesh(mesh_file::String)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("BeamWithNotchSymThreePtBending")

    gmsh.model.geo.addPoint((L/2)+(CW/2), 0.0, 0.0, hf, 1)
    gmsh.model.geo.addPoint(L, 0.0, 0.0, h, 2)
    gmsh.model.geo.addPoint(L, H, 0.0, h, 3)
    gmsh.model.geo.addPoint(LR, H, 0.0, hf, 4)
    gmsh.model.geo.addPoint(LL, H, 0.0, hf, 5)
    gmsh.model.geo.addPoint(0.0, H, 0.0, h, 6)
    gmsh.model.geo.addPoint(0.0, 0.0, 0.0, h, 7)
    gmsh.model.geo.addPoint((L/2)-(CW/2), 0.0, 0.0, hf, 8)
    gmsh.model.geo.addPoint((L/2), CH, 0.0, hfc, 9)

    gmsh.model.geo.addLine(1, 2, 1)
    gmsh.model.geo.addLine(2, 3, 2)
    gmsh.model.geo.addLine(3, 4, 3)
    gmsh.model.geo.addLine(4, 5, 4)
    gmsh.model.geo.addLine(5, 6, 5)
    gmsh.model.geo.addLine(6, 7, 6)
    gmsh.model.geo.addLine(7, 8, 7)
    gmsh.model.geo.addLine(8, 9, 8)
    gmsh.model.geo.addLine(9, 1, 9)

    gmsh.model.geo.addCurveLoop([1,2,3,4,5,6,7,8,9], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)
    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [1], 1)
    gmsh.model.addPhysicalGroup(1, [4], 1)
    gmsh.model.addPhysicalGroup(0, [7], 2)
    gmsh.model.addPhysicalGroup(0, [2], 3)
    gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.setPhysicalName(1, 1, "LoadLine")
    gmsh.model.setPhysicalName(0, 2, "LeftSupport")
    gmsh.model.setPhysicalName(0, 3, "RightSupport")

    gmsh.model.mesh.field.add("Box", 10)
    gmsh.model.mesh.field.setNumber(10, "VIn", hf)
    gmsh.model.mesh.field.setNumber(10, "VOut", h)
    gmsh.model.mesh.field.setNumber(10, "XMin", (L/2) - CW)
    gmsh.model.mesh.field.setNumber(10, "XMax", (L/2) + CW)
    gmsh.model.mesh.field.setNumber(10, "YMin", 0.0)
    gmsh.model.mesh.field.setNumber(10, "YMax", H)
    gmsh.model.mesh.field.setAsBackgroundMesh(10)

    gmsh.model.mesh.generate(2)
    gmsh.write(mesh_file)

    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    n_tris = length(gmsh.model.mesh.getElementsByType(2)[1])
    println("  nodes = $(n_nodes)")
    println("  triangles = $(n_tris)")
    println("  hf = $(round(hf, digits=5)) mm, h_tip = $(round(hfc, digits=5)) mm, h_coarse = $(round(h, digits=5)) mm")
    gmsh.finalize()
    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATED", n_tris)
end

function plot_mesh(mesh_file::String, output_dir::String)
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
    p = plot(aspect_ratio=:equal, size=(900,300), dpi=200, xlabel="x (mm)", ylabel="y (mm)",
             legend=false, grid=false, title="TPB mesh", framestyle=:box,
             xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
             tick_direction=:in, foreground_color_axis=:black,
             foreground_color_border=:black, foreground_color_guide=:black)
    triangles = ((node_map[Int(tri_nodes[k])] for k in i:(i + 2)) for i in 1:3:length(tri_nodes))
    xs, ys = mesh_outline_xy(triangles)
    plot!(p, xs, ys; seriestype=:path, linecolor=:gray55, linewidth=0.12, label=false)
    savefig(p, joinpath(output_dir, "mesh.png"))
    gmsh.finalize()
end

function save_damage_plot(Ω, sh, output_file::String; title_str::String)
    cell_coords = get_cell_coordinates(Ω)
    qc = CellQuadrature(Ω, 2)
    vals = evaluate(sh, get_cell_points(qc))
    cell_vals = [1.0 - mean(vals[i]) for i in eachindex(vals)]
    grad = cgrad(:jet)
    p = plot(aspect_ratio=:equal, size=(900,300), dpi=200, xlabel="x (mm)", ylabel="y (mm)",
             legend=false, grid=false, title=title_str, framestyle=:box)
    for i in eachindex(cell_coords)
        xs = [v[1] for v in cell_coords[i]]
        ys = [v[2] for v in cell_coords[i]]
        ξ = clamp(cell_vals[i], 0.0, 1.0)
        plot!(p, Shape(xs, ys), fillcolor=grad[ξ], linecolor=:transparent, linewidth=0.0)
    end
    heatmap!(p, [NaN NaN; NaN NaN], c=:jet, clims=(0,1), colorbar_title="d")
    savefig(p, output_file)
end

function run_case(model, case_label::String, R_ratio::Float64, output_dir::String, at_model::Symbol)
    println("\n" * "-"^78)
    println("Running case: $(case_label)")
    println("-"^78)

    at_model == :AT1 || error("TPB uses AT1 with the Mandal degradation")
    N_CYCLES > 0 && SAVE_CYCLE_INTERVAL > 0 || error("Cycle counts must be positive")
    order = 1
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    V_s = TestFESpace(model, ReferenceFE(lagrangian, Float64, order); conformity=:H1)
    U_s = TrialFESpace(V_s)
    # The left support slides in x. The right support fixes both components.
    V_u = TestFESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, order);
        conformity=:H1, dirichlet_tags=["LeftSupport","RightSupport","LoadLine"],
        dirichlet_masks=[(false,true), (true,true), (false,true)])
    function displacement(s,load)
        fixed(x) = VectorValue(0.0,0.0)
        down(x) = VectorValue(0.0,-load)
        U_u = TrialFESpace(V_u,[fixed,fixed,down])
        elastic_fatigue_displacement(s,U_u,V_u,dΩ)
    end

    graph = crack_graph(Ω,V_s)
    root = notch_node(graph,L/2,CH)
    sh = interpolate_everywhere(x->1.0,U_s)
    Hplus = CellState(0.0,dΩ)
    history = fatigue_state(dΩ)
    levels = cycle_levels(U_MAX,R_ratio,N_STEPS_PER_CYCLE)
    cycles, advance, loads, displacements = [0.0], [0.0], [0.0], [0.0]
    probe = VectorValue(L/2,2CH)
    tip = (L/2,CH)
    open(joinpath(output_dir,"history.csv"),"w") do io
        println(io,"step,time,cycle,u_app,load,x_tip,y_tip,delta_a,alpha_bar,f_degrad,frac_energy")
        println(io,join((0,0,0,0,0,L/2,CH,0,0,1,0),','))
        for cycle in 1:N_CYCLES
            if R_ratio > 0
                preload = displacement(sh,last(levels))
                observe_elastic!(Hplus,history,sh,preload;preload=true)
            end
            for (i,v) in enumerate(levels)
                step = (cycle-1)*N_STEPS_PER_CYCLE + i
                count = step/N_STEPS_PER_CYCLE
                uh = displacement(sh,v)
                observe_elastic!(Hplus,history,sh,uh)
                if i == N_STEPS_PER_CYCLE
                    commit_cycle!(history,1,αT)
                    Hfield = project_field(Hplus,model,dΩ,order)
                    factor = project_field(history.factor,model,dΩ,order)
                    sh = solve_at1(sh,Hfield,factor,V_s,U_s,dΩ)
                    uh = displacement(sh,v)
                    damage = 1 .- get_free_dof_values(sh)
                    # Crack extension is measured vertically from the notch tip.
                    tip,_ = connected_front(graph,damage,root,1-DAMAGE_TOL;axis=2)
                end
                stress = (phase_degradation ∘ sh) * (C_mat ⊙ symmetric_gradient(uh))
                load = v == 0 ? 0.0 : conjugate_force(uh,stress,v,dΩ)
                # Cell averages preserve bounds at VTU vertices and avoid a global solve per substep.
                accumulated = evaluate(history.accumulated,history.points)
                increment = evaluate(history.increment,history.points)
                total = CellField([mean(a)+mean(b) for (a,b) in zip(accumulated,increment)],Ω)
                αprobe = max(0.0, evaluate(total,probe))
                fprobe = fatigue_factor(αprobe,αT)
                # The historical frac_energy column records the AT1 crack surface per unit thickness (mm).
                surface = sum(∫((3/8)*((1-sh)/ls + ls*(∇(sh) ⋅ ∇(sh)))) * dΩ)
                push!(cycles,count)
                push!(advance,tip[2]-CH)
                push!(loads,load)
                push!(displacements,v)
                println(io,join((step,T_TOTAL*count/N_CYCLES,count,v,load,tip[1],tip[2],
                                 tip[2]-CH,αprobe,fprobe,surface),','))
                if i == N_STEPS_PER_CYCLE
                    if cycle % SAVE_CYCLE_INTERVAL == 0 || cycle in (1,120,280,400,N_CYCLES)
                        f_out = CellField([mean(v) for v in evaluate(history.factor,history.points)],Ω)
                        writevtk(Ω,joinpath(output_dir,@sprintf("cycle_%04d",cycle)),
                            cellfields=["u"=>uh,"uh"=>uh,"s"=>sh,"d"=>1.0-sh,
                                        "epsi"=>symmetric_gradient(uh), "sigmaeq"=>sigmaeq ∘ symmetric_gradient(uh),
                                        "falpha"=>f_out,"Fdeg"=>f_out,"alpha_bar"=>total,"alphabar"=>total])
                    end
                    @printf("  cycle %4d | Δa = %.4f mm | Fmax = %.5f kN | f(P)=%.4f\n",
                            cycle,last(advance),maximum(loads[end-N_STEPS_PER_CYCLE+1:end]),fprobe)
                end
            end
        end
    end
    save_damage_plot(Ω,sh,joinpath(output_dir,"damage_final.png");
                     title_str="Length-scale insensitive TPB fatigue, $(case_label)")
    return cycles, advance, loads, displacements
end

function prepare_mesh_assets()
    mkpath(OUTPUT_ROOT)
    mesh_file = joinpath(OUTPUT_ROOT, "BeamWithNotchSymThreePtBending.msh")
    GUI_RUN_MODE == "mesh" && mesh_progress("GENERATING")
    create_mesh(mesh_file)
    GUI_RUN_MODE == "mesh" && mesh_progress("RENDERING")
    plot_mesh(mesh_file, OUTPUT_ROOT)
    return mesh_file
end

function main()
    println("="^78)
    println("Length-scale insensitive TPB fatigue | AT1 baseline")
    println("="^78)
    @printf("  E = %.3f, nu = %.3f, Gc = %.6f, ls = %.4f\n", E_mat, ν_mat, Gc, ls)
    @printf("  alphaT = %.8f, U_MAX = %.5f, cycles = %d, steps/cycle = %d\n", αT, U_MAX, N_CYCLES, N_STEPS_PER_CYCLE)

    mesh_file = prepare_mesh_assets()
    if GUI_RUN_MODE == "mesh"
        println("Mesh stage completed.")
        flush(stdout)
        return
    end
    model = GmshDiscreteModel(mesh_file)

    p_crack = plot(xlabel="N", ylabel="Δa (mm)", title="TPB fatigue crack growth (AT1)", grid=true, size=(850,600), dpi=220)
    p_load = plot(xlabel="u (mm)", ylabel="Load (kN)", title="TPB load-displacement (AT1)", grid=true, size=(850,600), dpi=220)

    R_ratio = R_CASES[1]
    for at_model in [:AT1]
        case_label = @sprintf("%s, R=%.1f", at_model, R_ratio)
        case_dir = joinpath(OUTPUT_ROOT, string(at_model))
        mkpath(case_dir)
        cycles, delta_a, Load, Disp = run_case(model, case_label, R_ratio, case_dir, at_model)
        plot!(p_crack, cycles, delta_a, linewidth=2, label=string(at_model))
        plot!(p_load, Disp, Load, linewidth=2, label=string(at_model))
    end

    savefig(p_crack, joinpath(OUTPUT_ROOT, "a_N_curve.png"))
    savefig(p_load, joinpath(OUTPUT_ROOT, "F_u_curve.png"))
end

main()
