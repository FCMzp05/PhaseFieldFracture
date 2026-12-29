# SENT tension, Zhang et al. (2026), Table 4. Geometry after Miehe, Hofacker
# and Welschinger (2010), §5.1. Lengths in mm, stress in MPa and Gc in N/mm.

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
using Printf
ENV["GKSwstype"] = "100"
using Plots
gr(show=false)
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

# Geometry in mm. The notch width is set by the local mesh spacing.
const W = 1.0
const H = 1.0
const a0 = 0.5
const y_notch = 0.5
const CH_PRECRACK_FACTOR = 0.5

# Isotropic plane-strain elasticity in MPa.
const E_mat = 210_000.0
const ν_mat = 0.3
const G_mat = E_mat / (2*(1+ν_mat))
const λ_mat = E_mat*ν_mat / ((1+ν_mat)*(1-2ν_mat))

# AT2 fracture toughness (N/mm) and length scale (mm).
const Gc   = 2.7
const l0   = 0.015

const h_fine   = 0.005
const h_coarse = 0.05
const REFINE_XMIN_SENT = 0.45
const REFINE_XMAX_SENT = 1.00
const REFINE_YMIN_SENT = 0.35
const REFINE_YMAX_SENT = 0.65

const N_STEPS_COARSE = 500
const Δu_coarse      = 8.0e-6
const Δu_fine        = 8.0e-6
const u_end          = 8.0e-3
const F_STOP_TOL     = 1.0e-3

const OUTPUT_DIR    = "results_ElasticFracture_SENT_Tension"
const SAVE_VTK      = true
const ENABLE_PNG    = true
const PNG_DPI       = 150
const PNG_NX        = 520
const PNG_NY        = 520
const VTK_ONSET_LEVEL = 0.999
const VTK_FORCE_DROP_LEVELS = (0.75, 0.50, 0.25)
const CASES_TO_RUN = [
    (tag="amor_eta1em10", split=:amor, eta_k=1e-10, label="Amor, η=1e-10"),
    (tag="spectral_eta1em10", split=:spectral, eta_k=1e-10, label="Spectral, η=1e-10"),
]

function elastic_stiffness()
    C1111 = λ_mat + 2G_mat
    C1122 = λ_mat
    C1212 = G_mat
    return SymFourthOrderTensorValue(
        C1111, 0.0,   C1122,
        0.0,   C1212, 0.0,
        C1122, 0.0,   C1111
    )
end
const C_elastic = elastic_stiffness()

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

function create_mesh()
    mkpath(OUTPUT_DIR)
    println("\nGenerating the SENT mesh (a₀ = $(a0) mm)...")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("SENT_tension")

    CH = CH_PRECRACK_FACTOR * h_fine
    gmsh.model.geo.addPoint(0.0,         0.0,           0.0, h_coarse, 1)
    gmsh.model.geo.addPoint(W,           0.0,           0.0, h_coarse, 2)
    gmsh.model.geo.addPoint(W,           y_notch,       0.0, h_coarse, 10)
    gmsh.model.geo.addPoint(W,           H,             0.0, h_coarse, 3)
    gmsh.model.geo.addPoint(0.0,         H,             0.0, h_coarse, 4)
    gmsh.model.geo.addPoint(0.0,         y_notch+CH,    0.0, h_coarse, 5)
    gmsh.model.geo.addPoint(a0,          y_notch+CH,    0.0, h_fine,   6)
    gmsh.model.geo.addPoint(a0,          y_notch,       0.0, h_fine,   7)
    gmsh.model.geo.addPoint(a0,          y_notch-CH,    0.0, h_fine,   8)
    gmsh.model.geo.addPoint(0.0,         y_notch-CH,    0.0, h_coarse, 9)

    gmsh.model.geo.addLine(1, 2,  1)
    gmsh.model.geo.addLine(2, 10, 2)
    gmsh.model.geo.addLine(10, 3, 10)
    gmsh.model.geo.addLine(3, 4,  3)
    gmsh.model.geo.addLine(4, 5,  4)
    gmsh.model.geo.addLine(5, 6,  5)
    gmsh.model.geo.addLine(6, 7,  6)
    gmsh.model.geo.addLine(7, 8,  7)
    gmsh.model.geo.addLine(8, 9,  8)
    gmsh.model.geo.addLine(9, 1,  9)

    gmsh.model.geo.addCurveLoop([1, 2, 10, 3, 4, 5, 6, 7, 8, 9], 1)
    gmsh.model.geo.addPlaneSurface([1], 1)
    gmsh.model.geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [1],  1);  gmsh.model.setPhysicalName(2, 1, "Domain")
    gmsh.model.addPhysicalGroup(1, [1],  1);  gmsh.model.setPhysicalName(1, 1, "bottom")
    gmsh.model.addPhysicalGroup(1, [3],  2);  gmsh.model.setPhysicalName(1, 2, "top")

    gmsh.model.mesh.field.add("Box", 1)
    gmsh.model.mesh.field.setNumber(1, "VIn",  h_fine)
    gmsh.model.mesh.field.setNumber(1, "VOut", h_coarse)
    gmsh.model.mesh.field.setNumber(1, "XMin", REFINE_XMIN_SENT)
    gmsh.model.mesh.field.setNumber(1, "XMax", REFINE_XMAX_SENT)
    gmsh.model.mesh.field.setNumber(1, "YMin", REFINE_YMIN_SENT)
    gmsh.model.mesh.field.setNumber(1, "YMax", REFINE_YMAX_SENT)
    gmsh.model.mesh.field.setAsBackgroundMesh(1)

    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombineAll", 0)
    gmsh.option.setNumber("Mesh.Smoothing", 2)

    gmsh.model.mesh.generate(2)
    mesh_file = joinpath(OUTPUT_DIR, "mesh_SENT.msh")
    gmsh.write(mesh_file)

    n_nodes = length(gmsh.model.mesh.getNodes()[1])
    n_quads = length(gmsh.model.mesh.getElementsByType(3)[1])
    n_trias = length(gmsh.model.mesh.getElementsByType(2)[1])
    println("  Mesh nodes:   $(n_nodes)")
    println("  Triangles: $(n_trias)")
    println("  Quadrilaterals: $(n_quads)")
    println("  Refined region: x ∈ [$(REFINE_XMIN_SENT), $(REFINE_XMAX_SENT)], y ∈ [$(REFINE_YMIN_SENT), $(REFINE_YMAX_SENT)]")

    gmsh.finalize()
    return mesh_file
end

function plot_mesh(mesh_file::String)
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
    tri_nodes  = gmsh.model.mesh.getElementsByType(2)[2]
    n_quads = length(quad_nodes) ÷ 4
    n_trias = length(tri_nodes) ÷ 3
    n_cells = n_quads + n_trias

    p = plot(aspect_ratio=:equal, size=(700, 700), dpi=200,
             xlabel="x (mm)", ylabel="y (mm)", legend=false, grid=false,
             title="SENT Mesh  ($(n_cells) elements)", framestyle=:box,
             xmirror=false, ymirror=false, guidefontsize=15, tickfontsize=8,
             tick_direction=:in, foreground_color_axis=:black,
             foreground_color_border=:black, foreground_color_guide=:black)

    for i in 1:n_quads
        ids = quad_nodes[4*(i-1)+1:4*i]
        pts = [node_map[Int(id)] for id in ids]
        xs = [pt[1] for pt in pts]
        ys = [pt[2] for pt in pts]
        plot!(p, Shape(xs, ys), fillcolor=:white, linecolor=:gray55, linewidth=0.35)
    end

    for i in 1:n_trias
        ids = tri_nodes[3*(i-1)+1:3*i]
        pts = [node_map[Int(id)] for id in ids]
        xs = [pt[1] for pt in pts]
        ys = [pt[2] for pt in pts]
        plot!(p, Shape(xs, ys), fillcolor=:white, linecolor=:gray55, linewidth=0.25)
    end

    savefig(p, joinpath(OUTPUT_DIR, "mesh_SENT.png"))
    gmsh.finalize()
    println("  Mesh plot: mesh_SENT.png")
end

function save_damage_plot(cell_coords, d_vals::Vector{Float64};
                          title_str::String, out_file::String,
                          dpi::Int=PNG_DPI, cmap=:jet, vmin=0.0, vmax=1.0)
    grad = cgrad(cmap)
    p = plot(aspect_ratio=:equal, size=(820,700), dpi=dpi,
             xlabel="x (mm)", ylabel="y (mm)", title=title_str,
             legend=false, grid=false, framestyle=:box,
             xlims=(0.0, W), ylims=(0.0, H))
    for i in eachindex(cell_coords)
        xs = [v[1] for v in cell_coords[i]]
        ys = [v[2] for v in cell_coords[i]]
        ξ = clamp((clamp(d_vals[i], vmin, vmax) - vmin) / max(vmax - vmin, 1e-12), 0.0, 1.0)
        plot!(p, Shape(xs, ys), fillcolor=grad[ξ],
              linecolor=:transparent, linewidth=0.0, label="")
    end
    plot!(p, [0.0, a0], [y_notch, y_notch], color=:white, linewidth=1.2, label=false)
    savefig(p, out_file)
end

case_curve_csv(tag::String) = joinpath(OUTPUT_DIR, "F_u_curve_$(tag).csv")
case_curve_png(tag::String) = joinpath(OUTPUT_DIR, "F_u_curve_SENT_$(tag).png")
case_damage_png(tag::String) = joinpath(OUTPUT_DIR, "d_final_SENT_$(tag).png")
function load_curve_csv(tag::String)
    csv_file = case_curve_csv(tag)
    if isfile(csv_file)
        data = readdlm(csv_file, ',', skipstart=1)
    else
        return nothing
    end
    ndims(data) == 1 && (data = reshape(data, 1, :))
    return (
        step = Int.(data[:,1]),
        time_s = Float64.(data[:,2]),
        u_mm = Float64.(data[:,3]),
        F_N = Float64.(data[:,4]),
        F_kN = Float64.(data[:,5]),
    )
end

function save_combined_fu_plot()
    styles = Dict(
        :spectral => (color=:royalblue, linestyle=:dash),
        :amor => (color=:firebrick2, linestyle=:solid),
    )
    p = plot(xlabel="Displacement u (×10⁻³ mm)", ylabel="Reaction F (kN)",
             title="SENT tensile response",
             size=(860, 520), dpi=150, grid=true, legend=:topright)
    n_loaded = 0
    for case in CASES_TO_RUN
        curve = load_curve_csv(case.tag)
        curve === nothing && continue
        sty = styles[case.split]
        plot!(p, curve.u_mm .* 1e3, curve.F_kN;
              label=case.label, color=sty.color, linestyle=sty.linestyle, linewidth=2.2)
        n_loaded += 1
    end
    if n_loaded > 0
        savefig(p, joinpath(OUTPUT_DIR, "F_u_curve_SENT_compare.png"))
        println("Combined force–displacement plot: F_u_curve_SENT_compare.png")
    end
end

function run_case(model, Ω, dΩ, cell_coords, V_u, V_d, U_d, case)
    n_cells = num_cells(Ω)
    dh     = interpolate_everywhere(x -> 0.0, U_d)
    H_vals = zeros(n_cells)
    H_fe = CellField(H_vals, Ω)

    quad_cache = CellQuadrature(Ω, 2)
    cell_pts   = get_cell_points(quad_cache)

    u_history = Float64[]
    F_history = Float64[]
    F_kN_history = Float64[]
    time_history = Float64[]

    crack_started = false
    F_onset = 0.0
    next_vtk_level = 1
    uh = nothing
    run_t0 = time()

    println("\n" * "-"^70)
    println("Case: $(case.label)")
    println("-"^70)

    loads = monotone_loads(u_end, Δu_fine; coarse_steps=N_STEPS_COARSE, coarse_increment=Δu_coarse)
    for (step,u_current) in enumerate(loads)
        u_bc_bottom(x) = VectorValue(0.0, 0.0)
        u_bc_top(x)    = VectorValue(0.0, u_current)
        U_u = TrialFESpace(V_u, [u_bc_bottom, u_bc_top])

        uh, dh, H_fe, F_y = elastic_increment(dh, H_vals, U_u, V_u, U_d, V_d, Ω, dΩ, cell_pts,
            C_elastic, u_current, λ_mat, G_mat, Gc, l0, case.eta_k, case.split)
        F_kN = F_y * 1e-3
        d_max = maximum(get_free_dof_values(dh))

        push!(u_history, u_current)
        push!(F_history, F_y)
        push!(F_kN_history, F_kN)
        push!(time_history, time() - run_t0)

        if step % 50 == 0 || d_max > 0.3 || step <= 5
            @printf "  [%s] Step %4d | u = %.2e mm | F = %.4f kN | d_max = %.4f\n" case.tag step u_current F_kN d_max
        end

        if SAVE_VTK && !crack_started && d_max >= VTK_ONSET_LEVEL
            crack_started = true
            F_onset = max(F_y, F_STOP_TOL)
            fname = joinpath(OUTPUT_DIR, @sprintf("result_onset_%s_step%04d", case.tag, step))
            writevtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, G_mat), nsubcells=4)
        end

        while SAVE_VTK && crack_started && next_vtk_level <= length(VTK_FORCE_DROP_LEVELS) &&
              F_y <= VTK_FORCE_DROP_LEVELS[next_vtk_level] * F_onset
            target_ratio = VTK_FORCE_DROP_LEVELS[next_vtk_level]
            fname = joinpath(OUTPUT_DIR,
                             @sprintf("result_drop%02d_%s_step%04d", round(Int, 100 * target_ratio), case.tag, step))
            writevtk(Ω, fname, cellfields=elastic_fields(dh, uh, H_fe, G_mat), nsubcells=4)
            next_vtk_level += 1
        end

        if step > 1 && F_y <= F_STOP_TOL
            println("$(case.tag) Reaction reached the stopping tolerance.")
            break
        end
    end

    if SAVE_VTK
        writevtk(Ω, joinpath(OUTPUT_DIR, "result_final_$(case.tag)"),
                 cellfields=elastic_fields(dh, uh, H_fe, G_mat), nsubcells=4)
    end

    step_history = collect(1:length(u_history))
    fu_data = hcat(step_history, time_history, u_history, F_history, F_kN_history)
    open(case_curve_csv(case.tag), "w") do f
        println(f, "step,time_s,u_mm,F_N,F_kN")
        writedlm(f, fu_data, ',')
    end

    p_fu = plot(u_history .* 1e3, F_kN_history;
                xlabel="Displacement u (×10⁻³ mm)", ylabel="Reaction F (kN)",
                title="SENT force–displacement | $(case.label)",
                linewidth=2.2, color=:royalblue, legend=false,
                size=(800, 500), dpi=150, grid=true)
    savefig(p_fu, case_curve_png(case.tag))

    d_qp_final = evaluate(dh, cell_pts)
    d_cell_final = [mean(d_qp_final[i]) for i in eachindex(d_qp_final)]
    save_damage_plot(cell_coords, d_cell_final;
        title_str = "Final phase-field d | $(case.label)",
        out_file  = case_damage_png(case.tag),
        vmin=0.0, vmax=1.0)

end

function run_simulation()
    mkpath(OUTPUT_DIR)
    println("="^70)
    println(" SENT elastic fracture  |  Miehe / Amor")
    println("="^70)
    @printf "  λ = %.0f MPa,  G = %.0f MPa\n" λ_mat G_mat
    @printf "  E ≈ %.0f MPa,  ν ≈ %.4f\n" E_mat ν_mat
    @printf "  Gc = %.4f N/mm,  l₀ = %.4f mm\n" Gc l0
    @printf "  h_fine = %.4f mm = l₀/%.1f\n" h_fine (l0/h_fine)
    println("  Cases on the same mesh = $(length(CASES_TO_RUN))")
    println("="^70)

    mesh_file = create_mesh()
    model = GmshDiscreteModel(mesh_file)
    if ENABLE_PNG
        plot_mesh(mesh_file)
    end

    Ω  = Triangulation(model)
    dΩ = Measure(Ω, 2)
    cell_coords = get_cell_coordinates(Ω)
    println("\nElements: $(num_cells(Ω))")

    order = 1
    reffe_u  = ReferenceFE(lagrangian, VectorValue{2,Float64}, order)
    reffe_d  = ReferenceFE(lagrangian, Float64, order)

    # Both grips restrain horizontal motion. Only the top moves vertically.
    V_u = TestFESpace(model, reffe_u, conformity=:H1,
                      dirichlet_tags=["bottom", "top"],
                      dirichlet_masks=[(true,true), (true,true)])
    V_d = TestFESpace(model, reffe_d, conformity=:H1)
    U_d = TrialFESpace(V_d)

    for case in CASES_TO_RUN
        run_case(model, Ω, dΩ, cell_coords, V_u, V_d, U_d, case)
    end

    save_combined_fu_plot()

    println("\n" * "="^70)
    println(" All cases completed. Output directory: $(OUTPUT_DIR)/")
    println("="^70)
end

run_simulation()
