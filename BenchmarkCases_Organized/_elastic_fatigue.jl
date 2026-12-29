function elastic_fatigue_displacement(s, trial, test, dΩ)
    a(u,v) = ∫((phase_degradation ∘ s) *
        ((C_mat ⊙ symmetric_gradient(u)) ⊙ symmetric_gradient(v))) * dΩ
    b(v) = ∫(VectorValue(0.0,0.0) ⋅ v) * dΩ
    solve(AffineFEOperator(a,b,trial,test))
end

@inline elastic_fatigue_energy(e) = amor_energy(e,lame_first,shear_modulus)

function fatigue_state(dΩ)
    points = get_cell_points(dΩ)
    (; points, H=CellState(0.0,points), peak=CellState(0.0,points),
       accumulated=CellState(0.0,points), factor=CellState(1.0,points))
end

# With constant s and nonnegative proportional loading the Amor energy
# scales as (u_app / U_MAX)^2. Only the loading branch adds to the range.
# Refresh the peak once for each new s, before advancing the next cycle.
function update_elastic_peak!(history, s, u)
    energy = elastic_fatigue_energy ∘ symmetric_gradient(u)
    update_state!(history.H, history.peak, energy, phase_degradation ∘ s) do H, _, ψ, g
        return true, max(H, ψ), g * ψ
    end
end

function accumulate_elastic!(history, R, threshold)
    accumulated = quadrature_samples(history.accumulated, history.points)
    peak = quadrature_samples(history.peak, history.points)
    factor = quadrature_samples(history.factor, history.points)
    accumulate_elastic!(accumulated, peak, factor, 1 - R^2, threshold)
end

# CellState exposes abstract arrays. Dispatch once on the concrete storage
# so the quadrature loop operates on scalar values without boxing.
function accumulate_elastic!(accumulated, peak, factor, amplitude, threshold)
    changed = false
    αmax = 0.0
    for cell in eachindex(accumulated)
        a, p, f = accumulated[cell], peak[cell], factor[cell]
        for q in eachindex(a)
            a[q] += amplitude * p[q]
            αmax = max(αmax, a[q])
            next = fatigue_factor(a[q], threshold)
            changed |= next != f[q]
            f[q] = next
        end
    end
    return changed, αmax
end

function finish_elastic_cycle!(history, s, R, fresh_peak, project, solve_at1)
    changed, αmax = accumulate_elastic!(history, R, αT)
    # If the previous solve left s unchanged, H and the upper bound also
    # repeat. Only an exactly identical factor permits skipping that solve.
    if fresh_peak || changed
        next = solve_at1(s, project(history.H), project(history.factor))
        if get_free_dof_values(next) != get_free_dof_values(s)
            return next, true, αmax
        end
    end
    return s, false, αmax
end

# cycle_levels checks 0 ≤ R < 1 and U_MAX > 0. With fixed s, homogeneous
# supports and no body forces, both free and prescribed DOFs scale together.
function scaled_displacement(peak, V, load)
    load == U_MAX && return peak
    scale = load / U_MAX
    trial = TrialFESpace(scale .* get_dirichlet_dof_values(peak), V)
    FEFunction(trial, scale .* get_free_dof_values(peak))
end

# Constrained Newton solve of Eq. (16) with the rational Mandal g.
# Reuse the scalar P1 sparsity pattern only. Both the tangent entries and
# the active set may change on every iteration. The phase space has no BCs.
function at1_solver(V, U, dΩ)
    assembler = SparseMatrixAssembler(U, V)
    pattern(s, q) = ∫(s*q) * dΩ
    A = Gridap.FESpaces.allocate_matrix(pattern, assembler, U, V)
    rhs = zeros(num_free_dofs(V))
    residual = similar(rhs)
    free = Int[]
    function solve_at1(previous, H, f)
        upper = get_free_dof_values(previous)
        x = copy(upper)
        for iteration in 1:80
            current = FEFunction(U,x)
            gp = mandal_derivative ∘ current
            gpp = mandal_curvature ∘ current
            a(s,q) = ∫((3Gc*ls/4)*f*(∇(s) ⋅ ∇(q)) + gpp*H*s*q) * dΩ
            b(q) = ∫(((3Gc/(8ls))*f + (gpp*current-gp)*H)*q) * dΩ
            Gridap.FESpaces.assemble_matrix_and_vector!(a,b,A,rhs,assembler,U,V)
            mul!(residual,A,x)
            residual .-= rhs
            empty!(free)
            err = 0.0
            for i in eachindex(x)
                r = residual[i]
                scale = A[i,i]
                isfinite(r) && scale > 0 ||
                    error("Invalid AT1 tangent or residual. Check material parameters.")
                projected = clamp(x[i] - r / scale, 0.0, upper[i])
                err = max(err, abs(projected - x[i]))
                if (x[i]>0 || r<0) && (x[i]<upper[i] || r>0)
                    push!(free,i)
                end
            end
            err < 1e-9 && return current
            step = A[free,free] \ residual[free]
            x[free] .= clamp.(x[free] .- step,0.0,upper[free])
        end
        error("AT1 phase solve did not converge")
    end
end
