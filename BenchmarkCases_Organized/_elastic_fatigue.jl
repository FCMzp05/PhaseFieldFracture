function elastic_fatigue_displacement(s, trial, test, dΩ)
    a(u,v) = ∫((phase_degradation ∘ s) *
        ((C_mat ⊙ symmetric_gradient(u)) ⊙ symmetric_gradient(v))) * dΩ
    b(v) = ∫(VectorValue(0.0,0.0) ⋅ v) * dΩ
    solve(AffineFEOperator(a,b,trial,test))
end

@inline elastic_fatigue_energy(e) = amor_energy(e,lame_first,shear_modulus)

# Eqs. (28)–(31). Evaluate strain energy once per quadrature point and
# advance both histories. Preload only resets the reference for the range.
function observe_elastic!(H, history, s, u; preload=false)
    function observe(old, previous, increment, energy, weight)
        current = weight * energy
        change = preload ? 0.0 : max(current - previous, 0.0)
        return true, max(old, energy), current, increment + change
    end
    energy = elastic_fatigue_energy ∘ symmetric_gradient(u)
    update_state!(observe, H, history.previous, history.increment, energy, phase_degradation ∘ s)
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
