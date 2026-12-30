# Reuse storage for a single mesh and constrained space. Never return a
# displacement backed by a scratch vector: callers keep earlier load levels.
function picard_buffers(states, C, λ, V, dΩ, Ω, points)
    assembler = SparseMatrixAssembler(V, V)
    strain = Vector{SymTensorValue{2,Float64,3}}(undef, length(states))
    rhs = zeros(num_free_dofs(V))
    ids = get_cell_dof_ids(V)
    load_basis = [similar(strain, length(cell)) for cell in ids]
    (; V, C, λ, Ω, dΩ, assembler, points, d=zeros(length(states)), strain,
       ids, load_basis, rhs, change=similar(rhs),
       work=copy_plastic_state.(states), start=copy_plastic_state.(states))
end

# Fatigue rebuilds for each change in damage, fracture at every replay.
function picard_system(damage, buffers)
    (; V, C, Ω, dΩ, assembler, points, d, load_basis) = buffers
    weight = (x -> (1 - x)^2 + η_stab) ∘ damage
    stiffness(u, v) = ∫(weight * (C ⊙ ε(u)) ⊙ ε(v)) * dΩ
    K = assemble_matrix(stiffness, assembler, V, V)
    factors = lu(K)

    # Plastic eigenstress is constant per cell. Integrate the weighted
    # test strains once at the original quadrature points for this damage.
    weighted = (∫(weight * ε(get_fe_basis(V))) * dΩ)[Ω]
    basis_cache = array_cache(weighted)

    # The material models use the first quadrature point of each cell.
    values = evaluate(damage, points)
    cache = array_cache(values)
    for i in eachindex(d)
        copyto!(load_basis[i], getindex!(basis_cache, weighted, i))
        d[i] = clamp(getindex!(cache, values, i)[1], 0.0, 1.0)
    end
    (; buffers..., stiffness, K, factors)
end

@inline function plastic_eigenstress(C, λ, state)
    a = λ * state.εp33
    return (C ⊙ state.εp) + SymTensorValue{2,Float64}(a, 0.0, a)
end

function plastic_rhs!(system)
    (; rhs, ids, load_basis, C, λ, work) = system
    fill!(rhs, 0.0)
    cache = array_cache(ids)
    for i in eachindex(work)
        stress = plastic_eigenstress(C, λ, work[i])
        dofs = getindex!(cache, ids, i)
        basis = load_basis[i]
        for j in eachindex(dofs)
            # Negative ids are prescribed components. Keep the full tensor
            # contraction, including both off-diagonal entries.
            k = dofs[j]
            k > 0 && (rhs[k] += basis[j] ⊙ stress)
        end
    end
    rhs
end

function restore_states!(dest, src)
    for i in eachindex(dest, src)
        copy_plastic_state!(dest[i], src[i])
    end
end

# zero(U) includes the prescribed values. A proportional load can
# scale the unit lift -K_fc*u_c while the damage and constraints are fixed.
function displacement_rhs(system, U)
    lift = zero(U)
    load = assemble_vector(v -> system.stiffness(lift, v), system.assembler, system.V)
    load .*= -1
end

function picard_substep!(update!, system, U, load, uh, tol, failure; scale=1.0)
    (; factors, points, d, strain, change, work, start) = system
    restore_states!(start, work)
    du = dp = balance = Inf
    for picard in 1:1000
        rhs = plastic_rhs!(system)
        rhs .+= scale .* load
        # A fresh solution owns its DOFs, including when saved as the cycle peak.
        u = factors \ rhs
        change .= u .- get_free_dof_values(uh)
        uh = FEFunction(U, u)

        strains = evaluate(ε(uh), points)
        cache = array_cache(strains)
        dp = 0.0
        for i in eachindex(work)
            old_εp, old_εp33 = work[i].εp, work[i].εp33
            strain[i] = getindex!(cache, strains, i)[1]
            copy_plastic_state!(work[i], start[i])
            update!(strain[i], work[i], d[i])
            δ = work[i].εp - old_εp
            δ33 = work[i].εp33 - old_εp33
            # The tensor contraction counts both shear entries. Scale locally
            # so that a small plastic zone cannot disappear in a global norm.
            dp = max(dp, sqrt((δ ⊙ δ) + δ33^2) / max(work[i].εp_eq, 1e-6))
        end
        du = norm(change) / (norm(u) + 1e-10)
        isfinite(du) && isfinite(dp) || error("$failure: non-finite Picard update")
        # Identical eigenstrains imply zero displacement change on the next solve.
        if (du < tol || iszero(dp)) && dp < tol
            # Check free-DOF equilibrium after the return map, including the
            # prescribed-displacement lift or the applied pin tractions.
            updated = plastic_rhs!(system)
            updated .+= scale .* load
            mul!(change, system.K, u)
            reference = max(norm(updated), norm(change), 1e-10)
            change .-= updated
            balance = norm(change) / reference
            isfinite(balance) || error("$failure: non-finite equilibrium residual")
            balance < tol && return uh
        end
    end
    error("$failure (displacement=$du, plastic strain=$dp, last equilibrium residual=$balance)")
end
