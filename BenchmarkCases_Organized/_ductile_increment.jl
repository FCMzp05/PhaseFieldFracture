# Each staggered trial replays the physical increment from the last
# committed state. Commit only the replay at the converged damage.
function ductile_increment(replay, dh, states, history, mat, V_d, U_d, buffers)
    (; C, Ω, dΩ, strain, work) = buffers
    committed_d = dh
    trial_H = similar(history)
    change = similar(get_free_dof_values(dh))
    function trial_at(d)
        restore_states!(work, states)
        uh = replay(picard_system(d, buffers))
        for i in eachindex(work)
            ps = work[i]
            elastic = strain[i] - ps.εp
            ψplus = amor_energy(elastic, mat.λ, mat.G, -ps.εp33)
            trial_H[i] = max(history[i], ψplus + plastic_strain_energy(ps.εp_eq, mat))
        end
        return uh, CellField(trial_H, Ω)
    end

    for iteration in 1:max_stagger
        _, H = trial_at(dh)
        next = solve_phase_field(committed_d, H, V_d, U_d, dΩ)
        values = get_free_dof_values(next)
        change .= values .- get_free_dof_values(dh)
        err = norm(change) / max(norm(values), eps())
        dh = next
        if err < stagger_tol
            uh, H = trial_at(dh)
            eigenstress = CellField([plastic_eigenstress(C, mat.λ, ps) for ps in work], Ω)
            weight = (d -> (1-d)^2 + η_stab) ∘ dh
            stress = weight * ((C ⊙ symmetric_gradient(uh)) - eigenstress)
            restore_states!(states, work)
            copyto!(history, trial_H)
            return uh, dh, H, stress
        end
    end
    error("Ductile staggered solve did not converge after $max_stagger iterations")
end

function solve_phase_field(dh_prev, H_field, V_d, U_d, dΩ)
    a(d, φ) = ∫(
        (Gc / lc + 2.0 * H_field) * d * φ +
        Gc * lc * ∇(d) ⋅ ∇(φ)
    ) * dΩ
    b(φ) = ∫(2.0 * H_field * φ) * dΩ

    op = AffineFEOperator(a, b, U_d, V_d)
    dh_solved = solve(op)

    d_new = get_free_dof_values(dh_solved)
    d_old = get_free_dof_values(dh_prev)
    for i in eachindex(d_new)
        isfinite(d_new[i]) || error("Non-finite damage at degree of freedom $i")
        d_new[i] = clamp(max(d_new[i], d_old[i]), 0.0, 1.0)
    end
    return FEFunction(U_d, d_new)
end

include(joinpath(@__DIR__, "_step_vtu.jl"))

function ductile_snapshots(plot_fields, buffers, states, mat, output_dir)
    (; Ω, points, strain) = buffers
    d_vals = zeros(length(states))
    epspeq = similar(d_vals)
    save_vtu = step_vtu() do base, uh, dh, H
        d_qp = evaluate(dh, points)
        cache = array_cache(d_qp)
        for i in eachindex(states)
            d_vals[i] = clamp(mean(getindex!(cache, d_qp, i)), 0.0, 1.0)
            epspeq[i] = states[i].εp_eq
        end
        # The accepted replay left its final strain in the Picard buffer.
        vm = [effective_mises(strain[i] - ps.εp, mat.G, -ps.εp33)
              for (i, ps) in enumerate(states)]
        energy = [plastic_strain_energy(p, mat) for p in epspeq]
        writevtk(Ω, base, cellfields=[
            "d" => dh, "u" => uh, "epspeq" => CellField(epspeq, Ω),
            "psip" => CellField(energy, Ω), "sigmaeq" => CellField(vm, Ω), "H" => H
        ], nsubcells=4)
    end
    function snapshot(step, tag, uh, dh, H)
        save_vtu(step, joinpath(output_dir, "result_$(tag)"), uh, dh, H)
        # PNG titles contain the requested tag even for coincident thresholds.
        plot_fields(tag, d_vals, epspeq)
    end
end
