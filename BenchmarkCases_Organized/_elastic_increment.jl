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
        cache = array_cache(strains)
        for i in eachindex(history)
            strain = getindex!(cache,strains,i)[1]
            trial_history[i] = max(history[i],elastic_drive(strain,λ,G,split))
        end
        CellField(trial_history,Ω)
    end
    lower = get_free_dof_values(dh)
    previous_u = nothing
    Δu = zeros(num_free_dofs(V_u))
    Δd = similar(lower)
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
        du = Inf
        if !isnothing(previous_u)
            Δu .= u .- previous_u
            du = norm(Δu)/max(norm(u),eps())
        end
        Δd .= values .- get_free_dof_values(dh)
        dd = norm(Δd)/max(norm(values),eps())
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
