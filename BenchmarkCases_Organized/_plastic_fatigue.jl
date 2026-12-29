function fatigue_state(dΩ)
    points = get_cell_points(dΩ)
    ncells = num_cells(get_triangulation(points))
    (; points, previous=zeros(ncells), increment=zeros(ncells),
       accumulated=CellState(0.0,points), factor=CellState(1.0,points))
end

# The plastic driving energy is cellwise constant. At each quadrature
# point the same nonnegative g(d) multiplies every level of this cycle,
# so it can be applied after summing the positive changes. Keep every
# reversal. Preload only establishes the reference at the current damage.
@inline function observe_fatigue!(history, i, drive, preload)
    if preload
        history.increment[i] = 0.0
    else
        history.increment[i] += max(drive - history.previous[i], 0.0)
    end
    history.previous[i] = drive
end

function commit_cycle!(history, damage, jump, threshold)
    jump > 0 || throw(ArgumentError("Cycle jump must be positive"))
    weights = evaluate(phase_field_degradation ∘ damage, history.points)
    accumulated = quadrature_samples(history.accumulated, history.points)
    factor = quadrature_samples(history.factor, history.points)
    accumulate_plastic!(accumulated, factor, weights, history.increment, jump, threshold)
end

function accumulate_plastic!(accumulated, factor, weights, increment, jump, threshold)
    cache = array_cache(weights)
    for i in eachindex(increment)
        g = getindex!(cache, weights, i)
        a, f = accumulated[i], factor[i]
        for q in eachindex(a)
            a[q] += jump * (g[q] * increment[i])
            f[q] = fatigue_factor(a[q], threshold)
        end
    end
end
