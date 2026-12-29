# Gridap evaluates a CellState by comparing the quadrature coordinates
# and returning its storage. Identity is sufficient for the common case
# in which both objects use the same points, including the same mesh.
function quadrature_samples(q, points)
    q isa CellState && q.points === points && return q.values
    evaluate(q, points)
end

# The L² space has no shared DOFs. For the affine triangles in the fatigue
# meshes, |det J| cancels between the two sides of each local projection.
function l2_projector(model, dΩ, order)
    V = FESpace(model, ReferenceFE(lagrangian, Float64, order), conformity=:L2)
    points = get_cell_points(dΩ)
    geometry = Gridap.Geometry.get_reffes(get_triangulation(points))
    if length(geometry) == 1 && Gridap.ReferenceFEs.get_order(only(geometry)) == 1 &&
       Gridap.ReferenceFEs.get_polytope(only(geometry)) == Gridap.ReferenceFEs.TRI
        B = first(evaluate(get_fe_basis(V), points))
        W = Diagonal(first(Gridap.CellData.get_cell_quadrature(dΩ).cell_weight))
        BtW = transpose(B) * W
        projection = (BtW * B) \ BtW
        ids = get_cell_dof_ids(V)
        return q -> local_projection(V, ids, projection, quadrature_samples(q, points))
    end

    # Retain the original physical measure for mixed or curved meshes.
    assembler = SparseMatrixAssembler(V, V)
    mass(u, v) = ∫(u*v) * dΩ
    factors = lu(assemble_matrix(mass, assembler, V, V))
    rhs = zeros(num_free_dofs(V))
    function project(q)
        load(v) = ∫(v*q) * dΩ
        Gridap.FESpaces.assemble_vector!(load, rhs, assembler, V)
        FEFunction(V, factors \ rhs)
    end
end

function local_projection(V, ids, projection, samples)
    # Each returned field owns its coefficients. H and f coexist in the solve.
    values = Vector{Float64}(undef, num_free_dofs(V))
    dof_cache = array_cache(ids)
    sample_cache = array_cache(samples)
    for cell in eachindex(ids)
        dofs = getindex!(dof_cache, ids, cell)
        q = getindex!(sample_cache, samples, cell)
        for j in eachindex(dofs)
            value = 0.0
            for k in eachindex(q)
                value += projection[j,k] * q[k]
            end
            values[dofs[j]] = value
        end
    end
    FEFunction(V, values)
end
