# One projector per mesh, order and integration rule. Each returned FE field
# owns its solution, since the driving force and fatigue factor coexist.
function l2_projector(model, dΩ, order)
    V = FESpace(model, ReferenceFE(lagrangian, Float64, order), conformity=:L2)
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
