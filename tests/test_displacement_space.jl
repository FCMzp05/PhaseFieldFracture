# Run with julia --project=. tests/test_displacement_space.jl
using Gridap
using Gridap.Geometry
using Test
include(joinpath(@__DIR__, "..", "BenchmarkCases_Organized", "_displacement_space.jl"))

# Assign physical labels only to edges, as in a Gmsh file whose vertices
# belong to separate geometric entities. No equilibrium solve is needed.
function fixture(; notches=false)
    model = simplexify(CartesianDiscreteModel((0., 4., 0., 4.), (4, 4)))
    topo = get_grid_topology(model)
    points = Gridap.Geometry.get_vertex_coordinates(topo)
    labels = get_face_labeling(model)
    vertices = Gridap.Geometry.get_face_entity(labels, 0)
    edges = Gridap.Geometry.get_face_entity(labels, 1)
    fill!(vertices, 0)
    fill!(edges, 0)
    for (i, edge) in enumerate(Gridap.Geometry.get_faces(topo, 1, 0))
        x, y = (points[edge[1]] + points[edge[2]]) / 2
        if y == 0 && (!notches || x > 1)
            edges[i] = 101
        elseif y == 4 && (!notches || x < 3)
            edges[i] = 102
        elseif x == 0 && (!notches || y > 1)
            edges[i] = 103
        elseif x == 4 && (!notches || y < 3)
            edges[i] = 104
        end
    end
    for (i, name) in enumerate(["bottom", "top", "left", "right"])
        Gridap.Geometry.add_tag!(labels, name, [100+i])
    end
    node(x,y) = only(findall(==(VectorValue(x,y)), points))
    vertices[node(0.,0.)] = 105
    vertices[node(4.,0.)] = 106
    for (name, id) in (("left_anchor",105), ("LeftSupport",105), ("RightSupport",106), ("LoadLine",102))
        Gridap.Geometry.add_tag!(labels, name, [id])
    end
    return model, node
end

@testset "Boundary closure and prescribed components" begin
    reffe = ReferenceFE(lagrangian, VectorValue{2,Float64}, 1)
    both, vertical, horizontal = (true,true), (false,true), (true,false)
    model, node = fixture()
    for (tags, masks, count) in [
        (["bottom","top"], [both,both], 20),
        (["bottom","top"], [both,vertical], 15),
        (["bottom","top","left"], [both,both,vertical], 23),
        (["bottom","top","left_anchor"], [vertical,vertical,both], 11),
        (["LeftSupport","RightSupport","LoadLine"], [vertical,both,vertical], 8)]
        V = displacement_space(model, reffe; dirichlet_tags=tags, dirichlet_masks=masks)
        @test Gridap.FESpaces.num_dirichlet_dofs(V) == count
        ids = V.metadata.node_and_comp_to_dof
        @test ids[node(0.,4.)][2] < 0
        @test (ids[node(0.,4.)][1] < 0) == (masks[2] == both && tags[2] == "top")
        @test all(>(0), Tuple(ids[node(2.,2.)]))
    end
    @test !any(get_face_mask(get_face_labeling(model), "top", 0))

    plate, at = fixture(notches=true)
    V = displacement_space(plate, reffe;
        dirichlet_tags=["bottom","right","top","left","loaded_corner"],
        dirichlet_masks=[both,both,vertical,horizontal,both])
    ids = V.metadata.node_and_comp_to_dof
    @test Gridap.FESpaces.num_dirichlet_dofs(V) == 22
    for (dx,dy) in ((-0.28,0.40), (0.,1.), (1.,0.))
        fixed = VectorValue(0.,0.)
        U = TrialFESpace(V, [fixed, fixed, VectorValue(0.,dy), VectorValue(dx,0.), VectorValue(dx,dy)])
        values = Gridap.FESpaces.get_dirichlet_dof_values(U)
        components(x,y) = map(id -> id < 0 ? values[-id] : nothing, Tuple(ids[at(x,y)]))
        @test components(0.,4.) == (dx,dy)
        @test components(3.,4.) == (nothing,dy)
        @test components(0.,1.) == (dx,nothing)
        @test components(4.,0.) == (0.,0.)
        @test components(1.,0.) == (0.,0.)
        @test components(4.,3.) == (0.,0.)
    end
end
