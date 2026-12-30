# Gmsh classifies curve endpoints on geometric points. Build a separate
# displacement labeling from the edges and their vertices, leaving the
# original physical groups intact for integration and post-processing.
function displacement_space(model, reffe; dirichlet_tags, dirichlet_masks)
    tags = dirichlet_tags
    source = get_face_labeling(model)
    vertices = zeros(Int32, length(Gridap.Geometry.get_face_entity(source, 0)))
    edges = zeros(Int32, length(Gridap.Geometry.get_face_entity(source, 1)))
    endpoints = Gridap.Geometry.get_faces(get_grid_topology(model), 1, 0)
    corner = findfirst(==("loaded_corner"), tags)

    for (i, tag) in enumerate(tags)
        tag == "loaded_corner" && continue  # Inferred below, including on legacy meshes.
        if tag in ("LeftSupport", "RightSupport", "left_anchor")
            node = only(findall(get_face_mask(source, tag, 0)))
            if tag == "left_anchor"
                vertices[node] == findfirst(==("bottom"), tags) ||
                    error("The horizontal anchor must lie on the bottom edge")
            elseif vertices[node] != 0
                error("Overlapping supports at vertex $node")
            end
            vertices[node] = i
            continue
        end

        selected = get_face_mask(source, tag, 1)
        any(selected) || error("Empty displacement boundary: $tag")
        for edge in eachindex(selected)
            selected[edge] || continue
            edges[edge] == 0 || error("Overlapping displacement boundaries at edge $edge")
            edges[edge] = i
            for node in endpoints[edge]
                old = vertices[node]
                if old == 0 || old == i
                    vertices[node] = i
                elseif tags[old] == "top" && tag == "left" && corner !== nothing
                    vertices[node] = corner
                elseif (tags[old] == "bottom" && tag == "right") ||
                       (corner === nothing && tags[old] in ("bottom", "top") && tag == "left")
                    # Both fixed grips agree at the bottom right. In shear,
                    # the bottom and top grips already enforce zero vertical motion.
                    continue
                else
                    error("Conflicting boundaries $(tags[old]) and $tag at vertex $node")
                end
            end
        end
    end
    if corner !== nothing
        node = only(findall(==(corner), vertices))
        if "loaded_corner" in Gridap.Geometry.get_tag_name(source)
            only(findall(get_face_mask(source, "loaded_corner", 0))) == node ||
                error("The loaded corner must join the top and left edges")
        end
    end

    labels = Gridap.Geometry.FaceLabeling(
        [vertices, edges, zeros(Int32, num_cells(model))],
        [Int32[i] for i in eachindex(tags)], tags)
    TestFESpace(model, reffe; conformity=:H1, labels=labels,
                dirichlet_tags=tags, dirichlet_masks=dirichlet_masks)
end
