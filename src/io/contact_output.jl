# The contact of a probe run as ParaView series: when each node joined, the faces the solver slips on, and their
# files. One writer for the plate and the probe experiments. Included after solver/probe_system.jl (`_contact_pool`).

"""
    contact_join_steps(res, nnodes) -> Vector{Int}

Per node, the step after which it is in contact: 0 from the start, -1 never. `res` is a `simulate_probe` result
(`contact_history`: the set at each step's start, `contact_nodes`: the set after the last step). The first join
counts, whether or not the node later leaves.
"""
function contact_join_steps(res, nnodes::Int)
    join_steps = fill(-1, nnodes)
    sets = vcat(res.contact_history, [res.contact_nodes])
    for (j, set) in enumerate(sets), k in set
        join_steps[k] < 0 && (join_steps[k] = j - 1)
    end
    return join_steps
end

# Order of a face's nodes in a VTK cell: corners first, then the edge nodes by the edge each is nearest, since
# the mesh's own order is not VTK's on every face (6 nodes: edges 12, 23, 31; 9 nodes: 12, 23, 34, 41, then
# the centre node).
function _vtk_face_order(face::AbstractVector{Int}, X::AbstractMatrix)
    length(face) in (3, 4) && return collect(1:length(face))
    ncorners = length(face) == 6 ? 3 : 4
    free = collect((ncorners + 1):length(face))
    order = collect(1:ncorners)
    for a in 1:ncorners
        midpoint = (X[:, face[a]] + X[:, face[mod1(a + 1, ncorners)]]) / 2
        j = free[argmin([norm(X[:, face[i]] - midpoint) for i in free])]
        push!(order, j)
        filter!(!=(j), free)
    end
    return append!(order, free)
end

"""
    contact_surface(mdl::Stokes, in_contact) -> Matrix{Int}

The faces of the solver's contact pool (`_contact_pool`: top faces and side faces) whose nodes are all in
contact, one per column: the faces `simulate_probe` slips on. Nodes are in VTK order, found from the mesh at t = 0.
"""
function contact_surface(mdl::Stokes, in_contact::AbstractVector{Bool})
    pool, _ = _contact_pool(mdl)
    faces = pool[:, [f for f in axes(pool, 2) if all(in_contact[pool[:, f]])]]
    X0 = mdl.mesh_x.initial_state
    for f in axes(faces, 2)
        faces[:, f] = faces[_vtk_face_order(faces[:, f], X0), f]
    end
    return faces
end

const _VTK_FACE_CELLS = Dict(3 => VTKCellTypes.VTK_TRIANGLE, 4 => VTKCellTypes.VTK_QUAD,
                             6 => VTKCellTypes.VTK_QUADRATIC_TRIANGLE, 9 => VTKCellTypes.VTK_BIQUADRATIC_QUAD)

"""
    write_contact_series(dir, mdl::Stokes, pos3D, join_steps; dt) -> String

Writes `dir/vtkFiles/contact.pvd` (the contact faces, cell field `joined`: 1 when a node of the face joined after
the start) and `contact_nodes.pvd` (the nodes in contact as points, `joined` as point field). Entry i is the
geometry `pos3D[i]`, with the nodes whose join step is `0 <= join_steps[k] < i`; field data `t_s = (i - 1) dt`,
collection time `i - 1`, as `write_stokes_scene`. `join_steps` comes from `contact_join_steps`. Returns the path of
`contact.pvd`.
"""
function write_contact_series(dir::String, mdl::Stokes, pos3D, join_steps::Vector{Int}; dt::Real)
    vtk_dir = mkpath(joinpath(dir, "vtkFiles"))
    paraview_collection(joinpath(vtk_dir, "contact")) do pvd
        for (i, X) in enumerate(pos3D)
            faces = contact_surface(mdl, 0 .<= join_steps .< i)
            used = sort(unique(vec(faces)))
            index = Dict(k => j for (j, k) in enumerate(used))
            cells = [MeshCell(_VTK_FACE_CELLS[size(faces, 1)], [index[k] for k in faces[:, f]])
                     for f in axes(faces, 2)]
            vtk_grid(joinpath(vtk_dir, "contact_$i"), X[:, used], cells) do vtk
                # WriteVTK cannot write an empty array: a step without faces gets the file only, no `joined`.
                isempty(used) || (vtk["joined", VTKCellData()] = [Int(any(>(0), join_steps[faces[:, f]]))
                                                                  for f in axes(faces, 2)])
                vtk["t_s", VTKFieldData()] = (i - 1) * dt
                pvd[i - 1] = vtk
            end
        end
    end
    paraview_collection(joinpath(vtk_dir, "contact_nodes")) do pvd
        for (i, X) in enumerate(pos3D)
            nodes = findall(a -> 0 <= a < i, join_steps)
            cells = [MeshCell(VTKCellTypes.VTK_VERTEX, [j]) for j in eachindex(nodes)]
            vtk_grid(joinpath(vtk_dir, "contact_nodes_$i"), X[:, nodes], cells) do vtk
                isempty(nodes) || (vtk["joined", VTKPointData()] = Int.(join_steps[nodes] .> 0))
                vtk["t_s", VTKFieldData()] = (i - 1) * dt
                pvd[i - 1] = vtk
            end
        end
    end
    return joinpath(vtk_dir, "contact.pvd")
end
