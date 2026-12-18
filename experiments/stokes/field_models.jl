# Stokes models meshed from an analytic signed distance (`mesh_from_field`, Tet2 velocity/geometry, P1
# pressure), with the free surface as the contact pool (IEN_sides, no top faces), and the probe scenario.
# Shared by the probe stress test (probe_meshes.jl) and the gripper-letters demo (gripper/gripper.jl).

using smearFEM
using LinearAlgebra

# smooth minimum of two signed distances (k mm of blending)
_smin(a, b, k) = -k * log(exp(-a / k) + exp(-b / k))
# ellipsoid distance bound (exact on the surface, |∇| ≈ 1 near it)
function _ellipsoid_sd(p, c, r)
    q = (p .- c) ./ r
    k0 = norm(q)
    k1 = norm(q ./ r)
    return k0 * (k0 - 1) / k1
end

# A perception-like field of `sd` (shape on z = 0) with the table at tz: NaN beyond μ outside / `depth`
# inside; the grid reaches ±`half` in x, y and `ztop` above the table.
function sd_field(sd; Δ=1.0, tz=3.0, μ=3.0, depth=7.0, half=40.0, ztop=48.0)
    n = round(Int, half / Δ)
    nz = round(Int, (ztop + tz) / Δ) + 1
    grid = PerceptionGrid([0.0, 0.0, 0.0], Δ, [n, n, 0], [2n + 1, 2n + 1, nz])
    xs, ys, zs = smearFEM._grid_centres(grid)
    phi = Array{Float32}(undef, length(xs), length(ys), length(zs))
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys), (k, z) in enumerate(zs)
        d = sd([x, y, z - tz])
        phi[i, j, k] = (z < tz || d > μ || d < -depth) ? NaN : d
    end
    return phi, grid, tz
end

# Stokes meshes on one Tet2 mesh of the field: P2 velocity/geometry, P1 pressure on its corners. The free
# surface is the contact pool (`IEN_sides`, no top faces); the table nodes are moved onto z = 0 exactly (the
# BCs test z == 0).
function field_stokes(phi, grid, tz; elem_size, η, mesh_kw...)
    m = mesh_from_field(phi, grid; table_z=tz, elem_size, basis_order=2, mesh_kw...)
    X = copy(m.NodeList)
    X[3, :] .-= tz
    X[3, m.bottom_nodes] .= 0.0
    X[3, :] .= max.(X[3, :], 0.0)
    nN = m.nNodes
    none = Matrix{Int}(undef, 6, 0)
    side = sort(setdiff(m.free_nodes, m.bottom_nodes))
    mk(ndof) = MeshgridCylinder(r=0.0, h=maximum(X[3, :]), NodeList=copy(X), IEN=m.IEN, IEN_top=none,
        IEN_bottom=m.IEN_bottom, IEN_sides=m.IEN_free, ID=smearFEM._dof_ids(ndof, nN),
        volume_element_shape=:Tet,
        basis_order=2, nNodes=nN, ne=m.ne, top_nodes=Int[], bottom_nodes=m.bottom_nodes, side_nodes=side,
        effect_elem_sze=Float64(elem_size))
    corners = sort(unique(vec(m.IEN[1:4, :])))
    index = zeros(Int, nN)
    index[corners] = 1:length(corners)
    onc(nodes) = index[filter(a -> index[a] > 0, nodes)]
    mesh_p = MeshgridCylinder(r=0.0, h=maximum(X[3, :]), NodeList=X[:, corners], IEN=index[m.IEN[1:4, :]],
        IEN_top=Matrix{Int}(undef, 3, 0), IEN_bottom=index[m.IEN_bottom[1:3, :]],
        IEN_sides=index[m.IEN_free[1:3, :]],
        ID=smearFEM._dof_ids(1, length(corners)), volume_element_shape=:Tet, basis_order=1,
        nNodes=length(corners), ne=m.ne, top_nodes=Int[], bottom_nodes=onc(m.bottom_nodes),
        side_nodes=onc(side),
        effect_elem_sze=Float64(elem_size))
    mesh_u, mesh_x = mk(3), mk(1)
    for mesh in (mesh_u, mesh_p, mesh_x)
        update_initial_state!(mesh, mesh.NodeList)
    end
    return Stokes(ndim=3, mesh_x=mesh_x, mesh_u=mesh_u, nDof_u=3, mesh_p=mesh_p, nDof_p=1, η=[Float64(η)])
end

# The scenario for a model built here: probe force/velocity rows `cp` (z, x, y) under `control`, β on the
# table and βc on the probe.
function probe_scene(mdl::Stokes, β, cp, control, dt; βc=β)
    q_tp, q_side, q_btm, C_uc = smearFEM.set_boundary_cond(mdl)
    return SqueezeFlow([Float64(β)], [q_tp, q_btm, q_side], C_uc, control, size(cp, 2) * dt, dt, "constant",
                       cp,
                       [Float64(βc)])
end
