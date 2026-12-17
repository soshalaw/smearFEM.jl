# Model builders for the probe stress test (probe_stress.jl): the paper-1 cylinder and a box, Gmsh Tet and structured
# Hex, an observed-style cylinder meshed from an analytic field, and play-dough blobs (domed, free top) meshed from an
# analytic signed distance by `mesh_from_field`. Every builder returns (model, scene) with the probe force rows
# (z, x, y) of `cp` under `control`, η and β of `P`, and the material's lowest point on z = 0.

using smearFEM
using LinearAlgebra

const _CTL3 = ["force", "force", "force"]

# smooth minimum of two signed distances (k mm of blending)
_smin(a, b, k) = -k * log(exp(-a / k) + exp(-b / k))
# ellipsoid distance bound (exact on the surface, |∇| ≈ 1 near it)
function _ellipsoid_sd(p, c, r)
    q = (p .- c) ./ r
    k0 = norm(q)
    k1 = norm(q ./ r)
    return k0 * (k0 - 1) / k1
end

# Play-dough lumps standing on the table z = tz (centre of each ellipsoid on the table: a dome).
const BLOBS = Dict(
    # one oblong lump, 56 x 44 mm, 20 mm high
    :blob_dome => p -> _ellipsoid_sd(p, [0.0, 0.0, 0.0], [28.0, 22.0, 20.0]),
    # a lump with two bulges: a flatter body, a rounded side lobe and a low knob
    :blob_lumpy => p -> _smin(_smin(_ellipsoid_sd(p, [0.0, 0.0, 0.0], [26.0, 20.0, 16.0]),
                                    _ellipsoid_sd(p, [14.0, 10.0, 0.0], [13.0, 13.0, 21.0]), 4.0),
                              _ellipsoid_sd(p, [-16.0, -8.0, 0.0], [10.0, 9.0, 12.0]), 4.0),
    # the paper-1 cylinder as perception would see it (flat top, sharp rims bevelled by marching cubes)
    :obs_cylinder => p -> max(hypot(p[1], p[2]) - 25.0, -p[3], p[3] - 40.0),
)

# A perception-like field of `sd` (shape on z = 0) with the table at tz: NaN beyond μ outside / `depth` inside.
function _blob_field(sd; Δ=1.0, tz=3.0, μ=3.0, depth=7.0, half=40.0, ztop=48.0)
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

# Stokes meshes on one Tet2 mesh of the field: P2 velocity/geometry, P1 pressure on its corners. The free surface is
# the contact pool (`IEN_sides`, no top faces); the table nodes are moved onto z = 0 exactly (the BCs test z == 0).
function blob_stokes(name::Symbol, elem_size, η; Δ=1.0)
    phi, grid, tz = _blob_field(BLOBS[name]; Δ)
    m = mesh_from_field(phi, grid; table_z=tz, elem_size, basis_order=2)
    X = copy(m.NodeList)
    X[3, :] .-= tz
    X[3, m.bottom_nodes] .= 0.0
    X[3, :] .= max.(X[3, :], 0.0)
    nN = m.nNodes
    none = Matrix{Int}(undef, 6, 0)
    side = sort(setdiff(m.free_nodes, m.bottom_nodes))
    mk(ndof) = MeshgridCylinder(r=0.0, h=maximum(X[3, :]), NodeList=copy(X), IEN=m.IEN, IEN_top=none,
        IEN_bottom=m.IEN_bottom, IEN_sides=m.IEN_free, ID=smearFEM._dof_ids(ndof, nN), volume_element_shape=:Tet,
        basis_order=2, nNodes=nN, ne=m.ne, top_nodes=Int[], bottom_nodes=m.bottom_nodes, side_nodes=side,
        effect_elem_sze=Float64(elem_size))
    corners = sort(unique(vec(m.IEN[1:4, :])))
    index = zeros(Int, nN)
    index[corners] = 1:length(corners)
    onc(nodes) = index[filter(a -> index[a] > 0, nodes)]
    mesh_p = MeshgridCylinder(r=0.0, h=maximum(X[3, :]), NodeList=X[:, corners], IEN=index[m.IEN[1:4, :]],
        IEN_top=Matrix{Int}(undef, 3, 0), IEN_bottom=index[m.IEN_bottom[1:3, :]], IEN_sides=index[m.IEN_free[1:3, :]],
        ID=smearFEM._dof_ids(1, length(corners)), volume_element_shape=:Tet, basis_order=1,
        nNodes=length(corners), ne=m.ne, top_nodes=Int[], bottom_nodes=onc(m.bottom_nodes), side_nodes=onc(side),
        effect_elem_sze=Float64(elem_size))
    mesh_u, mesh_x = mk(3), mk(1)
    for mesh in (mesh_u, mesh_p, mesh_x)
        update_initial_state!(mesh, mesh.NodeList)
    end
    return Stokes(ndim=3, mesh_x=mesh_x, mesh_u=mesh_u, nDof_u=3, mesh_p=mesh_p, nDof_p=1, η=[Float64(η)])
end

# The scenario for a model built here: probe force/velocity rows `cp` (z, x, y) under `control`, β on the table and
# βc on the probe.
function probe_scene(mdl::Stokes, β, cp, control, dt; βc=β)
    q_tp, q_side, q_btm, C_uc = smearFEM.set_boundary_cond(mdl)
    return SqueezeFlow([Float64(β)], [q_tp, q_btm, q_side], C_uc, control, size(cp, 2) * dt, dt, "constant", cp,
                       [Float64(βc)])
end

blob_model(name::Symbol, elem_size, η, β, cp, control, dt; Δ=1.0) =
    (m = blob_stokes(name, elem_size, η; Δ); (m, probe_scene(m, β, cp, control, dt)))

# The material's top height z(x, y) of shape `name` (largest z with sd < 0 in the column), nothing off the shape.
function surface_height(name::Symbol, x, y; zmax=60.0)
    sd = BLOBS[name]
    sd([x, y, 1e-6]) < 0 || return nothing          # just above the table (a flat-bottomed shape is 0 on it)
    lo, hi = 1e-6, zmax
    for _ in 1:60
        m = (lo + hi) / 2
        sd([x, y, m]) < 0 ? (lo = m) : (hi = m)
    end
    return lo
end

# Presses `probe` (reference point x_p) into the free-top mesh of shape `name`, as `indent_mesh!` does under a flat
# top: in each column under the probe the material is compressed linearly from the table, z -> z s / h, h the
# shape's height there and s the probe's lower surface; the free-surface nodes at the top of those columns (within
# 1 mm of h: they sit up to a fraction of a voxel off the analytic surface) and any node still inside go onto it. Returns the nodes moved onto it.
function indent_free!(mdl::Stokes, probe, x_p, name::Symbol)
    X0 = mdl.mesh_u.initial_state
    X = copy(X0)
    free = falses(size(X, 2))
    free[mdl.mesh_u.side_nodes] .= true
    onto = 0
    for k in axes(X, 2)
        dz = smearFEM._lower_surface(probe, X[1, k] - x_p[1], X[2, k] - x_p[2])
        dz === nothing && continue
        s = x_p[3] + dz
        h = surface_height(name, X[1, k], X[2, k])
        squeezed = h !== nothing && h > s
        squeezed && (X[3, k] *= max(s, 0.0) / h)
        if X[3, k] > s || (squeezed && free[k] && X0[3, k] > h - 1.0)   # the column's top node, not a wall's
            X[3, k] = s
            onto += 1
        end
    end
    for mesh in (mdl.mesh_u, mdl.mesh_x)
        update_initial_state!(mesh, X)
    end
    corners = sort(unique(vec(mdl.mesh_u.IEN[1:4, :])))
    update_initial_state!(mdl.mesh_p, X[:, corners])
    return onto
end
