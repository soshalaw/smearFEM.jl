# Model builders for the probe stress test (probe_stress.jl): the paper-1 cylinder and a box, Gmsh Tet and structured
# Hex, an observed-style cylinder meshed from an analytic field, and play-dough blobs (domed, free top) meshed from an
# analytic signed distance by `mesh_from_field`. Every builder returns (model, scene) with the probe force rows
# (z, x, y) of `cp` under `control`, and the material's lowest point on z = 0. Then the stress-test cases: meshes, probes,
# force directions, paper 1's slips, and `setup` (model, scenario and the probe pressed in to its start depth), shared by
# experiments/stokes/probe_stress.jl and test/probe_stress_test.jl.

using smearFEM
using LinearAlgebra
include(joinpath(@__DIR__, "field_models.jl"))

@isdefined(PAPER1) || include(joinpath(@__DIR__, "paper1_cases.jl"))

const _CTL3 = ["force", "force", "force"]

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

# The blob's Stokes model (field_models.jl) at element size `elem_size` and field spacing Δ; `mesh_kw` go to
# `mesh_from_field` (e.g. `out_dir`, which pins Gmsh's folder).
blob_stokes(name::Symbol, elem_size, η; Δ=1.0, mesh_kw...) =
    field_stokes(sd_field(BLOBS[name]; Δ)...; elem_size, η, mesh_kw...)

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

# ---- stress-test cases ----
const MESHES = [:cyl_tet, :cyl_hex, :box_tet, :box_hex, :obs_cylinder, :blob_dome, :blob_lumpy]
const PROBES = [("flat", FlatProbe(), nothing),
                ("sphere_R25", SphereProbe(25.0), (25.0, 25.0, 25.0)),
                ("sphere_R12.5", SphereProbe(12.5), (12.5, 12.5, 12.5)),
                ("ellipsoid_30x15x15", EllipsoidProbe(30.0, 15.0, 15.0), (30.0, 15.0, 15.0))]
# force rows (z, x, y) as fractions of the force scale
const FORCES = [("z", [-1.0, 0.0, 0.0]), ("z_x10", [-1.0, 0.1, 0.0]), ("z_xy10", [-1.0, 0.1, -0.1]),
                ("z_x30", [-1.0, 0.3, 0.0])]
const FREE_TOP = (:obs_cylinder, :blob_dome, :blob_lumpy)
const _BLOBS = Dict{Symbol,Stokes}()
# slip on the probe and the table, and the force scale, of the current run
const DEFAULT_SLIP = (βc=PAPER1.β, βb=PAPER1.β, F=PAPER1.F)
const SLIP = Ref(DEFAULT_SLIP)

# Runs `f` with `SLIP[] = slip`, then puts the default back, so a later `setup` in the session does not inherit it.
function with_slip(f, slip)
    SLIP[] = slip
    try
        return f()
    finally
        SLIP[] = DEFAULT_SLIP
    end
end

function stokes_for(mesh::Symbol, n, cp; control=_CTL3, nz=6)
    T = n * PAPER1.dt
    tet = (:Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
    hex = (:Hex, 2, 3, :Hex, 1, 1, :Hex, 2)
    if mesh in (:cyl_tet, :cyl_hex, :box_tet, :box_hex)
        geom = mesh in (:cyl_tet, :cyl_hex) ? Cylinder(PAPER1.r, PAPER1.h) : Cuboid(50.0, 50.0, PAPER1.h)
        el = mesh in (:cyl_tet, :box_tet) ? tet : hex
        return def_problem(geom, nz, PAPER1.η, el..., SLIP[].βb, cp, control, "constant", T, PAPER1.dt;
                           GMESH_MESH=el === tet, β_top=[SLIP[].βc])
    end
    # one Gmsh mesh per free-top shape for the whole test (Gmsh's mesh can depend on the folder)
    base = get!(() -> blob_stokes(mesh, mesh === :obs_cylinder ? 5.0 : 4.0, PAPER1.η), _BLOBS, mesh)
    m = deepcopy(base)
    return m, probe_scene(m, SLIP[].βb, cp, control, PAPER1.dt; βc=SLIP[].βc)
end

# The model with the probe pressed in to its start depth; returns (model, scene, x_p or nothing, d0). `control` is
# the control of the scene's three rows (z, x, y), `nz` the Gmsh cylinder/box resolution, `centre` (x, y) the
# probe's axis (default: the top face's centre, or the blob's apex).
function setup(mesh, probe, R, n, frac; control=_CTL3, centre=nothing, nz=6)
    cp = repeat(SLIP[].F .* frac, 1, n)
    model, scene = stokes_for(mesh, n, cp; control, nz)
    X = model.mesh_u.initial_state
    free = mesh in FREE_TOP
    surf = free ? model.mesh_u.side_nodes : unique(vec(model.mesh_u.IEN_top))
    # the highest point: the top face's centre on flat tops, the apex on a blob
    k = mesh in (:blob_dome, :blob_lumpy) ? surf[argmax(X[3, surf])] : 0
    mean_xy = [sum(X[1, surf]) / length(surf), sum(X[2, surf]) / length(surf)]
    c0 = centre !== nothing ? collect(centre) : k > 0 ? X[1:2, k] : mean_xy
    ztop = k > 0 ? X[3, k] : maximum(X[3, surf])
    if free
        cz = R === nothing ? 0.0 : R[3]
        d0 = mesh === :obs_cylinder ? (R === nothing ? 0.3 : cz * (1 - sqrt(1 - PAPER1.a0^2 / min(R[1], R[2])^2))) : 1.5
        x_p = [c0[1], c0[2], ztop + cz - d0]
        indent_free!(model, probe, x_p, mesh)
        return model, scene, x_p, d0
    end
    R === nothing && return model, scene, nothing, 0.0
    a, b, c = R
    d0 = c * (1 - sqrt(1 - PAPER1.a0^2 / min(a, b)^2))
    x_p = [c0[1], c0[2], ztop + c - d0]
    indent_mesh!(model, probe, x_p)      # the start set is the nodes on the probe: whole faces are not needed
    return model, scene, x_p, d0
end

_probe(pname) = only(filter(p -> p[1] == pname, PROBES))
_force(fname) = only(filter(f -> f[1] == fname, FORCES))[2]
