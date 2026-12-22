using LinearAlgebra

# Rigid probes of arbitrary shape, each given by a level set φ_p(y) of the position y = x - x_p
# relative to the probe's reference point x_p: φ_p < 0 inside the probe, φ_p = 0 on its surface.
# Only the zero level set and the sign matter. The contact normal n = -∇φ_p/|∇φ_p| points into
# the probe, i.e. it is the material's outward normal on the contact boundary Γ_c.
# Formulation: probe_arbitrary_surface.pdf (owner's notes, 16 Dec 2026), Section 1.2.

"""
    AbstractProbe

A rigid probe that translates without rotating. Concrete probes: `FlatProbe`, `SphereProbe`,
`EllipsoidProbe`. Each defines `probe_level_set`, `probe_gradient` and `probe_hessian` of the
position relative to the probe's reference point `x_p`.
"""
abstract type AbstractProbe end

"""
    FlatProbe()

Flat plate whose contact plane passes through `x_p`, material below: φ_p(y) = -y_z, n = e_z.
paper 1's top plate.
"""
struct FlatProbe <: AbstractProbe end

"""
    SphereProbe(R)

Sphere of radius `R` (mm) centred at `x_p`: φ_p(y) = |y| - R, n = -y/|y|. Its normal lines all
pass through the centre, so the normal tractions exert no moment about `x_p`.
"""
struct SphereProbe <: AbstractProbe
    R::Float64
    function SphereProbe(R::Real)
        R > 0 || throw(ArgumentError("the sphere radius must be positive, got $R"))
        return new(Float64(R))
    end
end

"""
    EllipsoidProbe(a, b, c)

Ellipsoid with semi-axes `a`, `b`, `c` (mm) along x, y, z, centred at `x_p`: φ_p(y) = yᵀQy - 1,
Q = diag(a⁻², b⁻², c⁻²). With `a == b` it is a spheroid, a surface of revolution about the vertical.
"""
struct EllipsoidProbe <: AbstractProbe
    a::Float64
    b::Float64
    c::Float64
    function EllipsoidProbe(a::Real, b::Real, c::Real)
        all(>(0), (a, b, c)) || throw(ArgumentError("the semi-axes must be positive, got ($a, $b, $c)"))
        return new(Float64(a), Float64(b), Float64(c))
    end
end

"""
    RoundedBoxProbe(half, radius; yaw=0.0)

Cuboid with rounded edges and corners, centred at `x_p`: half sizes `half` (mm) along its own axes x, y,
z, edges and corners rounded with `radius` (mm), turned by `yaw` (rad) about the vertical. φ_p is the exact
signed distance, so the closest point is y - φ∇φ. A gripper finger: x is its closing axis, y its width, z its
height.
"""
struct RoundedBoxProbe <: AbstractProbe
    half::Vector{Float64}
    radius::Float64
    yaw::Float64
    R::Matrix{Float64}
    function RoundedBoxProbe(half::AbstractVector, radius::Real; yaw::Real=0.0)
        length(half) == 3 || throw(ArgumentError("three half sizes needed, got $(length(half))"))
        radius >= 0 && all(>=(radius), half) && all(>(0), half) ||
            throw(ArgumentError("need half sizes ≥ radius ≥ 0, got $half and $radius"))
        c, s = cos(yaw), sin(yaw)
        return new(Vector{Float64}(half), Float64(radius), Float64(yaw), [c -s 0.0; s c 0.0; 0.0 0.0 1.0])
    end
end

# The box's signed distance at y: (φ, ∇φ, H), from its own frame. q = |x| - (b - r): with every q_i ≤ 0 the
# point is inside the core box (nearest face, H = 0); else the distance to the core box minus r.
function _rounded_box(p::RoundedBoxProbe, y::AbstractVector)
    x = p.R' * y
    sg = [xi < 0 ? -1.0 : 1.0 for xi in x]
    q = abs.(x) .- (p.half .- p.radius)
    if all(<=(0), q)
        k = argmax(q)
        g = zeros(3)
        g[k] = sg[k]
        return q[k] - p.radius, p.R * g, zeros(3, 3)
    end
    o = max.(q, 0.0)
    no = norm(o)
    ô = o ./ no
    S = Diagonal(sg)
    PA = Diagonal(Float64.(q .> 0))
    H = S * (PA - ô * ô') * S ./ no
    return no - p.radius, p.R * (S * ô), p.R * H * p.R'
end

"""
    ProbeContact(probe; x_p=nothing, faces=nothing, nodes=nothing)

A probe in place of the top plate, for a scenario (`SqueezeFlow`'s `probe`): its shape, its
initial reference point `x_p` (mm; `nothing` = the default of `simulate_probe`, flat probe only)
and its initial contact set (`nodes`, else the nodes of `faces`, else the nodes on the probe at
the start; see `simulate_probe`). With `scene.probe` set, the fits (`fit_model`,
`estimate_window`, `predict_window`) run `simulate_probe`. `estimate_window` moves `x_p` to where
the probe ended and keeps that run's final contact set, so the next window starts from the
committed mesh with the probe on it.

# Arguments
- `probe::AbstractProbe`: Probe shape.
- `x_p`: Initial reference point (see `simulate_probe`).
- `faces`: Initial contact faces (columns of `mdl.mesh_u.IEN_top`).
- `nodes`: Initial contact nodes (global node numbers); take precedence over `faces`.
"""
mutable struct ProbeContact
    probe::AbstractProbe
    x_p::Union{Nothing,Vector{Float64}}
    faces::Union{Nothing,Vector{Int}}
    nodes::Union{Nothing,Vector{Int}}
    x_end::Union{Nothing,Vector{Float64}}      # probe position at the end of the last run
    nodes_run::Union{Nothing,Vector{Int}}      # contact nodes at the end of the last run
end
ProbeContact(probe::AbstractProbe; x_p=nothing, faces=nothing, nodes=nothing) =
    ProbeContact(probe, x_p === nothing ? nothing : Vector{Float64}(x_p),
                 faces === nothing ? nothing : Vector{Int}(faces),
                 nodes === nothing ? nothing : Vector{Int}(nodes), nothing, nothing)

"""
    probe_level_set(probe::AbstractProbe, y) -> Float64

φ_p at the position `y` relative to the probe's reference point (negative inside the probe).
"""
probe_level_set(::FlatProbe, y::AbstractVector) = -y[3]
probe_level_set(p::SphereProbe, y::AbstractVector) = norm(y) - p.R
probe_level_set(p::EllipsoidProbe, y::AbstractVector) = (y[1] / p.a)^2 + (y[2] / p.b)^2 + (y[3] / p.c)^2 - 1
probe_level_set(p::RoundedBoxProbe, y::AbstractVector) = _rounded_box(p, y)[1]

"""
    probe_gradient(probe::AbstractProbe, y) -> Vector{Float64}

∇φ_p at `y` (relative to the probe's reference point).
"""
probe_gradient(::FlatProbe, y::AbstractVector) = [0.0, 0.0, -1.0]
probe_gradient(::SphereProbe, y::AbstractVector) = Vector{Float64}(y) ./ norm(y)
probe_gradient(p::EllipsoidProbe, y::AbstractVector) = 2 .* [y[1] / p.a^2, y[2] / p.b^2, y[3] / p.c^2]
probe_gradient(p::RoundedBoxProbe, y::AbstractVector) = _rounded_box(p, y)[2]

"""
    probe_hessian(probe::AbstractProbe, y) -> Matrix{Float64}

∇∇φ_p at `y` (relative to the probe's reference point).
"""
probe_hessian(::FlatProbe, y::AbstractVector) = zeros(3, 3)
function probe_hessian(::SphereProbe, y::AbstractVector)
    r = norm(y)
    ŷ = y ./ r
    return (I - ŷ * ŷ') ./ r
end
probe_hessian(p::EllipsoidProbe, y::AbstractVector) = Matrix(Diagonal(2 .* [p.a^-2, p.b^-2, p.c^-2]))
probe_hessian(p::RoundedBoxProbe, y::AbstractVector) = _rounded_box(p, y)[3]

"""
    probe_normal(probe::AbstractProbe, y) -> Vector{Float64}

Unit normal n = -∇φ_p/|∇φ_p| at `y` (relative to the probe's reference point): into the probe,
the outward normal of the material in contact.
"""
function probe_normal(probe::AbstractProbe, y::AbstractVector)
    g = probe_gradient(probe, y)
    return g ./ (-norm(g))
end

# Height of the probe's lower surface above x_p at the horizontal offset (dx, dy), or nothing
# outside its footprint. Used to fit a flat-topped mesh to a curved probe (`indent_mesh!`).
_lower_surface(::FlatProbe, dx, dy) = 0.0
function _lower_surface(p::SphereProbe, dx, dy)
    s = p.R^2 - dx^2 - dy^2
    return s < 0 ? nothing : -sqrt(s)
end
function _lower_surface(p::EllipsoidProbe, dx, dy)
    s = 1 - (dx / p.a)^2 - (dy / p.b)^2
    return s < 0 ? nothing : -p.c * sqrt(s)
end

"""
    indent_mesh!(mdl::Stokes, probe::AbstractProbe, x_p; tol=1e-9) -> Vector{Int}

Fit the flat top face of `mdl`'s meshes to a curved probe whose reference point is at `x_p`, as
if the probe had been pressed in: every node under the probe's footprint moves down by the
probe's depth below the top plane there, scaled linearly from the full depth at the top to zero
at the bottom plane. The moved mesh becomes the initial state (`update_initial_state!`), so
`simulate_probe` starts from it. Returns the contact faces: the columns of `mesh_u.IEN_top`
whose nodes all lie on the probe (|φ_p| ≤ `tol` relative to the probe's size).

`simulate_probe` needs no faces: by default it takes every boundary node on the probe at the
start, and nodes that enter the probe later join the contact set. A flat probe needs no
indentation: all top faces are in contact.

# Arguments
- `mdl::Stokes`: Model whose meshes share the node numbering of `mesh_u` (the usual set-up).
- `probe::AbstractProbe`: The probe.
- `x_p`: Probe reference point (mm), e.g. a sphere's centre, below which the probe dips into
  the top plane.
- `tol::Real`: Relative tolerance of the on-surface test.

# Returns
- `Vector{Int}`: Indices of the contact faces among the columns of `mdl.mesh_u.IEN_top`.
"""
function indent_mesh!(mdl::Stokes, probe::AbstractProbe, x_p::AbstractVector; tol::Real=1e-9)
    X_old = copy(mdl.mesh_u.initial_state)
    X = copy(X_old)
    top = unique(vec(mdl.mesh_u.IEN_top))
    btm = unique(vec(mdl.mesh_u.IEN_bottom))
    z_top = maximum(X[3, top])
    z_btm = minimum(X[3, btm])
    for k in axes(X, 2)
        s = _lower_surface(probe, X[1, k] - x_p[1], X[2, k] - x_p[2])
        s === nothing && continue
        depth = z_top - (x_p[3] + s)
        depth > 0 || continue
        X[3, k] -= depth * (X[3, k] - z_btm) / (z_top - z_btm)
    end
    for mesh in (mdl.mesh_u, mdl.mesh_x)
        update_initial_state!(mesh, X)
    end
    _move_pressure_nodes!(mdl, X_old, X)
    return contact_faces(mdl, probe, x_p; tol=tol)
end

# Move the pressure mesh's nodes with the velocity mesh's nodes at the same initial position
# (they are its corner nodes), after `indent_mesh!` moved those from X_old to X_new.
function _move_pressure_nodes!(mdl::Stokes, X_old::Matrix{Float64}, X_new::Matrix{Float64})
    rnd(c) = round(c, digits=6) + 0.0          # + 0.0 turns -0.0 into 0.0 (a different Dict key)
    key(x) = (rnd(x[1]), rnd(x[2]), rnd(x[3]))
    index = Dict(key(view(X_old, :, k)) => k for k in axes(X_old, 2))
    Xp = copy(mdl.mesh_p.initial_state)
    for k in axes(Xp, 2)
        j = get(index, key(view(Xp, :, k)), 0)
        j == 0 && throw(ArgumentError("pressure node $k is not a velocity node"))
        Xp[:, k] = view(X_new, :, j)
    end
    update_initial_state!(mdl.mesh_p, Xp)
    return nothing
end

"""
    contact_faces(mdl::Stokes, probe::AbstractProbe, x_p; tol=1e-9) -> Vector{Int}

The columns of `mdl.mesh_u.IEN_top` whose nodes all lie on the probe surface (|φ_p|/|∇φ_p| ≤
`tol` times the probe's size) at the current geometry. All top faces for a `FlatProbe` through
the top plane.
"""
function contact_faces(mdl::Stokes, probe::AbstractProbe, x_p::AbstractVector; tol::Real=1e-9)
    X = mdl.mesh_x.NodeList
    IEN_top = mdl.mesh_u.IEN_top
    L = _probe_size(probe)
    on_probe(k) = begin
        y = X[:, k] .- x_p
        abs(probe_level_set(probe, y)) / norm(probe_gradient(probe, y)) <= tol * L
    end
    return [f for f in axes(IEN_top, 2) if all(on_probe, view(IEN_top, :, f))]
end

"""
    _closest_point(probe::AbstractProbe, y) -> (z, J)

Closest point `z` on the probe surface φ_p = 0 to the position `y` (both relative to the probe's
reference point), and its Jacobian J = ∂z/∂y. From z + t∇φ(z) = y, φ(z) = 0:
J = A⁻¹ - A⁻¹ggᵀA⁻¹/(gᵀA⁻¹g), A = I + tH(z), g = ∇φ(z). Closed forms for the plane and the sphere;
Newton for any other level set (from the radial guess, for points near the surface).
"""
function _closest_point(::FlatProbe, y::AbstractVector)
    return [y[1], y[2], 0.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0]
end
function _closest_point(p::SphereProbe, y::AbstractVector)
    r = norm(y)
    ŷ = y ./ r
    return p.R .* ŷ, (p.R / r) .* (I - ŷ * ŷ')
end
function _closest_point(p::RoundedBoxProbe, y::AbstractVector)
    φ, g, H = _rounded_box(p, y)
    return y .- φ .* g, I - g * g' - φ .* H
end
function _closest_point(probe::AbstractProbe, y::AbstractVector; maxiter::Int=50)
    L = _probe_size(probe)
    # radial guess: along the ray from x_p, by the secant of φ (exact for a sphere)
    z = Vector{Float64}(y)
    for _ in 1:maxiter
        φ, g = probe_level_set(probe, z), probe_gradient(probe, z)
        δ = φ / dot(g, z ./ norm(z))
        z .-= δ .* (z ./ norm(z))
        abs(δ) <= 1e-15 * L && break
    end
    t = dot(y .- z, probe_gradient(probe, z)) / sum(abs2, probe_gradient(probe, z))
    converged = false
    for _ in 1:maxiter
        g, H = probe_gradient(probe, z), probe_hessian(probe, z)
        res = vcat(z .+ t .* g .- y, probe_level_set(probe, z))
        Jac = [I + t .* H g; g' 0.0]
        δ = Jac \ res
        z .-= δ[1:3]
        t -= δ[4]
        if norm(δ[1:3]) <= 1e-14 * L
            converged = true
            break
        end
    end
    converged || throw(ErrorException("closest point on the probe did not converge from $y"))
    g = probe_gradient(probe, z)
    Ainv = inv(I + t .* probe_hessian(probe, z))
    Ag = Ainv * g
    return z, Ainv .- (Ag * Ag') ./ dot(g, Ag)
end

_probe_size(::FlatProbe) = 1.0
_probe_size(p::SphereProbe) = p.R
_probe_size(p::EllipsoidProbe) = max(p.a, p.b, p.c)
_probe_size(p::RoundedBoxProbe) = maximum(p.half)
