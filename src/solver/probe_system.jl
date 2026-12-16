using LinearAlgebra
using SparseArrays

# A rigid probe of arbitrary shape pressed into the Stokes material, in the multiplier form of
# probe_arbitrary_surface.pdf (Sections 3 and 6-8). The material equations
#
#     M0 z = G u_p,   z = [a_0; p; λ],   M0 = [C0'AC0  C0'B'  C0'Bc'; BC0  0  0; BcC0  0  0]
#
# have the nodal velocities a = C0 a_0 (only the table's u_z = 0 eliminated; the contact nodes keep
# all three components), the pressure p and one multiplier λ_k per contact node, the normal
# traction that enforces n_k·a_k = n_k·u_p (Bc = -blockdiag(n_kᵀ)). A = η K̄ + S_b + S with the
# probe slip in its nodal form S = β_c P̂ M_Γ P̂ (P̂ = blockdiag(I - n_k n_kᵀ), exact probe normals at
# the nodes; on a flat probe this is the top plate's slip matrix). G = [C0'SE; 0; BcE], E putting
# u_p on every contact node. The three unit responses Z = M0⁻¹G give the 3×3 resistance matrix
# C = E'SE - G'Z, F = C u_p, and every control mode is algebra on C (mixed per direction).
#
# M0 does not contain u_p, so one factorization serves force, velocity and mixed control. The
# pattern is fixed for a given contact set; the normals only change values.

"""
    ProbeSystem

Material system `M0` of a probe in contact with the Stokes material, on a fixed sparsity
pattern for one contact set, with its unit responses. Build it with `_probe_system`.
"""
mutable struct ProbeSystem
    K::SparseMatrixCSC{Float64,Int}       # M0 at the current geometry
    visc_ptr::Vector{Int32}               # gather lists of the element matrices (as SqueezeSystem)
    visc_src::Vector{Int32}
    div_ptr::Vector{Int32}
    div_src::Vector{Int32}
    btm_pos::Vector{Int}                  # K.nzval index of each bottom-slip entry
    pos_slip_btm::Matrix{Int}             # (2nS², faces) -> index into btm_nz
    btm_nz::Vector{Float64}               # bottom slip per unit β_b
    cnodes::Vector{Int}                   # contact nodes (global node numbers)
    cfaces::Matrix{Int}                   # (nS, nfc) contact faces, global node numbers
    pairs::Matrix{Int}                    # (2, npair) local contact nodes (a, b) sharing a contact face
    pair_of::Array{Int,3}                 # (nS, nS, nfc) pair index of face nodes (a, b)
    pos_S::Matrix{Int}                    # (9, npair) K.nzval index of (dof i of a, dof j of b), 0 = none
    pos_λ::Array{Int,3}                   # (3, nc, 2) K.nzval index of (dof i of node k, λ_k), mirror
    m::Vector{Float64}                    # contact-face mass ∫N_a N_b dΓ per pair
    normals::Matrix{Float64}              # (3, nc) probe normals at the contact nodes
    G::Matrix{Float64}                    # (n, 3) right-hand sides of the unit probe velocities
    ESE::Matrix{Float64}                  # E'SE (3 × 3)
    Z::Matrix{Float64}                    # (n, 3) unit responses M0 Z = G
    Ke_visc::Matrix{Float64}              # element matrices (as SqueezeSystem)
    Ke_div::Matrix{Float64}
    lu::Union{Nothing,_Pardiso,_Umfpack}
    nf::Int                               # velocity unknowns a_0
    np::Int                               # pressure unknowns
    nc::Int                               # contact nodes (multipliers)
    node_dofs::Matrix{Int}                # (3, nNodes) unknown of each nodal velocity, 0 = eliminated
    β_c::Float64                          # probe slip S was last assembled with
    scratch::Vector{Tuple{Matrix{Float64},Array{Float64,3},Array{Float64,3}}}
end

"""
    _probe_system(mdl::Stokes, scene::SqueezeFlow, faces) -> ProbeSystem

Pattern and position maps of the probe system for the contact faces `faces` (columns of
`mdl.mesh_u.IEN_top`). The boundary conditions are the scene's, except that the top face's
normal velocity is free: on the contact faces the multipliers impose it.
"""
function _probe_system(mdl::Stokes, scene::SqueezeFlow, faces::AbstractVector{Int})
    IEN::Matrix{Int} = mdl.mesh_u.IEN
    ID::Matrix{Int} = mdl.mesh_u.ID
    IEN_top::Matrix{Int} = mdl.mesh_u.IEN_top
    IEN_bottom::Matrix{Int} = mdl.mesh_u.IEN_bottom
    IEN_p::Matrix{Int} = mdl.mesh_p.IEN
    nDof = mdl.nDof_u
    nDof == 3 || throw(ArgumentError("the probe needs a 3D model, got $nDof velocity components"))
    nU, ne = size(IEN)
    nP = size(IEN_p, 1)
    nS = size(IEN_top, 1)
    isempty(faces) && throw(ArgumentError("no contact face"))

    # free velocity unknowns: the scene's, plus the top face's normal components (the top plate's
    # lifting q_top), which the contact multipliers constrain instead
    C_uc = sparse(scene.C_uc)
    red = zeros(Int, size(C_uc, 1))
    rows, cols, _ = findnz(C_uc)
    red[rows] .= cols
    nf = size(C_uc, 2)
    for g in sort(findnz(sparse(scene.q_d[:top])[:])[1])
        nf += 1
        red[g] = nf
    end
    np = mdl.mesh_p.nNodes
    node_dofs = [red[ID[i, a]] for i in 1:nDof, a in axes(ID, 2)]

    cfaces = IEN_top[:, faces]
    cnodes = sort(unique(vec(cfaces)))
    nc = length(cnodes)
    local_of = Dict(k => i for (i, k) in enumerate(cnodes))
    iλ(k) = nf + np + k
    n = nf + np + nc

    ru = reshape([red[ID[i, IEN[a, e]]] for i in 1:nDof, a in 1:nU, e in 1:ne], nDof * nU, ne)
    rp = IEN_p .+ nf
    Is = Int[]; Js = Int[]
    for e in 1:ne
        for c in ru[:, e], r in ru[:, e]
            r != 0 && c != 0 && (push!(Is, r); push!(Js, c))
        end
        for k in rp[:, e], r in ru[:, e]
            r != 0 && (push!(Is, r, k); push!(Js, k, r))
        end
    end
    for (k, node) in enumerate(cnodes), i in 1:nDof
        r = node_dofs[i, node]
        r != 0 && (push!(Is, r, iλ(k)); push!(Js, iλ(k), r))
    end
    # contact node pairs sharing a face (inside the element pattern, listed for safety)
    pair_index = Dict{Tuple{Int,Int},Int}()
    pair_of = zeros(Int, nS, nS, length(faces))
    for f in axes(cfaces, 2), b in 1:nS, a in 1:nS
        key = (local_of[cfaces[a, f]], local_of[cfaces[b, f]])
        pair_of[a, b, f] = get!(pair_index, key, length(pair_index) + 1)
    end
    pairs = zeros(Int, 2, length(pair_index))
    for ((a, b), q) in pair_index
        pairs[1, q], pairs[2, q] = a, b
        for j in 1:nDof, i in 1:nDof
            r, c = node_dofs[i, cnodes[a]], node_dofs[j, cnodes[b]]
            r != 0 && c != 0 && (push!(Is, r); push!(Js, c))
        end
    end
    K = sparse(Is, Js, ones(length(Is)), n, n)

    nUd = nDof * nU
    pos_visc = zeros(Int, nUd^2, ne)
    pos_div = zeros(Int, nP * nUd, ne, 2)
    for e in 1:ne
        for j in 1:nUd, i in 1:nUd
            pos_visc[(j-1)*nUd + i, e] = _nz_index(K, ru[i, e], ru[j, e])
        end
        for l in 1:nUd, k in 1:nP
            pos_div[(l-1)*nP + k, e, 1] = _nz_index(K, ru[l, e], rp[k, e])
            pos_div[(l-1)*nP + k, e, 2] = _nz_index(K, rp[k, e], ru[l, e])
        end
    end
    src_visc = zeros(Int, nUd^2, ne)
    for e in 1:ne, c in 1:nUd, r in 1:nUd
        upper = div(r - 1, nDof) <= div(c - 1, nDof)
        src_visc[(c-1)*nUd + r, e] = (e - 1) * nUd^2 + (upper ? (c-1)*nUd + r : (r-1)*nUd + c)
    end

    # bottom slip on the tangential (x, y) components, compacted as in SqueezeSystem
    pos_btm = zeros(Int, 2nS^2, size(IEN_bottom, 2))
    for f in axes(IEN_bottom, 2), i in 1:2, b in 1:nS, a in 1:nS
        r = red[ID[i, IEN_bottom[a, f]]]
        c = red[ID[i, IEN_bottom[b, f]]]
        pos_btm[((i-1)*nS + (b-1))*nS + a, f] = _nz_index(K, r, c)
    end
    btm_pos = sort(unique(filter(!=(0), vec(pos_btm))))
    btm_index = zeros(Int, length(K.nzval))
    btm_index[btm_pos] = eachindex(btm_pos)
    pos_slip_btm = map(p -> p == 0 ? 0 : btm_index[p], pos_btm)

    pos_S = zeros(Int, 9, size(pairs, 2))
    for q in axes(pairs, 2), j in 1:3, i in 1:3
        pos_S[(j-1)*3 + i, q] = _nz_index(K, node_dofs[i, cnodes[pairs[1, q]]],
                                          node_dofs[j, cnodes[pairs[2, q]]])
    end
    pos_λ = zeros(Int, 3, nc, 2)
    for (k, node) in enumerate(cnodes), i in 1:3
        pos_λ[i, k, 1] = _nz_index(K, node_dofs[i, node], iλ(k))
        pos_λ[i, k, 2] = _nz_index(K, iλ(k), node_dofs[i, node])
    end

    nzv = length(K.nzval)
    return ProbeSystem(K, _gather_lists(pos_visc, nzv; src_of=src_visc)..., _gather_lists(pos_div, nzv)...,
                       btm_pos, pos_slip_btm, zeros(length(btm_pos)),
                       cnodes, cfaces, pairs, pair_of, pos_S, pos_λ,
                       zeros(size(pairs, 2)), zeros(3, nc), zeros(n, 3), zeros(3, 3), zeros(n, 3),
                       zeros(nUd^2, ne), zeros(nP * nUd, ne), nothing, nf, np, nc, node_dofs, 0.0,
                       Tuple{Matrix{Float64},Array{Float64,3},Array{Float64,3}}[])
end

# Scalar mass ∫ N_a N_b dΓ of the contact faces, per node pair, at the current geometry X.
function _contact_face_mass!(m::Vector{Float64}, pair_of::Array{Int,3}, cfaces::Matrix{Int},
                             X::Matrix{Float64},
                             N_gp::Vector{Vector{Float64}}, ΔN_gp::Vector{Matrix{Float64}},
                             wpoints::Vector{Float64})
    fill!(m, 0.0)
    nS = size(cfaces, 1)
    @inbounds for f in axes(cfaces, 2), gp in eachindex(wpoints)
        ΔN = ΔN_gp[gp]
        t1x = t1y = t1z = t2x = t2y = t2z = 0.0
        for a in 1:nS
            k = cfaces[a, f]
            t1x += X[1,k]*ΔN[a,1]; t1y += X[2,k]*ΔN[a,1]; t1z += X[3,k]*ΔN[a,1]
            t2x += X[1,k]*ΔN[a,2]; t2y += X[2,k]*ΔN[a,2]; t2z += X[3,k]*ΔN[a,2]
        end
        w = wpoints[gp] * sqrt((t1y*t2z - t1z*t2y)^2 + (t1z*t2x - t1x*t2z)^2 + (t1x*t2y - t1y*t2x)^2)
        N = N_gp[gp]
        for b in 1:nS, a in 1:nS
            m[pair_of[a, b, f]] += w * N[a] * N[b]
        end
    end
    return m
end

# β_c m_q P_a P_b: the slip block S_ab of pair q.
function _slip_block(sys::ProbeSystem, q::Int, β_c::Real)
    na, nb = view(sys.normals, :, sys.pairs[1, q]), view(sys.normals, :, sys.pairs[2, q])
    return (β_c * sys.m[q]) .* ((I - na * na') * (I - nb * nb'))
end

"""
    _assemble_probe_system!(sys, mdl, cache, probe, x_p, η, β_b, β_c)

Assemble M0, G and E'SE at the current geometry `mdl.mesh_x.NodeList`, with the probe's
reference point at `x_p`, viscosity `η`, table slip `β_b` and probe slip `β_c`.
"""
function _assemble_probe_system!(sys::ProbeSystem, mdl::Stokes, cache::StokesBasisCache,
                                 probe::AbstractProbe,
                                 x_p::AbstractVector, η::Real, β_b::Real, β_c::Real)
    _volume_matrices!(sys, mdl, cache)
    _gather_all!(sys, η)
    nzval = sys.K.nzval
    X::Matrix{Float64} = mdl.mesh_x.NodeList
    N_s_gp, ΔN_s_gp, _, _, _, _, wpoints = cache.bf_surface

    fill!(sys.btm_nz, 0.0)
    _slip_faces!(sys.btm_nz, sys.pos_slip_btm, mdl.mesh_x.IEN_bottom, X, N_s_gp, ΔN_s_gp, wpoints)
    @inbounds for (i, p) in enumerate(sys.btm_pos)
        nzval[p] += β_b * sys.btm_nz[i]
    end

    _contact_face_mass!(sys.m, sys.pair_of, sys.cfaces, X, N_s_gp, ΔN_s_gp, wpoints)
    for (k, node) in enumerate(sys.cnodes)
        sys.normals[:, k] = probe_normal(probe, view(X, :, node) .- x_p)
    end
    G, ESE = sys.G, sys.ESE
    fill!(G, 0.0)
    fill!(ESE, 0.0)
    for q in axes(sys.pairs, 2)
        S_ab = _slip_block(sys, q, β_c)
        node_a = sys.cnodes[sys.pairs[1, q]]
        for j in 1:3, i in 1:3
            p = sys.pos_S[(j-1)*3 + i, q]
            p != 0 && (nzval[p] += S_ab[i, j])
        end
        for i in 1:3
            r = sys.node_dofs[i, node_a]
            r != 0 && (@views G[r, :] .+= S_ab[i, :])     # (S E)_a = Σ_b S_ab
        end
        ESE .+= S_ab
    end
    iλ0 = sys.nf + sys.np
    for k in 1:sys.nc, i in 1:3
        v = -sys.normals[i, k]
        sys.pos_λ[i, k, 1] != 0 && (nzval[sys.pos_λ[i, k, 1]] = v)
        sys.pos_λ[i, k, 2] != 0 && (nzval[sys.pos_λ[i, k, 2]] = v)
        G[iλ0 + k, i] = v                                 # Bc E e_i = -n_k·e_i
    end
    sys.β_c = β_c
    return sys
end

# Unit responses M0 Z = G (direct solve plus iterative refinement) and C = E'SE - G'Z.
function _probe_unit_responses!(sys::ProbeSystem; tol::Real=1e-12, max_rounds::Int=5)
    sys.lu === nothing && (sys.lu = _sparse_lu(sys.K))
    _factorize!(sys.lu, sys.K)
    for k in 1:3
        _probe_solve!(view(sys.Z, :, k), sys, view(sys.G, :, k); tol=tol, max_rounds=max_rounds)
    end
    return sys.ESE - sys.G' * sys.Z
end

# Nodal velocities (3 × nNodes) of z = [a_0; p; λ].
function _probe_nodal_velocity(sys::ProbeSystem, z::AbstractVector{Float64})
    v = zeros(size(sys.node_dofs))
    @inbounds for i in eachindex(v, sys.node_dofs)
        k = sys.node_dofs[i]
        k != 0 && (v[i] = z[k])
    end
    return v
end

# Forces of the probe on the contact nodes, f_k = λ_k n_k - Σ_b S_kb (v_b - u_p) (3 × nc).
function _probe_nodal_forces(sys::ProbeSystem, v::Matrix{Float64}, λ::AbstractVector, u_p::AbstractVector)
    f = sys.normals .* λ'
    for q in axes(sys.pairs, 2)
        a, b = sys.pairs[1, q], sys.pairs[2, q]
        @views f[:, a] .-= _slip_block(sys, q, sys.β_c) * (v[:, sys.cnodes[b]] .- u_p)
    end
    return f
end

# Probe directions x, y, z are the scene's rows t1, t2, n of cParam and control.
const _PROBE_ROW = (2, 3, 1)

"""
    simulate_probe(mdl, scene, probe; x_p, faces=nothing, sensitivities=false, frozen_geometry=false)

Time-step a rigid probe of arbitrary shape (`FlatProbe`, `SphereProbe`, `EllipsoidProbe`) pressed
into the Stokes material: the extension of the top plate of `simulate` to any probe shape
(probe_arbitrary_surface.pdf). The probe translates without rotating; each direction is driven
by `scene.cParam` and `scene.control` as the top plate is (rows n, t1, t2 = z, x, y): under
`"force"` the row is the force the probe exerts on the material in that direction (pushing down
is negative), under `"velocity"` the probe velocity. Mixed control per direction is allowed. A
vector `cParam` drives z only and holds the probe horizontally, as for the plate.

On the contact faces the material does not penetrate the probe (n·u = n·u_p, imposed by one
multiplier per contact node: the normal traction λ) and slips along it with traction
-β_c P(u - u_p), β_c = `scene.β_top` (or `scene.β`); the table as in `simulate`. The probe's
moment about `x_p` is the reaction of its rotation lock, an output. The contact set is fixed
(default: the top faces on the probe at the start, `contact_faces`); fit a flat-topped mesh to a
curved probe first with `indent_mesh!`.

Each step assembles the material system on the current geometry, factorizes it once, solves the
three unit responses and the 3 × 3 resistance matrix C (F = C u_p), resolves the control, and
moves the mesh and the probe by forward Euler. With `sensitivities`, the derivatives with respect
to θ = [η, β_c, β_b] (or [η, β] when `scene.β_top` is empty and one β is both slips) follow with
one extra solve per parameter on the step's factorization; they are exact over the whole run
(the geometric term of the node and probe positions the parameters moved in earlier steps
included, as in `simulate`). Under bulk viscosity a step's derivative is with respect to that
step's value, so the run's is with respect to a shift of the whole history.

# Arguments
- `mdl::Stokes`: Model (3D) from `def_problem`.
- `scene::SqueezeFlow`: Control history, viscosity law, slips and time grid.
- `probe::AbstractProbe`: Probe shape.
- `x_p`: Initial probe reference point (mm): the plane's point for a `FlatProbe` (default: the
  top face's centroid in x, y at its height), the centre for a sphere or an ellipsoid.
- `faces`: Contact faces (columns of `mdl.mesh_u.IEN_top`); `nothing` = `contact_faces` at the start.
- `sensitivities::Bool`: Compute the parameter sensitivities (default `false`).
- `frozen_geometry::Bool`: Drop the geometric term (paper 1's approximation, exact after one step
  only); default `false`.

# Returns
A named tuple:
- `pos3D`: Node positions (3 × nNodes) before the first step and after each step.
- `velocity`, `pressure`: Nodal velocities (3 × nNodes) and pressures per step.
- `probe_position::Matrix{Float64}`: x_p (3 × (n_steps + 1)).
- `probe_velocity`, `force`, `moment::Matrix{Float64}`: u_p, F = Σ f_k and M = Σ (x_k - x_p) × f_k
  per step (3 × n_steps; x, y, z).
- `contact_pressure::Vector{Vector{Float64}}`: λ per step (negative = compression).
- `resistance::Vector{Matrix{Float64}}`: C per step.
- `contact_nodes::Vector{Int}`: The contact nodes (global numbers), the order of λ.
- `faces::Vector{Int}`: The contact faces used (columns of `mdl.mesh_u.IEN_top`).
- `volume::Vector{Float64}`: Mesh volume before the first step and after each step.
- `sensitivity`: `nothing` without `sensitivities`, else a named tuple over the parameters `θ`
  (symbols, the third index of each array): `pos3D` (3 × nNodes × nθ per instant, as `pos3D`),
  `probe_position` (3 × nθ × (n_steps + 1)), `probe_velocity`, `force` and `moment`
  (3 × nθ × n_steps).
"""
function simulate_probe(mdl::Stokes, scene::SqueezeFlow, probe::AbstractProbe;
                        x_p::Union{Nothing,AbstractVector}=nothing,
                        faces::Union{Nothing,AbstractVector{Int}}=nothing,
                        sensitivities::Bool=false, frozen_geometry::Bool=false)
    reset_model!(mdl)
    if x_p === nothing
        probe isa FlatProbe || throw(ArgumentError("give the probe's reference point x_p"))
        top = unique(vec(mdl.mesh_u.IEN_top))
        X0 = mdl.mesh_x.NodeList
        x_p = [sum(X0[1, top]) / length(top), sum(X0[2, top]) / length(top), maximum(X0[3, top])]
    end
    x_p = Vector{Float64}(x_p)
    faces === nothing && (faces = contact_faces(mdl, probe, x_p))
    cache = StokesBasisCache(mdl)
    sys = _probe_system(mdl, scene, faces)

    η_all, β_all = mdl.η, scene.β
    β_c_all = isempty(scene.β_top) ? β_all : scene.β_top
    bulk = scene.viscosity_type == "bulk_viscosity"
    dt = scene.t_steps
    len_t = length(range(start=dt, stop=scene.sim_time, step=dt))
    size(scene.cParam, 2) >= len_t ||
        throw(DimensionMismatch("cParam has $(size(scene.cParam, 2)) steps, the time grid $len_t"))
    ctrl = [scene.control[_PROBE_ROW[j]] for j in 1:3]
    If = findall(==("force"), ctrl)
    Iu = findall(==("velocity"), ctrl)
    pick(v, it) = bulk && length(v) > 1 ? v[it] : v[1]

    X = copy(mdl.mesh_x.NodeList)
    pos3D = [X]
    velocity = Matrix{Float64}[]
    pressure = Vector{Float64}[]
    probe_position = zeros(3, len_t + 1)
    probe_position[:, 1] = x_p
    probe_velocity = zeros(3, len_t)
    force = zeros(3, len_t)
    moment = zeros(3, len_t)
    contact_pressure = Vector{Float64}[]
    resistance = Matrix{Float64}[]
    volume = [mesh_volume(mdl, cache)]
    prange = (sys.nf + 1):(sys.nf + sys.np)
    λrange = (sys.nf + sys.np + 1):(sys.nf + sys.np + sys.nc)
    if sensitivities
        sens = _ProbeSensitivity(sys, mdl)
        dpos3D = [zeros(size(X)..., 3)]
        dprobe_position = zeros(3, 3, len_t + 1)
        dprobe_velocity = zeros(3, 3, len_t)
        dforce = zeros(3, 3, len_t)
        dmoment = zeros(3, 3, len_t)
    end

    for it in 1:len_t
        η_t, β_t, β_c_t = pick(η_all, it), pick(β_all, it), pick(β_c_all, it)
        _assemble_probe_system!(sys, mdl, cache, probe, x_p, η_t, β_t, β_c_t)
        C = _probe_unit_responses!(sys)
        u_p = zeros(3)
        F_given = zeros(3)
        for j in 1:3
            c = scene.cParam[_PROBE_ROW[j], it]
            ctrl[j] == "force" ? (F_given[j] = c) : (u_p[j] = c)
        end
        if !isempty(If)
            u_p[If] = C[If, If] \ (F_given[If] - C[If, Iu] * u_p[Iu])
        end
        z = sys.Z * u_p
        v = _probe_nodal_velocity(sys, z)
        λ = z[λrange]
        f = _probe_nodal_forces(sys, v, λ, u_p)
        F = vec(sum(f, dims=2))
        M = zeros(3)
        for (k, node) in enumerate(sys.cnodes)
            M .+= cross(X[:, node] .- x_p, f[:, k])
        end

        probe_velocity[:, it] = u_p
        force[:, it] = F
        moment[:, it] = M
        push!(velocity, v)
        push!(pressure, z[prange])
        push!(contact_pressure, λ)
        push!(resistance, C)

        if sensitivities
            _gather_viscous!(sens, sys)
            frozen_geometry || _probe_shape_products!(sens, sys, mdl, cache, v, z[prange], η_t, β_t)
            das = map(1:3) do j
                du, da, dF, dM = _probe_step_derivative(sys, sens, mdl, cache, probe, j, x_p, z, v, λ, f,
                                                        u_p, C, If, β_c_t, !frozen_geometry)
                dprobe_velocity[:, j, it] = du
                dforce[:, j, it] = dF
                dmoment[:, j, it] = dM
                da
            end
            for j in 1:3
                sens.dX[j] .+= dt .* das[j]
            end
            sens.dxp .+= dt .* dprobe_velocity[:, :, it]
            push!(dpos3D, cat(sens.dX..., dims=3))
            dprobe_position[:, :, it + 1] = sens.dxp
        end

        X = X .+ dt .* v
        mdl.mesh_x.NodeList = X
        x_p = x_p .+ dt .* u_p
        probe_position[:, it + 1] = x_p
        push!(pos3D, X)
        push!(volume, mesh_volume(mdl, cache))
    end
    sensitivity = nothing
    if sensitivities
        sensitivity = (; θ=(:η, :β_c, :β_b), pos3D=dpos3D, probe_position=dprobe_position,
                       probe_velocity=dprobe_velocity, force=dforce, moment=dmoment)
        isempty(scene.β_top) && (sensitivity = _tie_slips(sensitivity))
    end
    return (; pos3D, velocity, pressure, probe_position, probe_velocity, force, moment, contact_pressure,
            resistance, contact_nodes=sys.cnodes, faces=collect(faces), volume, sensitivity)
end

# The scenario's probe (`scene.probe`, a ProbeContact) with sensitivities: the fits' forward model.
# It records where the probe ended, which `_commit_probe!` makes the next window's start.
function _simulate_probe(mdl::Stokes, scene::SqueezeFlow)
    pc = scene.probe::ProbeContact
    res = simulate_probe(mdl, scene, pc.probe; x_p=pc.x_p, faces=pc.faces, sensitivities=true)
    pc.x_end = res.probe_position[:, end]
    pc.faces_run = copy(res.faces)
    return res
end

# Called with `update_model!`: the probe stays on the committed mesh (same run, same faces).
function _commit_probe!(scene::SqueezeFlow)
    pc = scene.probe
    (pc === nothing || pc.x_end === nothing) && return
    pc.x_p = copy(pc.x_end)
    pc.faces = copy(pc.faces_run)
    return
end

# One slip coefficient for both faces: d/dβ = ∂/∂β_c + ∂/∂β_b.
function _tie_slips(s)
    tie(A, d) = cat(selectdim(A, d, 1:1), selectdim(A, d, 2:2) .+ selectdim(A, d, 3:3), dims=d)
    return (; θ=(:η, :β), pos3D=[tie(A, 3) for A in s.pos3D], probe_position=tie(s.probe_position, 2),
            probe_velocity=tie(s.probe_velocity, 2), force=tie(s.force, 2), moment=tie(s.moment, 2))
end
