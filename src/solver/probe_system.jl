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
# M0 does not contain u_p, so one factorization serves force, velocity and mixed control.
#
# Contact set: every boundary node that can touch the probe (a candidate) has a multiplier unknown,
# so the pattern never changes when nodes join the contact. An inactive candidate's multiplier row
# is decoupled (M0[λ_k, λ_k] = 1, so λ_k = 0); an active one carries -n_k with a zero diagonal. The
# slip acts on the contact faces: boundary faces whose nodes are all active.

"""
    ProbeSystem

Material system `M0` of a probe in contact with the Stokes material, on a sparsity pattern fixed
by its candidate contact nodes, with its unit responses. Build it with `_probe_system`.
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
    cnodes::Vector{Int}                   # candidate nodes, one multiplier each (global node numbers)
    active::BitVector                     # candidates in contact (n·u = n·u_p imposed)
    local_of::Vector{Int}                 # (nNodes) candidate index of each node, 0 = none
    pool::Matrix{Int}                     # (nS, n) boundary faces that can be in contact, global nodes
    ntop::Int                             # pool columns 1:ntop are mesh_u.IEN_top's
    faces::Vector{Int}                    # contact faces: pool columns with every node active
    cfaces::Matrix{Int}                   # (nS, nfc) contact faces, global node numbers
    pairs::Matrix{Int}                    # (2, npair) candidates (a, b) sharing a contact face
    pair_of::Array{Int,3}                 # (nS, nS, nfc) pair index of face nodes (a, b)
    pos_S::Matrix{Int}                    # (9, npair) K.nzval index of (dof i of a, dof j of b), 0 = none
    pos_λ::Array{Int,3}                   # (3, nc, 2) K.nzval index of (dof i of node k, λ_k), mirror
    pos_λλ::Vector{Int}                   # (nc) K.nzval index of (λ_k, λ_k)
    m::Vector{Float64}                    # contact-face mass ∫N_a N_b dΓ per pair
    normals::Matrix{Float64}              # (3, nc) probe normals at the active candidates (0 elsewhere)
    G::Matrix{Float64}                    # (n, 3) right-hand sides of the unit probe velocities
    ESE::Matrix{Float64}                  # E'SE (3 × 3)
    Z::Matrix{Float64}                    # (n, 3) unit responses M0 Z = G
    Ke_visc::Matrix{Float64}              # element matrices (as SqueezeSystem)
    Ke_div::Matrix{Float64}
    lu::Union{Nothing,_Pardiso,_Umfpack}
    nf::Int                               # velocity unknowns a_0
    np::Int                               # pressure unknowns
    nc::Int                               # candidates (multipliers)
    node_dofs::Matrix{Int}                # (3, nNodes) unknown of each nodal velocity, 0 = eliminated
    β_c::Float64                          # probe slip S was last assembled with
    scratch::Vector{Tuple{Matrix{Float64},Array{Float64,3},Array{Float64,3}}}
    nprobe::Int                           # probes N (G, Z have 3N columns, E'SE is 3N × 3N)
    owner::Vector{Int}                    # (nc) probe each candidate is in contact with, 0 = none
end

# Velocity unknowns of the probe system: the scene's free components plus the top face's normal ones
# (the top plate's lifting q_top), which the contact multipliers constrain instead. Returns the map
# from global dof to unknown (0 = eliminated), the number of velocity unknowns and the (3, nNodes)
# unknown of each nodal velocity.
function _probe_dofs(mdl::Stokes, scene::SqueezeFlow)
    mdl.nDof_u == 3 ||
        throw(ArgumentError("the probe needs a 3D model, got $(mdl.nDof_u) velocity components"))
    C_uc = sparse(scene.C_uc)
    red = zeros(Int, size(C_uc, 1))
    rows, cols, _ = findnz(C_uc)
    red[rows] .= cols
    nf = size(C_uc, 2)
    for g in sort(findnz(sparse(scene.q_d[:top])[:])[1])
        nf += 1
        red[g] = nf
    end
    ID = mdl.mesh_u.ID
    return red, nf, [red[ID[i, a]] for i in 1:3, a in axes(ID, 2)]
end

# Boundary faces that can be in contact: the top faces and, where the mesh has them with the same
# node count, the side faces. Returns the pool and how many of its columns are top faces.
function _contact_pool(mdl::Stokes)
    mesh = mdl.mesh_u
    top = mesh.IEN_top
    groups = hasproperty(mesh, :IEN_sides) ? (mesh.IEN_sides,) :
             hasproperty(mesh, :IEN_front) ?
                 (mesh.IEN_front, mesh.IEN_back, mesh.IEN_left, mesh.IEN_right) : ()
    # a mesher that fills no side faces leaves an empty (or default) table: skip it
    usable(F) = size(F, 1) == size(top, 1) && size(F, 2) > 0 && all(k -> 1 <= k <= mesh.nNodes, F)
    return reduce(hcat, filter(usable, collect(groups)); init=Matrix(top)), size(top, 2)
end

# Boundary nodes that can touch the probe: the nodes of the pool and the side nodes whose three
# velocity components are all unknowns (this leaves out the table, u_z = 0). With `table`, also every
# table node whose x and y velocities are unknowns, the rim and the rows inside it (a probe that reaches
# below the table plane sweeps over them; their contact row only has n_x, n_y).
function _contact_candidates(mdl::Stokes, node_dofs::Matrix{Int}; table::Bool=false)
    pool, _ = _contact_pool(mdl)
    nodes = union(vec(pool), mdl.mesh_u.side_nodes)
    table && (nodes = union(nodes, vec(mdl.mesh_u.IEN_bottom)))
    on_table = table ? Set(vec(mdl.mesh_u.IEN_bottom)) : Set{Int}()
    ok(k) = all(!=(0), view(node_dofs, :, k)) ||
            (k in on_table && node_dofs[1, k] != 0 && node_dofs[2, k] != 0)
    return sort([k for k in nodes if ok(k)])
end

"""
    _probe_system(mdl::Stokes, scene::SqueezeFlow, faces) -> ProbeSystem
    _probe_system(mdl::Stokes, scene::SqueezeFlow, cnodes, active) -> ProbeSystem

Pattern and position maps of the probe system. The first form is a fixed contact set: the nodes of
the contact faces `faces` (columns of `mdl.mesh_u.IEN_top`), all in contact. The second has one
multiplier per candidate node `cnodes` (global numbers, sorted), `active` saying which are in
contact. The boundary conditions are the scene's, except that the top face's normal velocity is
free: the multipliers impose it where there is contact.
"""
function _probe_system(mdl::Stokes, scene::SqueezeFlow, faces::AbstractVector{Int})
    isempty(faces) && throw(ArgumentError("no contact face"))
    cnodes = sort(unique(vec(mdl.mesh_u.IEN_top[:, faces])))
    return _probe_system(mdl, scene, cnodes, trues(length(cnodes)))
end

function _probe_system(mdl::Stokes, scene::SqueezeFlow, cnodes::AbstractVector{Int},
                       active::AbstractVector{Bool}; nprobe::Int=1, owner::AbstractVector{Int}=Int.(active))
    IEN::Matrix{Int} = mdl.mesh_u.IEN
    ID::Matrix{Int} = mdl.mesh_u.ID
    IEN_bottom::Matrix{Int} = mdl.mesh_u.IEN_bottom
    IEN_p::Matrix{Int} = mdl.mesh_p.IEN
    nDof = 3
    # typed: the mesh fields are abstract, and an untyped `np` made K's type unknown, so every
    # position lookup below went through dynamic dispatch (9 s of a 10 s build on 60k unknowns)
    red::Vector{Int}, nf::Int, node_dofs::Matrix{Int} = _probe_dofs(mdl, scene)
    nU, ne = size(IEN)
    nP = size(IEN_p, 1)
    pool, ntop = _contact_pool(mdl)
    nS = size(pool, 1)
    length(cnodes) == length(active) == length(owner) ||
        throw(DimensionMismatch("one active flag and one owner per candidate node"))
    all(k -> (owner[k] == 0) == !active[k] && 0 <= owner[k] <= nprobe, eachindex(owner)) ||
        throw(ArgumentError("each active candidate needs an owner probe in 1:$nprobe, " *
                            "each inactive one none"))
    issorted(cnodes) && allunique(cnodes) || throw(ArgumentError("candidate nodes must be sorted and unique"))

    np::Int = mdl.mesh_p.nNodes
    nc = length(cnodes)
    local_of = zeros(Int, mdl.mesh_u.nNodes::Int)
    local_of[cnodes] = eachindex(cnodes)
    iλ(k) = nf + np + k
    n = nf + np + nc

    ru::Matrix{Int} = reshape([red[ID[i, IEN[a, e]]] for i in 1:nDof, a in 1:nU, e in 1:ne], nDof * nU, ne)
    rp::Matrix{Int} = IEN_p .+ nf
    Is = Int[]; Js = Int[]
    nhint = ne * (nDof * nU) * (nDof * nU + 2nP)
    sizehint!(Is, nhint); sizehint!(Js, nhint)
    for e in 1:ne
        re = view(ru, :, e)
        for c in re, r in re
            r != 0 && c != 0 && (push!(Is, r); push!(Js, c))
        end
        for k in view(rp, :, e), r in re
            r != 0 && (push!(Is, r, k); push!(Js, k, r))
        end
    end
    for (k, node) in enumerate(cnodes)
        push!(Is, iλ(k)); push!(Js, iλ(k))
        for i in 1:nDof
            r = node_dofs[i, node]
            r != 0 && (push!(Is, r, iλ(k)); push!(Js, iλ(k), r))
        end
    end
    # node pairs of every pool face (inside the element pattern; listed for safety)
    for f in axes(pool, 2), b in 1:nS, a in 1:nS, j in 1:nDof, i in 1:nDof
        r, c = node_dofs[i, pool[a, f]], node_dofs[j, pool[b, f]]
        r != 0 && c != 0 && (push!(Is, r); push!(Js, c))
    end
    K::SparseMatrixCSC{Float64,Int} = sparse(Is, Js, ones(length(Is)), n, n)

    nUd = nDof * nU
    pos_visc = zeros(Int, nUd^2, ne)
    pos_div = zeros(Int, nP * nUd, ne, 2)
    Threads.@threads for e in 1:ne      # each element fills its own columns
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

    pos_λ = zeros(Int, 3, nc, 2)
    for (k, node) in enumerate(cnodes), i in 1:3
        pos_λ[i, k, 1] = _nz_index(K, node_dofs[i, node], iλ(k))
        pos_λ[i, k, 2] = _nz_index(K, iλ(k), node_dofs[i, node])
    end
    pos_λλ = [_nz_index(K, iλ(k), iλ(k)) for k in 1:nc]

    nzv = length(K.nzval)
    sys = ProbeSystem(K, _gather_lists(pos_visc, nzv; src_of=src_visc)..., _gather_lists(pos_div, nzv)...,
                      btm_pos, pos_slip_btm, zeros(length(btm_pos)),
                      collect(cnodes), BitVector(active), local_of, pool, ntop, Int[], zeros(Int, nS, 0),
                      zeros(Int, 2, 0), zeros(Int, nS, nS, 0), zeros(Int, 9, 0), pos_λ, pos_λλ,
                      Float64[], zeros(3, nc), zeros(n, 3nprobe), zeros(3nprobe, 3nprobe), zeros(n, 3nprobe),
                      zeros(nUd^2, ne), zeros(nP * nUd, ne), nothing, nf, np, nc, node_dofs, 0.0,
                      Tuple{Matrix{Float64},Array{Float64,3},Array{Float64,3}}[], nprobe, Vector{Int}(owner))
    return _set_contact_faces!(sys)
end

# Contact faces from the active set: the pool faces whose nodes are all active candidates, their
# node pairs and the pairs' positions in K. Call after `sys.active` changed.
function _set_contact_faces!(sys::ProbeSystem)
    lo, pool = sys.local_of, sys.pool
    nS = size(pool, 1)
    # every node in contact, and with the same probe (slip acts relative to that probe)
    on(f) = all(k -> lo[k] != 0 && sys.active[lo[k]], view(pool, :, f)) &&
            all(k -> sys.owner[lo[k]] == sys.owner[lo[pool[1, f]]], view(pool, :, f))
    sys.faces = [f for f in axes(pool, 2) if on(f)]
    sys.cfaces = pool[:, sys.faces]
    pair_index = Dict{Tuple{Int,Int},Int}()
    sys.pair_of = zeros(Int, nS, nS, length(sys.faces))
    for f in axes(sys.cfaces, 2), b in 1:nS, a in 1:nS
        key = (lo[sys.cfaces[a, f]], lo[sys.cfaces[b, f]])
        sys.pair_of[a, b, f] = get!(pair_index, key, length(pair_index) + 1)
    end
    sys.pairs = zeros(Int, 2, length(pair_index))
    sys.pos_S = zeros(Int, 9, length(pair_index))
    for ((a, b), q) in pair_index
        sys.pairs[1, q], sys.pairs[2, q] = a, b
        for j in 1:3, i in 1:3
            sys.pos_S[(j-1)*3 + i, q] = _nz_index(sys.K, sys.node_dofs[i, sys.cnodes[a]],
                                                  sys.node_dofs[j, sys.cnodes[b]])
        end
    end
    sys.m = zeros(length(pair_index))
    return sys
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
    return _assemble_probe_system!(sys, mdl, cache, [probe], [x_p], η, β_b, β_c)
end

# N probes: each active candidate's normal comes from its owner probe; the slip and multiplier right-hand
# sides of probe o fill G's columns 3(o-1)+1 : 3o and E'SE's block (o, o).
function _assemble_probe_system!(sys::ProbeSystem, mdl::Stokes, cache::StokesBasisCache,
                                 probes::AbstractVector{<:AbstractProbe},
                                 x_ps::AbstractVector, η::Real, β_b::Real, β_c::Real)
    length(probes) == length(x_ps) == sys.nprobe ||
        throw(DimensionMismatch("$(sys.nprobe) probes in the system, " *
                                "got $(length(probes)) and $(length(x_ps))"))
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
        if sys.active[k]
            o = sys.owner[k]
            sys.normals[:, k] = probe_normal(probes[o], view(X, :, node) .- x_ps[o])
        else
            sys.normals[:, k] .= 0.0
        end
    end
    G, ESE = sys.G, sys.ESE
    fill!(G, 0.0)
    fill!(ESE, 0.0)
    for q in axes(sys.pairs, 2)
        S_ab = _slip_block(sys, q, β_c)
        node_a = sys.cnodes[sys.pairs[1, q]]
        cols = 3(sys.owner[sys.pairs[1, q]] - 1) .+ (1:3)
        for j in 1:3, i in 1:3
            p = sys.pos_S[(j-1)*3 + i, q]
            p != 0 && (nzval[p] += S_ab[i, j])
        end
        for i in 1:3
            r = sys.node_dofs[i, node_a]
            r != 0 && (@views G[r, cols] .+= S_ab[i, :])     # (S E)_a = Σ_b S_ab
        end
        @views ESE[cols, cols] .+= S_ab
    end
    iλ0 = sys.nf + sys.np
    for k in 1:sys.nc
        for i in 1:3
            v = -sys.normals[i, k]                        # 0 for an inactive candidate
            sys.pos_λ[i, k, 1] != 0 && (nzval[sys.pos_λ[i, k, 1]] = v)
            sys.pos_λ[i, k, 2] != 0 && (nzval[sys.pos_λ[i, k, 2]] = v)
            G[iλ0 + k, 3(max(sys.owner[k], 1) - 1) + i] = v   # Bc E e_i = -n_k·e_i
        end
        nzval[sys.pos_λλ[k]] = sys.active[k] ? 0.0 : 1.0  # inactive: λ_k = 0, decoupled
    end
    sys.β_c = β_c
    return sys
end

# Unit responses M0 Z = G (direct solve plus iterative refinement) and C = E'SE - G'Z.
function _probe_unit_responses!(sys::ProbeSystem; tol::Real=1e-12, max_rounds::Int=5)
    sys.lu === nothing && (sys.lu = _sparse_lu(sys.K))
    _factorize!(sys.lu, sys.K)
    for k in axes(sys.G, 2)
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

# Forces of the probe on the contact nodes, f_k = λ_k n_k - Σ_b S_kb (v_b - u_p) (3 × nc); with N probes
# (u_ps 3 × N) each node's own probe's velocity.
_probe_nodal_forces(sys::ProbeSystem, v::Matrix{Float64}, λ::AbstractVector, u_p::AbstractVector) =
    _probe_nodal_forces(sys, v, λ, reshape(u_p, 3, 1))
function _probe_nodal_forces(sys::ProbeSystem, v::Matrix{Float64}, λ::AbstractVector, u_ps::AbstractMatrix)
    f = sys.normals .* λ'
    for q in axes(sys.pairs, 2)
        a, b = sys.pairs[1, q], sys.pairs[2, q]
        @views f[:, a] .-= _slip_block(sys, q, sys.β_c) * (v[:, sys.cnodes[b]] .- u_ps[:, sys.owner[a]])
    end
    return f
end

# Probe directions x, y, z are the scene's rows t1, t2, n of cParam and control.
const _PROBE_ROW = (2, 3, 1)

# Contact tolerance, relative to the probe's size: a node is on the probe when |φ|/|∇φ| ≤ tol·L
# and inside it when φ/|∇φ| < -tol·L. A node projected onto the surface is already in contact, so
# round-off never sends it back and forth.
const _CONTACT_TOL = 1e-9

# Signed distance to the probe surface to first order, φ/|∇φ| (exact for the plane and the sphere).
function _probe_distance(probe::AbstractProbe, X::AbstractMatrix, node::Int, x_p::AbstractVector)
    y = view(X, :, node) .- x_p
    return probe_level_set(probe, y) / norm(probe_gradient(probe, y))
end

# Radius of a ball about the reference point that holds the whole probe, for probes whose level set
# is a signed distance (then φ ≥ |y| - bound outside it); Inf = no such bound.
_probe_bound(p::RoundedBoxProbe) = norm(p.half)
_probe_bound(p::SphereProbe) = p.R
_probe_bound(::AbstractProbe) = Inf

# Whether the node is surely farther than `tol` outside the probe, so the distance check can be skipped.
# Every node is checked against every probe each step, which took 0.35 s a step on 18k nodes.
function _far_from_probe(probe::AbstractProbe, X::AbstractMatrix, node::Int, x_p::AbstractVector, tol::Real)
    b = _probe_bound(probe)
    isfinite(b) || return false
    s = (X[1, node] - x_p[1])^2 + (X[2, node] - x_p[2])^2 + (X[3, node] - x_p[3])^2
    return s > (1.001 * (b + abs(tol)))^2
end

# The pattern stays, but a multiplier's diagonal went from 1 to 0: Pardiso's analysis (its matching
# and pivot order use the values) and UMFPACK's symbolic factorization are redone.
_reanalyse!(f::_Pardiso) = (f.analysed = false; f)
_reanalyse!(f::_Umfpack) = (f.F = nothing; f)
_reanalyse!(::Nothing) = nothing
# K's values with every inactive candidate's multiplier row as an active one (zero diagonal, coupled to
# its free velocity components), for a symbolic analysis that still fits when nodes join: with the
# identity rows of the inactive candidates in the analysis, every join made Pardiso perturb pivots.
function _analysis_values(sys::ProbeSystem)
    nz = copy(sys.K.nzval)
    for k in 1:sys.nc
        sys.active[k] && continue
        nfree = count(i -> sys.pos_λ[i, k, 1] != 0, 1:3)
        for i in 1:3, s in 1:2
            sys.pos_λ[i, k, s] != 0 && (nz[sys.pos_λ[i, k, s]] = -1 / sqrt(nfree))
        end
        nz[sys.pos_λλ[k]] = 0.0
    end
    return nz
end

# Whether the next factorization runs a symbolic analysis; whether the last one ran on a fresh one.
_needs_analysis(f::_Pardiso) = !f.analysed
_needs_analysis(f::_Umfpack) = f.F === nothing
_fresh(f::_Pardiso) = f.fresh
_fresh(::_Umfpack) = true      # lu! redoes UMFPACK's pivoting numerically: nothing kept to go stale

# Contact update after a step moved the nodes to X and the probe to x_p: the candidates `release`
# (local indices) leave the contact set, the other candidates inside the probe join it, and every
# node in contact goes to its closest point on the probe surface, with its sensitivities
# dX_k ← dx_p + J (dX_k - dx_p) when `dX` is given. A released node does not join again in the same
# update (it held the constraint during the step, so it is on the surface to first order). Any
# other node inside the probe (the table, the interior) is an error. Returns whether the set
# changed and the largest projection move.
function _update_contact!(sys::ProbeSystem, X::Matrix{Float64}, probe::AbstractProbe, x_p::Vector{Float64},
                          tolL::Real; dX=nothing, dxp=nothing, release::AbstractVector{Int}=Int[])
    changed = false
    held = falses(sys.nc)
    for k in release
        sys.active[k] || continue
        sys.active[k] = false
        held[k] = true
        changed = true
    end
    for (k, node) in enumerate(sys.cnodes)
        if !sys.active[k] && !held[k] && _probe_distance(probe, X, node, x_p) < -tolL
            sys.active[k] = true
            sys.owner[k] = 1
            changed = true
        end
    end
    for node in axes(X, 2)
        sys.local_of[node] == 0 || continue
        d = _probe_distance(probe, X, node, x_p)
        d < -tolL && throw(ErrorException("node $node, which cannot be in contact (the table or the " *
                                          "interior), is $(-d) mm inside the probe"))
    end
    move = 0.0
    for (k, node) in enumerate(sys.cnodes)
        sys.active[k] || continue
        y = X[:, node] .- x_p
        z, J = _closest_point(probe, y)
        move = max(move, norm(z .- y))
        X[:, node] = x_p .+ z
        dX === nothing && continue
        for j in eachindex(dX)
            @views dX[j][:, node] = dxp[:, j] .+ J * (dX[j][:, node] .- dxp[:, j])
        end
    end
    changed && (_set_contact_faces!(sys); _reanalyse!(sys.lu))
    return changed, move
end

# Exact scalar face mass Σ_f ∫ N_a N_b dΓ over the faces F (nS × nf, global nodes) at the geometry X,
# on the local numbering `local_of` (n × n). The surface rule of the assembly (3 points on a 6-node
# triangle, 2 × 2 on a 9-node quad) leaves this matrix singular; the release test needs it exact.
function _exact_face_mass(F::AbstractMatrix{Int}, X::AbstractMatrix, shape::Symbol, local_of::Dict{Int,Int})
    pts, w = get_quadrature(shape, shape == :Tri ? 6 : 3)
    basis = [basis_function((length(p) == 2 ? (p[1], p[2], nothing) : p)..., shape, 2) for p in pts]
    I_, J_, V_ = Int[], Int[], Float64[]
    nS = size(F, 1)
    for f in axes(F, 2), g in eachindex(w)
        N, ΔN = basis[g]
        t1 = zeros(3); t2 = zeros(3)
        for a in 1:nS
            @views t1 .+= X[:, F[a, f]] .* ΔN[a, 1]
            @views t2 .+= X[:, F[a, f]] .* ΔN[a, 2]
        end
        jw = w[g] * norm(cross(t1, t2))
        for b in 1:nS, a in 1:nS
            push!(I_, local_of[F[a, f]]); push!(J_, local_of[F[b, f]]); push!(V_, jw * N[a] * N[b])
        end
    end
    n = length(local_of)
    return sparse(I_, J_, V_, n, n)
end

"""
    _recovered_contact_pressure(sys, X, λ, shape) -> (p, on_face)

Normal contact pressure at the active candidates (in their order; positive = tension) recovered
from the multipliers λ (one per candidate): p_h on the pool faces touching the contact (any node
active) with ∫ p_h N_k dΓ = λ_k at every node of those faces (λ_k = 0 at the inactive ones), the
face mass integrated exactly. λ_k itself is a nodal force: on a 6-node triangle a vertex node's
shape function integrates to zero, so a compressive pressure varying over the face gives vertex
forces of either sign, and the sign of λ_k is no test of contact there. `on_face[i]` is false for
an active node on no pool face (no surface to recover on): its p is λ_k.
"""
function _recovered_contact_pressure(sys::ProbeSystem, X::AbstractMatrix, λ::AbstractVector, shape::Symbol)
    act = findall(sys.active)
    p = λ[act]
    on_face = falses(length(act))
    lo = sys.local_of
    touching = [f for f in axes(sys.pool, 2)
                if any(k -> lo[k] != 0 && sys.active[lo[k]], view(sys.pool, :, f))]
    isempty(touching) && return p, on_face
    F = sys.pool[:, touching]
    nodes = sort(unique(vec(F)))
    local_of = Dict(k => i for (i, k) in enumerate(nodes))
    M = _exact_face_mass(F, X, shape, local_of)
    rhs = [lo[k] != 0 && sys.active[lo[k]] ? λ[lo[k]] : 0.0 for k in nodes]
    ph = cholesky(Symmetric(M)) \ rhs
    for (i, k) in enumerate(act)
        j = get(local_of, sys.cnodes[k], 0)
        j == 0 && continue
        p[i] = ph[j]
        on_face[i] = true
    end
    return p, on_face
end

# The contact update with N probes (no sensitivities): a candidate inside exactly one probe joins it, inside
# two is an error; every node in contact goes to the closest point on its own probe.
function _update_contact!(sys::ProbeSystem, X::Matrix{Float64}, probes::AbstractVector{<:AbstractProbe},
                          x_ps::AbstractVector, tolL::Real; reanalyse::Bool=true)
    grew = false
    for (k, node) in enumerate(sys.cnodes)
        sys.active[k] && continue
        inside = [o for o in eachindex(probes) if !_far_from_probe(probes[o], X, node, x_ps[o], tolL) &&
                                                  _probe_distance(probes[o], X, node, x_ps[o]) < -tolL]
        length(inside) > 1 &&
            throw(ErrorException("node $node is inside probes $(inside[1]) and $(inside[2])"))
        if length(inside) == 1
            sys.active[k] = true
            sys.owner[k] = inside[1]
            grew = true
        end
    end
    for node in axes(X, 2), o in eachindex(probes)
        sys.local_of[node] == 0 && !_far_from_probe(probes[o], X, node, x_ps[o], tolL) || continue
        d = _probe_distance(probes[o], X, node, x_ps[o])
        d < -tolL && throw(ErrorException("node $node, which cannot be in contact (the table or the " *
                                          "interior), is $(-d) mm inside probe $o"))
    end
    move = 0.0
    for (k, node) in enumerate(sys.cnodes)
        sys.active[k] || continue
        o = sys.owner[k]
        y = X[:, node] .- x_ps[o]
        z, _ = _closest_point(probes[o], y)
        move = max(move, norm(z .- y))
        X[:, node] = x_ps[o] .+ z
    end
    grew && (_set_contact_faces!(sys); reanalyse && _reanalyse!(sys.lu))
    return grew, move
end

# Gradients of the geometry's shape functions at the points where det J is checked for a change of
# sign: the nodes (edge midpoints included) first, then the quadrature points (`_fold_check_nodes` of them
# are nodes).
function _fold_check_gradients(shape::Symbol, order::Int)
    if shape == :Tet
        return order == 2 ? _tet2_jacobian_gradients() : [basis_function(0.25, 0.25, 0.25, 0.25, :Tet, 1)[2]]
    elseif shape == :Hex
        pts = order == 2 ? [(a, b, c) for a in -1.0:1.0, b in -1.0:1.0, c in -1.0:1.0] :
                           [(a, b, c) for a in (-1.0, 1.0), b in (-1.0, 1.0), c in (-1.0, 1.0)]
        g = 1 / sqrt(3)
        pts = vcat(vec(pts), vec([(a, b, c) for a in (-g, g), b in (-g, g), c in (-g, g)]))
        return [basis_function(p..., :Hex, order)[2] for p in pts]
    end
    throw(ArgumentError("no fold check for $shape elements"))
end

# How many of `_fold_check_gradients`' points are nodes; the rest are quadrature points (a P1 tet's
# one point, its centroid, counts as a quadrature point).
_fold_check_nodes(shape::Symbol, order::Int) =
    shape == :Tet ? (order == 2 ? 10 : 0) : (order == 2 ? 27 : 8)

# det J of element e at each check point (one column of `out` per element).
function _element_dets!(out::AbstractVector{Float64}, X::Matrix{Float64}, IEN::Matrix{Int}, e::Int, grads)
    for (p, ΔN) in enumerate(grads)
        J = zeros(3, 3)
        for a in axes(IEN, 1), j in 1:3, i in 1:3
            J[i, j] += X[i, IEN[a, e]] * ΔN[a, j]
        end
        out[p] = det(J)
    end
    return out
end

# Fold check of the elements touching the contact. A fold (owner, 2026-12-15: what breaks the solve) is
# det J changing sign at a quadrature point (`grads[n_nodes+1:end]`) or a node that is not finite: an
# error. A sign change at a node only (a corner or mid-edge point) is counted, not an error: the
# quadrature still sees a valid element, and these are what a remesh would act on. A point is compared
# with its sign at the start (`det0`, multiplied by the element's sign `sgn`); points already of the
# wrong sign at the start are skipped: the structured cylinder's Hex27 elements at the core's corners
# have det J < 0 along one edge of nodes (-0.09 of their largest value). Returns the number of elements
# inverted at a node only.
function _check_folds(X::Matrix{Float64}, IEN::Matrix{Int}, elems, grads, det0::Matrix{Float64},
                      sgn::Vector{Float64}, it::Int, n_nodes::Int)
    d = zeros(length(grads))
    inverted = 0
    for e in elems
        all(isfinite, view(X, :, view(IEN, :, e))) ||
            throw(ErrorException("element $e has a node that is not finite at step $it"))
        _element_dets!(d, X, IEN, e, grads)
        at_node = false
        for p in eachindex(d)
            det0[p, e] > 0 && sgn[e] * d[p] <= 0 || continue
            p > n_nodes && throw(ErrorException("element $e folded at step $it (det J at its quadrature " *
                                                "point $(p - n_nodes) changed sign) next to the contact: " *
                                                "reduce dt or refine the mesh"))
            at_node = true
        end
        inverted += at_node
    end
    return inverted
end

"""
    simulate_probe(mdl, scene, probe; x_p, faces=nothing, sensitivities=false, frozen_geometry=false)

Time-step a rigid probe of arbitrary shape (`FlatProbe`, `SphereProbe`, `EllipsoidProbe`) pressed
into the Stokes material: the extension of the top plate of `simulate` to any probe shape
(probe_arbitrary_surface.pdf). The probe translates without rotating; each direction is driven
by `scene.cParam` and `scene.control` as the top plate is (rows n, t1, t2 = z, x, y): under
`"force"` the row is the force the probe exerts on the material in that direction (pushing down
is negative), under `"velocity"` the probe velocity. Mixed control per direction is allowed. A
vector `cParam` drives z only and holds the probe horizontally, as for the plate.

At the contact nodes the material does not penetrate the probe (n·u = n·u_p, imposed by one
multiplier per node: the normal traction λ), and on the contact faces (boundary faces whose nodes
are all in contact) it slips along it with traction -β_c P(u - u_p), β_c = `scene.β_top` (or
`scene.β`); the table as in `simulate`. The probe's moment about `x_p` is the reaction of its
rotation lock, an output.

Contact set: at the start, `nodes`, else the nodes of `faces`, else every boundary node on the
probe (|φ_p|/|∇φ_p| within 1e-9 of the probe's size). With `contact_update` (default), after each
step every boundary node that entered the probe (φ_p < 0: the top, the sides; not the table) joins
the set, and every node of the set moves to its closest point on the probe surface, which also
removes the outward drift of sliding nodes. Without `release` the set only grows: contact is
bilateral (λ > 0 is a tension that holds the material on the probe). With `release`, after each
step the nodes whose recovered contact pressure is tensile (above `release_tol` times the largest
|pressure| at the contact) leave the set and move freely from the next step on; they join again
if they enter the probe. The pressure is recovered from the multipliers with an exactly integrated
face mass over the faces touching the contact, not read from λ_k: λ_k is a nodal force, and on a
6-node triangle a compressive pressure gives vertex nodes forces of either sign. A node joins or
leaves one step after the step that decided it, so keep dt·|u_p| small against the element size;
elements touching the contact are checked after each projection: a fold (det J changing sign at a
quadrature point, or a node that is not finite) is an error, an element inverted at a node only is
counted (`node_inversions`). A node inside the probe at
the start, or a table or interior node inside it later, is an error. Fit a flat-topped mesh to a
curved probe first with `indent_mesh!`. Without `contact_update` the start set stays (no
projection).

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
- `faces`: Initial contact faces (columns of `mdl.mesh_u.IEN_top`).
- `nodes`: Initial contact nodes (global numbers); take precedence over `faces`. Neither given: the
  boundary nodes on the probe at the start. May be empty with `release` (a run continuing after
  the probe let go).
- `contact_update::Bool`: Grow the contact set and project it onto the probe each step (default `true`).
- `release::Bool`: Let nodes under tension leave the contact set (needs `contact_update`; default
  `false`: bilateral contact).
- `release_tol::Real`: A node leaves when its recovered pressure exceeds `release_tol` times the
  largest |recovered pressure| at the step's contact nodes (default `0.05`: at the contact edge of
  a sphere pushed into a Tet10 mesh the recovered pressure shows tension of 1-5 % of the peak, a
  discretization effect that a smaller value releases and re-joins step after step).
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
- `contact_pressure::Vector{Vector{Float64}}`: λ per step at that step's contact nodes
  (negative = compression).
- `contact_history::Vector{Vector{Int}}`: The contact nodes of each step's solve (global numbers,
  sorted), the order of that step's λ.
- `projection::Vector{Float64}`: Largest move of a node onto the probe surface after each step (mm).
- `node_inversions::Vector{Int}`: Elements touching the contact that are inside out at a node only (a
  corner or an edge midpoint; their quadrature points still valid) after each step; 0 without
  `contact_update`. Candidates for remeshing, not folds.
- `resistance::Vector{Matrix{Float64}}`: C per step.
- `released::Vector{Vector{Int}}`: The nodes that left the contact set after each step (empty
  without `release`).
- `contact_nodes::Vector{Int}`: The contact set after the last step (the start of a next run).
- `faces::Vector{Int}`: The top faces in contact after the last step (columns of
  `mdl.mesh_u.IEN_top`).
- `volume::Vector{Float64}`: Mesh volume before the first step and after each step.
- `sensitivity`: `nothing` without `sensitivities`, else a named tuple over the parameters `θ`
  (symbols, the third index of each array): `pos3D` (3 × nNodes × nθ per instant, as `pos3D`),
  `probe_position` (3 × nθ × (n_steps + 1)), `probe_velocity`, `force` and `moment`
  (3 × nθ × n_steps).
"""
function simulate_probe(mdl::Stokes, scene::SqueezeFlow, probe::AbstractProbe;
                        x_p::Union{Nothing,AbstractVector}=nothing,
                        faces::Union{Nothing,AbstractVector{Int}}=nothing,
                        nodes::Union{Nothing,AbstractVector{Int}}=nothing, contact_update::Bool=true,
                        release::Bool=false, release_tol::Real=0.05,
                        sensitivities::Bool=false, frozen_geometry::Bool=false)
    _assert_topology_unchanged(mdl)
    release && !contact_update && throw(ArgumentError("release needs contact_update"))
    reset_model!(mdl)
    if x_p === nothing
        probe isa FlatProbe || throw(ArgumentError("give the probe's reference point x_p"))
        top = unique(vec(mdl.mesh_u.IEN_top))
        X0 = mdl.mesh_x.NodeList
        x_p = [sum(X0[1, top]) / length(top), sum(X0[2, top]) / length(top), maximum(X0[3, top])]
    end
    x_p = Vector{Float64}(x_p)
    tolL = _CONTACT_TOL * _probe_size(probe)
    X0 = mdl.mesh_x.NodeList
    _, _, node_dofs = _probe_dofs(mdl, scene)
    candidates = _contact_candidates(mdl, node_dofs)
    start = if nodes !== nothing
        sort(unique(nodes))
    elseif faces !== nothing
        sort(unique(vec(mdl.mesh_u.IEN_top[:, faces])))
    else
        [k for k in candidates if abs(_probe_distance(probe, X0, k, x_p)) <= tolL]
    end
    # an empty set is a run that continues after the probe let go (`nodes` from the last one)
    isempty(start) && !(release && nodes !== nothing) &&
        throw(ArgumentError("the probe touches no node at the start"))
    if contact_update
        bad = setdiff(start, candidates)
        isempty(bad) || throw(ArgumentError("nodes $bad cannot be in contact (table or interior nodes)"))
        in_start = falses(size(X0, 2))
        in_start[start] .= true
        for k in axes(X0, 2)
            d = _probe_distance(probe, X0, k, x_p)
            in_start[k] || d >= -tolL ||
                throw(ArgumentError("node $k starts $(-d) mm inside the probe: fit the mesh with " *
                                    "indent_mesh!"))
        end
        sys = _probe_system(mdl, scene, candidates, in_start[candidates])
        mesh_x = mdl.mesh_x
        fold_grads = _fold_check_gradients(mesh_x.volume_element_shape, mesh_x.basis_order)
        fold_nodes = _fold_check_nodes(mesh_x.volume_element_shape, mesh_x.basis_order)
        IEN_x::Matrix{Int} = mesh_x.IEN
        det0 = zeros(length(fold_grads), size(IEN_x, 2))
        for e in axes(IEN_x, 2)
            _element_dets!(view(det0, :, e), X0, IEN_x, e, fold_grads)
        end
        fold_sgn = vec(sign.(sum(det0, dims=1)))
        det0 .*= fold_sgn'
        elems_of = [Int[] for _ in sys.cnodes]
        for e in axes(IEN_x, 2), a in axes(IEN_x, 1)
            k = sys.local_of[IEN_x[a, e]]
            k != 0 && push!(elems_of[k], e)
        end
        top_nodes = Set(vec(mdl.mesh_u.IEN_top))
        warned_sides = false
    else
        sys = _probe_system(mdl, scene, start, trues(length(start)))
    end
    cache = StokesBasisCache(mdl)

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
    contact_history = Vector{Int}[]
    projection = zeros(len_t)
    node_inversions = zeros(Int, len_t)
    released = [Int[] for _ in 1:len_t]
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
            any(sys.active) || throw(ErrorException("step $it: the probe has no contact left (every node " *
                "released), so it cannot carry the force along $(["x", "y", "z"][If])"))
            Cff = Symmetric(C[If, If])
            eigmin(Cff) > 1e-12 * max(maximum(abs, C), eps()) ||
                throw(ErrorException("step $it: the contact resists no force along the force-driven " *
                    "directions $(["x", "y", "z"][If]) (C singular there; e.g. tangential force on " *
                    "contact nodes without contact faces)"))
            u_p[If] = Cff \ (F_given[If] - C[If, Iu] * u_p[Iu])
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
        push!(contact_pressure, λ[sys.active])
        push!(contact_history, sys.cnodes[sys.active])
        push!(resistance, C)
        to_release = Int[]
        if release && any(sys.active)
            pc, _ = _recovered_contact_pressure(sys, X, λ, mdl.mesh_u.surface_element_shape)
            pmax = maximum(abs, pc)
            act = findall(sys.active)
            to_release = [act[i] for i in eachindex(act) if pmax > 0 && pc[i] > release_tol * pmax]
            released[it] = sys.cnodes[to_release]
        end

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
        end

        X = X .+ dt .* v
        x_p = x_p .+ dt .* u_p
        if contact_update
            n_before = count(sys.active)
            joined = sys.cnodes[.!sys.active]
            _, projection[it] = sensitivities ?
                _update_contact!(sys, X, probe, x_p, tolL; dX=sens.dX, dxp=sens.dxp, release=to_release) :
                _update_contact!(sys, X, probe, x_p, tolL; release=to_release)
            if !warned_sides && count(sys.active) > n_before && size(sys.pool, 2) == sys.ntop &&
               any(k -> !(k in top_nodes), filter(k -> sys.active[sys.local_of[k]], joined))
                @warn "simulate_probe: nodes off the top faces joined the contact, and the mesh has no " *
                      "side faces: they carry the normal constraint without slip"
                warned_sides = true
            end
            touched = Set{Int}()
            for k in findall(sys.active)
                union!(touched, elems_of[k])
            end
            node_inversions[it] = _check_folds(X, IEN_x, touched, fold_grads, det0, fold_sgn, it, fold_nodes)
        end
        mdl.mesh_x.NodeList = X
        probe_position[:, it + 1] = x_p
        push!(pos3D, X)
        push!(volume, mesh_volume(mdl, cache))
        if sensitivities
            push!(dpos3D, cat(sens.dX..., dims=3))
            dprobe_position[:, :, it + 1] = sens.dxp
        end
    end
    sensitivity = nothing
    if sensitivities
        sensitivity = (; θ=(:η, :β_c, :β_b), pos3D=dpos3D, probe_position=dprobe_position,
                       probe_velocity=dprobe_velocity, force=dforce, moment=dmoment)
        isempty(scene.β_top) && (sensitivity = _tie_slips(sensitivity))
    end
    return (; pos3D, velocity, pressure, probe_position, probe_velocity, force, moment, contact_pressure,
            contact_history, projection, node_inversions, released, resistance,
            contact_nodes=sys.cnodes[sys.active],
            faces=[f for f in sys.faces if f <= sys.ntop], volume, sensitivity)
end

"""
    simulate_probes(mdl, scene, probes, x_ps; probe_velocity, table_contact=true, on_fold=:error,
                    stop_quality=0.0) -> NamedTuple

Several rigid probes (e.g. the two fingers of a gripper) pressed into the Stokes material in one solve, each
moving at a prescribed velocity: `probe_velocity[o]` is 3 × n_steps (x, y, z; mm/s) for probe `o` with its
reference point starting at `x_ps[o]`. The level-set contact update of `simulate_probe` runs for every probe:
a candidate node inside a probe joins that probe's contact (never released) and every node in contact goes to
the closest point on its own probe; a node inside two probes is an error. Viscosity `mdl.η[1]`, table slip
`scene.β[1]`, probe slip `scene.β_top[1]` (else β), time step `scene.t_steps`; `scene.cParam` and
`scene.control` are not used. No sensitivities.

# Arguments
- `mdl::Stokes`, `scene::SqueezeFlow`: Model and boundary conditions (the top's normal velocity is freed, as
  in `simulate_probe`).
- `probes::AbstractVector{<:AbstractProbe}`, `x_ps`: Probe shapes and initial reference points (mm). Each
  probe must touch at least one candidate node at the start (within the contact tolerance) and no node may
  start inside.
- `probe_velocity`: One 3 × n_steps matrix per probe.
- `table_contact::Bool=true`: Table nodes (z fixed, x, y free), the rim and the rows inside it, can touch
  a probe.
- `on_fold::Symbol=:error`: `:stop` ends the run before the step in which an element folds (det J changes sign
  at a quadrature point) and returns what it has, `folded = true`.
- `stop_quality::Real=0.0`: When > 0, the run ends after the first step in which the mean ratio
  (`mesh_quality`) of an element next to the contact is below `stop_quality` and below its value at the start
  (`stopped = true`; that step is kept). The trigger for remeshing, with a fold (`on_fold = :stop`). Elements
  inverted at a node only are no fold and do not stop the run (`node_inversions` counts them).
- `reuse_analysis::Bool=false`: When a node joins the contact, keep the factorization's symbolic analysis
  instead of redoing it (Pardiso's matching and pivot order use the values, so it is redone by default). The
  analysis is then run on K with every candidate's multiplier row as if active, and redone anyway when
  Pardiso perturbs a pivot; the solves are refined to the same tolerance either way. Results differ from the
  default at round-off (5e-14 mm on a gripper pinch) and the analysis, ~55 % of a pinch, runs about once.
  UMFPACK keeps its symbolic factorization either way (`lu!`).

# Returns
- `pos3D`, `velocity`, `pressure`, `volume`: As `simulate_probe`, for the steps done.
- `probe_position` (3 × N × (steps + 1)), `probe_velocity`, `force` (3 × N × steps): reference points,
  velocities and each probe's force on the material (kg·mm/s²).
- `contact_history`: Per step, one list of contact nodes per probe (before the step's update), and
  `contact_nodes`: one list per probe after the last step.
- `projection`, `node_inversions`: Per step.
- `steps_done::Int`, `folded::Bool`, `stopped::Bool`.
- `analyses::Int`: How many symbolic analyses the factorizations needed.
"""
function simulate_probes(mdl::Stokes, scene::SqueezeFlow, probes::AbstractVector{<:AbstractProbe},
                         x_ps::AbstractVector; probe_velocity::AbstractVector, table_contact::Bool=true,
                         on_fold::Symbol=:error, stop_quality::Real=0.0, reuse_analysis::Bool=false)
    N = length(probes)
    N >= 1 && length(x_ps) == N && length(probe_velocity) == N ||
        throw(DimensionMismatch("one reference point and one velocity matrix per probe"))
    len_t = size(probe_velocity[1], 2)
    all(u -> size(u) == (3, len_t), probe_velocity) ||
        throw(DimensionMismatch("every probe_velocity must be 3 × $len_t"))
    on_fold in (:error, :stop) || throw(ArgumentError("on_fold must be :error or :stop, got $on_fold"))
    reset_model!(mdl)
    xs = [Vector{Float64}(x) for x in x_ps]
    tolL = _CONTACT_TOL * minimum(_probe_size, probes)
    X0 = mdl.mesh_x.NodeList
    _, _, node_dofs = _probe_dofs(mdl, scene)
    candidates = _contact_candidates(mdl, node_dofs; table=table_contact)
    is_candidate = falses(size(X0, 2))
    is_candidate[candidates] .= true
    owner_of = zeros(Int, size(X0, 2))
    for k in axes(X0, 2), o in 1:N
        _far_from_probe(probes[o], X0, k, xs[o], tolL) && continue     # neither inside nor on it
        d = _probe_distance(probes[o], X0, k, xs[o])
        d < -tolL && throw(ArgumentError("node $k starts $(-d) mm inside probe $o"))
        if is_candidate[k] && abs(d) <= tolL
            owner_of[k] == 0 ||
                throw(ErrorException("node $k is on probes $(owner_of[k]) and $o at the start"))
            owner_of[k] = o
        end
    end
    for o in 1:N
        any(==(o), owner_of) || throw(ArgumentError("probe $o touches no node at the start"))
    end
    owner = owner_of[candidates]
    sys = _probe_system(mdl, scene, candidates, owner .> 0; nprobe=N, owner)
    cache = StokesBasisCache(mdl)
    mesh_x = mdl.mesh_x
    IEN_x::Matrix{Int} = mesh_x.IEN
    fold_grads = _fold_check_gradients(mesh_x.volume_element_shape, mesh_x.basis_order)
    fold_nodes = _fold_check_nodes(mesh_x.volume_element_shape, mesh_x.basis_order)
    det0 = zeros(length(fold_grads), size(IEN_x, 2))
    for e in axes(IEN_x, 2)
        _element_dets!(view(det0, :, e), X0, IEN_x, e, fold_grads)
    end
    fold_sgn = vec(sign.(sum(det0, dims=1)))
    det0 .*= fold_sgn'
    elems_of = [Int[] for _ in sys.cnodes]
    for e in axes(IEN_x, 2), a in axes(IEN_x, 1)
        k = sys.local_of[IEN_x[a, e]]
        k != 0 && push!(elems_of[k], e)
    end
    ΔN_x = cache.bf_volume[6]
    q0 = stop_quality > 0 ? mesh_quality(X0, IEN_x, ΔN_x).mean_ratio : Float64[]
    on_table = [k for k in sys.cnodes if node_dofs[3, k] == 0]

    η, β_b = mdl.η[1], scene.β[1]
    β_c = isempty(scene.β_top) ? β_b : scene.β_top[1]
    dt = scene.t_steps
    X = copy(X0)
    pos3D = [X]
    velocity = Matrix{Float64}[]
    pressure = Vector{Float64}[]
    probe_position = zeros(3, N, len_t + 1)
    for o in 1:N
        probe_position[:, o, 1] = xs[o]
    end
    force = zeros(3, N, len_t)
    contact_history = Vector{Vector{Int}}[]
    projection = zeros(len_t)
    node_inversions = zeros(Int, len_t)
    volume = [mesh_volume(mdl, cache)]
    prange = (sys.nf + 1):(sys.nf + sys.np)
    λrange = (sys.nf + sys.np + 1):(sys.nf + sys.np + sys.nc)
    contacts() = [sys.cnodes[sys.active .& (sys.owner .== o)] for o in 1:N]
    contact_nodes = contacts()
    steps_done, folded, stopped = 0, false, false
    analyses = 0
    for it in 1:len_t
        _assemble_probe_system!(sys, mdl, cache, probes, xs, η, β_b, β_c)
        sys.lu === nothing && (sys.lu = _sparse_lu(sys.K))
        analyses += _needs_analysis(sys.lu)
        reuse_analysis ? _factorize!(sys.lu, sys.K; analyse_on=_analysis_values(sys)) :
                         _factorize!(sys.lu, sys.K)
        if reuse_analysis && _singular(sys.lu) && !_fresh(sys.lu)   # the kept analysis no longer fits
            _reanalyse!(sys.lu)
            analyses += _needs_analysis(sys.lu)
            _factorize!(sys.lu, sys.K; analyse_on=_analysis_values(sys))
        end
        U = reduce(hcat, [probe_velocity[o][:, it] for o in 1:N])
        z = zeros(size(sys.K, 1))
        _probe_solve!(z, sys, sys.G * vec(U))
        v = _probe_nodal_velocity(sys, z)
        f = _probe_nodal_forces(sys, v, z[λrange], U)
        hist = contacts()

        Xn = X .+ dt .* v
        xn = [xs[o] .+ dt .* U[:, o] for o in 1:N]
        _, proj = _update_contact!(sys, Xn, probes, xn, tolL; reanalyse=!reuse_analysis)
        for k in on_table
            sys.active[sys.local_of[k]] || continue
            abs(Xn[3, k] - X0[3, k]) <= 1e-9 * max(1.0, abs(X0[3, k])) ||
                throw(ErrorException("table node $k left the table plane by " *
                                     "$(Xn[3, k] - X0[3, k]) mm in contact"))
            Xn[3, k] = X0[3, k]
        end
        touched = Set{Int}()
        for k in findall(sys.active)
            union!(touched, elems_of[k])
        end
        local ninv
        try
            ninv = _check_folds(Xn, IEN_x, touched, fold_grads, det0, fold_sgn, it, fold_nodes)
        catch e
            (on_fold == :stop && e isa ErrorException && occursin("folded", e.msg)) || rethrow()
            folded = true
            break
        end
        if stop_quality > 0
            tl = collect(touched)
            q = isempty(tl) ? Float64[] : mesh_quality(Xn, IEN_x[:, tl], ΔN_x).mean_ratio
            stopped = any(i -> q[i] < stop_quality && q[i] < q0[tl[i]], eachindex(tl))
        end
        X = Xn
        xs = xn
        mdl.mesh_x.NodeList = X
        push!(pos3D, X)
        push!(velocity, v)
        push!(pressure, z[prange])
        push!(volume, mesh_volume(mdl, cache))
        push!(contact_history, hist)
        for o in 1:N
            force[:, o, it] = vec(sum(f[:, sys.owner .== o], dims=2))
            probe_position[:, o, it + 1] = xs[o]
        end
        projection[it] = proj
        node_inversions[it] = ninv
        contact_nodes = contacts()
        steps_done = it
        stopped && break
    end
    n = steps_done
    return (; pos3D, velocity, pressure, volume, probe_position=probe_position[:, :, 1:(n + 1)],
            probe_velocity=cat([reshape(u[:, 1:n], 3, 1, n) for u in probe_velocity]...; dims=2),
            force=force[:, :, 1:n], contact_history, contact_nodes, projection=projection[1:n],
            node_inversions=node_inversions[1:n], steps_done, folded, stopped, analyses)
end

# The scenario's probe (`scene.probe`, a ProbeContact) with sensitivities: the fits' forward model.
# It records where the probe ended, which `_commit_probe!` makes the next window's start.
function _simulate_probe(mdl::Stokes, scene::SqueezeFlow)
    pc = scene.probe::ProbeContact
    res = simulate_probe(mdl, scene, pc.probe; x_p=pc.x_p, faces=pc.faces, nodes=pc.nodes, sensitivities=true)
    pc.x_end = res.probe_position[:, end]
    pc.nodes_run = copy(res.contact_nodes)
    return res
end

# Called with `update_model!`: the probe stays on the committed mesh (same run, same contact set).
function _commit_probe!(scene::SqueezeFlow)
    pc = scene.probe
    (pc === nothing || pc.x_end === nothing) && return
    pc.x_p = copy(pc.x_end)
    pc.nodes = copy(pc.nodes_run)
    return
end

# One slip coefficient for both faces: d/dβ = ∂/∂β_c + ∂/∂β_b.
function _tie_slips(s)
    tie(A, d) = cat(selectdim(A, d, 1:1), selectdim(A, d, 2:2) .+ selectdim(A, d, 3:3), dims=d)
    return (; θ=(:η, :β), pos3D=[tie(A, 3) for A in s.pos3D], probe_position=tie(s.probe_position, 2),
            probe_velocity=tie(s.probe_velocity, 2), force=tie(s.force, 2), moment=tie(s.moment, 2))
end
