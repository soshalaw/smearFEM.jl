using LinearAlgebra
using SparseArrays

# Parameter sensitivities of `simulate_probe`, θ = [η, β_c, β_b] (probe_arbitrary_surface.pdf,
# Section 9), exact over the whole run: each step's derivative includes the geometric term, the
# change of the system with the node positions X and the probe position x_p that earlier steps'
# parameters moved (dX/dθ, dx_p/dθ carried from step to step).
#
# One step, M0 z = G u_p with z = [a_0; p; λ]. For one parameter ξ, with the total derivative
# d = ∂/∂ξ + ∂/∂X·dX + ∂/∂x_p·dx_p:
#
#     r  = dG u_p - dM0 z                         (no solve: products)
#     c  = E'dS E u_p - dG'z - Z'r = dC u_p        (M0 symmetric: G'M0⁻¹ = Z')
#     du_p: 0 on velocity-driven directions, -C_ff⁻¹ c_f on force-driven ones (dF_f = 0)
#     dz = M0⁻¹ r + Z du_p                          (one solve on the step's factorization)
#     dF = c + C du_p
#
# Only the contact terms enter E'dS E u_p - dG'z, and with g_k = λ_k dn_k - Σ_b dS_kb (a_b - u_p)
# (the derivative of the nodal force at fixed λ, a and u_p) it equals Σ_k g_k, while g_k is also
# the contact part of r's velocity rows. The probe's multiplier rows of r get dn_k·(a_k - u_p).
#
# Contact update (`_update_contact!`): a node projected onto the probe, X_k ← x_p + z(X_k - x_p), carries
# dX_k ← dx_p + J (dX_k - dx_p), J = ∂z/∂y; inactive candidates have no multiplier and no normal. Exact
# for the discrete run at a fixed contact history (which step each node joined).
#
# Geometry: the volume (η K̄, B) and the table slip change as in `simulate` (`_shape_volume!`,
# `_shape_slip!`); on the contact, the face mass m_q (area element) and the normals,
# dn_k = -(I - n_k n_kᵀ) H(x_k - x_p) (dX_k - dx_p) / |∇φ_p|, through P_a = I - n_a n_aᵀ in the slip
# blocks S_ab = β_c m_q P_a P_b and through the multiplier blocks Bc = -blockdiag(n_kᵀ).

# Work arrays and the carried sensitivities of one `simulate_probe` call.
mutable struct _ProbeSensitivity
    Kη::SparseMatrixCSC{Float64,Int}      # ∂M0/∂η: the viscous part at unit η, on M0's pattern
    btm_row::Vector{Int}                  # row and column of each bottom-slip entry (sys.btm_pos)
    btm_col::Vector{Int}
    bufs::ShapeProductBuffers
    ys::Vector{Vector{Float64}}           # geometric products δM0 z of the volume and the table
    dX::Vector{Matrix{Float64}}           # dX/dξ (3 × nNodes) per parameter
    dxp::Matrix{Float64}                  # dx_p/dξ (3 × nθ)
    δn::Matrix{Float64}                   # (3, nc) geometric derivative of the normals
    δm::Vector{Float64}                   # (npair) geometric derivative of the contact face mass
end

function _ProbeSensitivity(sys::ProbeSystem, mdl::Stokes)
    K = sys.K
    nθ = 3
    ne = size(mdl.mesh_x.IEN, 2)
    nN = size(sys.node_dofs, 2)
    chunks = collect(Iterators.partition(1:ne, cld(ne, Threads.nthreads())))
    bufs = ShapeProductBuffers([zeros(3, nN, nθ) for _ in chunks], [zeros(sys.np, nθ) for _ in chunks],
                               zeros(3, nN), chunks)
    btm_col = [searchsortedlast(K.colptr, p) for p in sys.btm_pos]
    Kη = SparseMatrixCSC(size(K)..., K.colptr, K.rowval, zeros(length(K.nzval)))
    return _ProbeSensitivity(Kη, K.rowval[sys.btm_pos], btm_col, bufs,
                             [zeros(size(K, 1)) for _ in 1:nθ], [zeros(3, nN) for _ in 1:nθ], zeros(3, nθ),
                             zeros(3, sys.nc), zeros(size(sys.pairs, 2)))
end

# Kη.nzval = the viscous gathers at unit η (the element matrices of the step's geometry).
function _gather_viscous!(sens::_ProbeSensitivity, sys::ProbeSystem)
    nz = sens.Kη.nzval
    Kv, vp, vs = sys.Ke_visc, sys.visc_ptr, sys.visc_src
    @sync for chunk in Iterators.partition(1:length(nz), cld(length(nz), Threads.nthreads()))
        Threads.@spawn @inbounds for p in chunk
            v = 0.0
            for k in vp[p]:(vp[p+1] - 1)
                v += Kv[vs[k]]
            end
            nz[p] = v
        end
    end
    return nothing
end

# M0 x = b by the step's factorization and iterative refinement, to relative residual `tol` or
# a componentwise backward error at round-off (`_backward_error`; near no-slip the residual
# stalls far above `tol`). M0 is symmetric up to round-off in its assembly.
function _probe_solve!(x::AbstractVector{Float64}, sys::ProbeSystem, b::AbstractVector{Float64};
                       tol::Real=1e-12, max_rounds::Int=5)
    _solve!(x, sys.lu, b)
    r = similar(x)
    dx = similar(x)
    nb = norm(b)
    for round in 0:max_rounds
        mul!(r, sys.K, x)
        r .= b .- r
        (norm(r) <= tol * nb || _backward_error(sys.K, b, x, r) <= _ROUNDOFF) && return x
        round == max_rounds && error("probe solve did not converge: relative residual $(norm(r) / nb)")
        _solve!(dx, sys.lu, r)
        x .+= dx
    end
end

# sens.ys[j] = (∂M0/∂X · dX_j) z for the volume and the table slip (rows of M0's unknowns).
function _probe_shape_products!(sens::_ProbeSensitivity, sys::ProbeSystem, mdl::Stokes,
                                cache::StokesBasisCache, v::Matrix{Float64}, p::AbstractVector{Float64},
                                η::Real, β_b::Real)
    _, ΔN_u_gp, N_p_gp, _, _, ΔN_x_gp, wpoints = cache.bf_volume
    X::Matrix{Float64} = mdl.mesh_x.NodeList
    IEN_x::Matrix{Int} = mdl.mesh_x.IEN
    IEN_u::Matrix{Int} = mdl.mesh_u.IEN
    IEN_p::Matrix{Int} = mdl.mesh_p.IEN
    Np = [N_p_gp[gp][k] for gp in eachindex(wpoints), k in eachindex(N_p_gp[1])]
    bufs, Ws, ys = sens.bufs, sens.dX, sens.ys
    @sync for (c, chunk) in enumerate(bufs.chunks)
        Threads.@spawn _shape_volume!(bufs.fV[c], bufs.fp[c], chunk, X, IEN_x, IEN_u, IEN_p, v, p, Ws,
                                      ΔN_u_gp, ΔN_x_gp, Np, wpoints, Float64(η))
    end
    nnd = length(sys.node_dofs)
    for d in eachindex(Ws)
        y = ys[d]
        fill!(y, 0.0)
        for c in eachindex(bufs.chunks)
            fV, fp = bufs.fV[c], bufs.fp[c]
            @inbounds for i in eachindex(sys.node_dofs)
                k = sys.node_dofs[i]
                k != 0 && (y[k] += fV[(d - 1) * nnd + i])
            end
            @inbounds for k in 1:sys.np
                y[sys.nf + k] += fp[k, d]
            end
        end
    end
    N_s_gp, ΔN_s_gp, _, _, _, _, ws = cache.bf_surface
    _shape_slip!(ys, sys, mdl.mesh_x.IEN_bottom, X, v, Ws, N_s_gp, ΔN_s_gp, ws, Float64(β_b), (0.0, 0.0),
                 nothing)
    return ys
end

# Geometric derivatives of the contact normals (sens.δn) and face mass (sens.δm) for the node
# displacement W and the probe displacement w_p.
function _contact_shape!(sens::_ProbeSensitivity, sys::ProbeSystem, mdl::Stokes, cache::StokesBasisCache,
                         probe::AbstractProbe, x_p::AbstractVector, W::Matrix{Float64}, w_p::AbstractVector)
    X::Matrix{Float64} = mdl.mesh_x.NodeList
    for (k, node) in enumerate(sys.cnodes)
        if !sys.active[k]                    # no multiplier, no normal
            sens.δn[:, k] .= 0.0
            continue
        end
        y = X[:, node] .- x_p
        n = view(sys.normals, :, k)
        δg = probe_hessian(probe, y) * (W[:, node] .- w_p)
        sens.δn[:, k] = -(δg .- n .* dot(n, δg)) ./ norm(probe_gradient(probe, y))
    end
    N_gp, ΔN_gp, _, _, _, _, wpoints = cache.bf_surface
    δm = fill!(resize!(sens.δm, length(sys.m)), 0.0)    # the contact faces change with the set
    cf = sys.cfaces
    nS = size(cf, 1)
    @inbounds for f in axes(cf, 2), gp in eachindex(wpoints)
        ΔN, N = ΔN_gp[gp], N_gp[gp]
        t1 = t2 = δt1 = δt2 = (0.0, 0.0, 0.0)
        for a in 1:nS
            k = cf[a, f]
            x = (X[1, k], X[2, k], X[3, k])
            w = (W[1, k], W[2, k], W[3, k])
            t1 = t1 .+ ΔN[a, 1] .* x
            t2 = t2 .+ ΔN[a, 2] .* x
            δt1 = δt1 .+ ΔN[a, 1] .* w
            δt2 = δt2 .+ ΔN[a, 2] .* w
        end
        c = _cross(t1, t2)
        dc = _cross(δt1, t2) .+ _cross(t1, δt2)
        δw = wpoints[gp] * (c[1]*dc[1] + c[2]*dc[2] + c[3]*dc[3]) / sqrt(c[1]^2 + c[2]^2 + c[3]^2)
        for b in 1:nS, a in 1:nS
            δm[sys.pair_of[a, b, f]] += δw * N[a] * N[b]
        end
    end
    return sens
end

# Derivative of the slip block S_ab of pair q: material (∂/∂β_c, `material`) plus geometric
# (`geometric`: from sens.δm and sens.δn).
function _slip_block_derivative(sys::ProbeSystem, sens::_ProbeSensitivity, q::Int, β_c::Real,
                                material::Bool, geometric::Bool)
    a, b = sys.pairs[1, q], sys.pairs[2, q]
    na, nb = sys.normals[:, a], sys.normals[:, b]
    Pa, Pb = I - na * na', I - nb * nb'
    dS = material ? sys.m[q] .* (Pa * Pb) : zeros(3, 3)
    if geometric
        δna, δnb = sens.δn[:, a], sens.δn[:, b]
        δPa = -(δna * na' + na * δna')
        δPb = -(δnb * nb' + nb * δnb')
        dS .+= β_c .* (sens.δm[q] .* (Pa * Pb) .+ sys.m[q] .* (δPa * Pb .+ Pa * δPb))
    end
    return dS
end

# One step's derivatives for parameter j (1 η, 2 β_c, 3 β_b); updates nothing in sens.
# Returns du_p, the nodal velocity derivative da (3 × nNodes), dF and dM.
function _probe_step_derivative(sys::ProbeSystem, sens::_ProbeSensitivity, mdl::Stokes,
                                cache::StokesBasisCache, probe::AbstractProbe, j::Int,
                                x_p::Vector{Float64}, z::Vector{Float64}, v::Matrix{Float64},
                                λ::AbstractVector{Float64}, f::Matrix{Float64}, u_p::Vector{Float64},
                                C::Matrix{Float64}, If::Vector{Int}, β_c::Real, geometric::Bool)
    n = size(sys.K, 1)
    iλ0 = sys.nf + sys.np
    X::Matrix{Float64} = mdl.mesh_x.NodeList
    r = zeros(n)
    if j == 1
        mul!(r, sens.Kη, z, -1.0, 0.0)
    elseif j == 3
        @inbounds for i in eachindex(sys.btm_pos)
            r[sens.btm_row[i]] -= sys.btm_nz[i] * z[sens.btm_col[i]]
        end
    end
    if geometric
        r .-= sens.ys[j]
        _contact_shape!(sens, sys, mdl, cache, probe, x_p, sens.dX[j], view(sens.dxp, :, j))
    end
    # contact: g_k = λ_k dn_k - Σ_b dS_kb (a_b - u_p)
    g = geometric ? sens.δn .* λ' : zeros(3, sys.nc)
    if j == 2 || geometric
        for q in axes(sys.pairs, 2)
            a, b = sys.pairs[1, q], sys.pairs[2, q]
            dS = _slip_block_derivative(sys, sens, q, β_c, j == 2, geometric)
            @views g[:, a] .-= dS * (v[:, sys.cnodes[b]] .- u_p)
        end
    end
    for (k, node) in enumerate(sys.cnodes)
        for i in 1:3
            row = sys.node_dofs[i, node]
            row != 0 && (r[row] += g[i, k])
        end
        geometric && (r[iλ0 + k] += dot(view(sens.δn, :, k), view(v, :, node) .- u_p))
    end
    c = vec(sum(g, dims=2)) .- sys.Z' * r
    du = zeros(3)
    isempty(If) || (du[If] = -(C[If, If] \ c[If]))
    dz = _probe_solve!(zeros(n), sys, r)
    dz .+= sys.Z * du
    dF = c .+ C * du
    da = _probe_nodal_velocity(sys, dz)

    # moment M = Σ_k (x_k - x_p) × f_k, f_k = λ_k n_k - Σ_b S_kb (a_b - u_p)
    df = sys.normals .* view(dz, (iλ0 + 1):(iλ0 + sys.nc))' .+ g
    for q in axes(sys.pairs, 2)
        a, b = sys.pairs[1, q], sys.pairs[2, q]
        @views df[:, a] .-= _slip_block(sys, q, β_c) * (da[:, sys.cnodes[b]] .- du)
    end
    dM = zeros(3)
    for (k, node) in enumerate(sys.cnodes)
        dM .+= cross(X[:, node] .- x_p, df[:, k])
        geometric && (dM .+= cross(sens.dX[j][:, node] .- sens.dxp[:, j], f[:, k]))
    end
    return du, da, dF, dM
end
