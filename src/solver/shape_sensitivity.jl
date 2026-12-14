# Shape derivative of the squeeze-flow system: (∂K/∂X · W) x, matrix-free.
#
# The nodes move with the fluid, X_{k+1} = X_k + Δt v(X_k, θ), so the exact sensitivity of the node
# positions S = dX/dθ follows
#
#     S_{k+1} = S_k + Δt (∂v/∂θ + ∂v/∂X · S_k),     K (∂x/∂X · S) = -(∂K/∂X · S) x,
#
# with the prescribed rows of the right-hand side zeroed, as for ∂/∂β. Dropping the second term is
# the frozen-geometry approximation (exact after one step only). This file computes (∂K/∂X · W) x
# for several node-displacement fields W at once, element by element, without forming ∂K/∂X.
#
# With G = ∇W (physical gradient of W in the geometry basis) at a Gauss point:
#     δ det J = det J tr G,   δ∇N = -Gᵀ ∇N,   δ(∇v) = -(∇v) G,
# so for the viscous rows η w E ∇N_a (E = ∇v + ∇vᵀ), the pressure-gradient rows -w p ∇N_a and the
# divergence rows -w N_k div v:
#     δ(η w E ∇N_a) = η w (tr G E ∇N_a + δE ∇N_a - E Gᵀ ∇N_a),   δE = -(∇v G) - (∇v G)ᵀ
#     δ(-w p ∇N_a)   = -w p (tr G ∇N_a - Gᵀ ∇N_a)
#     δ(-w N_k div v) = -w N_k (tr G div v - tr(∇v G))
# On the top and bottom faces only the area element changes: δ|t1 × t2| = n̂·(δt1 × t2 + t1 × δt2),
# multiplying β ∫ N_a s_i (s = tangential slip velocity, u - U on the top under shear) and, in the
# tangential plate rows, -β_t ∫ s_i.

"""
    ShapeProductBuffers(sys, mdl, nd)

Work arrays of `_shape_products!` for `nd` displacement fields: per thread chunk, the nodal and
pressure accumulators; allocated once per `simulate` call.
"""
struct ShapeProductBuffers
    fV::Vector{Array{Float64,3}}     # (3, nNodes, nd) per chunk
    fp::Vector{Matrix{Float64}}      # (np, nd) per chunk
    V::Matrix{Float64}               # nodal velocity of x
    chunks::Vector{UnitRange{Int}}
end

function ShapeProductBuffers(sys::SqueezeSystem, mdl::Stokes, nd::Int)
    ne = size(mdl.mesh_x.IEN, 2)
    nN = size(sys.node_dofs, 2)
    chunks = collect(Iterators.partition(1:ne, cld(ne, Threads.nthreads())))
    return ShapeProductBuffers([zeros(3, nN, nd) for _ in chunks], [zeros(sys.np, nd) for _ in chunks],
                               zeros(size(sys.node_dofs)), chunks)
end

"""
    _shape_products!(ys, sys, mdl, cache, Ws, x, η, β, β_top, bufs)

ys[d] = (∂K/∂X · Ws[d]) x for each node-displacement field Ws[d] (3 × nNodes), at the current
geometry and the viscosity and slip K was assembled with. x is a full solution [q_f; p; μ]
(prescribed plate velocities included). Rows follow K's unknowns.
"""
function _shape_products!(ys::AbstractVector{<:AbstractVector{Float64}}, sys::SqueezeSystem, mdl::Stokes,
                          cache::StokesBasisCache, Ws::AbstractVector{<:AbstractMatrix{Float64}},
                          x::AbstractVector{Float64}, η::Real, β::Real, β_top::Real,
                          bufs::ShapeProductBuffers)
    nd = length(Ws)
    _, ΔN_u_gp, N_p_gp, _, _, ΔN_x_gp, wpoints = cache.bf_volume
    X::Matrix{Float64} = mdl.mesh_x.NodeList
    IEN_x::Matrix{Int} = mdl.mesh_x.IEN
    IEN_u::Matrix{Int} = mdl.mesh_u.IEN
    IEN_p::Matrix{Int} = mdl.mesh_p.IEN
    ngp = length(wpoints)
    Np = [N_p_gp[gp][k] for gp in 1:ngp, k in eachindex(N_p_gp[1])]
    nf = sys.nf
    V = _nodal_velocity!(bufs.V, Vector{Float64}(x), sys)
    p = view(x, (nf + 1):(nf + sys.np))
    @sync for (c, chunk) in enumerate(bufs.chunks)
        Threads.@spawn _shape_volume!(bufs.fV[c], bufs.fp[c], chunk, X, IEN_x, IEN_u, IEN_p, V, p, Ws,
                                      ΔN_u_gp, ΔN_x_gp, Np, wpoints, Float64(η))
    end
    for d in 1:nd
        y = ys[d]
        fill!(y, 0.0)
        for c in eachindex(bufs.chunks)
            fV, fp = bufs.fV[c], bufs.fp[c]
            @inbounds for i in eachindex(sys.node_dofs)
                k = sys.node_dofs[i]
                k != 0 && (y[k] += fV[(d - 1) * length(sys.node_dofs) + i])
            end
            @inbounds for k in 1:sys.np
                y[nf + k] += fp[k, d]
            end
        end
    end
    # slip faces: top (with the plate's tangential velocity under shear) and bottom
    N_s_gp, ΔN_s_gp, _, _, _, _, ws = cache.bf_surface
    Ut = sys.nplate == 3 ? (x[_plate_index(sys, 2)], x[_plate_index(sys, 3)]) : (0.0, 0.0)
    plate_rows = sys.nplate == 3 ? (_plate_index(sys, 2), _plate_index(sys, 3)) : nothing
    _shape_slip!(ys, sys, mdl.mesh_x.IEN_top, X, V, Ws, N_s_gp, ΔN_s_gp, ws, Float64(β_top), Ut, plate_rows)
    _shape_slip!(ys, sys, mdl.mesh_x.IEN_bottom, X, V, Ws, N_s_gp, ΔN_s_gp, ws, Float64(β), (0.0, 0.0), nothing)
    return ys
end

function _shape_volume!(fV::Array{Float64,3}, fp::Matrix{Float64}, chunk::UnitRange{Int}, X::Matrix{Float64},
                        IEN_x::Matrix{Int}, IEN_u::Matrix{Int}, IEN_p::Matrix{Int}, V::Matrix{Float64},
                        p::AbstractVector{Float64}, Ws::AbstractVector{<:AbstractMatrix{Float64}},
                        ΔN_u_gp::Vector{Matrix{Float64}}, ΔN_x_gp::Vector{Matrix{Float64}}, Np::Matrix{Float64},
                        wpoints::Vector{Float64}, η::Float64)
    fill!(fV, 0.0)
    fill!(fp, 0.0)
    nd = length(Ws)
    nX, nU, nP = size(IEN_x, 1), size(IEN_u, 1), size(IEN_p, 1)
    coords = zeros(3, nX)
    gu = zeros(3, nU)
    gx = zeros(3, nX)
    @inbounds for e in chunk
        for a in 1:nX, i in 1:3
            coords[i, a] = X[i, IEN_x[a, e]]
        end
        for gp in eachindex(wpoints)
            (i11, i12, i13, i21, i22, i23, i31, i32, i33), detJ = _inverse_jacobian(coords, ΔN_x_gp[gp])
            w = wpoints[gp] * abs(detJ)
            for (g, ΔN, n) in ((gu, ΔN_u_gp[gp], nU), (gx, ΔN_x_gp[gp], nX))
                for b in 1:n
                    s, t, u = ΔN[b, 1], ΔN[b, 2], ΔN[b, 3]
                    g[1, b] = s*i11 + t*i21 + u*i31
                    g[2, b] = s*i12 + t*i22 + u*i32
                    g[3, b] = s*i13 + t*i23 + u*i33
                end
            end
            # L = ∇v (L[i,j] = ∂v_i/∂x_j), the pressure at the point
            L = _grad(V, IEN_u, e, gu)
            ph = 0.0
            for k in 1:nP
                ph += Np[gp, k] * p[IEN_p[k, e]]
            end
            E = L + L'
            divv = L[1, 1] + L[2, 2] + L[3, 3]
            for d in 1:nd
                G = _grad(Ws[d], IEN_x, e, gx)
                trG = G[1, 1] + G[2, 2] + G[3, 3]
                LG = L * G
                δE = -(LG + LG')
                A = trG * E + δE         # acts on ∇N_a
                for a in 1:nU
                    ga = (gu[1, a], gu[2, a], gu[3, a])
                    Gtg = (G[1, 1]*ga[1] + G[2, 1]*ga[2] + G[3, 1]*ga[3],
                           G[1, 2]*ga[1] + G[2, 2]*ga[2] + G[3, 2]*ga[3],
                           G[1, 3]*ga[1] + G[2, 3]*ga[2] + G[3, 3]*ga[3])   # Gᵀ ∇N_a
                    node = IEN_u[a, e]
                    for i in 1:3
                        visc = A[i, 1]*ga[1] + A[i, 2]*ga[2] + A[i, 3]*ga[3] -
                               (E[i, 1]*Gtg[1] + E[i, 2]*Gtg[2] + E[i, 3]*Gtg[3])
                        fV[i, node, d] += w * (η * visc - ph * (trG * ga[i] - Gtg[i]))
                    end
                end
                ddiv = trG * divv - (LG[1, 1] + LG[2, 2] + LG[3, 3])
                for k in 1:nP
                    fp[IEN_p[k, e], d] -= w * Np[gp, k] * ddiv
                end
            end
        end
    end
    return nothing
end

# Physical gradient (3×3 tuple-backed matrix) of a nodal field F (3 × nNodes) on element e.
@inline function _grad(F::AbstractMatrix{Float64}, IEN::Matrix{Int}, e::Int, g::Matrix{Float64})
    a11 = a12 = a13 = a21 = a22 = a23 = a31 = a32 = a33 = 0.0
    @inbounds for b in axes(g, 2)
        n = IEN[b, e]
        f1, f2, f3 = F[1, n], F[2, n], F[3, n]
        g1, g2, g3 = g[1, b], g[2, b], g[3, b]
        a11 += f1*g1; a12 += f1*g2; a13 += f1*g3
        a21 += f2*g1; a22 += f2*g2; a23 += f2*g3
        a31 += f3*g1; a32 += f3*g2; a33 += f3*g3
    end
    return _M3(a11, a12, a13, a21, a22, a23, a31, a32, a33)
end

# A small immutable 3×3 matrix (row-major constructor) with the products the kernel needs.
struct _M3
    m::NTuple{9,Float64}     # column-major
end
_M3(a11, a12, a13, a21, a22, a23, a31, a32, a33) = _M3((a11, a21, a31, a12, a22, a32, a13, a23, a33))
@inline Base.getindex(A::_M3, i::Int, j::Int) = A.m[(j - 1) * 3 + i]
@inline Base.adjoint(A::_M3) = _M3(A[1, 1], A[2, 1], A[3, 1], A[1, 2], A[2, 2], A[3, 2], A[1, 3], A[2, 3], A[3, 3])
@inline Base.:+(A::_M3, B::_M3) = _M3(A.m .+ B.m)
@inline Base.:-(A::_M3) = _M3(.-A.m)
@inline Base.:*(s::Real, A::_M3) = _M3(s .* A.m)
@inline function Base.:*(A::_M3, B::_M3)
    _M3(ntuple(k -> begin
            i, j = mod1(k, 3), cld(k, 3)
            A[i, 1] * B[1, j] + A[i, 2] * B[2, j] + A[i, 3] * B[3, j]
        end, 9))
end

function _shape_slip!(ys, sys::SqueezeSystem, IEN_s::Matrix{Int}, X::Matrix{Float64}, V::Matrix{Float64},
                      Ws::AbstractVector{<:AbstractMatrix{Float64}}, N_gp::Vector{Vector{Float64}},
                      ΔN_gp::Vector{Matrix{Float64}}, wpoints::Vector{Float64}, β::Float64,
                      Ut::NTuple{2,Float64}, plate_rows)
    nS = size(IEN_s, 1)
    @inbounds for f in axes(IEN_s, 2), gp in eachindex(wpoints)
        ΔN, N = ΔN_gp[gp], N_gp[gp]
        t1 = t2 = (0.0, 0.0, 0.0)
        s1 = s2 = 0.0
        for a in 1:nS
            n = IEN_s[a, f]
            t1 = t1 .+ ΔN[a, 1] .* (X[1, n], X[2, n], X[3, n])
            t2 = t2 .+ ΔN[a, 2] .* (X[1, n], X[2, n], X[3, n])
            s1 += N[a] * V[1, n]; s2 += N[a] * V[2, n]
        end
        s1 -= Ut[1]; s2 -= Ut[2]
        c = _cross(t1, t2)
        nc = sqrt(c[1]^2 + c[2]^2 + c[3]^2)
        for d in eachindex(Ws)
            W = Ws[d]
            δt1 = δt2 = (0.0, 0.0, 0.0)
            for a in 1:nS
                n = IEN_s[a, f]
                δt1 = δt1 .+ ΔN[a, 1] .* (W[1, n], W[2, n], W[3, n])
                δt2 = δt2 .+ ΔN[a, 2] .* (W[1, n], W[2, n], W[3, n])
            end
            dc = _cross(δt1, t2) .+ _cross(t1, δt2)
            δw = β * wpoints[gp] * (c[1]*dc[1] + c[2]*dc[2] + c[3]*dc[3]) / nc
            y = ys[d]
            for a in 1:nS
                n = IEN_s[a, f]
                k1, k2 = sys.node_dofs[1, n], sys.node_dofs[2, n]
                k1 != 0 && (y[k1] += δw * N[a] * s1)
                k2 != 0 && (y[k2] += δw * N[a] * s2)
            end
            if plate_rows !== nothing
                y[plate_rows[1]] -= δw * s1
                y[plate_rows[2]] -= δw * s2
            end
        end
    end
    return nothing
end

@inline _cross(a, b) = (a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])
