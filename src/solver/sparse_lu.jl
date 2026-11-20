using LinearAlgebra
using SparseArrays
using Pardiso

# The sparse direct solver behind `_refined_solve!` and `_lagged_solve!`, for the symmetric
# matrices of an `ElasticSystem` and a `SqueezeSystem` (Stokes, a saddle point). MKL Pardiso where
# MKL is available (x86-64); UMFPACK everywhere else. On a Stokes squeeze of n = 5653 Pardiso
# factorized in ~9 ms on 8 threads and solved in ~1.3 ms, UMFPACK in ~150 ms and ~3.6 ms. Both
# reach relative residuals ~1e-14.

# UMFPACK's factorization and solves are not thread-safe
const SPARSE_LU_LOCK = ReentrantLock()

const _UmfpackLU = SparseArrays.UMFPACK.UmfpackLU{Float64,Int}

mutable struct _Umfpack
    F::Union{Nothing,_UmfpackLU}
end

mutable struct _Pardiso
    ps::MKLPardisoSolver
    A::SparseMatrixCSC{Float64,Int32}   # lower triangle of K plus every diagonal entry, which
                                        # Pardiso requires; Int32 is Pardiso.jl's index type here,
                                        # anything else is converted on every call
    from::Vector{Int}                   # K.nzval index of each A.nzval entry, 0 = added diagonal
    analysed::Bool
    x::Vector{Float64}                  # every solve goes through these two fixed buffers: MKL's
    b::Vector{Float64}                  # results depend on the alignment of its arguments
    X2::Matrix{Float64}                 # the same for `_solve_pair!`: state and sensitivity as
    B2::Matrix{Float64}                 # the two columns of one right-hand side
end

_sparse_lu(K::SparseMatrixCSC{Float64,Int}) = Pardiso.mkl_is_available() ? _Pardiso(K) : _Umfpack(nothing)

function _Pardiso(K::SparseMatrixCSC{Float64,Int})
    n = size(K, 1)
    colptr = ones(Int32, n + 1); rowval = Int32[]; from = Int[]
    for c in 1:n
        rows = [(K.rowval[k], k) for k in K.colptr[c]:(K.colptr[c+1] - 1) if K.rowval[k] >= c]
        any(r == c for (r, _) in rows) || push!(rows, (c, 0))
        sort!(rows)
        append!(rowval, first.(rows)); append!(from, last.(rows))
        colptr[c+1] = length(rowval) + 1
    end
    ps = MKLPardisoSolver()
    set_matrixtype!(ps, Pardiso.REAL_SYM_INDEF)
    pardisoinit(ps)
    fix_iparm!(ps, :N)
    set_iparm!(ps, 2, 2)      # METIS ordering
    set_iparm!(ps, 8, 0)      # no refinement inside Pardiso: `_refined_solve!` refines
    set_iparm!(ps, 11, 1)     # scaling and weighted matching
    set_iparm!(ps, 13, 1)
    set_iparm!(ps, 34, Pardiso.get_nprocs_mkl())   # fixed thread count: bit-identical repeats
    L = SparseMatrixCSC(n, n, colptr, rowval, zeros(length(rowval)))
    f = _Pardiso(ps, L, from, false, zeros(n), zeros(n), zeros(n, 2), zeros(n, 2))
    # Pardiso's memory lives outside Julia's heap
    finalizer(f) do f
        f.analysed || return
        set_phase!(f.ps, Pardiso.RELEASE_ALL)
        try pardiso(f.ps) catch end
    end
    return f
end

_factorize!(f::_Pardiso, K::SparseMatrixCSC{Float64,Int}) = _factorize_copied!(_copy_values!(f, K))

function _copy_values!(f::_Pardiso, K::SparseMatrixCSC{Float64,Int})
    nz, Kz, from = f.A.nzval, K.nzval, f.from
    @inbounds for i in eachindex(from)
        k = from[i]
        nz[i] = k == 0 ? 0.0 : Kz[k]
    end
    return f
end

# Touches nothing but `f`, so it may run on another thread (squeeze_system.jl's background
# refactorization).
function _factorize_copied!(f::_Pardiso)
    # Analysed once per handle. The analysis uses K's values too (scaling, matching), not only its
    # pattern, so a SqueezeSystem analyses its two handles at the same K (`_refactor!`).
    if !f.analysed
        set_phase!(f.ps, Pardiso.ANALYSIS)
        pardiso(f.ps, f.x, f.A, f.b)
        f.analysed = true
    end
    set_phase!(f.ps, Pardiso.NUM_FACT)
    pardiso(f.ps, f.x, f.A, f.b)
    return f
end

function _factorize!(f::_Umfpack, K::SparseMatrixCSC{Float64,Int})
    lock(SPARSE_LU_LOCK) do
        f.F === nothing ? (f.F = lu(K)) : lu!(f.F, K)
    end
    return f
end

function _solve!(x::AbstractVector{Float64}, f::_Pardiso, b::AbstractVector{Float64})
    copyto!(f.b, b)
    set_phase!(f.ps, Pardiso.SOLVE_ITERATIVE_REFINE)
    pardiso(f.ps, f.x, f.A, f.b)
    return copyto!(x, f.x)
end

_solve!(x::AbstractVector{Float64}, f::_Umfpack, b::AbstractVector{Float64}) =
    lock(() -> ldiv!(x, f.F, b), SPARSE_LU_LOCK)

# x = F \ b and y = F \ c: the Stokes squeeze with its sensitivities. Pardiso takes both as one
# n×2 right-hand side (2.8 ms against 4.0 for two calls; Carreau/5 conformed squeeze, n = 8579).
function _solve_pair!(x, y, f::_Pardiso, b, c)
    copyto!(view(f.B2, :, 1), b)
    copyto!(view(f.B2, :, 2), c)
    set_phase!(f.ps, Pardiso.SOLVE_ITERATIVE_REFINE)
    pardiso(f.ps, f.X2, f.A, f.B2)
    copyto!(x, view(f.X2, :, 1))
    copyto!(y, view(f.X2, :, 2))
    return nothing
end

# UMFPACK one after the other (the realtime_solver line ran them at once on a copy of F)
function _solve_pair!(x, y, f::_Umfpack, b, c)
    _solve!(x, f, b)
    _solve!(y, f, c)
    return nothing
end

# Whether the last factorization found K singular, e.g. a rigid-body mode no boundary condition
# removes. Neither solver refuses: Pardiso perturbs the zero pivots, UMFPACK keeps its rounding-level
# ones, and a solve then returns some solution with an arbitrary amount of that mode. Pardiso
# counts the perturbed pivots; for UMFPACK, min|diag U| / max|diag U| sits at rounding level
# (~1e-15) when a mode is free, against ~1e-9 even for a deliberately tiny slip (β = 1e-9 kPa/mm).
_singular(f::_Pardiso) = get_iparm(f.ps, 14) > 0
_singular(f::_Umfpack) = f.F.info[SparseArrays.LibSuiteSparse.UMFPACK_RCOND + 1] < 1e-12

# Pardiso refactorizes in about three refinement rounds' time, so once a round shows the
# factorization has gone stale — contracting the residual by less than 20×, which took ~25 steps
# of mesh deformation on the former Stokes squeeze — it is replaced at the start of the next step,
# before any round is spent on it (a SqueezeSystem: in the background, squeeze_system.jl). UMFPACK
# takes ~40 rounds' worth, so it never does that; only a solve that needs more than five rounds
# refactorizes, there and then (Pardiso: if refining stops working).
_stale(::_Pardiso, ρ::Float64) = ρ > 0.05
_stale(::_Umfpack, ρ::Float64) = false
_refactor_now(::_Pardiso, ρ::Float64, rounds::Int) = ρ > 0.5
_refactor_now(::_Umfpack, ρ::Float64, rounds::Int) = rounds > 5
