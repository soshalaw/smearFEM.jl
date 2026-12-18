# fit_model with 3D observations: the side-surface nodes of a synthetic run at θ_gt, no camera.
# Same small problem as tikhonov_test.jl.

using smearFEM, LinearAlgebra, Test
include("field_helpers.jl")

r, h = 25.0, 40.0
ndim = 3
fem = (:Hex, 2, ndim, :Hex, 1, 1, :Hex, 2)   # u shape/order/ndof, p shape/order/ndof, x shape/order
ne = 6
sim_time, steps = 0.5, 5
t_steps = sim_time/steps
control, visc = "force", "constant"
F = -9.813e3*0.85*ones(Float64, round(Int, sim_time/t_steps))
geom = Cylinder(r, h)
θ_gt, θ0 = [100.0, 100.0], [70.0, 130.0]

mdl, scn = def_problem(geom, ne, θ_gt[1], fem..., θ_gt[2], F, control, visc, sim_time, t_steps)
cond = Conditions()
pos3D = simulate(mdl, scn, cond)[4]
side = mdl.mesh_u.side_nodes
obs = Vector{AbstractArray}([x[:, side] for x in pos3D])

fresh() = def_problem(geom, ne, θ0[1], fem..., θ0[2], F, control, visc, sim_time, t_steps)

@testset "fit_model on 3D observations" begin
    for method in (:gn, :lm, :gn_tikhonov)
        m, s = fresh()
        kw = method == :gn_tikhonov ? (; λ_scale=0.0) : (;)
        st = fit_model(m, s, cond, obs, copy(θ0); method=method, kw...)
        @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-3)
        @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-3)
    end
end

@testset "side-node normals point radially outward" begin
    X = pos3D[1]
    nrm = smearFEM._side_normals(mdl, X)
    @test size(nrm) == (3, length(side))
    @test all(c -> isapprox(norm(c), 1.0; atol=1e-12), eachcol(nrm))
    c = vec(sum(X[1:2, side]; dims=2)) ./ length(side)          # cylinder axis (x-y centre)
    zs = X[3, side]
    away = findall(z -> minimum(zs) + 1 < z < maximum(zs) - 1, zs)  # off the rims
    radial = [X[1:2, side[i]] .- c for i in away]
    cosines = [dot(nrm[1:2, i], ρ) / norm(ρ) for (i, ρ) in zip(away, radial)]
    @test minimum(cosines) > 0.999
    @test maximum(abs.(nrm[3, away])) < 0.05
end

# φ_s of a simulated frame, as perception would send it: the side as the radius profile R(z)
# through the side nodes (the squeeze is axisymmetric), the plates as planes, NaN outside the
# truncation band and where `hidden` holds.
function surface_field(x; δ=1.0, hidden=(x, y, z) -> false)
    c = vec(sum(x[1:2, side]; dims=2)) ./ length(side)
    zs, rs = x[3, side], hypot.(x[1, side] .- c[1], x[2, side] .- c[2])
    levels = unique(round.(sort(zs); digits=6))
    R = [sum(rs[abs.(zs .- l) .< 1e-5]) / count(abs.(zs .- l) .< 1e-5) for l in levels]
    function Rz(z)
        z <= levels[1] && return R[1]
        z >= levels[end] && return R[end]
        k = searchsortedlast(levels, z)
        t = (z - levels[k]) / (levels[k+1] - levels[k])
        return (1 - t) * R[k] + t * R[k+1]
    end
    top, w = levels[end], maximum(R) + 3
    f(px, py, pz) = max(hypot(px - c[1], py - c[2]) - Rz(pz), pz - top, -pz)
    return test_field(f, (c[1] - w, c[2] - w, -3.0), (c[1] + w, c[2] + w, top + 3), δ; hidden)
end

@testset "fit_model with GatedClosestPointCost on φ_s fields" begin
    gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
    fields = [surface_field(x) for x in pos3D]

    m, s = fresh()
    st = fit_model(m, s, cond, fields, copy(θ0); cost=gate)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-2)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-2)

    # A quarter of the surface hidden (an occluder, NaN in φ_s): its nodes find no crossing in
    # their patch, drop out, and the rest still identify θ.
    c = vec(sum(pos3D[1][1:2, side]; dims=2)) ./ length(side)
    occluded = [surface_field(x; hidden=(px, py, pz) -> py > c[2] + 10.0) for x in pos3D]
    m, s = fresh()
    st = fit_model(m, s, cond, occluded, copy(θ0); cost=gate)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-2)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-2)
end

# θ = [η, β_top, β_b]: top and bottom slip fitted apart, under a shear force (rows n, x, y), and
# without shear (the top slip then shows only through the squeeze).
@testset "fit_model with three parameters [η, β_top, β_b]" begin
    θ3_gt, θ3_0 = [100.0, 50.0, 150.0], [70.0, 80.0, 110.0]
    Fs = [F'; 20000.0 * ones(length(F))'; -10000.0 * ones(length(F))']
    for (label, cp) in (("shear", Fs), ("squeeze", F))
        mk(θ) = def_problem(geom, ne, θ[1], fem..., θ[3], cp, control, visc, sim_time, t_steps; β_top=[θ[2]])
        m_gt, s_gt = mk(θ3_gt)
        obs3 = Vector{AbstractArray}([x[:, side] for x in simulate(m_gt, s_gt, cond; sensitivities=false)[4]])
        for method in (:gn, :lm)
            m, s = mk(θ3_0)
            st = fit_model(m, s, cond, obs3, copy(θ3_0); method=method)
            @test length(st["θ"]) == 3
            @test isapprox(st["θ"], θ3_gt; rtol=1e-3)
            @test st["β_top"] == st["θ"][2] && st["β"] == st["θ"][3]
            @test s.β_top == [st["θ"][2]] && s.β == [st["θ"][3]]
            @test all(length(t) == 3 for t in st["θList"]) && length(st["θList"]) == length(st["cost_list"])
        end
    end
    # a two-parameter fit ties the slips again, even on a scene made with β_top
    m, s = def_problem(geom, ne, θ0[1], fem..., θ0[2], F, control, visc, sim_time, t_steps; β_top=[300.0])
    st = fit_model(m, s, cond, obs, copy(θ0))
    @test isempty(s.β_top) && !haskey(st, "β_top")
    @test isapprox(st["θ"], θ_gt; rtol=1e-3)
    # window estimation carries all three parameters
    m, s = def_problem(geom, ne, 70.0, fem..., 110.0, F, control, visc, sim_time, t_steps; β_top=[80.0])
    m_gt, s_gt = def_problem(geom, ne, 100.0, fem..., 150.0, F, control, visc, sim_time, t_steps; β_top=[50.0])
    obs3 = Vector{AbstractArray}([x[:, side] for x in simulate(m_gt, s_gt, cond; sensitivities=false)[4]])
    θw = [70.0, 80.0, 110.0]
    estimate_window(m, s, cond, obs3, θw; method=:lm)
    @test isapprox(θw, [100.0, 50.0, 150.0]; rtol=1e-3)
    @test_throws ArgumentError fit_model(m, s, cond, obs3, [70.0, 80.0, 110.0, 1.0])
end

# T5 (owner, 2026-12-07): the same fits with the fill's node-to-surface matching as the cost
@testset "fit_model with NormalSearchCost on φ_s fields" begin
    search = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
    fields = [surface_field(x) for x in pos3D]

    m, s = fresh()
    st = fit_model(m, s, cond, fields, copy(θ0); cost=search)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-2)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-2)

    c = vec(sum(pos3D[1][1:2, side]; dims=2)) ./ length(side)
    occluded = [surface_field(x; hidden=(px, py, pz) -> py > c[2] + 10.0) for x in pos3D]
    m, s = fresh()
    st = fit_model(m, s, cond, occluded, copy(θ0); cost=search)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-2)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-2)
end
