# fit_model with 3D observations: the side-surface nodes of a synthetic run at θ_gt, no camera.
# Same small problem as tikhonov_test.jl.

using smearFEM, LinearAlgebra, Test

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

@testset "fit_model with GatedClosestPointCost" begin
    gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
    obs_n = [(; points=x[:, side], normals=smearFEM._side_normals(mdl, x)) for x in pos3D]

    m, s = fresh()
    st = fit_model(m, s, cond, obs_n, copy(θ0); cost=gate)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-3)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-3)

    # A quarter of the surface hidden (an occluder): its nodes find no observed point in their
    # patch, drop out, and the rest still identify θ.
    c = vec(sum(pos3D[1][1:2, side]; dims=2)) ./ length(side)
    seen(x) = findall(i -> x[2, side[i]] < c[2] + 10.0, eachindex(side))
    occluded = [(; points=f.points[:, seen(x)], normals=f.normals[:, seen(x)])
                for (f, x) in zip(obs_n, pos3D)]
    @test all(f -> size(f.points, 2) < length(side), occluded)
    m, s = fresh()
    st = fit_model(m, s, cond, occluded, copy(θ0); cost=gate)
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-3)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-3)
end
