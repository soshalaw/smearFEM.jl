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

    # Point-to-plane on the observed surface (normals fitted from the observed points).
    m, s = fresh()
    st = fit_model(m, s, cond, obs, copy(θ0); cost=SignedDistanceCost())
    @test isapprox(first(st["η"]), θ_gt[1]; rtol=1e-2)
    @test isapprox(first(st["β"]), θ_gt[2]; rtol=1e-2)
end
