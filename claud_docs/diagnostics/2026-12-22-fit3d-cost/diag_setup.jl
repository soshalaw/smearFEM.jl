using smearFEM, LinearAlgebra, Statistics
include("/home/user/integ_gripper/test/field_helpers.jl")
r, h = 25.0, 40.0; ndim = 3
fem = (:Hex, 2, ndim, :Hex, 1, 1, :Hex, 2); ne = 6
sim_time, steps = 0.5, 5; t_steps = sim_time/steps
control, visc = "force", "constant"
F = -9.813e3*0.85*ones(Float64, round(Int, sim_time/t_steps))
geom = Cylinder(r, h)
run(θ) = (m = def_problem(geom, ne, θ[1], fem..., θ[2], F, control, visc, sim_time, t_steps);
          (m[1], simulate(m[1], m[2], Conditions())[4]))
mdl, pos_gt = run([100.0, 100.0])
side = mdl.mesh_u.side_nodes
function surface_field(x; δ=1.0)
    c = vec(sum(x[1:2, side]; dims=2)) ./ length(side)
    zs, rs = x[3, side], hypot.(x[1, side] .- c[1], x[2, side] .- c[2])
    levels = unique(round.(sort(zs); digits=6))
    R = [sum(rs[abs.(zs .- l) .< 1e-5]) / count(abs.(zs .- l) .< 1e-5) for l in levels]
    Rz(z) = z <= levels[1] ? R[1] : z >= levels[end] ? R[end] :
        (k = searchsortedlast(levels, z); t = (z - levels[k]) / (levels[k+1] - levels[k]); (1-t)*R[k] + t*R[k+1])
    top, w = levels[end], maximum(R) + 3
    f(px, py, pz) = max(hypot(px - c[1], py - c[2]) - Rz(pz), pz - top, -pz)
    return test_field(f, (c[1]-w, c[2]-w, -3.0), (c[1]+w, c[2]+w, top+3), δ), levels, R, rs, zs
end
fields = [surface_field(x)[1] for x in pos_gt]
gate = GatedClosestPointCost(; patch=5.0, max_angle_deg=5.0)
