# Cost landscape of the 3D fit test: ground truth (η, β) = (100, 100), grid 50..150 for both.
include("/tmp/claude-0/s/755775517163/scratchpad/fit3d/diag_setup.jl")
search = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
z0 = mdl.mesh_x.NodeList[3, side]
inner = findall((z0 .> 1e-6) .& (z0 .< h - 1e-6))           # side nodes off the plate rims
exact = [x[:, side] for x in pos_gt]
ηs = βs = collect(50.0:5.0:150.0)
out = ARGS[1]
names = ["exact_closest", "gated", "normal_search", "gated_norim", "normal_search_norim"]
io = open(out, "w"); println(io, "eta,beta,", join(names, ",")); flush(io)
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
for η in ηs, β in βs
    t = @elapsed begin
        m, s = def_problem(geom, ne, η, fem..., β, F, control, visc, sim_time, t_steps)
        pos = simulate(m, s, Conditions(); sensitivities=false)[4]
        nrm = [smearFEM._side_normals(m, x) for x in pos]
        full = [(; points=x[:, side], normals=n) for (x, n) in zip(pos, nrm)]
        cut  = [(; points=x[:, side[inner]], normals=n[:, inner]) for (x, n) in zip(pos, nrm)]
        c = quiet() do
            [sum(contour_cost([x[:, side] for x in pos], exact)[1]),
             sum(contour_cost(full, fields; cost=gate)[1]),
             sum(contour_cost(full, fields; cost=search)[1]),
             sum(contour_cost(cut, fields; cost=gate)[1]),
             sum(contour_cost(cut, fields; cost=search)[1])]
        end
    end
    println(io, η, ",", β, ",", join(c, ",")); flush(io)
    println(stderr, "η $η β $β  $(round(t, digits=2)) s"); flush(stderr)
end
close(io)
