# Cost landscape against the (100, 100) run's own surface, grid η, β ∈ 50:5:150.
include("/tmp/claude-0/s/755775517163/scratchpad/fit3d/implicit.jl")
search = NormalSearchCost(; reach=10.0, max_angle_deg=5.0)
grids, elems = face_grids(mdl.mesh_x, pos_gt[1])
surfs = [Implicit(triangles(X, grids, elems, mdl.mesh_x.IEN)) for X in pos_gt]
z0 = pos_gt[1][3, side]
inner = findall((z0 .> 1e-6) .& (z0 .< h - 1e-6))
# the implicit surface sampled as perception would send it: 1 mm voxels, NaN beyond 3 mm
vfields = map(surfs) do S
    c = vec(sum(pos_gt[1][1:2, side]; dims=2)) / length(side); w = 25.0 + 4
    test_field((x, y, z) -> phi(S, [x, y, z]), (c[1] - w, c[2] - w, -3.0), (c[1] + w, c[2] + w, h + 3), 1.0)
end
println(stderr, "fields built; inner $(length(inner)) of $(length(side))")
q(u) = dot(u, u) / (4 * length(u))          # the library's per-frame normalization u'u / (2 · 2n)
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
names = ["node_to_node", "implicit_p2plane", "implicit_p2plane_norim",
         "voxel_gated", "voxel_normal_search", "voxel_gated_norim", "voxel_normal_search_norim"]
io = open(ARGS[1], "w"); println(io, "eta,beta,", join(names, ",")); flush(io)
for η in 50.0:5.0:150.0, β in 50.0:5.0:150.0
    t = @elapsed begin
        m, s = def_problem(geom, ne, η, fem..., β, F, control, visc, sim_time, t_steps)
        pos = simulate(m, s, Conditions(); sensitivities=false)[4]
        nrm = [smearFEM._side_normals(m, x) for x in pos]
        full = [(; points=x[:, side], normals=n) for (x, n) in zip(pos, nrm)]
        cut  = [(; points=x[:, side[inner]], normals=n[:, inner]) for (x, n) in zip(pos, nrm)]
        n2n = sum(q(vec(x[:, side] - g[:, side])) for (x, g) in zip(pos, pos_gt))
        dφ  = [[phi(S, x[:, i]) for i in side] for (x, S) in zip(pos, surfs)]
        imp = sum(q(d) for d in dφ)
        impc = sum(q(d[inner]) for d in dφ)
        c = quiet() do
            [sum(contour_cost(full, vfields; cost=gate)[1]), sum(contour_cost(full, vfields; cost=search)[1]),
             sum(contour_cost(cut, vfields; cost=gate)[1]), sum(contour_cost(cut, vfields; cost=search)[1])]
        end
    end
    println(io, η, ",", β, ",", join([n2n, imp, impc, c...], ",")); flush(io)
    println(stderr, "η $η β $β  $(round(t, digits=2)) s"); flush(stderr)
end
close(io)
