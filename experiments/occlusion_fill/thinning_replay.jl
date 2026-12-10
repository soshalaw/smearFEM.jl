# Thinning replay: how thin the surface-layer tets get, step by step (monitor + remesh on, as replay_all). Per
# step: thinnest signed apex height / mean edge over the tets with 3 surface corners (negative = inside out),
# counts below 0.2 / 0.1 / 0.05 and below 0, and the flips of `improve_slivers!` when --slivers=D is given.
#
# usage: julia -O3 --threads=auto --project thinning_replay.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> [last_step=40] [matched|curved] [--slivers=D]
include(joinpath(@__DIR__, "trace_fold.jl"))

# Signed apex height over the triangle's mean edge: positive when the tet is valid (`o` = mesh orientation).
function layer_heights(X, IEN, surf, o)
    h = Float64[]
    for e in axes(IEN, 2)
        c = IEN[1:4, e]
        count(a -> surf[a], c) == 3 || continue
        s = filter(a -> surf[a], c)
        i = only(filter(a -> !surf[a], c))
        a, b, d = (X[:, k] for k in s)
        n = normalize(cross(b - a, d - a))
        height = abs(dot(X[:, i] - (a + b + d) / 3, n)) / mean(norm.((b - a, d - b, a - d)))
        valid = o * det(hcat(X[:, c[2]] - X[:, c[1]], X[:, c[3]] - X[:, c[1]], X[:, c[4]] - X[:, c[1]])) > 0
        push!(h, valid ? height : -height)
    end
    return h
end

function thinning_main(args)
    flags, args = filter(startswith("--"), args), filter(!startswith("--"), args)
    length(args) in (4, 5, 6) && all(startswith("--slivers="), flags) ||
        error("usage: thinning_replay.jl <field.h5> <samples.csv> <trajectory.csv> <mesh_dir> [last_step] " *
              "[matched|curved] [--slivers=D]")
    slivers = isempty(flags) ? nothing : parse(Float64, split(last(flags), "="; limit=2)[2])
    field, ps = read_stl_field(args[1]), read_probe_samples(args[2])
    steps = trajectory_steps(field, read_trajectory(args[3]), median(norm.(eachcol(ps.points))))
    mesh = read_saved_mesh(args[4], field.phi, field.grid; elem_size=ELEM_SIZE)
    last_step = length(args) >= 5 ? parse(Int, args[5]) : 40
    edges = Symbol(length(args) == 6 ? args[6] : "curved")
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, get_volume_basis_functions(mdl.mesh)[2])
    function report(n, contact, flips, tripped)
        surf = falses(mdl.mesh.nNodes)
        foreach(f -> surf[f.nodes] .= true, smearFEM._boundary_faces(mdl.mesh))
        h = layer_heights(mdl.mesh.NodeList, mdl.mesh.IEN, surf, o)
        println(join((n, contact, round(minimum(h), digits=3), count(<(0.2), h), count(<(0.1), h),
                      count(<(0.05), h), count(<(0), h), flips, tripped), ","))
    end
    println("step,contact,thinnest,below_0.2,below_0.1,below_0.05,through,flips,tripped")
    report(1, steps[1].contact, 0, false)
    for n in 2:last_step
        step = steps[n]
        res = volume_update!(mdl, (; phi=step.phi, field.grid); gate=GATE, probe=(; ps..., pose=step.probe_pose),
                             contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH,
                             quality_threshold=QUALITY_FLOOR, edges)
        flips = isnothing(slivers) ? nothing : improve_slivers!(mdl; threshold=slivers)
        report(n, step.contact, isnothing(flips) ? 0 : flips.flips, res.quality.tripped)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && thinning_main(ARGS)
