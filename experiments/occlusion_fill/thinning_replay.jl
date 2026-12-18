# Thinning replay: how flat the elements get, step by step (monitor + remesh on, as replay_all). Per step, the
# corner tet's signed mean ratio (the Jacobian measure of the flips; 1 regular, 0 flat, < 0 inside out) of every
# element: the thinnest, the counts below 0.2 / 0.1 and below 0 (inverted), the flips of `improve_slivers!` when
# --slivers=D is given, and the worst ratio among the elements that are, or replace, the original elements of
# --track=E1,E2 (empty without the flag).
#
# usage: julia -O3 --threads=auto --project thinning_replay.jl <field.h5> <indentor_samples.csv>
#        <trajectory.csv> <mesh_dir> [last_step=40] [matched|curved] [--slivers=D] [--track=E1,E2]
include(joinpath(@__DIR__, "trace_fold.jl"))

# The corner mean ratio of every element (`o` = mesh orientation)
corner_ratios(X, IEN, o) = [smearFEM._corner_quality(X, IEN, e, o) for e in axes(IEN, 2)]

# The elements that are or replace an original one of `tracked`; `origin[e]` lists the originals of element e
tracked_elements(origin, tracked) = [e for (e, from) in enumerate(origin) if any(in(tracked), from)]

# `origin` after a flip pass: each new element goes back to the originals of the ones it replaces
carry_origin(origin, elem_map) = [sort!(unique(reduce(vcat, origin[from]))) for from in elem_map]

function thinning_main(args)
    flags, args = filter(startswith("--"), args), filter(!startswith("--"), args)
    length(args) in (4, 5, 6) && all(f -> startswith(f, "--slivers=") || startswith(f, "--track="), flags) ||
        error("usage: thinning_replay.jl <field.h5> <samples.csv> <trajectory.csv> <mesh_dir> [last_step] " *
              "[matched|curved] [--slivers=D] [--track=E1,E2]")
    function flag(name)
        i = findlast(startswith("--$name="), flags)
        return isnothing(i) ? nothing : split(flags[i], "="; limit=2)[2]
    end
    slivers = isnothing(flag("slivers")) ? nothing : parse(Float64, flag("slivers"))
    tracked = isnothing(flag("track")) ? Int[] : parse.(Int, split(flag("track"), ","))
    field, ps = read_stl_field(args[1]), read_probe_samples(args[2])
    steps = trajectory_steps(field, read_trajectory(args[3]), median(norm.(eachcol(ps.points))))
    mesh = read_saved_mesh(args[4], field.phi, field.grid; elem_size=ELEM_SIZE)
    last_step = length(args) >= 5 ? parse(Int, args[5]) : 40
    edges = Symbol(length(args) == 6 ? args[6] : "curved")
    λ, μ = lame_parameters(1.0, 0.3)
    mdl = LinearElasticity(; mesh=deepcopy(mesh), λ, μ)
    o = smearFEM._orientation(mdl.mesh.NodeList, mdl.mesh.IEN, get_volume_basis_functions(mdl.mesh)[2])
    origin = [[e] for e in axes(mdl.mesh.IEN, 2)]
    function report(n, contact, flips, tripped)
        r = corner_ratios(mdl.mesh.NodeList, mdl.mesh.IEN, o)
        watched = tracked_elements(origin, tracked)
        worst_tracked = isempty(watched) ? "" : round(minimum(r[watched]), digits=3)
        println(join((n, contact, round(minimum(r), digits=3), count(<(0.2), r), count(<(0.1), r), count(<(0), r),
                      flips, tripped, worst_tracked), ","))
    end
    println("step,contact,thinnest,below_0.2,below_0.1,inverted,flips,tripped,tracked_worst")
    report(1, steps[1].contact, 0, false)
    for n in 2:last_step
        step = steps[n]
        res = volume_update!(mdl, (; phi=step.phi, field.grid); gate=GATE, probe=(; ps..., pose=step.probe_pose),
                             contact=step.contact == 1, match=MATCH, partial_patch=PARTIAL_PATCH,
                             quality_threshold=QUALITY_FLOOR, edges)
        flips = isnothing(slivers) ? nothing : improve_slivers!(mdl; threshold=slivers)
        !isnothing(flips) && !isnothing(flips.elem_map) && (origin = carry_origin(origin, flips.elem_map))
        report(n, step.contact, isnothing(flips) ? 0 : flips.flips, res.quality.tripped)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && thinning_main(ARGS)
