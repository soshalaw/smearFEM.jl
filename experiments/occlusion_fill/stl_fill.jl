# The fill on a field that is the whole truth (the owner's STL test): the signed distance field of an STL
# (smearPerception `tools/test_objects/stl_field.py`) is meshed with conform in three folders, then
# `volume_update!` with its guard runs on (i) the same field held still for 20 steps, where nothing should
# move or wear, and (ii) a sphere (the render's indentor) pressed into the top (by default 5 mm over 10
# steps) and back out, the field max(φ, r − |x − c|): run A with the indentor in contact while it overlaps
# the dough by more than 0.1 mm, run B without. To render_fill.jl's table each step adds every free node's
# distance to the field's surface (|φ| at the node: the field is a signed distance here), the same for the
# mid-nodes alone, and the volume against step 0's.
#
# usage: julia -O3 --threads=auto --project=<repo> stl_fill.jl <field.h5> <indentor_samples.csv> <out_dir>
#        [elem_size_mm] [--press-depth=D] [--press-frames=N] [--trajectory=CSV] [--mesh=DIR] [--no-still]
#        [--edges=E]
# field.h5: `stl_field.py`; indentor_samples.csv: smearPerception `tools/analysis/indentor_gt.py` (a sphere).
# --press-depth: how deep the sphere goes [mm], 5 by default; --press-frames: frames to reach it (and as many
# back out), 10 by default; --trajectory: move the sphere through the centres of an
# `indentor_trajectory.csv` (smear-rendering `make_indentor_run.py --trajectory-only`, one frame per step)
# instead of the straight press, the tables then carry the file's phase; --mesh: read the conform mesh a run
# made before in DIR instead of meshing again; --no-still: leave out the held-still test; --edges:
# `volume_update!`'s `edges`, matched (default), straight (every edge straight) or curved (straight, then the
# mid-nodes onto the surface, limited so nothing folds).
include(joinpath(@__DIR__, "render_fill.jl"))

const STILL_STEPS = 20
const PRESS_DEPTH = 5.0          # mm
const PRESS_STEPS = 10           # in, then as many out
const CONTACT_OVERLAP = 0.1      # mm, as the indentor ground truth's contact flag
const MESH_FOLDERS = ("mesh_a", "mesh_b", joinpath("deeper", "path", "mesh_c"))   # Gmsh can depend on it
const STL_USAGE = "usage: stl_fill.jl <field.h5> <indentor_samples.csv> <out_dir> [elem_size_mm] " *
                  "[--press-depth=D] [--press-frames=N] [--trajectory=CSV] [--mesh=DIR] [--no-still] " *
                  "[--edges=E]"

"""
    read_stl_field(path) -> (; phi, grid, table_z)

`stl_field.py`'s field (Float32, (nx, ny, nz), mm), its grid (voxel (0, 0, 0) centred at `x0`) and the table's
height [mm].
"""
function read_stl_field(path)
    return h5open(path) do f
        phi = Float32.(read(f["phi"]))
        a = attributes(f)
        grid = smearFEM.PerceptionGrid(Float64.(read(a["x0"])), Float64(read(a["delta"])), [0, 0, 0],
                                       collect(size(phi)))
        (; phi, grid, table_z=Float64(read(a["table_z"])))
    end
end

"""
    top_point(phi, grid) -> Vector{Float64}

Where the press starts: the highest crossing within one voxel of the vertical line through the material's
centroid (x, y).
"""
function top_point(phi, grid)
    xs, ys, _ = smearFEM._grid_centres(grid)
    inside = findall(<(0), phi)
    xc, yc = mean(xs[J[1]] for J in inside), mean(ys[J[2]] for J in inside)
    P, _ = zero_crossings(phi, grid)
    near = findall(j -> hypot(P[1, j] - xc, P[2, j] - yc) <= grid.delta, axes(P, 2))
    isempty(near) && error("no crossing above the material's centroid ($xc, $yc)")
    return [xc, yc, maximum(P[3, near])]
end

"""The field with a sphere of radius `r` at `c` taken out of the material."""
function pressed_field(phi, grid, c, r)
    xs, ys, zs = smearFEM._grid_centres(grid)
    return [max(phi[i, j, k], Float32(r - norm((xs[i] - c[1], ys[j] - c[2], zs[k] - c[3]))))
            for i in axes(phi, 1), j in axes(phi, 2), k in axes(phi, 3)]
end

# One step as `run_fill` reads it (the `PerceptionStep` fields it uses): the field and its crossings, the
# indentor's pose (centre `c`), its overlap as the contact flag and as the force (1 N per mm, as
# render_fill.jl's plots read it).
function truth_step(n, phi, grid, c, overlap)
    points, normals = zero_crossings(phi, grid)
    pose = Matrix{Float64}(I, 4, 4)
    pose[1:3, 4] = c
    return (; n, phi, points, normals, contact=Int8(overlap > CONTACT_OVERLAP),
            wrench=[0.0, 0.0, 1e3 * overlap, 0.0, 0.0, 0.0], probe_pose=pose)
end

"""The field held still for `STILL_STEPS` after step 0; the sphere rests on the top (`c` its centre)."""
still_steps(field, c) = [truth_step(n, field.phi, field.grid, c, 0.0) for n in 0:STILL_STEPS]

"""The sphere (radius `r`) pressed `depth` into the top at `top` over `frames` steps and back out."""
function press_steps(field, top, r; frames=PRESS_STEPS, depth=PRESS_DEPTH)
    return map(0:2frames) do n
        d = depth * min(n, 2frames - n) / frames
        c = top + [0.0, 0.0, r - d]
        truth_step(n, pressed_field(field.phi, field.grid, c, r), field.grid, c, d)
    end
end

"""
Frames with a section plot for a press over `frames` steps: half way in, full depth, half way out
(rounded down for odd `frames`; for 1, full depth and the release).
"""
function section_frames(frames)
    half = max(1, frames ÷ 2)
    return Tuple(unique((half, frames, frames + half)))
end

"""
    read_trajectory(path) -> (; frames, centres, phases)

smear-rendering's `indentor_trajectory.csv` (frame, t_s, x_mm, y_mm, z_mm, phase): the frames, the sphere's
centre per frame (3 × frames, mm, in the dough's frame) and the phase names.
"""
function read_trajectory(path)
    t = CSV.read(path, DataFrame)
    t.frame == 0:nrow(t) - 1 || error("$path: the frames must run 0, 1, 2, … in order")
    return (; frames=collect(t.frame), centres=permutedims(Matrix{Float64}(t[:, [:x_mm, :y_mm, :z_mm]])),
            phases=String.(t.phase))
end

"""
    sphere_overlap(phi, grid, P, c, r) -> Float64

How deep a sphere (radius `r`, centre `c`) reaches into the material [mm], 0 when apart: `r` minus the
centre's distance to the surface, the field's signed distance where `c` is on the grid, else the distance to
the nearest crossing in `P` (the unpressed field's).
"""
function sphere_overlap(phi, grid, P, c, r)
    d = sample_field(phi, grid, reshape(c, 3, 1))[1]
    isfinite(d) || (d = minimum(norm(p - c) for p in eachcol(P)))
    return max(0.0, r - d)
end

"""The sphere (radius `r`) moved through `trajectory`'s centres (`read_trajectory`), one step per frame."""
function trajectory_steps(field, trajectory, r)
    P, _ = zero_crossings(field.phi, field.grid)
    return map(trajectory.frames, eachcol(trajectory.centres)) do n, c
        truth_step(n, pressed_field(field.phi, field.grid, c, r), field.grid, collect(c),
                   sphere_overlap(field.phi, field.grid, P, c, r))
    end
end

"""Frames with a section plot on a trajectory: each press at full depth (its hold's first frame), the last."""
function trajectory_section_frames(trajectory)
    phases = trajectory.phases
    hold_starts = [trajectory.frames[i] for i in eachindex(phases)
                   if startswith(phases[i], "hold") && (i == 1 || phases[i - 1] != phases[i])]
    return Tuple(unique([hold_starts; trajectory.frames[end]]))
end

"""
    read_conform_mesh(dir, phi, grid; elem_size) -> MeshgridObserved

The mesh `mesh_from_field(phi, grid; conform=true, elem_size, out_dir=dir)` made before, read from its
`observed.msh` instead of meshed again (Gmsh's mesh can depend on the folder). The file holds the mesh before
conform, so its boundary nodes go onto `phi`'s crossings again, as in `mesh_from_field`.
"""
function read_conform_mesh(dir, phi, grid; elem_size)
    path = joinpath(dir, "observed.msh")
    isfile(path) || error("no observed.msh in $dir")
    # a copy of mesh_from_field's read-and-conform tail (src/fem/meshes/mesh_observed.jl): keep them in step
    n_free = count(l -> occursin("\"Patch", l), eachline(path))
    NodeList, IEN, faces, nNodes, sets, ne = smearFEM._get_mesh_data(path; mesh_order=2, mesh_dim=3,
        body_group="Volume", body_dim=3, face_groups=["Bottom", "Free", ["Patch$i" for i in 1:n_free]...],
        node_set_groups=["Bottom", "Free"])
    smearFEM._conform_to_observations!(NodeList, IEN, faces[3:end], unique(vec(faces[1])),
                                       zero_crossings(phi, grid)...; delta=grid.delta)
    return MeshgridObserved(NodeList=NodeList, IEN=IEN, IEN_bottom=faces[1], IEN_free=faces[2],
        ID=smearFEM._dof_ids(3, nNodes), basis_order=2, nNodes=nNodes, ne=ne, bottom_nodes=sets[1],
        free_nodes=sets[2], effect_elem_sze=Float64(elem_size))
end

"""
    meshes_in_folders(field, out_dir, elem_size) -> (meshes, names)

`field` meshed with conform in each of `MESH_FOLDERS` under `out_dir`; only the first when all agree.
"""
function meshes_in_folders(field, out_dir, elem_size)
    meshes = map(MESH_FOLDERS) do folder
        t = @elapsed m = mesh_from_field(field.phi, field.grid; field.table_z, elem_size, conform=true,
                                         out_dir=mkpath(joinpath(out_dir, folder)))
        @info "$folder: $(m.nNodes) nodes, $(size(m.IEN, 2)) elements, $(round(t, digits=1)) s"
        m
    end
    same = [m.NodeList == meshes[1].NodeList && m.IEN == meshes[1].IEN for m in meshes]
    @info "meshes identical to $(MESH_FOLDERS[1]): $same" * (all(same) ? "; the runs use it alone" : "")
    keep = all(same) ? [1] : collect(eachindex(meshes))
    return collect(meshes)[keep], [basename(MESH_FOLDERS[i]) for i in keep]
end

"""
    truth_measures(scene, steps, grid, nodes, mesh) -> DataFrame

Per step (`scene[i]` from `run_fill` belongs to `steps[i]`): the free nodes' distance to the field's surface
(|φ| at the node, trilinear) median, 95th percentile and maximum, and how many fall off the grid; the same for
the free mid-nodes alone (where curving shows); the largest move since step 0; the volume against step 0's
[%].
"""
function truth_measures(scene, steps, grid, nodes, mesh)
    _, ΔN, w = get_volume_basis_functions(mesh)
    volume(X) = smearFEM.mesh_volume(X, mesh.IEN, ΔN, w)
    v0 = volume(first(scene).X)
    mid = .!in.(nodes, Ref(Set(vec(mesh.IEN[1:4, :]))))
    rows = map(zip(scene, steps)) do (s, step)
        d = abs.(sample_field(step.phi, grid, s.X[:, nodes]))
        on_grid, on_grid_mid = filter(isfinite, d), filter(isfinite, d[mid])
        (; n=step.n, surface_med=_median(on_grid), surface_p95=_p95(on_grid), surface_max=_max(on_grid),
         off_grid=count(!isfinite, d), surface_mid_med=_median(on_grid_mid),
         surface_mid_p95=_p95(on_grid_mid), surface_mid_max=_max(on_grid_mid),
         moved_since_0_max=maximum(norm, eachcol(s.since_0)),
         volume_pct=100 * (volume(s.X) - v0) / v0)
    end
    return DataFrame(rows)
end

# One line of summary.csv: a run's worst over its steps and where it ended.
function _summary(mesh_name, run, table, folds, t)
    last_row = table[end, :]
    folded(col) = (f = folds[folds[!, col], :n]; isempty(f) ? missing : minimum(f))
    fill_rows = dropmissing(table, :ms)
    curved = all(!ismissing, fill_rows.curve_acted)
    return (; mesh=mesh_name, run, first_fold_quadrature=folded(:at_quadrature), first_fold_14=folded(:at_14),
            worst_mean_ratio_14=minimum(fill_rows.worst_mean_ratio_14),
            worst_bezier=minimum(fill_rows.worst_bezier),
            bezier_not_certified_steps=count(>(0), fill_rows.bezier_not_certified),
            bezier_not_certified_max=maximum(fill_rows.bezier_not_certified),
            guard_acted_steps=count(>(0), fill_rows.guard_acted),
            guard_unresolved=sum(fill_rows.guard_unresolved),
            curve_acted_steps=curved ? count(>(0), fill_rows.curve_acted) : missing,
            curve_flattened_max=curved ? maximum(fill_rows.curve_flattened) : missing,
            curve_unresolved=curved ? sum(fill_rows.curve_unresolved) : missing,
            surface_mid_med_max=maximum(table.surface_mid_med),
            surface_mid_max=maximum(table.surface_mid_max),
            surface_max=maximum(table.surface_max), surface_med_last=last_row.surface_med,
            moved_since_0_max_last=last_row.moved_since_0_max, volume_pct_last=last_row.volume_pct,
            inside_indentor_max=maximum(fill_rows.inside_indentor), t...)
end

function stl_main(args)
    flags, positional = filter(startswith("--"), args), filter(!startswith("--"), args)
    valued = ("press-depth", "press-frames", "trajectory", "mesh", "edges")
    known(f) = f == "--no-still" || any(startswith(f, "--$o=") for o in valued)
    unknown = filter(!known, flags)
    isempty(unknown) && length(positional) in (3, 4) || error(STL_USAGE)
    option(name) = (i = findlast(startswith("--$name="), flags);
                    isnothing(i) ? nothing : split(flags[i], '='; limit=2)[2])
    trajectory_path = option("trajectory")
    isnothing(trajectory_path) || all(isnothing, (option("press-depth"), option("press-frames"))) ||
        error("--trajectory replaces --press-depth and --press-frames")
    press_depth = parse(Float64, something(option("press-depth"), string(PRESS_DEPTH)))
    press_depth > 0 || error("--press-depth must be positive, got $press_depth")
    press_frames = parse(Int, something(option("press-frames"), string(PRESS_STEPS)))
    press_frames >= 1 || error("--press-frames must be at least 1, got $press_frames")
    mesh_dir = option("mesh")
    edges = Symbol(something(option("edges"), "matched"))
    edges in (:matched, :straight, :curved) ||
        error("--edges must be matched, straight or curved, got $edges")
    field_path, samples_path, out_dir = positional[1:3]
    elem_size = length(positional) == 4 ? parse(Float64, positional[4]) : ELEM_SIZE
    field = read_stl_field(field_path)
    probe_samples = read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    top = top_point(field.phi, field.grid)
    tests = Pair{String,Vector}[]
    "--no-still" in flags || push!(tests, "still" => still_steps(field, top + [0.0, 0.0, r]))
    if isnothing(trajectory_path)
        @info "indentor r $(round(r, digits=3)) mm, pressed $press_depth mm deep at " *
              "$(round.(top, digits=2)) mm over $press_frames frames"
        push!(tests, "press" => press_steps(field, top, r; frames=press_frames, depth=press_depth))
        sections = section_frames(press_frames)
    else
        trajectory = read_trajectory(trajectory_path)
        @info "indentor r $(round(r, digits=3)) mm along $trajectory_path, " *
              "$(length(trajectory.frames)) frames"
        push!(tests, "press" => trajectory_steps(field, trajectory, r))
        sections = trajectory_section_frames(trajectory)
    end

    meshes, names = if isnothing(mesh_dir)
        meshes_in_folders(field, out_dir, elem_size)
    else
        m = read_conform_mesh(mesh_dir, field.phi, field.grid; elem_size)
        @info "$(mesh_dir): $(m.nNodes) nodes, $(size(m.IEN, 2)) elements (read, not meshed)"
        [m], [basename(normpath(mesh_dir))]
    end
    summary = NamedTuple[]
    for (mesh, mesh_name) in zip(meshes, names)
        dir = mkpath(joinpath(out_dir, "fill_" * mesh_name))
        step0_report(mesh)
        nodes = unique(vec(mesh.IEN_free))
        press_runs = Pair{String,DataFrame}[]
        for (test, steps) in tests, (name, use_contact) in (test == "still" ? (("still", false),) :
                                                             (("press_A", true), ("press_B", false)))
            res = run_fill(mesh, (; steps, field.grid); probe_samples, use_contact,
                           frames=test == "press" ? sections : (), edges)
            table = sort(outerjoin(truth_measures(res.scene, steps, field.grid, nodes, mesh), res.rows;
                                   on=:n), :n)
            # frames run 0, 1, 2, … (read_trajectory checks), so frame n is row n + 1
            test == "press" && !isnothing(trajectory_path) &&
                insertcols!(table, 2, :phase => trajectory.phases[table.n .+ 1])
            CSV.write(joinpath(dir, "$name.csv"), table)
            CSV.write(joinpath(dir, "folds_$name.csv"), res.folds)
            write_series(joinpath(dir, "series_$name"), res.scene, steps, mesh.IEN)
            for (n, snap) in sort(collect(res.snapshots); by=first)
                x_c = snap.pose[1, 4]          # the cut through the sphere's centre
                plot_section(snap, mesh, probe_samples, x_c; slab=0.5 * field.grid.delta,
                             title="$name, step $n, x = $(round(x_c, digits=1)) mm",
                             path=joinpath(dir, "section_$(name)_$(lpad(n, 3, '0')).png"))
            end
            test == "press" && push!(press_runs, name => res.rows)
            s = _summary(mesh_name, name, table, res.folds, timing_summary(res.rows.ms))
            push!(summary, s)
            mm(x) = round(x, digits=3)
            @info "$(s.mesh) $name: $(s.steps) steps, first fold (quadrature / 14 points) " *
                  "$(s.first_fold_quadrature) / $(s.first_fold_14), worst $(mm(s.worst_mean_ratio_14)); " *
                  "free nodes to the surface max $(mm(s.surface_max)) mm, last median " *
                  "$(mm(s.surface_med_last)) mm; last step moved max $(mm(s.moved_since_0_max_last)) mm, " *
                  "volume $(mm(s.volume_pct_last)) %; guard acted in $(s.guard_acted_steps) steps; ms " *
                  "median $(round(s.median_ms, digits=1)), max $(round(s.max_ms, digits=1))"
        end
        plot_steps(press_runs, joinpath(dir, "press_steps"))
    end
    CSV.write(joinpath(out_dir, "summary.csv"), DataFrame(summary))
    return summary
end

abspath(PROGRAM_FILE) == (@__FILE__) && stl_main(ARGS)
