# The fill on a field that is the whole truth (the owner's STL test): the signed distance field of an STL
# (smearPerception `tools/test_objects/stl_field.py`) is meshed with conform in three folders, then
# `volume_update!` with its guard runs on (i) the same field held still for 20 steps, where nothing should
# move or wear, and (ii) a sphere (the render's indentor) pressed 5 mm into the top over 10 steps and back
# out, the field max(φ, r − |x − c|): run A with the indentor in contact while it overlaps the dough by more
# than 0.1 mm, run B without. To render_fill.jl's table each step adds every free node's distance to the
# field's surface (|φ| at the node: the field is a signed distance here) and the volume against step 0's.
#
# usage: julia -O3 --threads=auto --project=<repo> stl_fill.jl <field.h5> <indentor_samples.csv> <out_dir>
#        [elem_size_mm]
# field.h5: `stl_field.py`; indentor_samples.csv: smearPerception `tools/analysis/indentor_gt.py` (a sphere).
include(joinpath(@__DIR__, "render_fill.jl"))

const STILL_STEPS = 20
const PRESS_DEPTH = 5.0          # mm
const PRESS_STEPS = 10           # in, then as many out
const CONTACT_OVERLAP = 0.1      # mm, as the indentor ground truth's contact flag
const PRESS_FRAMES = (5, 10, 15)
const MESH_FOLDERS = ("mesh_a", "mesh_b", joinpath("deeper", "path", "mesh_c"))   # Gmsh can depend on it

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

"""The sphere (radius `r`) pressed `PRESS_DEPTH` into the top at `top` over `PRESS_STEPS` and back out."""
function press_steps(field, top, r)
    return map(0:2PRESS_STEPS) do n
        depth = PRESS_DEPTH * min(n, 2PRESS_STEPS - n) / PRESS_STEPS
        c = top + [0.0, 0.0, r - depth]
        truth_step(n, pressed_field(field.phi, field.grid, c, r), field.grid, c, depth)
    end
end

"""
    truth_measures(scene, steps, grid, nodes, mesh) -> DataFrame

Per step (`scene[i]` from `run_fill` belongs to `steps[i]`): the free nodes' distance to the field's surface
(|φ| at the node, trilinear) median, 95th percentile and maximum, and how many fall off the grid; the largest
move since step 0; the volume against step 0's [%].
"""
function truth_measures(scene, steps, grid, nodes, mesh)
    _, ΔN, w = get_volume_basis_functions(mesh)
    volume(X) = smearFEM.mesh_volume(X, mesh.IEN, ΔN, w)
    v0 = volume(first(scene).X)
    rows = map(zip(scene, steps)) do (s, step)
        d = abs.(sample_field(step.phi, grid, s.X[:, nodes]))
        on_grid = filter(isfinite, d)
        (; n=step.n, surface_med=_median(on_grid), surface_p95=_p95(on_grid), surface_max=_max(on_grid),
         off_grid=count(!isfinite, d), moved_since_0_max=maximum(norm, eachcol(s.since_0)),
         volume_pct=100 * (volume(s.X) - v0) / v0)
    end
    return DataFrame(rows)
end

# One line of summary.csv: a run's worst over its steps and where it ended.
function _summary(mesh_name, run, table, folds, t)
    last_row = table[end, :]
    folded(col) = (f = folds[folds[!, col], :n]; isempty(f) ? missing : minimum(f))
    fill_rows = dropmissing(table, :ms)
    return (; mesh=mesh_name, run, steps=nrow(fill_rows),
            first_fold_quadrature=folded(:at_quadrature), first_fold_14=folded(:at_14),
            worst_mean_ratio_14=minimum(fill_rows.worst_mean_ratio_14),
            guard_acted_steps=count(>(0), fill_rows.guard_acted),
            guard_unresolved=sum(fill_rows.guard_unresolved),
            surface_max=maximum(table.surface_max), surface_med_last=last_row.surface_med,
            moved_since_0_max_last=last_row.moved_since_0_max, volume_pct_last=last_row.volume_pct,
            inside_indentor_max=maximum(fill_rows.inside_indentor), t...)
end

function stl_main(args)
    length(args) in (3, 4) ||
        error("usage: stl_fill.jl <field.h5> <indentor_samples.csv> <out_dir> [elem_size_mm]")
    field_path, samples_path, out_dir = args[1:3]
    elem_size = length(args) == 4 ? parse(Float64, args[4]) : 6.667
    field = read_stl_field(field_path)
    probe_samples = read_probe_samples(samples_path)
    r = median(norm.(eachcol(probe_samples.points)))
    top = top_point(field.phi, field.grid)
    @info "indentor r $(round(r, digits=3)) mm, pressed at $(round.(top, digits=2)) mm"
    tests = ("still" => still_steps(field, top + [0.0, 0.0, r]), "press" => press_steps(field, top, r))

    meshes = map(MESH_FOLDERS) do folder
        t = @elapsed m = mesh_from_field(field.phi, field.grid; field.table_z, elem_size, conform=true,
                                         out_dir=mkpath(joinpath(out_dir, folder)))
        @info "$folder: $(m.nNodes) nodes, $(size(m.IEN, 2)) elements, $(round(t, digits=1)) s"
        m
    end
    same = [m.NodeList == meshes[1].NodeList && m.IEN == meshes[1].IEN for m in meshes]
    @info "meshes identical to $(MESH_FOLDERS[1]): $same" * (all(same) ? "; the runs use it alone" : "")
    summary = NamedTuple[]
    for i in (all(same) ? [1] : eachindex(meshes))
        mesh, dir = meshes[i], mkpath(joinpath(out_dir, "fill_" * basename(MESH_FOLDERS[i])))
        step0_report(mesh)
        nodes = unique(vec(mesh.IEN_free))
        press_runs = Pair{String,DataFrame}[]
        for (test, steps) in tests, (name, use_contact) in (test == "still" ? (("still", false),) :
                                                             (("press_A", true), ("press_B", false)))
            res = run_fill(mesh, (; steps, field.grid); probe_samples, use_contact,
                           frames=test == "press" ? PRESS_FRAMES : ())
            table = sort(outerjoin(truth_measures(res.scene, steps, field.grid, nodes, mesh), res.rows;
                                   on=:n), :n)
            CSV.write(joinpath(dir, "$name.csv"), table)
            CSV.write(joinpath(dir, "folds_$name.csv"), res.folds)
            write_series(joinpath(dir, "series_$name"), res.scene, steps, mesh.IEN)
            for (n, snap) in sort(collect(res.snapshots); by=first)
                plot_section(snap, mesh, probe_samples, top[1]; slab=0.5 * field.grid.delta,
                             title="$name, step $n, x = $(round(top[1], digits=1)) mm",
                             path=joinpath(dir, "section_$(name)_$(lpad(n, 3, '0')).png"))
            end
            test == "press" && push!(press_runs, name => res.rows)
            s = _summary(basename(MESH_FOLDERS[i]), name, table, res.folds, timing_summary(res.rows.ms))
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
