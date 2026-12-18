# Probes of different sizes and shapes pressed into the paper-1 cylinder under a constant force, with the contact set
# grown from the probe's level set each step (`simulate_probe`, `contact_update=true`).
#
# Gmsh Tet P2/P1 cylinder r 25, h 40 (nz 6), η 100, β 100 on probe and table, vertical force 9518.61
# (paper 1's β = 100 case, ~9.5 N), x and y held (velocity 0), dt 0.1. Probes: the flat probe (the top plate),
# spheres R 50, 25, 12.5 (sizes) and ellipsoids with semi-axes (a, b, c) = (30, 15, 15) (long along x),
# (20, 20, 10) (flattened) and (15, 15, 30) (pointed) (shapes). A curved probe starts pressed in to the depth
# d0 whose footprint has radius a0 = 10 mm across its narrower axis, d0 = c (1 - sqrt(1 - a0² / min(a, b)²)),
# so the start contact holds whole faces; `indent_mesh!` fits the mesh to it. Each run lasts `sim_time` or until the probe has
# travelled `max_travel` (a 2 s pilot run sets the duration); a fold at a quadrature point ends it one step
# before the fold.
#
# Per case, under <out>/<case>/:
#   data/*.csv              probe position, travel, force, contact count, node-only inversions, volume, projection,
#                           contact_joined_after (node, step)
#   data/vtkFiles/*.pvd     ParaView: velocity, pressure, geometry (Lagrange Tet10), contact (the solver's slip faces),
#                           contact_nodes (points), probe (the probe's surface); one time axis = the step number
#   probe.gif               3D view and the r-z profile, contact nodes coloured, probe drawn
# and <out>/summary.csv, <out>/travel.pdf/png, <out>/contact.pdf/png across the cases.
#
#   julia -O3 --threads=auto --project experiments/stokes/probe_sizes.jl [--out=DIR] [--nz=6] [--simtime=20]

using smearFEM
using Plots
using Printf
using DelimitedFiles
using LinearAlgebra

@isdefined(PAPER1) || include(joinpath(@__DIR__, "paper1_cases.jl"))
@isdefined(setup) || include(joinpath(@__DIR__, "probe_meshes.jl"))
@isdefined(run_until_fold) || include(joinpath(@__DIR__, "probe_runs.jl"))

# (name, probe, semi-axes (a, b, c); nothing for the flat probe[, centre offset (x, y)])
probe_cases() = [("flat", FlatProbe(), nothing),
                 ("sphere_R50", SphereProbe(50.0), (50.0, 50.0, 50.0)),
                 ("sphere_R25", SphereProbe(25.0), (25.0, 25.0, 25.0)),
                 ("sphere_R12.5", SphereProbe(12.5), (12.5, 12.5, 12.5)),
                 ("ellipsoid_30x15x15", EllipsoidProbe(30.0, 15.0, 15.0), (30.0, 15.0, 15.0)),
                 ("ellipsoid_20x20x10", EllipsoidProbe(20.0, 20.0, 10.0), (20.0, 20.0, 10.0)),
                 ("ellipsoid_15x15x30", EllipsoidProbe(15.0, 15.0, 30.0), (15.0, 15.0, 30.0)),
                 ("sphere_R25_offcentre_x10", SphereProbe(25.0), (25.0, 25.0, 25.0), [10.0, 0.0])]

# A case's centre offset in x, y (mm): the 4th entry, else the cylinder's axis.
_offset(case) = length(case) > 3 ? case[4] : [0.0, 0.0]

# The paper-1 cylinder under a vertical force, x and y held, the probe pressed in to its start depth.
_build(probe, R, nz, offset) = n -> setup(:cyl_tet, probe, R, n, [-1.0, 0.0, 0.0];
                                         control=["force", "velocity", "velocity"], centre=offset, nz)

# Steps for `max_travel` mm of probe travel: from a pilot run, whose last speed is the fastest left (the
# contact only grows, so the probe slows), capped at sim_time.
function steps_for(probe, R, nz, sim_time, max_travel; offset=[0.0, 0.0])
    n_max = round(Int, sim_time / PAPER1.dt)
    n_pilot = min(20, n_max)
    res = run_until_fold(_build(probe, R, nz, offset), probe, n_pilot).res
    done = abs(res.probe_position[3, end] - res.probe_position[3, 1])
    v = abs(res.probe_velocity[3, end])
    return min(n_max, n_pilot + floor(Int, max(max_travel - done, 0) / (v * PAPER1.dt)))
end

function main(; out=resolve_data_path("experiments/sim_data/probe_sizes"), nz=6, sim_time=20.0, max_travel=15.0,
              gifs=true, only=nothing)
    mkpath(out)
    rows = []
    for case in probe_cases()
        name, probe, R = case[1:3]
        only === nothing || name in only || continue
        offset = _offset(case)
        n = steps_for(probe, R, nz, sim_time, max_travel; offset)
        @info "$name: $n steps"
        (; model, res, d0, t, n_fold) = run_until_fold(_build(probe, R, nz, offset), probe, n)
        dir = joinpath(out, name)
        isdir(dir) && @info "Stale folder moved to $(move_to_trash(dir))"
        write_probe_run(dir, model, res; dt=PAPER1.dt, probe, R)
        gifs && contact_gif(joinpath(dir, "probe.gif"), model, res.pos3D, contact_join_steps(res, model.mesh_u.nNodes);
                            dt=PAPER1.dt, probe_position=res.probe_position, R, title=name)
        k = length(res.velocity)
        travel = res.probe_position[3, 1] - res.probe_position[3, end]
        vol = (res.volume[end] - res.volume[1]) / res.volume[1]
        Fz_err = maximum(abs, res.force[3, :] .+ PAPER1.F) / PAPER1.F
        row = (; case=name, x0=offset[1], y0=offset[2], a=R === nothing ? Inf : R[1], b=R === nothing ? Inf : R[2],
               c=R === nothing ? Inf : R[3], d0, steps=k, sim_time_s=k * PAPER1.dt,
               stopped_by_fold=n_fold !== nothing, travel_mm=travel,
               contact_start=length(res.contact_history[1]), contact_end=length(res.contact_nodes),
               node_inversions_max=maximum(res.node_inversions), projection_max_mm=maximum(res.projection),
               volume_change=vol, Fz_rel_err=Fz_err, Fx_max=maximum(abs, res.force[1, :]),
               Fy_max=maximum(abs, res.force[2, :]), M_max=maximum(abs, res.moment), run_s=t)
        push!(rows, (row, res))
        @info @sprintf("%s: %d steps (%.1f s), travel %.2f mm, contact %d -> %d, inversions %d, volume %+.1e, run %.0f s",
                       name, k, k * PAPER1.dt, travel, row.contact_start, row.contact_end, row.node_inversions_max,
                       vol, t)
    end
    ks = collect(keys(first(rows)[1]))
    open(joinpath(out, "summary.csv"), "w") do io
        println(io, join(string.(ks), ","))
        writedlm(io, [r[1][k] for r in rows, k in ks], ',')
    end
    p = plot(xlabel="t (s)", ylabel="probe travel (mm)", legend=:topleft, size=(700, 450))
    q = plot(xlabel="t (s)", ylabel="contact nodes", legend=:topleft, size=(700, 450))
    for (row, res) in rows
        n = length(res.velocity)
        plot!(p, PAPER1.dt .* (0:n), res.probe_position[3, 1] .- res.probe_position[3, :]; lw=2, label=row.case)
        plot!(q, PAPER1.dt .* (0:(n - 1)), length.(res.contact_history); lw=2, label=row.case)
    end
    for (plt, f) in ((p, "travel"), (q, "contact")), ext in ("pdf", "png")
        savefig(plt, joinpath(out, "$f.$ext"))
    end
    @info "Results in $out"
    return first.(rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    arg(k, d) = (a = filter(startswith("--$k="), ARGS); isempty(a) ? d : split(only(a), "=")[2])
    main(; out=String(arg("out", resolve_data_path("experiments/sim_data/probe_sizes"))), nz=parse(Int, arg("nz", "6")),
         sim_time=parse(Float64, arg("simtime", "20")))
end
