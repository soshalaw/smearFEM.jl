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
#   data/*.csv              probe position, travel, force, contact count, node-only inversions, volume, projection
#   data/vtkFiles/*.pvd     ParaView: velocity, pressure, geometry (Lagrange Tet10), contact (boundary nodes with
#                           in_contact / joined), probe (the probe's surface); one time axis = the step number
#   probe.gif               3D view and the r-z profile, contact nodes coloured, probe drawn
# and <out>/summary.csv, <out>/travel.pdf/png, <out>/contact.pdf/png across the cases.
#
#   julia -O3 --threads=auto --project experiments/stokes/probe_sizes.jl [--out=DIR] [--nz=6] [--simtime=20]

using smearFEM
using Plots
using Printf
using DelimitedFiles
using LinearAlgebra
using WriteVTK

const PS = (r=25.0, h=40.0, η=100.0, β=100.0, F=9518.61, dt=0.1, a0=10.0)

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

function build_case(probe, R, nz, n; offset=[0.0, 0.0])
    cp = vcat(fill(-PS.F, 1, n), zeros(2, n))
    model, scene = def_problem(Cylinder(PS.r, PS.h), nz, PS.η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, PS.β, cp,
                               ["force", "velocity", "velocity"], "constant", n * PS.dt, PS.dt;
                               GMESH_MESH=true, β_top=[PS.β])
    R === nothing && return model, scene, nothing, 0.0
    a, b, c = R
    d0 = c * (1 - sqrt(1 - PS.a0^2 / min(a, b)^2))
    x_p = [offset[1], offset[2], PS.h + c - d0]
    faces = indent_mesh!(model, probe, x_p)
    isempty(faces) && throw(ArgumentError("probe $R at d0 $d0 mm holds no whole top face"))
    return model, scene, x_p, d0
end

# Runs n steps; on a fold at a quadrature point it runs again up to the step before it.
function run_case(probe, R, nz, n; offset=[0.0, 0.0])
    while true
        model, scene, x_p, d0 = build_case(probe, R, nz, n; offset)
        kw = x_p === nothing ? (;) : (; x_p)
        try
            t = @elapsed res = simulate_probe(model, scene, probe; kw...)
            return model, scene, res, d0, t, nothing
        catch e
            m = e isa ErrorException ? match(r"folded at step (\d+)", e.msg) : nothing
            (m === nothing || parse(Int, m[1]) <= 2) && rethrow()
            @warn "fold at step $(m[1]): running again to step $(parse(Int, m[1]) - 1)"
            n = parse(Int, m[1]) - 1
            n_fold = parse(Int, m[1])
            model, scene, x_p, d0 = build_case(probe, R, nz, n; offset)
            kw = x_p === nothing ? (;) : (; x_p)
            t = @elapsed res = simulate_probe(model, scene, probe; kw...)
            return model, scene, res, d0, t, n_fold
        end
    end
end

# Steps for `max_travel` mm of probe travel: from a pilot run, whose last speed is the fastest left (the
# contact only grows, so the probe slows), capped at sim_time.
function steps_for(probe, R, nz, sim_time, max_travel; offset=[0.0, 0.0])
    n_max = round(Int, sim_time / PS.dt)
    n_pilot = min(20, n_max)
    _, _, res, _, _, _ = run_case(probe, R, nz, n_pilot; offset)
    done = abs(res.probe_position[3, end] - res.probe_position[3, 1])
    v = abs(res.probe_velocity[3, end])
    return min(n_max, n_pilot + floor(Int, max(max_travel - done, 0) / (v * PS.dt)))
end

csv(path, A) = (mkpath(dirname(path)); writedlm(path * ".csv", A, ','))

# Step after which each node is in contact (0 = from the start, -1 = never), per node of `nodes`.
function joined_after(res, nodes)
    after = Dict{Int,Int}()
    for (it, set) in enumerate(res.contact_history), k in set
        get!(after, k, it - 1)
    end
    for k in res.contact_nodes
        get!(after, k, length(res.contact_history))
    end
    return [get(after, k, -1) for k in nodes]
end

# A UV sphere (triangles) or a square (flat probe), in the probe's frame.
function probe_surface(probe, R; nθ=24, nφ=48, half=40.0)
    if R === nothing
        P = [-half half half -half; -half -half half half; 0.0 0.0 0.0 0.0]
        return P, [MeshCell(VTKCellTypes.VTK_QUAD, [1, 2, 3, 4])]
    end
    P = zeros(3, 0)
    for i in 0:nθ, j in 0:(nφ - 1)
        θ, φ = π * i / nθ, 2π * j / nφ
        P = hcat(P, [R[1] * sin(θ) * cos(φ), R[2] * sin(θ) * sin(φ), R[3] * cos(θ)])
    end
    id(i, j) = i * nφ + mod(j, nφ) + 1
    cells = MeshCell[]
    for i in 0:(nθ - 1), j in 0:(nφ - 1)
        push!(cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, [id(i, j), id(i + 1, j), id(i + 1, j + 1)]))
        push!(cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, [id(i, j), id(i + 1, j + 1), id(i, j + 1)]))
    end
    return P, cells
end

function write_case(dir, model, scene, res, probe, R)
    data = joinpath(dir, "data")
    n = length(res.velocity)
    t = PS.dt .* (0:n)
    travel = res.probe_position[3, 1] .- res.probe_position[3, :]
    csv(joinpath(data, "probe_position"), [t res.probe_position'])
    csv(joinpath(data, "travel"), [t travel])
    csv(joinpath(data, "force"), [t[2:end] res.force'])
    csv(joinpath(data, "contact_count"), [t[1:n] length.(res.contact_history)])
    csv(joinpath(data, "node_inversions"), [t[2:end] res.node_inversions])
    csv(joinpath(data, "volume"), [t res.volume])
    csv(joinpath(data, "projection"), [t[2:end] res.projection])

    write_stokes_scene(data, model.mesh_u.NodeList, model.mesh_u.IEN, model.mesh_p.NodeList, model.mesh_p.IEN,
                       model.ne, model.ndim, res.velocity, res.pressure;
                       pos3D=AbstractArray[X for X in res.pos3D[1:end-1]],
                       element_shape_u=model.mesh_u.volume_element_shape, basis_order_u=model.mesh_u.basis_order,
                       element_shape_p=model.mesh_p.volume_element_shape, basis_order_p=model.mesh_p.basis_order)
    vtk = joinpath(data, "vtkFiles")
    nodes = sort(union(model.mesh_x.side_nodes, vec(model.mesh_x.IEN_top)))
    after = joined_after(res, nodes)
    cells = [MeshCell(VTKCellTypes.VTK_VERTEX, [j]) for j in eachindex(nodes)]
    paraview_collection(joinpath(vtk, "contact")) do pvd
        for i in 1:n
            vtk_grid(joinpath(vtk, "contact_$i"), res.pos3D[i][:, nodes], cells) do v
                v["in_contact"] = Int.(0 .<= after .< i)
                v["joined"] = Int.(after .> 0)
                v["joined_after_step"] = after
                v["t_s", VTKFieldData()] = (i - 1) * PS.dt
                pvd[i - 1] = v
            end
        end
    end
    P, pcells = probe_surface(probe, R)
    paraview_collection(joinpath(vtk, "probe")) do pvd
        for i in 1:n
            vtk_grid(joinpath(vtk, "probe_$i"), P .+ res.probe_position[:, i], pcells) do v
                v["t_s", VTKFieldData()] = (i - 1) * PS.dt
                pvd[i - 1] = v
            end
        end
    end
    return nothing
end

function case_gif(file, model, res, name, R; duration=10.0, fps=20)
    n = length(res.velocity) + 1                       # frames: the geometry before each step and the end
    edges, _ = smearFEM._tet_boundary_paths(Matrix(model.mesh_x.IEN))
    bnd = unique(vcat(edges...))
    after = joined_after(res, bnd)
    start = bnd[after .== 0]
    Xend = res.pos3D[n]
    W = maximum(hypot.(Xend[1, :], Xend[2, :])) + 5
    zmax = maximum(res.pos3D[1][3, :]) + 6
    stride = max(1, round(Int, n / (fps * duration)))
    frames = unique([1:stride:n; n])
    θs = range(0, 2π; length=73)
    anim = @animate for i in frames
        X, xp = res.pos3D[i], res.probe_position[:, i]
        incontact = bnd[0 .<= after .< i]
        joined = setdiff(incontact, start)
        line(k) = [v for path in edges for v in (X[k, path]..., NaN)]
        p1 = plot(line(1), line(2), line(3); color=:gray65, lw=0.5, label="", camera=(30, 20),
                  xlims=(-W, W), ylims=(-W, W), zlims=(-2, zmax), aspect_ratio=:equal,
                  xlabel="x (mm)", ylabel="y (mm)", zlabel="z (mm)", legend=:topright)
        if R === nothing
            s = W
            surface!(p1, [-s, s], [-s, s], fill(xp[3], 2, 2); color=:steelblue, fillalpha=0.35, colorbar=false,
                     label="")
            plot!(p1, [-s, s, s, -s, -s], [-s, -s, s, s, -s], fill(xp[3], 5); color=:steelblue, lw=1.5,
                  label="probe")
        else
            a, b, c = R                                       # the lower half as a wireframe, clipped to the view
            clip(x, y, z) = abs(x) <= W && abs(y) <= W ? (x, y, z) : (NaN, NaN, NaN)
            pts(t, f) = clip(xp[1] + a * sin(t) * cos(f), xp[2] + b * sin(t) * sin(f), xp[3] + c * cos(t))
            wire = NTuple{3,Float64}[]
            for f in range(0, 2π; length=25)[1:end-1]          # meridians
                append!(wire, [pts(t, f) for t in range(π / 2, π; length=20)]); push!(wire, (NaN, NaN, NaN))
            end
            for t in range(π / 2, π; length=7)[1:end-1]        # rings
                append!(wire, [pts(t, f) for f in range(0, 2π; length=73)]); push!(wire, (NaN, NaN, NaN))
            end
            plot!(p1, first.(wire), getindex.(wire, 2), last.(wire); color=:steelblue, lw=0.8, label="probe")
        end
        scatter3d!(p1, X[1, start], X[2, start], X[3, start]; ms=2, mc=:darkorange, msw=0, label="start contact")
        isempty(joined) || scatter3d!(p1, X[1, joined], X[2, joined], X[3, joined]; ms=4, mc=:red, msw=0,
                                      label="joined")
        # x-z section: boundary nodes within 3 mm of the plane y = 0, the contact coloured, the probe's section
        sec = bnd[abs.(X[2, bnd]) .< 3.0]
        p2 = scatter(X[1, sec], X[3, sec]; ms=2, mc=:gray55, msw=0, label="boundary nodes (|y| < 3 mm)",
                     xlims=(-W, W), ylims=(-2, zmax), aspect_ratio=:equal, xlabel="x (mm)", ylabel="z (mm)",
                     legend=:bottomleft)
        ic = intersect(incontact, sec)
        isempty(ic) || scatter!(p2, X[1, ic], X[3, ic]; ms=3.5, mc=:red, msw=0, label="contact")
        if R === nothing
            plot!(p2, [-W, W], [xp[3], xp[3]]; color=:steelblue, lw=2, label="probe")
        else
            ts = range(0, 2π; length=120)
            plot!(p2, xp[1] .+ R[1] .* cos.(ts), xp[3] .+ R[3] .* sin.(ts); color=:steelblue, lw=2, label="probe")
        end
        plot(p1, p2; layout=(1, 2), size=(1150, 520), plot_titlefontsize=11,
             plot_title=@sprintf("%s   t = %.1f s   travel %.2f mm   contact %d nodes (%d joined)",
                                 name, (i - 1) * PS.dt, res.probe_position[3, 1] - xp[3], length(incontact),
                                 length(joined)))
    end
    gif(anim, file; fps)
    return file
end

function main(; out=joinpath(homedir(), "probe_size_runs"), nz=6, sim_time=20.0, max_travel=15.0, gifs=true,
              only=nothing)
    mkpath(out)
    rows = []
    for case in probe_cases()
        name, probe, R = case[1:3]
        only === nothing || name in only || continue
        offset = _offset(case)
        n = steps_for(probe, R, nz, sim_time, max_travel; offset)
        @info "$name: $n steps"
        model, scene, res, d0, t, n_fold = run_case(probe, R, nz, n; offset)
        dir = joinpath(out, name)
        isdir(dir) && rm(dir; recursive=true)
        write_case(dir, model, scene, res, probe, R)
        gifs && case_gif(joinpath(dir, "probe.gif"), model, res, name, R)
        k = length(res.velocity)
        travel = res.probe_position[3, 1] - res.probe_position[3, end]
        vol = (res.volume[end] - res.volume[1]) / res.volume[1]
        Fz_err = maximum(abs, res.force[3, :] .+ PS.F) / PS.F
        row = (; case=name, x0=offset[1], y0=offset[2], a=R === nothing ? Inf : R[1], b=R === nothing ? Inf : R[2],
               c=R === nothing ? Inf : R[3], d0, steps=k, sim_time_s=k * PS.dt,
               stopped_by_fold=n_fold !== nothing, travel_mm=travel,
               contact_start=length(res.contact_history[1]), contact_end=length(res.contact_nodes),
               node_inversions_max=maximum(res.node_inversions), projection_max_mm=maximum(res.projection),
               volume_change=vol, Fz_rel_err=Fz_err, Fx_max=maximum(abs, res.force[1, :]),
               Fy_max=maximum(abs, res.force[2, :]), M_max=maximum(abs, res.moment), run_s=t)
        push!(rows, (row, res))
        @info @sprintf("%s: %d steps (%.1f s), travel %.2f mm, contact %d -> %d, inversions %d, volume %+.1e, run %.0f s",
                       name, k, k * PS.dt, travel, row.contact_start, row.contact_end, row.node_inversions_max,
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
        plot!(p, PS.dt .* (0:n), res.probe_position[3, 1] .- res.probe_position[3, :]; lw=2, label=row.case)
        plot!(q, PS.dt .* (0:(n - 1)), length.(res.contact_history); lw=2, label=row.case)
    end
    for (plt, f) in ((p, "travel"), (q, "contact")), ext in ("pdf", "png")
        savefig(plt, joinpath(out, "$f.$ext"))
    end
    @info "Results in $out"
    return first.(rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    arg(k, d) = (a = filter(startswith("--$k="), ARGS); isempty(a) ? d : split(only(a), "=")[2])
    main(; out=String(arg("out", joinpath(homedir(), "probe_size_runs"))), nz=parse(Int, arg("nz", "6")),
         sim_time=parse(Float64, arg("simtime", "20")))
end
