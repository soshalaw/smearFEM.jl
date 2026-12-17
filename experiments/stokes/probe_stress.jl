# Stress test of the rigid probe with the level-set contact update (`simulate_probe`): every mesh of probe_meshes.jl
# (cylinder and box, Gmsh Tet and structured Hex; an observed-style cylinder and two play-dough blobs meshed from
# analytic fields) x flat / sphere / ellipsoid probes x forces in z, z + x and z + x + y (all three directions under
# force control). Each run goes `--steps` steps (dt 0.1 s) or to a fold; any error is recorded, not raised.
# Paper 1's slip cases (β 0.01 … 1000, force F_ext(β) of its ground truth) on the probe (β_c) and the table (β_b)
# separately: every pair on three setups. Then whole-run finite differences of the sensitivities on a few cases.
#
# Writes <out>/stress.csv (one row per run, β 100 both), <out>/slip.csv (the slip pairs), <out>/fd.csv, and for the cases in VISUAL the probe_sizes.jl outputs
# (CSVs, ParaView series with probe and contact, probe.gif) under <out>/<mesh>/<probe>_<force>/.
#
#   julia -O3 --threads=auto --project experiments/stokes/probe_stress.jl [--out=DIR] [--steps=100] [--fd=true]

include(joinpath(@__DIR__, "probe_sizes.jl"))
include(joinpath(@__DIR__, "probe_meshes.jl"))

const MESHES = [:cyl_tet, :cyl_hex, :box_tet, :box_hex, :obs_cylinder, :blob_dome, :blob_lumpy]
const PROBES = [("flat", FlatProbe(), nothing),
                ("sphere_R25", SphereProbe(25.0), (25.0, 25.0, 25.0)),
                ("sphere_R12.5", SphereProbe(12.5), (12.5, 12.5, 12.5)),
                ("ellipsoid_30x15x15", EllipsoidProbe(30.0, 15.0, 15.0), (30.0, 15.0, 15.0))]
# force rows (z, x, y) as fractions of PS.F
const FORCES = [("z", [-1.0, 0.0, 0.0]), ("z_x10", [-1.0, 0.1, 0.0]), ("z_xy10", [-1.0, 0.1, -0.1]),
                ("z_x30", [-1.0, 0.3, 0.0])]
const VISUAL = Set([(m, p, "z_xy10") for m in (:cyl_tet, :box_tet, :obs_cylinder, :blob_dome, :blob_lumpy)
                    for p in ("flat", "sphere_R25", "ellipsoid_30x15x15")])
const FREE_TOP = (:obs_cylinder, :blob_dome, :blob_lumpy)
const _BLOBS = Dict{Symbol,Stokes}()
# paper 1's slip cases and the force of each (write_gt_stokes.jl's F_ext)
const PAPER1_BETA = [0.01, 10.0, 50.0, 100.0, 500.0, 1000.0]
f_ext(β) = 9.813e3 * (β <= 1 ? 0.85 : β <= 10 ? 0.93 : β <= 50 ? 0.955 : β <= 100 ? 0.97 : β <= 500 ? 0.99 : 1.0)
# slip on the probe and the table, and the force scale, of the current run
const SLIP = Ref((βc=PS.β, βb=PS.β, F=PS.F))

function stokes_for(mesh::Symbol, n, cp)
    T = n * PS.dt
    tet = (:Tet, 2, 3, :Tet, 1, 1, :Tet, 2)
    hex = (:Hex, 2, 3, :Hex, 1, 1, :Hex, 2)
    if mesh in (:cyl_tet, :cyl_hex, :box_tet, :box_hex)
        geom = mesh in (:cyl_tet, :cyl_hex) ? Cylinder(PS.r, PS.h) : Cuboid(50.0, 50.0, PS.h)
        el = mesh in (:cyl_tet, :box_tet) ? tet : hex
        return def_problem(geom, 6, PS.η, el..., SLIP[].βb, cp, _CTL3, "constant", T, PS.dt;
                           GMESH_MESH=el === tet, β_top=[SLIP[].βc])
    end
    # one Gmsh mesh per free-top shape for the whole test (Gmsh's mesh can depend on the folder)
    base = get!(() -> blob_stokes(mesh, mesh === :obs_cylinder ? 5.0 : 4.0, PS.η), _BLOBS, mesh)
    m = deepcopy(base)
    return m, probe_scene(m, SLIP[].βb, cp, _CTL3, PS.dt; βc=SLIP[].βc)
end

# The model with the probe pressed in to its start depth; returns (model, scene, x_p or nothing, d0).
function setup(mesh, probe, R, n, frac)
    cp = repeat(SLIP[].F .* frac, 1, n)
    model, scene = stokes_for(mesh, n, cp)
    X = model.mesh_u.initial_state
    free = mesh in FREE_TOP
    surf = free ? model.mesh_u.side_nodes : unique(vec(model.mesh_u.IEN_top))
    # the highest point: the top face's centre on flat tops, the apex on a blob
    k = mesh in (:blob_dome, :blob_lumpy) ? surf[argmax(X[3, surf])] : 0
    c0 = k > 0 ? X[1:2, k] : [sum(X[1, surf]) / length(surf), sum(X[2, surf]) / length(surf)]
    ztop = k > 0 ? X[3, k] : maximum(X[3, surf])
    if free
        cz = R === nothing ? 0.0 : R[3]
        d0 = mesh === :obs_cylinder ? (R === nothing ? 0.3 : cz * (1 - sqrt(1 - PS.a0^2 / min(R[1], R[2])^2))) : 1.5
        x_p = [c0[1], c0[2], ztop + cz - d0]
        indent_free!(model, probe, x_p, mesh)
        return model, scene, x_p, d0
    end
    R === nothing && return model, scene, nothing, 0.0
    a, b, c = R
    d0 = c * (1 - sqrt(1 - PS.a0^2 / min(a, b)^2))
    x_p = [c0[1], c0[2], ztop + c - d0]
    indent_mesh!(model, probe, x_p)      # the start set is the nodes on the probe: whole faces are not needed
    return model, scene, x_p, d0
end

function one_run(mesh, pname, probe, R, fname, frac, nsteps; out, visual)
    n = nsteps
    status, n_fold = "ok", 0
    local model, scene, res, x_p, t
    for attempt in 1:2
        try
            model, scene, x_p, d0 = setup(mesh, probe, R, n, frac)
            kw = x_p === nothing ? (;) : (; x_p)
            t = @elapsed res = simulate_probe(model, scene, probe; kw...)
            break
        catch e
            msg = sprint(showerror, e)
            m = match(r"folded at step (\d+)", msg)
            if attempt == 1 && m !== nothing && parse(Int, m[1]) > 2
                n_fold = parse(Int, m[1]); n = n_fold - 1; status = "fold at step $n_fold"
                continue
            end
            return (; mesh, probe=pname, force=fname, status="error: " * first(replace(msg, '\n' => ' '), 160),
                    βc=SLIP[].βc, βb=SLIP[].βb, F=SLIP[].F, steps=0)
        end
    end
    F = res.force                                        # rows x, y, z
    want = SLIP[].F .* frac[[2, 3, 1]]
    ferr = maximum(abs.(F .- want)) / SLIP[].F
    P = res.probe_position
    row = (; mesh, probe=pname, force=fname, status, βc=SLIP[].βc, βb=SLIP[].βb, F=SLIP[].F, steps=n, nodes=model.mesh_u.nNodes,
           travel_z=P[3, 1] - P[3, end], drift_x=P[1, end] - P[1, 1], drift_y=P[2, end] - P[2, 1],
           contact_start=length(res.contact_history[1]), contact_end=length(res.contact_nodes),
           node_inversions_max=maximum(res.node_inversions; init=0), volume_change=res.volume[end] / res.volume[1] - 1,
           force_err_rel=ferr, moment_max=maximum(abs, res.moment), projection_max=maximum(res.projection; init=0.0),
           run_s=t)
    if visual
        dir = joinpath(out, string(mesh), "$(pname)_$(fname)")
        mkpath(dir)
        write_case(dir, model, scene, res, probe, R)
        model.mesh_x.volume_element_shape === :Tet &&
            case_gif(joinpath(dir, "probe.gif"), model, res, "$mesh  $pname  force $fname", R)
    end
    @info @sprintf("βc %-5g βb %-5g %-13s %-19s %-7s %-22s steps %3d travel %6.2f drift (%6.2f, %6.2f) contact %3d -> %3d inv %d dV %.1e Ferr %.0e %.0f s",
                   SLIP[].βc, SLIP[].βb, mesh, pname, fname, status, n, row.travel_z, row.drift_x, row.drift_y, row.contact_start,
                   row.contact_end, row.node_inversions_max, row.volume_change, ferr, t)
    return row
end

# Whole-run central differences of dX/dθ, dx_p/dθ, dF/dθ, dM/dθ at the same contact history.
function fd_check(mesh, pname, probe, R, fname, frac; n=15)
    rel(a, b) = norm(a - b) / max(norm(b), eps())
    model, scene, x_p, _ = setup(mesh, probe, R, n, frac)
    kw = x_p === nothing ? (;) : (; x_p)
    res = simulate_probe(model, scene, probe; kw..., sensitivities=true)
    S = res.sensitivity
    θ0 = (PS.η, SLIP[].βc, SLIP[].βb)
    set!(j, v) = j == 1 ? (model.η = [v]) : j == 2 ? (scene.β_top = [v]) : (scene.β = [v])
    rows = []
    for j in 1:3
        ε = 1e-5 * θ0[j]
        rp, rm = map((θ0[j] + ε, θ0[j] - ε)) do v
            set!(j, v); simulate_probe(model, scene, probe; kw...)
        end
        set!(j, θ0[j])
        same = rp.contact_history == res.contact_history && rm.contact_history == res.contact_history
        r = (; mesh, probe=pname, force=fname, βc=SLIP[].βc, βb=SLIP[].βb, θ=("η", "β_c", "β_b")[j], same_history=same,
             joins=length(res.contact_nodes) - length(res.contact_history[1]),
             X=rel(S.pos3D[end][:, :, j], (rp.pos3D[end] - rm.pos3D[end]) / 2ε),
             x_p=rel(S.probe_position[:, j, :], (rp.probe_position - rm.probe_position) / 2ε),
             F=rel(S.force[:, j, :], (rp.force - rm.force) / 2ε),
             M=rel(S.moment[:, j, :], (rp.moment - rm.moment) / 2ε))
        @info @sprintf("FD βc %g βb %g %-13s %-19s %-7s %-4s same %-5s joins %3d  X %.1e  x_p %.1e  F %.1e  M %.1e",
                       SLIP[].βc, SLIP[].βb, mesh, pname,
                       fname, r.θ, same, r.joins, r.X, r.x_p, r.F, r.M)
        push!(rows, r)
    end
    return rows
end

function write_rows(file, rows)
    ks = collect(keys(first(rows)))
    open(file, "w") do io
        println(io, join(ks, ','))
        for r in rows
            println(io, join([replace(string(get(r, k, "")), ',' => ';') for k in ks], ','))
        end
    end
end

function _push_write!(rows, row, file)
    push!(rows, row)
    ks = union(keys.(rows)...)
    write_rows(file, [NamedTuple{Tuple(ks)}(Tuple(get(r, k, "") for k in ks)) for r in rows])
end

_probe(pname) = only(filter(p -> p[1] == pname, PROBES))
_force(fname) = only(filter(f -> f[1] == fname, FORCES))[2]

# The three setups of the slip sweep and the finite differences
const SLIP_SETUPS = [(:cyl_tet, "sphere_R25", "z_xy10"), (:box_hex, "ellipsoid_30x15x15", "z_x10"),
                     (:blob_dome, "sphere_R25", "z_xy10")]

function stress_main(; out=joinpath(homedir(), "probe_stress"), steps=100, fd=true, meshes=MESHES, parts=(:matrix, :slip, :fd))
    mkpath(out)
    rows, srows, fdrows = [], [], []
    if :matrix in parts
        SLIP[] = (βc=PS.β, βb=PS.β, F=PS.F)
        for mesh in meshes, (pname, probe, R) in PROBES, (fname, frac) in FORCES
            row = one_run(mesh, pname, probe, R, fname, frac, steps; out, visual=(mesh, pname, fname) in VISUAL)
            row.status == "ok" || @warn "$mesh $pname $fname: $(row.status)"
            _push_write!(rows, row, joinpath(out, "stress.csv"))
        end
    end
    if :slip in parts
        for (mesh, pname, fname) in SLIP_SETUPS, βc in PAPER1_BETA, βb in PAPER1_BETA
            SLIP[] = (; βc, βb, F=f_ext(βc))
            _, probe, R = _probe(pname)
            row = one_run(mesh, pname, probe, R, fname, _force(fname), steps; out, visual=false)
            row.status == "ok" || @warn "βc $βc βb $βb $mesh $pname $fname: $(row.status)"
            _push_write!(srows, row, joinpath(out, "slip.csv"))
        end
    end
    if fd && :fd in parts
        cases = [(s..., b) for s in SLIP_SETUPS for b in ((100.0, 100.0), (0.01, 1000.0), (1000.0, 0.01))]
        append!(cases, [(:obs_cylinder, "flat", "z_xy10", (100.0, 100.0)),
                        (:blob_lumpy, "sphere_R12.5", "z_x30", (100.0, 100.0))])
        for (mesh, pname, fname, (βc, βb)) in cases
            SLIP[] = (; βc, βb, F=f_ext(βc))
            _, probe, R = _probe(pname)
            try
                foreach(r -> _push_write!(fdrows, r, joinpath(out, "fd.csv")),
                        fd_check(mesh, pname, probe, R, fname, _force(fname)))
            catch e
                _push_write!(fdrows, (; mesh, probe=pname, force=fname, βc, βb,
                                      θ="error: " * first(replace(sprint(showerror, e), '\n' => ' '), 160)),
                             joinpath(out, "fd.csv"))
            end
        end
    end
    return rows, srows, fdrows
end

if abspath(PROGRAM_FILE) == @__FILE__
    arg(k, d) = (a = filter(startswith("--$k="), ARGS); isempty(a) ? d : split(only(a), "=")[2])
    stress_main(; out=String(arg("out", joinpath(homedir(), "probe_stress"))), steps=parse(Int, arg("steps", "100")),
                fd=parse(Bool, arg("fd", "true")), parts=Tuple(Symbol.(split(arg("parts", "matrix,slip,fd"), ","))))
end
