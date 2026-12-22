# "X MAS" with a two-finger gripper: each 40 mm cube is pinched into its letter, every pinch chosen by the FE
# planner (planner.jl) and executed on the finer plant model, which is remeshed while deforming.
#
#   julia -O3 --threads=auto --project experiments/stokes/gripper/xmas.jl [out] [letters, e.g. X-MAS] [K]
#         [eval_remesh] [max_pinches] [min_gain] [s_step] [ds, e.g. 1,2,4,6] [box|cyl] [per_angle]
#   (defaults 12 4 10 0.005 4 2,4,6 box unlimited; "-" in letters is the dash; see README.md here)
#
# Writes, per letter, <out>/<L>/: plan.csv, topview.gif, data/vtkFiles/{geometry,fingers}.pvd (+ .vtu);
# and <out>/xmas.png, xmas.gif, README.md. Render the 3D views afterwards with gripper_render.py <out>/<L>.

include(joinpath(@__DIR__, "gripper.jl"))
include(joinpath(@__DIR__, "outline.jl"))
include(joinpath(@__DIR__, "planner.jl"))
include(joinpath(@__DIR__, "views.jl"))

using Dates, Serialization

function _spike_table(out)
    f = joinpath(out, "spike", "spike.csv")
    isfile(f) || return "(spike.csv not found)"
    lines = readlines(f)
    hdr = split(lines[1], ',')
    rows = [split(l, ',') for l in lines[2:end]]
    return join(["| " * join(hdr, " | ") * " |", "|" * repeat("---|", length(hdr)),
                 ["| " * join(r, " | ") * " |" for r in rows]...], "\n")
end

function _readme(out, results, settings, g)
    io = IOBuffer()
    println(io, "# X MAS with a two-finger gripper\n")
    println(io, "Written by `experiments/stokes/gripper/xmas.jl` on ", Dates.format(now(),
            "yyyy-mm-dd HH:MM"), ".\n")
    println(io, "## Set-up\n")
    print(io, """
    - Material: 40 mm cube on the table, Stokes flow, η = 100, slip β_c = $(g.β_c) on the fingers,
      β_b = $(g.β_b) on the table; Tet10/Tet4 (P2/P1) from a field mesh.
    - Fingers: rigid rounded boxes $(g.width) mm wide × $(g.thickness) mm thick, z ∈ [$(g.zlo), $(g.zhi)] mm,
      edge radius $(g.radius) mm. They start touching the body and close symmetrically at $(g.step) mm per
      step (velocity control), keeping a gap of at least $(g.min_gap) mm.
    - A pinch = (θ, s, d): closing direction θ in the xy plane, offset s of the pinch line from the body's
      centroid, closing d per finger.
    - Planner: candidates θ ∈ 0:22.5:157.5°, s on a $(get(settings.cand, :s_step, 4.0)) mm grid,
      d ∈ $(get(settings.cand, :ds, (2.0, 4.0, 6.0))) mm; a kinematic pre-score ranks
      them, the best K = $(settings.K) run on a coarse model (elem $(settings.planner_elem) mm, field Δ
      $(settings.planner_Δ) mm, at most $(settings.eval_remesh) remeshes each) and the best predicted IoU
      with the letter is executed on the plant (elem $(settings.plant_elem) mm, field Δ
      $(settings.plant_Δ) mm). Stop when the predicted gain
      < $(settings.min_gain) or after $(settings.max_pinches) pinches.
    - The plant is remeshed while deforming when an element at the contact folds (det J < 0 at a
      quadrature point) or its mean ratio drops below 0.15; the run then continues on the new mesh.
    - IoU: top-view shadow vs the letter on a 0.25 mm raster. The letter is scaled to the shadow's area
      (the material is incompressible, so pinching moves material and keeps the area) and shifted by up
      to ±4 mm for the best match.

    """)
    println(io, "## Results\n")
    println(io, "| letter | pinches | IoU start | IoU end | remeshes | wall (min) |")
    println(io, "|---|---|---|---|---|---|")
    for (L, r) in results
        h = r.history
        i0 = isempty(h) ? NaN : h[1].iou_before
        i1 = isempty(h) ? NaN : h[end].iou_achieved
        @printf(io, "| %s | %d | %.3f | %.3f | %d | %.1f |\n", L, length(h), i0, i1,
                sum((x.remeshes for x in h); init=0), r.wall / 60)
    end
    for (L, r) in results
        println(io, "\n### $L\n")
        println(io, "| pinch | θ (°) | s (mm) | d (mm) | closed (mm) | IoU before | predicted | plant | ",
                "|F_A| | |F_B| | remeshes |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
        for (k, h) in enumerate(r.history)
            @printf(io, "| %d | %.1f | %.1f | %.1f | %.2f | %.3f | %.3f | %.3f | %.4g | %.4g | %d |\n", k,
                    h.action.θ, h.action.s, h.action.d, h.run.d_done, h.iou_before, h.iou_pred,
                        h.iou_achieved,
                    hypot(h.force_A...), hypot(h.force_B...), h.remeshes)
        end
    end
    println(io, "\nForces in kg·mm/s² (1 N = 1000), at the last step of each pinch.\n")
    println(io, "## Spike (one pinch each, before the planner)\n")
    println(io, _spike_table(out), "\n")
    println(io, "## Files\n")
    println(io, "- `xmas.png`, `xmas.gif`: the four letters (X — M A S), final and pinch by pinch.")
    println(io, "- `<L>/topview.gif`: shadow (grey), matched letter (red dashed), fingers (blue).")
    println(io, "- `<L>/plan.csv`: one row per pinch.")
    println(io, "- `<L>/data/vtkFiles/geometry.pvd` (|v| on the mesh) and `fingers.pvd`: open both in ",
            "ParaView; frames are numbered over all pinches.")
    println(io, "- `<L>/paraview_view.gif`, `paraview_end.png`: offscreen VTK renders (gripper_render.py).")
    write(joinpath(out, "README.md"), String(take!(io)))
end

function main(; out=resolve_data_path("experiments/sim_data/gripper_letters"), letters=(:X, :M, :A, :S),
              plant_elem=3.0, plant_Δ=0.5,
              planner_elem=4.0, planner_Δ=1.0, K=12, max_pinches=10, min_gain=0.005, g=Gripper(),
              eval_remesh=4, cand=(;), per_angle=typemax(Int))
    mkpath(out)
    settings = (; plant_elem, plant_Δ, planner_elem, planner_Δ, K, max_pinches, min_gain, eval_remesh, cand,
                per_angle)
    results = Pair{Symbol, NamedTuple}[]
    histories = Dict{Symbol, Any}()
    for L in letters
        dir = joinpath(out, String(L))
        mkpath(dir)
        wall = @elapsed history, _ = sculpt(L; plant_elem, plant_Δ, planner_elem, planner_Δ, K, max_pinches,
                                            min_gain, g, eval_remesh, cand, per_angle)
        histories[L] = history
        push!(results, L => (; history, wall))
        # the sculpted history first, so a failure in the outputs below cannot lose the run
        serialize(joinpath(dir, "history.jls"), (; history, wall, settings, g))
        isempty(history) && (@warn "$L: no pinch executed"; continue)
        n = write_letter_series(dir, history, g)
        topview_gif(joinpath(dir, "topview.gif"), history, L, g)
        @info "$L: $(length(history)) pinches, IoU $(round(history[end].iou_achieved, digits=4)), " *
              "$n frames, $(round(wall / 60, digits=1)) min"
        _readme(out, results, settings, g)
    end
    any(!isempty, values(histories)) &&
        xmas_figure(out, Dict(L => h for (L, h) in histories if !isempty(h)))
    _readme(out, results, settings, g)
    return results
end

if abspath(PROGRAM_FILE) == @__FILE__
    out = length(ARGS) >= 1 ? ARGS[1] : resolve_data_path("experiments/sim_data/gripper_letters")
    letters = length(ARGS) >= 2 ? Tuple(c == '-' ? :dash : Symbol(string(c)) for c in ARGS[2]) :
              (:X, :M, :A, :S)
    # optional: K (candidates on the planner model), remeshes per candidate, pinches per letter
    K = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 12
    eval_remesh = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 4
    max_pinches = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
    # optional: stop gain, offset step (mm), closings per finger (mm, comma-separated)
    min_gain = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 0.005
    s_step = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 4.0
    ds = length(ARGS) >= 8 ? Tuple(parse.(Float64, split(ARGS[8], ','))) : (2.0, 4.0, 6.0)
    # optional: finger shape, "box" (10 × 5 mm, edges rounded 2 mm) or "cyl" (a cylinder of diameter 10 mm)
    finger = length(ARGS) >= 9 ? ARGS[9] : "box"
    finger in ("box", "cyl") || error("finger must be box or cyl, got $finger")
    g = finger == "cyl" ? Gripper(thickness=10.0, radius=5.0) : Gripper()
    # optional: at most this many of the K simulated candidates per closing direction
    per_angle = length(ARGS) >= 10 ? parse(Int, ARGS[10]) : typemax(Int)
    main(; out, letters, K, eval_remesh, max_pinches, min_gain, cand=(; s_step, ds), g, per_angle)
end
