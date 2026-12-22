# Spike for the gripper-letters demo: does one pinch on the plant mesh (elem 3 mm, field Δ 0.5) run, how far
# does it close before the remesh trigger (an element at the contact folded at a quadrature point or below
# mean ratio 0.15), and how asymmetric is a corner-against-face pinch? (a) centred pinch θ = 0, d = 6; (b) θ =
# 153.43° on the line from the corner (−20, 20) to the face midpoint (20, 0), d = 4. Writes spike.csv.
#   julia -O3 --threads=auto --project experiments/stokes/gripper/spike.jl [out_dir]

include(joinpath(@__DIR__, "gripper.jl"))

# Volume centroid of the straight-sided corner tets (the P2 shape's first moment to O(h²)).
function _centroid(mdl::Stokes, X)
    IEN = mdl.mesh_x.IEN
    c, V = zeros(3), 0.0
    for e in axes(IEN, 2)
        a, b, cc, d = (X[:, IEN[i, e]] for i in 1:4)
        v = abs(dot(b - a, cross(cc - a, d - a))) / 6
        c .+= v .* (a + b + cc + d) ./ 4
        V += v
    end
    return c ./ V
end

function _line_offset(θ, p, centre)
    e⊥ = [-sind(θ), cosd(θ)]
    return dot(p .- centre, e⊥)
end

function main(; out=resolve_data_path("experiments/sim_data/gripper_letters/spike"))
    mkpath(out)
    g = Gripper()
    θb = atand(20.0, -40.0)                    # from the face midpoint (20, 0) to the corner (−20, 20)
    cases = [("a_centred", PinchAction(0.0, 0.0, 6.0)),
             ("b_corner_face", PinchAction(θb, _line_offset(θb, [20.0, 0.0], [0.0, 0.0]), 4.0))]
    rows = String["case,theta_deg,s_mm,d_mm,steps_done,d_done_mm,stopped,folded,node_inversions_max," *
                  "volume_change,delta_mm,indent_A_mm,indent_B_mm,force_A_e,force_B_e,wall_s"]
    for (name, a) in cases
        mdl = cube_model()
        t = @elapsed r = run_pinch(mdl, g, a, [0.0, 0.0]; stop_quality=0.15)
        r === nothing && (@warn "$name: fingers could not be placed"; continue)
        res = r.res
        e = _closing(a.θ)
        δ = dot(_centroid(mdl, res.pos3D[end]) .- _centroid(mdl, res.pos3D[1]), e)
        dv = res.volume[end] / res.volume[1] - 1
        nmax = isempty(res.node_inversions) ? 0 : maximum(res.node_inversions)
        fA, fB = isempty(res.force) ? (NaN, NaN) :
                 (dot(res.force[:, 1, end], e), dot(res.force[:, 2, end], e))
        push!(rows, join(Any[name, a.θ, a.s, r.action.d, res.steps_done, r.d_done, res.stopped, res.folded,
                             nmax, dv, δ, r.d_done - δ, r.d_done + δ, fA, fB, t], ","))
        @info "$name: θ $(round(a.θ, digits=2))°, closed $(r.d_done) of $(r.action.d) mm " *
              "(stopped $(res.stopped), folded $(res.folded)), δ $(round(δ, digits=3)) mm, " *
              "indent A/B $(round(r.d_done - δ, digits=3))/" *
              "$(round(r.d_done + δ, digits=3)) mm, ΔV $(round(dv, sigdigits=3)), $(round(t, digits=1)) s"
    end
    write(joinpath(out, "spike.csv"), join(rows, "\n") * "\n")
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(; (isempty(ARGS) ? () : (; out=ARGS[1]))...)
end
