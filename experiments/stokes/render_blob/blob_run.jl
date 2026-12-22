# A play-dough blob pressed by a sphere probe, written as a render dataset for smear-rendering.
#
# The FE run: `blob_lumpy` (probe_meshes.jl) under a sphere of radius R (default 15 mm = the rig's
# Ø 30 mm indentor, the `Indentor` of smear-rendering's indentation.blend), force control in z
# (and optionally x), level-set contact update, paper-1 η and β.
#
# The dataset (<out>/data), in the layout smear-rendering's render_data.py and renderer.py read:
#   Blender_obj/play_dough_<k>.obj   the FE boundary at step k, mm, specimen frame (table z = 0)
#   indentor_trajectory.csv          the sphere centre per frame, mm, same frame
#   indentor.obj                     the sphere, mm, centred
#   h.csv                            height per frame
#   sim_params.json                  the four-camera rig of paper 1's synthetic data
#   fe/                              the FE run's own outputs (positions, forces, the ParaView series)
#
# Each Tet10 boundary face is drawn as its four sub-triangles through the mid-nodes, so the render
# sees the quadratic surface at the mid-nodes, with area-weighted vertex normals for smooth shading.
#
#   julia -O3 --threads=auto --project experiments/stokes/render_blob/blob_run.jl <out> [steps] [R] [fx]
using smearFEM, LinearAlgebra, Printf, JSON
include(joinpath(@__DIR__, "..", "probe_meshes.jl"))
include(joinpath(@__DIR__, "..", "probe_runs.jl"))

# Paper 1's four-camera rig (sim_params of the 4TU synthetic ground truth, Carreau/1): K for a 2048 x 1536
# image stored column-major as smearFEM writes it, camera positions relative to the specimen, mm.
const RIG = Dict(
    "camera_matrix" => [2396.42674, 0.0, 0.0, 0.0, 2405.65353, 0.0, 1004.29248, 757.028161, 1.0],
    "obj_pose_1" => [150.0, 0.0, 20.0], "obj_pose_2" => [0.0, 300.0, 10.0],
    "obj_pose_3" => [0.0, -300.0, 10.0], "obj_pose_4" => [-300.0, 0.0, 100.0],
    "num_cameras" => 4, "z_angle_list" => [0.0],
    # renderer.post_process evaluates data["obj_pose"] as the default of data.get("obj_pose_i", ...), so the
    # key must exist although each camera has its own obj_pose_i
    "obj_pose" => [150.0, 0.0, 20.0])

const _TET10_EDGES = ((1, 2, 5), (2, 3, 6), (1, 3, 7), (1, 4, 8), (2, 4, 9), (3, 4, 10))

# The boundary of a Tet10 mesh as triangles: each 6-node face split into four through its mid-nodes,
# oriented away from its element. Returns a 3 x T matrix of node indices.
function surface_triangles(IEN, X)
    mid = Dict{Tuple{Int,Int},Int}()
    for e in axes(IEN, 2), (a, b, m) in _TET10_EDGES
        i, j = minmax(IEN[a, e], IEN[b, e])
        mid[(i, j)] = IEN[m, e]
    end
    edge(i, j) = mid[minmax(i, j)]
    tris = Int[]
    for f in smearFEM._boundary_faces(IEN, :Tet, 2)
        a, b, c = f.corners
        centre = sum(X[:, IEN[1:4, f.element]], dims=2)[:]
        n = cross(X[:, b] - X[:, a], X[:, c] - X[:, a])
        if dot(n, (X[:, a] + X[:, b] + X[:, c]) / 3 - centre / 4) < 0
            b, c = c, b
        end
        ab, bc, ca = edge(a, b), edge(b, c), edge(c, a)
        append!(tris, (a, ab, ca, ab, b, bc, ca, bc, c, ab, bc, ca))
    end
    return reshape(tris, 3, :)
end

function write_obj(path, X, tris; mtl="play_dough.mtl", material="play_dough_000")
    used = sort(unique(vec(tris)))
    idx = Dict(k => i for (i, k) in enumerate(used))
    normals = zeros(3, length(used))
    for t in eachcol(tris)
        p = X[:, collect(t)]
        n = cross(p[:, 2] - p[:, 1], p[:, 3] - p[:, 1])       # |n| = 2 area: area-weighted
        for k in t
            normals[:, idx[k]] .+= n
        end
    end
    open(path, "w") do io
        println(io, "mtllib $mtl\no play_dough")
        for k in used
            @printf(io, "v %.6f %.6f %.6f\n", X[1, k], X[2, k], X[3, k])
        end
        for j in axes(normals, 2)
            n = normals[:, j] / norm(normals[:, j])
            @printf(io, "vn %.6f %.6f %.6f\n", n...)
        end
        println(io, "usemtl $material\ns 1")
        for t in eachcol(tris)
            i, j, k = idx[t[1]], idx[t[2]], idx[t[3]]
            println(io, "f $i//$i $j//$j $k//$k")
        end
    end
end

# A UV sphere of radius R centred at the origin, as an OBJ (the bag's synthetic contact force reads it).
function write_sphere_obj(path, R; nθ=48, nφ=96)
    P = [[0.0, 0.0, R]]
    for i in 1:(nθ - 1), j in 0:(nφ - 1)
        θ, φ = π * i / nθ, 2π * j / nφ
        push!(P, R .* [sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ)])
    end
    push!(P, [0.0, 0.0, -R])
    ring(i, j) = 2 + (i - 1) * nφ + mod(j, nφ)
    F = NTuple{3,Int}[]
    for j in 0:(nφ - 1)
        push!(F, (1, ring(1, j), ring(1, j + 1)))
        push!(F, (length(P), ring(nθ - 1, j + 1), ring(nθ - 1, j)))
    end
    for i in 1:(nθ - 2), j in 0:(nφ - 1)
        push!(F, (ring(i, j), ring(i + 1, j), ring(i + 1, j + 1)))
        push!(F, (ring(i, j), ring(i + 1, j + 1), ring(i, j + 1)))
    end
    open(path, "w") do io
        for p in P
            @printf(io, "v %.6f %.6f %.6f\n", p...)
        end
        for f in F
            println(io, "f $(f[1]) $(f[2]) $(f[3])")
        end
    end
end

function main(out; steps=50, R=15.0, fx=0.0)
    probe = SphereProbe(R)
    run = run_until_fold(n -> setup(:blob_lumpy, probe, (R, R, R), n, [-1.0, fx, 0.0]), probe, steps)
    model, res = run.model, run.res
    n = length(res.velocity)
    data = joinpath(out, "data")
    objdir = joinpath(data, "Blender_obj")
    mkpath(objdir)

    IEN = model.mesh_u.IEN
    X0 = res.pos3D[1]
    tris = surface_triangles(IEN, X0)
    z0 = minimum(X0[3, unique(vec(tris))])            # the table: the specimen frame's z = 0
    shift = [0.0, 0.0, -z0]
    write(joinpath(objdir, "play_dough.mtl"),
          "newmtl play_dough_000\nKd 0.8 0.19 0.01\nKs 0.0 0.0 0.0\nNs 10\nd 1.0\nillum 2\n")
    heights = Float64[]
    for k in 0:n
        X = res.pos3D[k + 1] .+ shift
        write_obj(joinpath(objdir, @sprintf("play_dough_%03d.obj", k)), X, tris)
        nodes = unique(vec(tris))
        push!(heights, maximum(X[3, nodes]) - minimum(X[3, nodes]))
    end
    centre = res.probe_position .+ shift                # 3 x (n + 1), the sphere centre
    open(joinpath(data, "h.csv"), "w") do io
        foreach(h -> println(io, h), heights)
    end
    open(joinpath(data, "indentor_trajectory.csv"), "w") do io
        println(io, "frame,x_mm,y_mm,z_mm,phase")
        for k in 0:n
            @printf(io, "%d,%.6f,%.6f,%.6f,%s\n", k, centre[:, k + 1]..., k == 0 ? "start" : "press")
        end
    end
    write_sphere_obj(joinpath(data, "indentor.obj"), R)
    params = merge(RIG, Dict("time_steps" => PAPER1.dt, "simulation_time" => n * PAPER1.dt,
                             "probe" => "sphere", "probe_radius" => R, "mesh" => "blob_lumpy",
                             "eta" => PAPER1.η, "beta" => PAPER1.β, "force" => PAPER1.F .* [-1.0, fx, 0.0],
                             "table_shift_mm" => shift, "fe_steps" => n))
    open(io -> JSON.print(io, params, 2), joinpath(data, "sim_params.json"), "w")
    write_probe_run(joinpath(out, "fe"), model, res; dt=PAPER1.dt, probe, R=(R, R, R))
    travel = centre[3, 1] - centre[3, end]
    @info @sprintf("blob + sphere R %.1f: %d steps (%s), %d nodes, %d surface triangles, travel %.2f mm, %s",
                   R, n, run.n_fold === nothing ? "no fold" : "fold at $(run.n_fold)", model.mesh_u.nNodes,
                   size(tris, 2), travel,
                   @sprintf("height %.2f -> %.2f mm, %.0f s", heights[1], heights[end], run.t))
    return run
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[1]; steps=length(ARGS) > 1 ? parse(Int, ARGS[2]) : 50,
         R=length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 15.0,
         fx=length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 0.0)
end
