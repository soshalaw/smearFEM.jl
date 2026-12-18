using Plots, Plots.PlotMeasures
using LaTeXStrings
using StatsPlots
using ProgressMeter
using ArgCheck
using Base.Filesystem


"""
    plot_meshgrid(NodeList, IEN)

Function to plot the mesh

# Arguments:
- `NodeList::Matrix{Float64}{nNodes,ndim}`: array of nodes.
- `IEN::Matrix{nElem,nNodes}`: IEN array.
"""
function plot_mesh(NodeList, IEN)

    sz = size(NodeList,1)
    if sz == 2
        Plots.scatter(NodeList[1,:], NodeList[2,:], markersize=2, label="", dpi=:400)
        iter = 1:size(IEN,1)
        for i in iter
            x = NodeList[1,IEN[i,:]]
            y = NodeList[2,IEN[i,:]]
            Plots.plot!(x, y, marker=1.5, lw=0.5, label="")
        end

    elseif sz == 3
        Plots.scatter3d(NodeList[1,:], NodeList[2,:], NodeList[3,:], markersize=2, label="", dpi=:400, lw=1)
        iter = 1:size(IEN,1)
        for i in iter
            x = NodeList[1,IEN[i,:]]
            y = NodeList[2,IEN[i,:]]
            z = NodeList[3,IEN[i,:]]
            Plots.plot3d!(x, y, z,marker=1.5, lw=0.5, label="", dpi=:400)
        end

        Plots.xlabel!(L"x")
        Plots.ylabel!(L"y")
        Plots.zlabel!(L"z")
        Plots.title!("3D Grid")
    end
end

"""
    animate_fields(; filepath="None", Nodes=nothing, SurfaceNodes3D=nothing, IEN=nothing,
                   sim_border_nodes_2d=nothing, obs_border_nodes_2d=nothing, sim_pts_2d=nothing,
                   p=nothing, q=nothing, pObs=nothing, qObs=nothing, pgt=nothing, qgt=nothing,
                   cam_pose=nothing, h=nothing, plate=nothing, plates_2d=nothing, max_frames=200)

Function to animate the fields as a gif

# Arguments:
- `fields::Vector{Vector{Float64}}`: solution vector
- `sim_pts_2d::Vector{Vector{Float64}}`: 2D projection of the solution vector
- `border_nodes_2d::Vector{Vector{Float64}}`: 2D coordinates of the border nodes of the mesh
- `IEN::Matrix{Float64}{nElem, nNodes}`: IEN array
- `p::Vector{Float64}`: x coordinates of the extracted convex hull
- `q::Vector{Float64}`: y coordinates of the extracted convex hull
- `plate`: plates to draw in the 3D animations: one from `plate_frames` or `bottom_plate_frame`, or a
  vector of them; `nothing` draws none.
- `plates_2d`: plates to draw in the 2D animations, projected per view and frame (`project_contours`
  builds them); `nothing` draws none.
- `max_frames`: most frames per GIF; longer runs draw every ⌈n/max_frames⌉-th step and the last, at an fps
  that plays them in ~10 s.
"""
function animate_fields(; filepath::String="None", Nodes=nothing, SurfaceNodes3D=nothing, IEN=nothing,
                        sim_border_nodes_2d=nothing, obs_border_nodes_2d=nothing, sim_pts_2d=nothing,
                        p=nothing, q=nothing, pObs=nothing, qObs=nothing, pgt=nothing, qgt=nothing,
                        cam_pose::Union{Nothing,Vector{Float64}}=nothing, h::Union{Nothing,Float64}=nothing,
                        plate=nothing, plates_2d=nothing, max_frames::Int=200)
    set_file(filepath)
    if isnothing(Nodes) && isnothing(sim_pts_2d) && isnothing(sim_border_nodes_2d) && isnothing(IEN) &&
       isnothing(p) && isnothing(q) && isnothing(pObs) && isnothing(qObs)
        throw(AssertionError("No fields provided"))
    elseif isnothing(Nodes) && isnothing(SurfaceNodes3D)
        _animate_2d(border_nodes_2d=sim_border_nodes_2d, sim_pts_2d=sim_pts_2d,
                    obs_border_nodes_2d=obs_border_nodes_2d,
                    p=p, q=q, pObs=pObs, qObs=qObs, pgt=pgt, qgt=qgt, filepath=filepath,
                    plates_2d=plates_2d, max_frames=max_frames)
        return
    elseif isnothing(sim_pts_2d) && isnothing(sim_border_nodes_2d) && isnothing(p) && isnothing(q)
        _animate_3d(fields=Nodes, IEN=IEN, filepath=filepath, cam_pose=cam_pose, height=h, plate=plate, max_frames=max_frames)
        return
    else 
        if !isnothing(SurfaceNodes3D)
            _animate_3d(surface_pts=SurfaceNodes3D, filepath=filepath, cam_pose=cam_pose, height=h, plate=plate, max_frames=max_frames)
        else
            _animate_3d(fields=Nodes, IEN=IEN, filepath=filepath, cam_pose=cam_pose, height=h, plate=plate, max_frames=max_frames)
        end
        _animate_2d(border_nodes_2d=sim_border_nodes_2d, sim_pts_2d=sim_pts_2d,
                    obs_border_nodes_2d=obs_border_nodes_2d,
                    p=p, q=q, pObs=pObs, qObs=qObs, pgt=pgt, qgt=qgt, filepath=filepath,
                    plates_2d=plates_2d, max_frames=max_frames)
    end
end 

# Steps drawn in a GIF: at most `max_frames`, evenly strided, always the last; and the fps that keeps a
# strided run's play time near 10 s (unstrided runs keep `fps`).
function _gif_frames(n::Int, max_frames::Int, fps::Int)
    stride = max(1, cld(n, max_frames))
    frames = unique([1:stride:n; n])
    return frames, stride == 1 ? fps : max(fps, round(Int, length(frames) / 10))
end

"""
    _animate_2d(;border_nodes_2d=nothing, sim_pts_2d=nothing, p=nothing, q=nothing)

Function to animate the 2D fields as a gif

# Arguments:
- `border_nodes_2d::Vector{Vector{Float64}}`: 2D coordinates of the border nodes of the mesh
- `sim_pts_2d::Vector{Vector{Float64}}`: 2D projection of the solution vector
- `p::Vector{Float64}`: x coordinates of the extracted convex hull
- `q::Vector{Float64}`: y coordinates of the extracted convex hull
"""
function _animate_2d(; border_nodes_2d=nothing, sim_pts_2d=nothing, obs_border_nodes_2d=nothing,
                     p=nothing, q=nothing, pObs=nothing, qObs=nothing, pgt=nothing, qgt=nothing,
                     filepath="images/2D_grid.gif", plates_2d=nothing, max_frames::Int=200)

    if isnothing(border_nodes_2d) && isnothing(sim_pts_2d) && isnothing(p) && isnothing(pObs)
        throw(AssertionError("No fields provided"))
    else
        if !isnothing(border_nodes_2d)
            sz = length(border_nodes_2d)
        elseif !isnothing(p)
            sz = length(p)
        elseif !isnothing(sim_pts_2d)
            sz = length(sim_pts_2d)
        elseif !isnothing(pObs)
            sz = length(pObs)
        elseif !isnothing(pgt)
            sz = length(pgt)
        end

        # Preprocess [t][a] → [a][t] for both border_nodes_2d and sim_pts_2d
        _multi_angle(x) = !isnothing(x) && !isempty(x) && x[1] isa AbstractVector
        n_angles = _multi_angle(border_nodes_2d) ? length(border_nodes_2d[1]) :
                   _multi_angle(sim_pts_2d)      ? length(sim_pts_2d[1])      : 1

                   
        borders_θ = _multi_angle(border_nodes_2d) ?
            [[border_nodes_2d[t][a] for t in 1:sz] for a in 1:n_angles] : nothing
        obs_borders_θ = _multi_angle(obs_border_nodes_2d) ?
                [[obs_border_nodes_2d[t][a] for t in 1:sz] for a in 1:n_angles] :
                (!isnothing(obs_border_nodes_2d) ? [obs_border_nodes_2d for _ in 1:n_angles] : nothing)
        sim_pts_θ = _multi_angle(sim_pts_2d) ?
            [[sim_pts_2d[t][a] for t in 1:sz] for a in 1:n_angles] :
            [sim_pts_2d for _ in 1:n_angles]

        for a in 1:n_angles
            frames, fps = _gif_frames(sz, max_frames, 5)
            pr = Progress(length(frames); desc="Animating 2D fields (angle $a of $n_angles)...", showspeed=true)
            borders_a  = !isnothing(borders_θ) ? borders_θ[a] : nothing
            obs_borders_a = !isnothing(obs_borders_θ) ? obs_borders_θ[a] : nothing
            sim_pts_2d_a = !isnothing(sim_pts_θ) ? sim_pts_θ[a] : nothing

            animation = @animate for i in frames
                plt = set_plot(12, frame=true, bottom_margin=0mm)
                Plots.plot!(plt; dpi=_GIF_DPI)
                if !isnothing(plates_2d)
                    for (outline, edges) in plates_2d[a][min(i, length(plates_2d[a]))]
                        Plots.plot!(plt, Plots.Shape(outline[1, :], outline[2, :]); fillcolor=:slategray,
                                    fillalpha=0.35, linecolor=:dimgray, lw=1.5, label="")
                        Plots.plot!(plt, edges[1, :], edges[2, :]; color=:dimgray, lw=1, label="")
                    end
                end
                if !isnothing(pObs) && !isnothing(p) && !isnothing(pgt)
                    Plots.plot!(plt, p[i],q[i], labels=L"\mathrm{Lagrange basis}",
                                aspect_ratio=:equal, lw=2, color=:darkorange)
                    Plots.plot!(plt, pObs[i],qObs[i], labels=L"\mathrm{NURBS basis}",
                                aspect_ratio=:equal, lw=2, color=:cyan4)
                    Plots.plot!(plt, pgt[i],qgt[i], labels=L"\mathrm{Observation}",
                                aspect_ratio=:equal, lw=2, color=:green4)
                else
                    if !isnothing(p)
                        Plots.plot!(plt, p[i],q[i], legend=true, labels=L"\mathrm{Simulation}",
                                    aspect_ratio=:equal, lw=1, color=:darkorange)
                    end
                    if !isnothing(pObs)
                        Plots.plot!(plt, pObs[i],qObs[i], labels=L"\mathcal{B}_{k,j}",
                                    aspect_ratio=:equal, lw=2, color=:cyan4)
                    end
                    if !isnothing(sim_pts_2d_a)
                        Plots.scatter!(plt, sim_pts_2d_a[i][1,:], sim_pts_2d_a[i][2,:],
                                       ms=:2, mc=:royalblue, ma=:0.7, legend=true,
                                       labels=L"\mathcal{U}_{k,j}", aspect_ratio=:equal)
                    end
                    if !isnothing(borders_a)
                        Plots.scatter!(plt, borders_a[i][1,:], borders_a[i][2,:], ms=:3, mc=:indianred2,
                                       legend=true, labels=L"\widehat{\mathcal{B}}_{k,j}",
                                       aspect_ratio=:equal)
                    end
                    if !isnothing(obs_borders_a)
                        Plots.scatter!(plt, obs_borders_a[i][1,:], obs_borders_a[i][2,:], ms=:3, mc=:green4,
                                       legend=true, labels=L"\mathrm{Observation}",
                                       aspect_ratio=:equal)
                    end
                end

                Plots.xlabel!(plt, L"x\;[\mathrm{px}]")
                Plots.ylabel!(plt, L"y\;[\mathrm{px}]")
                Plots.xlims!(plt, 0,2048)
                Plots.ylims!(plt, 0,1536)
                Plots.yflip!(plt, true)
                next!(pr)
                try
                    yield()
                catch e
                    @debug "Animation yield interrupted (safe to continue): $(e.msg)"
                end
            end
            gif(animation, string(filepath, "/2D_grid_angle_$(a).gif"); fps)
        end
    end
end

# Resolution of the GIF frames: half of the old dpi 400, which made ~2000 px frames and slow runs.
const _GIF_DPI = 200

# Every edge of a tet mesh, each once, as its node path: corner, mid-edge node (Tet2, smearFEM's = VTK's
# order), corner. Drawn as one series with NaN breaks: one series per element, as for hexes, is slow at
# thousands of tets.
const _TET_EDGES = ((1, 5, 2), (2, 6, 3), (1, 7, 3), (1, 8, 4), (2, 9, 4), (3, 10, 4))

function _tet_edge_paths(IEN::Matrix{Int})
    paths = Dict{NTuple{2,Int},Vector{Int}}()
    for e in axes(IEN, 2), (a, m, b) in _TET_EDGES
        path = size(IEN, 1) == 10 ? IEN[[a, m, b], e] : IEN[[a, b], e]
        get!(paths, minmax(IEN[a, e], IEN[b, e]), path)
    end
    return collect(values(paths))
end

const _TET_FACES = ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))

# The boundary of a tet mesh (faces of one tet only): its edge paths, as `_tet_edge_paths`, and its nodes.
function _tet_boundary_paths(IEN::Matrix{Int})
    count = Dict{NTuple{3,Int},Int}()
    owner = Dict{NTuple{3,Int},Tuple{Int,NTuple{3,Int}}}()
    for e in axes(IEN, 2), f in _TET_FACES
        key = Tuple(sort(IEN[collect(f), e]))
        count[key] = get(count, key, 0) + 1
        owner[key] = (e, f)
    end
    paths = Dict{NTuple{2,Int},Vector{Int}}()
    for (key, n) in count
        n == 1 || continue
        e, f = owner[key]
        for (a, m, b) in _TET_EDGES
            (a in f && b in f) || continue
            path = size(IEN, 1) == 10 ? IEN[[a, m, b], e] : IEN[[a, b], e]
            get!(paths, minmax(IEN[a, e], IEN[b, e]), path)
        end
    end
    paths = collect(values(paths))
    return paths, unique(reduce(vcat, paths))
end

"""
    plate_frames(X0, top_nodes, plate; overhang=0.25, thickness=nothing)

The top plate of a squeeze run, frame by frame, for `animate_fields(...; plate)`.

The plate's lower face starts on the specimen's top face (`X0[3, top_nodes]`, centred over those
nodes) and moves by the plate displacement of each step (`simulate`'s `plate`, rows n, x, y). It
follows the plate, not the fluid: under slip the top nodes trail it.

# Arguments
- `X0::AbstractMatrix`: Node positions at the first frame (3 × nodes).
- `top_nodes::AbstractVector{Int}`: Nodes on the top face.
- `plate::AbstractMatrix`: Plate displacement per step, 3 × n_steps (`simulate`'s 10th output).
- `overhang::Real`: How far the plate reaches past the specimen on each side, as a fraction of
  the specimen's width.
- `thickness`: Plate thickness in mm; `nothing` = 5 % of the specimen's width.

# Returns
- A named tuple `(; centres, half, thickness)`: the lower face's centre at each frame (n_steps + 1
  of them, the first before any step), the half-width of the square plate and its thickness.
"""
function plate_frames(X0::AbstractMatrix, top_nodes::AbstractVector{<:Integer}, plate::AbstractMatrix;
                      overhang::Real=0.25, thickness=nothing)
    size(plate, 1) == 3 || throw(DimensionMismatch("plate must be 3 × n_steps (n, x, y)"))
    top = unique(top_nodes)
    width = _specimen_width(X0)
    c0 = [sum(X0[1, top]) / length(top), sum(X0[2, top]) / length(top), maximum(X0[3, top])]
    # rows are (n, x, y) and n is z
    moved = cumsum(plate[[2, 3, 1], :]; dims=2)
    centres = [c0 + (k == 0 ? zeros(3) : moved[:, k]) for k in 0:size(plate, 2)]
    t = isnothing(thickness) ? 0.05width : float(thickness)
    return (; centres, half=(0.5 + overhang) * width, thickness=t, below=false)
end

_specimen_width(X0) = max(maximum(X0[1, :]) - minimum(X0[1, :]), maximum(X0[2, :]) - minimum(X0[2, :]))

"""
    bottom_plate_frame(X0, bottom_nodes; overhang=0.25, thickness=nothing)

The bottom plate (the table) of a squeeze run for `animate_fields(...; plate)`: a slab whose upper
face is the specimen's bottom face (`X0[3, bottom_nodes]`, centred under those nodes). It does not
move; sized as `plate_frames` sizes the top plate, so the two match.

# Arguments
- `X0::AbstractMatrix`: Node positions at the first frame (3 × nodes).
- `bottom_nodes::AbstractVector{Int}`: Nodes on the bottom face.
- `overhang::Real`: How far the plate reaches past the specimen on each side, as a fraction of
  the specimen's width.
- `thickness`: Plate thickness in mm; `nothing` = 5 % of the specimen's width.

# Returns
- A named tuple `(; centres, half, thickness, below)` as `plate_frames`, with one centre (the
  upper face's, used for every frame) and `below = true`.
"""
function bottom_plate_frame(X0::AbstractMatrix, bottom_nodes::AbstractVector{<:Integer};
                            overhang::Real=0.25, thickness=nothing)
    btm = unique(bottom_nodes)
    width = _specimen_width(X0)
    c0 = [sum(X0[1, btm]) / length(btm), sum(X0[2, btm]) / length(btm), minimum(X0[3, btm])]
    t = isnothing(thickness) ? 0.05width : float(thickness)
    return (; centres=[c0], half=(0.5 + overhang) * width, thickness=t, below=true)
end

# z range of a plate slab: above its centre (top plate) or below it (bottom plate)
_slab_z(plate, c) = get(plate, :below, false) ? (c[3] - plate.thickness, c[3]) :
                                                 (c[3], c[3] + plate.thickness)

# The slab's 8 corners at frame i (3 × 8: lower face, then upper face, each counter-clockwise).
function _slab_corners(plate, i::Int)
    c = plate.centres[min(i, length(plate.centres))]
    a = plate.half
    z0, z1 = _slab_z(plate, c)
    sq = ((-1, -1), (1, -1), (1, 1), (-1, 1))
    return reduce(hcat, [[c[1] + a * p[1], c[2] + a * p[2], z] for z in (z0, z1) for p in sq])
end

const _SLAB_EDGES = ((1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5), (1, 5), (2, 6), (3, 7), (4, 8))

# Closed convex hull of 2D points (2 × n), by the monotone chain: a projected box is convex, so its
# hull is its silhouette.
function _hull_2d(P::AbstractMatrix)
    pts = sort([(P[1, j], P[2, j]) for j in axes(P, 2)])
    cross(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1])
    chain(seq) = foldl(seq; init=Tuple{Float64,Float64}[]) do h, p
        while length(h) >= 2 && cross(h[end-1], h[end], p) <= 0
            pop!(h)
        end
        push!(h, p)
    end
    lower, upper = chain(pts), chain(reverse(pts))
    hull = [lower[1:end-1]; upper[1:end-1]; lower[1:1]]
    return [first.(hull) last.(hull)]'
end

# A projected slab: its silhouette and its 12 edges as one NaN-separated path, from its 2D corners.
function _slab_2d(P::AbstractMatrix)
    edges = reduce(hcat, [[P[:, a] P[:, b] [NaN, NaN]] for (a, b) in _SLAB_EDGES])
    return (_hull_2d(P), edges)
end

# The plate as a translucent slab with dark edges.
function _draw_plate!(plt, plate, i::Int)
    c = plate.centres[min(i, length(plate.centres))]
    a = plate.half
    z0, z1 = _slab_z(plate, c)
    xs, ys = [c[1] - a, c[1] + a], [c[2] - a, c[2] + a]
    for z in (z0, z1)
        Plots.surface!(plt, xs, ys, fill(z, 2, 2); color=cgrad([:slategray, :slategray]), alpha=0.35,
                       colorbar=false, label="")
    end
    sq = [(-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1)]
    edge(k, z) = k == 1 ? [c[1] + a * p[1] for p in sq] : k == 2 ? [c[2] + a * p[2] for p in sq] : fill(z, 5)
    for z in (z0, z1)
        Plots.plot!(plt, edge(1, z), edge(2, z), edge(3, z); color=:dimgray, lw=1.5, label="")
    end
    for p in sq[1:4]
        Plots.plot!(plt, [c[1] + a * p[1], c[1] + a * p[1]], [c[2] + a * p[2], c[2] + a * p[2]],
                    [z0, z1]; color=:dimgray, lw=1.5, label="")
    end
    return plt
end

"""
    _animate_3d(fields)

Function to animate the 3D fields as a gif

# Arguments:
- `fields::Vector{Vector{Float64}}`: solution vector
"""
function _animate_3d(; fields=nothing, surface_pts=nothing, IEN=nothing, filepath="images/3D_grid.gif",
                     cam_pose::Union{Nothing,Vector{Float64}}=nothing, height::Union{Nothing,Float64}=nothing,
                     plate=nothing, max_frames::Int=200)
    
    if !isnothing(fields)
        sz = length(fields)
        xmax = maximum(fields[1][1,:])
        xmin = minimum(fields[1][1,:])
        ymax = maximum(fields[1][2,:])
        ymin = minimum(fields[1][2,:])
        zmax = maximum(fields[1][3,:])
        zmin = minimum(fields[1][3,:])
    elseif !isnothing(surface_pts)
        sz = length(surface_pts)            
        xmax = maximum(surface_pts[1][1,:])
        xmin = minimum(surface_pts[1][1,:])
        ymax = maximum(surface_pts[1][2,:])
        ymin = minimum(surface_pts[1][2,:])
        zmax = maximum(surface_pts[1][3,:])
        zmin = minimum(surface_pts[1][3,:])
    end

    if cam_pose !== nothing
        # Adjust limits to include camera position
        cam_x, cam_y, cam_z = cam_pose
        xmax = max(xmax, cam_x*1.1) # 10 % past the camera, so it stays in view
        xmin = min(xmin, cam_x*1.1)
        ymax = max(ymax, cam_y*1.1)
        ymin = min(ymin, cam_y*1.1)
        zmax = max(zmax, cam_z*1.1)
        zmin = min(zmin, cam_z*1.1)
    end

    plates = isnothing(plate) ? () : plate isa NamedTuple ? (plate,) : plate
    for pl in plates
        # room for each plate over the whole run: it overhangs the specimen and may slide
        a = pl.half
        xmin = min(xmin, minimum(c[1] for c in pl.centres) - a)
        xmax = max(xmax, maximum(c[1] for c in pl.centres) + a)
        ymin = min(ymin, minimum(c[2] for c in pl.centres) - a)
        ymax = max(ymax, maximum(c[2] for c in pl.centres) + a)
        zmin = min(zmin, minimum(_slab_z(pl, c)[1] for c in pl.centres))
        zmax = max(zmax, maximum(_slab_z(pl, c)[2] for c in pl.centres))
    end

    fz = 12
    iter, fps = _gif_frames(sz, max_frames, 10)
    fac = 0.2 # factor to extend the limits of the plot
    # (name, edge paths, nodes): tet meshes get a second GIF of their boundary alone
    variants = Any[("3D_grid.gif", nothing, nothing)]
    if !isnothing(IEN) && size(IEN, 1) in (4, 10)
        nodes_all = 1:size(fields[1], 2)
        variants = Any[("3D_grid.gif", _tet_edge_paths(IEN), nodes_all),
                       ("3D_surface.gif", _tet_boundary_paths(IEN)...)]
    end
    for (name, tet_edges, tet_nodes) in variants
        pr = Progress(length(iter); desc="Animating 3D fields...",showspeed=true)
        animation = @animate for i in iter

            plt = Plots.plot(1, dpi=_GIF_DPI,
                                xlims=(xmin-fac*(xmax-xmin), xmax+fac*(xmax-xmin)),
                                ylims=(ymin-fac*(ymax-ymin), ymax+fac*(ymax-ymin)),
                                zlims=(zmin, zmax+fac*(zmax-zmin)*0.1),

                                xlabel=L"x\;[\mathrm{mm}]", ylabel=L"y\;[\mathrm{mm}]",
                                zlabel=L"z\;[\mathrm{mm}]",

                                tickfontsize = fz-2,
                                guidefontsize = fz,
                                legendfontsize = fz-2, 

                                aspect_ratio = :equal, 

                                size = (500,500), 

                                fontfamily = "computer modern",
                                framestyle = :semi, 
                                margin = 0mm, 

                                grid = :true, 
                                minorgrid = :false, 
                                camera = (45, 20),
                                label="")
            if !isnothing(fields)
                if isnothing(IEN)
                    Plots.scatter3d!(plt,fields[i][1,:], fields[i][2,:], fields[i][3,:],
                                     mc=:indianred2, markersize=3, label=:"")
                elseif !isnothing(tet_edges)
                    # tets: the nodes and edges of every element (3D_grid) or of the boundary (3D_surface)
                    X = fields[i]
                    Plots.scatter3d!(plt, X[1, tet_nodes], X[2, tet_nodes], X[3, tet_nodes], mc=:royalblue,
                                     markersize=3, label=:"")
                    line(k) = [v for path in tet_edges for v in (X[k, path]..., NaN)]
                    Plots.plot!(plt, line(1), line(2), line(3), color=:black, label="", lw=1.5)
                else
                    ien_iter = 1:size(IEN,2)
                    Plots.scatter3d!(plt,fields[i][1,:], fields[i][2,:], fields[i][3,:],
                                     mc=:royalblue, markersize=3, label=:"")
                    seq = []
                    if size(IEN,1) == 27
                        seq = [1,9,2,10,3,11,4,12,1,17,5,13,6,14,7,15,8,16,5,13,6,18,2,10,3,19,7,15,8,20,4]
                    elseif size(IEN,1) == 8
                        seq = [1,2,3,4,1,5,6,8,5,6,2,3,7,8,4]
                    end
                    for e in ien_iter
                        IEN_e = IEN[:,e]
                        x = fields[i][1,IEN_e[seq]]
                        y = fields[i][2,IEN_e[seq]]
                        z = fields[i][3,IEN_e[seq]]
                        Plots.plot!(x,y,z,color=:black,label="",lw=1.5)
                    end
                end
            end

            foreach(pl -> _draw_plate!(plt, pl, i), plates)

            if !isnothing(cam_pose)
                cam_frame = _set_cam_frame(cam_pose, height/2)

                frame_x = cam_frame[1:3,1] + cam_pose
                frame_y = cam_frame[1:3,2] + cam_pose
                frame_z = cam_frame[1:3,3] + cam_pose

                cam_x, cam_y, cam_z = cam_pose
                len = 1.0 # length of the camera frame axes
                for (frame_axis, colour) in ((frame_x, :red), (frame_y, :green), (frame_z, :blue))
                    Plots.plot!(plt, [cam_pose[1], frame_axis[1]*len], [cam_pose[2], frame_axis[2]*len],
                                [cam_pose[3], frame_axis[3]*len], color=colour, label="", lw=2)
                end

            end
        
            if !isnothing(surface_pts)
                Plots.scatter3d!(plt, surface_pts[i][1,:], surface_pts[i][2,:], surface_pts[i][3,:],
                                 mc=:indianred2, markersize=3, label=:"")
            end
            next!(pr)
            try
                yield()
            catch e
                @debug "Animation yield interrupted (safe to continue): $(e.msg)"
            end
        end

        gif(animation, string(filepath, name); fps)
    end
end

# Object-to-camera transform of a camera at `cam_pose` whose optical axis points at (0, 0, height/2).
function _set_cam_frame(cam_pose::AbstractVector, height)

    cam_pose_ = cam_pose - [0.0, 0.0, height/2]  # translate to camera frame
    z = [0.0, 0.0, 1.0]
    z_ = -cam_pose_ / norm(cam_pose_)
    x_ = -cross(z, z_) / norm(cross(z, z_))
    y_ = cross(z_, x_) / norm(cross(z_, x_))

    T_o_c = [x_' -dot(x_, cam_pose); y_' -dot(y_, cam_pose); z_' -dot(z_, cam_pose); 0 0 0 1]

    return T_o_c
end

"""
    set_plot(fs; sz=(477,350), legend_column=1, right_margin=0pt, left_margin=0pt, top_margin=0pt,
             bottom_margin=-20mm, frame=false, legend=:outerbottom)

Create an empty single-panel plot with the project's publication styling (Computer Modern, boxed
frame, font sizes scaled from `fs`).

# Arguments
- `fs::Int`: Base font size; tick and legend fonts are scaled from it.
- `sz::Tuple{Int,Int}`: Figure size in pixels.
- `legend_column::Int`: Number of legend columns.
- `right_margin`, `left_margin`, `top_margin`, `bottom_margin`: Plot margins. `bottom_margin`
  defaults negative to pull an `:outerbottom` legend closer to the axes.
- `frame::Bool`: Whether to draw a border matching the axes.
- `legend`: Legend position.

# Returns
- `plt::Plots.Plot`: Styled empty plot to draw into.
"""
function set_plot(fs::Int; sz::Tuple{Int,Int}=(477,350), legend_column::Int=1,
                  right_margin=0pt, left_margin=0pt, top_margin=0pt, bottom_margin=-20mm,
                  frame=false, legend=:outerbottom)

    frame_brdr = nothing
    if frame
        frame_brdr = :match
    end
    plt = Plots.plot(1, 
                            xtickfontsize = round(Int,fs*0.85), ytickfontsize = round(Int,fs*0.85),
                            titlefontsize = fs,
                            xguidefontsize = fs,
                            yguidefontsize = fs,
                            legendfontsize = round(Int,fs*0.8), 

                            size = sz, 
                            fontfamily = "computer modern",
                            framestyle = :box, 
                            top_margin=top_margin,
                            left_margin=left_margin,
                            bottom_margin=bottom_margin, # negative margin to move legend down
                            right_margin=right_margin,

                            grid = :true, 
                            minorgrid = :true, 
                            lw = 1,
                            legend=legend, 
                            legend_column=legend_column, 
                            foreground_color_legend = frame_brdr,

                            label=false)
    return plt
end


"""
    set_subplot(fs; sz=(1000,750), layout=(1,1), legend=nothing, legend_column=nothing, bottom_margin=nothing)

Create an empty multi-panel plot with the project's publication styling. Unlike `set_plot`, the
legend and margin keywords are only applied when given, leaving the `Plots.jl` defaults in place
otherwise.

# Arguments
- `fs::Int`: Font size for ticks, title and axis guides.
- `sz::Tuple{Int,Int}`: Figure size in pixels.
- `layout`: Subplot layout passed to `Plots.plot`.
- `legend`: Legend position, or `nothing` to leave unset.
- `legend_column`: Number of legend columns, or `nothing` to leave unset.
- `bottom_margin`: Bottom margin, or `nothing` to leave unset.

# Returns
- `plt::Plots.Plot`: Styled empty plot to draw into.
"""
function set_subplot(fs::Int; sz::Tuple{Int,Int}=(1000,750), layout=(1,1), legend=nothing,
                     legend_column=nothing, bottom_margin=nothing)

    # Build optional kwargs for legend placement if provided
    kw = ()
    if legend !== nothing
        kw = (kw..., legend=legend)
    end
    if legend_column !== nothing
        kw = (kw..., legend_column=legend_column)
    end
    if bottom_margin !== nothing
        kw = (kw..., bottom_margin=bottom_margin)
    end

    plt = Plots.plot(layout=layout,
                            xtickfontsize = fs, ytickfontsize = fs,
                            titlefontsize = fs,
                            xguidefontsize = fs,
                            yguidefontsize = fs,
                            legendfontsize = fs, 

                            size = sz, 
                            fontfamily = "computer modern",
                            framestyle = :box, 
                            margin = 6mm, 

                            grid = :true, 
                            minorgrid = :true, 
                            lw = 4,
                            
                            label=""; kw...)
    return plt
end

"""
    set_plot_from_config(cfg; left_margin=nothing, right_margin=nothing, top_margin=nothing)

Build a plot from a `PLOT_CONFIG`-style dict holding `:font_size`, `:plot_width`,
`:plot_height`, `:left_margin`, `:right_margin`, and `:top_margin`. The margin
keyword arguments, when given, override the corresponding config entries.
"""
function set_plot_from_config(cfg; left_margin=nothing, right_margin=nothing, top_margin=nothing)
    lm = left_margin  !== nothing ? left_margin  : cfg[:left_margin]
    rm = right_margin !== nothing ? right_margin : cfg[:right_margin]
    tm = top_margin   !== nothing ? top_margin   : cfg[:top_margin]
    return set_plot(cfg[:font_size], sz=(cfg[:plot_width], cfg[:plot_height]),
                    left_margin=lm, right_margin=rm, top_margin=tm, legend_column=2)
end
