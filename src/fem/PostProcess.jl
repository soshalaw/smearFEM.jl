using LinearAlgebra
using DataInterpolations
using ConvexHulls2d
import ConvexHulls2d as ch
using Distributions
using Parameters
using Statistics

"""
    extract_borders(NodeList, camera_matrix, obj_pose; BorderNodesList, GRAD, dqdθ)

Project 3D mesh nodes to 2D, compute the convex-hull border, and optionally propagate
parameter gradients through the projection.

# Arguments
- `NodeList`: `(3, nNodes)` matrix of 3D node coordinates.
- `camera_matrix`: `(3, 3)` camera intrinsic matrix.
- `obj_pose`: `(4, 4)` object-to-camera rigid transformation.

# Keyword Arguments
- `BorderNodesList`: Subset of node indices to project (default: all nodes).
- `GRAD`: Propagate gradients when `true` (default: `false`).
- `dqdθ`: `(3, nNodes, nParams)` gradient tensor (required when `GRAD=true`).
# Returns (GRAD=false)
`border_pts_sorted, surface_pts_2d`

# Returns (GRAD=true)
`border_pts_sorted, ∇border_pts_sorted, surface_pts_2d, ∇surface_pts_2d`
"""
function extract_borders(NodeList::AbstractMatrix{Float64}, camera_matrix::AbstractMatrix{Float64}, obj_pose::AbstractArray{Float64}, height::Float64, rot_angle::Float64=0.0; BorderNodesList::Vector{Int64}=zeros(Int64,0), GRAD::Bool=false, dqdθ::AbstractArray{Float64}=zeros(2,2,2))

    if length(BorderNodesList) != 0
        surface_nodes = NodeList[:,BorderNodesList]
    else
        surface_nodes = NodeList
    end

    if GRAD
        ∇surface_nodes = length(BorderNodesList) != 0 ? dqdθ[:,BorderNodesList,:] : dqdθ
        surface_pts_2d, ∇surface_pts_2d = back_project(surface_nodes, camera_matrix, obj_pose, ∇surface_nodes, height, rot_angle)
    else
        surface_pts_2d = back_project(surface_nodes, camera_matrix, obj_pose, height, rot_angle)
    end

    hull = ch.ConvexHull(eachcol(surface_pts_2d))
    hull_vertex_ids = ch.indices(hull)

    border_pt_ids = get_convex_hull_boundary_points(surface_pts_2d, hull_vertex_ids)
    border_pts = surface_pts_2d[:,border_pt_ids]
    border_pts_sorted, border_pts_sorted_ids = sort_points(border_pts)


    if GRAD
        ∇border_pts = ∇surface_pts_2d[:,border_pt_ids,:]
        ∇border_pts_sorted = ∇border_pts[:,border_pts_sorted_ids,:]
    end

    if GRAD
        return border_pts_sorted, ∇border_pts_sorted, surface_pts_2d, ∇surface_pts_2d
    else
        return border_pts_sorted, surface_pts_2d
    end
end

function _get_2D_data(NodeList_cached::Matrix{Float64}, camera_matrix_cached::AbstractMatrix{Float64}, obj_pose_cached::AbstractArray{Float64}, h_cached::Float64; BorderNodesList::Vector{Int64}=zeros(Int64,0), GRAD::Bool=false, dqdθ::AbstractArray{Float64}=zeros(2,2,2), angles::Vector{Float64}=[0.0], FIT::Bool=true)
    nv = length(angles)
    BorderPts2D   = Vector{Matrix{Float64}}(undef, nv)
    SurfacePts2D  = Vector{Matrix{Float64}}(undef, nv)
    dudθ          = Vector{Array{Float64,3}}(undef, GRAD ? nv : 0)
    ∇SurfacePts2D = Vector{Array{Float64,3}}(undef, GRAD ? nv : 0)
    obs_border_pts = Vector{Matrix{Float64}}(undef, nv)

    # the views are independent
    @sync for (v, rot_angle) in enumerate(angles)
        Threads.@spawn begin
            if GRAD
                BorderPts2D[v], dudθ[v], SurfacePts2D[v], ∇SurfacePts2D[v] = extract_borders(NodeList_cached, camera_matrix_cached, obj_pose_cached, h_cached, rot_angle; BorderNodesList=BorderNodesList, GRAD=true, dqdθ=dqdθ)
            else
                BorderPts2D[v], SurfacePts2D[v] = extract_borders(NodeList_cached, camera_matrix_cached, obj_pose_cached, h_cached, rot_angle; BorderNodesList=BorderNodesList)
            end
            # resampled by a spline, as the observed contours are; `FIT=false` skips it
            if FIT
                pi_v, qi_v = fit_curve(border=BorderPts2D[v])
                obs_border_pts[v] = vcat(pi_v', qi_v')
            else
                obs_border_pts[v] = zeros(2, 0)
            end
        end
    end

    if GRAD
        return BorderPts2D, dudθ, SurfacePts2D, ∇SurfacePts2D, obs_border_pts
    else
        return BorderPts2D, SurfacePts2D, obs_border_pts
    end
end


"""
    get_convex_hull_boundary_points(surface_pts_2d, hull_vertex_ids; tol) -> Vector{Int}
-
Return sorted indices of all 2D points that lie on the convex hull boundary, including
points on straight hull edges (not just the vertex extremes).

# Arguments
- `surface_pts_2d`: `(2, nPoints)` matrix of projected 2D coordinates.
- `hull_vertex_ids`: Vertex indices of the convex hull (from `ConvexHulls2d`).

# Keyword Arguments
- `tol`: Perpendicular-distance tolerance for edge membership (default: `1e-6`).
"""
function get_convex_hull_boundary_points(surface_pts_2d::AbstractMatrix{Float64}, hull_vertex_ids::Vector{Int64}; tol::Float64=1.0)
    n_vertices = length(hull_vertex_ids)
    all_boundary_ids = Set(hull_vertex_ids)

    # scalar 2D arithmetic: this runs per hull edge × per point, every time step and view
    for i in 1:n_vertices
        v1_id = hull_vertex_ids[i]
        v2_id = hull_vertex_ids[mod(i, n_vertices) + 1]
        v1x, v1y = surface_pts_2d[1, v1_id], surface_pts_2d[2, v1_id]

        ex = surface_pts_2d[1, v2_id] - v1x
        ey = surface_pts_2d[2, v2_id] - v1y
        edge_len = sqrt(ex^2 + ey^2)
        if edge_len < tol
            continue
        end
        dx, dy = ex / edge_len, ey / edge_len

        for j in axes(surface_pts_2d, 2)
            if j == v1_id || j == v2_id
                continue
            end
            px, py = surface_pts_2d[1, j], surface_pts_2d[2, j]

            # projection onto the edge, then distance from the edge line
            proj_len = (px - v1x) * dx + (py - v1y) * dy
            if proj_len >= -tol && proj_len <= edge_len + tol
                perp_dist = sqrt((px - (v1x + proj_len * dx))^2 + (py - (v1y + proj_len * dy))^2)
                if perp_dist < tol
                    push!(all_boundary_ids, j)
                end
            end
        end
    end

    return sort(collect(all_boundary_ids))
end

"""
    sort_points(Data) -> (sorted_pts, sorted_ids)

Sort a 2D point cloud for contour traversal: left-half ascending in y, right-half
descending in y, producing a closed-loop ordering.

# Arguments
- `Data::Matrix{Float64}`: 2×N matrix of 2D point coordinates.

# Returns
- `sorted_pts::Matrix{Float64}`: 2×N reordered points.
- `sorted_ids::Vector{Int}`: original column indices in the new order.
"""
function sort_points(Data::Matrix{Float64})

    y_sorted_id = sortperm(Data[2,:])
    y_sorted = Data[:,y_sorted_id]
    
    pointsLeft_id = findall(y_sorted[1,:].<=y_sorted[1,1])
    leftElements = y_sorted_id[pointsLeft_id]
    pointsLeft = y_sorted[:,pointsLeft_id]

    pointsRight_id = findall(y_sorted[1,:].>y_sorted[1,1])
    rightElements = y_sorted_id[pointsRight_id]
    pointsRight = y_sorted[:,pointsRight_id]

    return hcat(pointsLeft, reverse(pointsRight,dims=2)), vcat(leftElements, reverse(rightElements))
end

""" 
    back_project(x::AbstractMatrix{Float64}, camera_matrix::AbstractMatrix{Float64}, dxdλ::AbstractMatrix{Float64}=nothing)

Project the 3D mesh to 2D image plane
    
# Arguments:
- `x::Matrix{Float64}{3,nNodes}`: 3D mesh grid
- `camera_matrix::AbstractMatrix{Float64}{3,3}`: Camera matrix

# Returns:
- `x2D::Matrix{Float64}{2,nNodes}`: 2D coordinates of the nodes
- `dπdx::Array{Float64, nNodes}`{nNodes×2×nParams}: ∇π(x)
"""
function back_project(x::AbstractMatrix{Float64}, camera_matrix::AbstractMatrix{Float64}, obj_pose::AbstractArray{Float64}, dxdθ::AbstractArray{Float64}, height::Float64, rot_angle::Float64=0.0)
    nx, nθ = size(x, 2), size(dxdθ, 3)
    T = _set_cam_frame(obj_pose, height)
    # A view turns the object about z, so the parameter sensitivities of the nodes turn with
    # their positions before the object-to-camera rotation.
    M = T[1:3, 1:3] * _rotation_z(rot_angle)
    c, s = cos(rot_angle/180 * π), sin(rot_angle/180 * π)
    C = camera_matrix
    x2D = zeros(2, nx)
    dudθ2D = zeros(2, nx, nθ)
    # scalar 3×3 algebra: this runs per node, per view, every time step
    @inbounds for j in 1:nx
        X, Y, Z = _to_camera(T, c, s, x[1,j], x[2,j], x[3,j])
        xn, yn = X/Z, Y/Z
        x2D[1,j] = C[1,1]*xn + C[1,2]*yn + C[1,3]*(Z/Z)
        x2D[2,j] = C[2,1]*xn + C[2,2]*yn + C[2,3]*(Z/Z)
        # ∇π = C * [1/Z 0 -X/Z²; 0 1/Z -Y/Z²; 0 0 0], applied to each parameter's gradient
        a, b = -X/Z^2, -Y/Z^2
        for i in 1:nθ
            d1, d2, d3 = dxdθ[1,j,i], dxdθ[2,j,i], dxdθ[3,j,i]
            dx = M[1,1]*d1 + M[1,2]*d2 + M[1,3]*d3
            dy = M[2,1]*d1 + M[2,2]*d2 + M[2,3]*d3
            dz = M[3,1]*d1 + M[3,2]*d2 + M[3,3]*d3
            gx = dx/Z + a*dz
            gy = dy/Z + b*dz
            dudθ2D[1,j,i] = C[1,1]*gx + C[1,2]*gy
            dudθ2D[2,j,i] = C[2,1]*gx + C[2,2]*gy
        end
    end
    return x2D, dudθ2D
end 

"""
    back_project(x, camera_matrix, obj_trans) -> x2D

Project 3D points into the 2D image plane without gradient computation.

# Arguments
- `x::AbstractMatrix{Float64}`: 3×N matrix of 3D coordinates (object frame).
- `camera_matrix::AbstractMatrix{Float64}`: 3×3 camera intrinsic matrix.
- `obj_trans::AbstractMatrix{Float64}`: 4×4 object-to-camera rigid transform.

# Returns
- `x2D::Matrix{Float64}`: 2×N matrix of pixel coordinates.
"""
function back_project(x::AbstractMatrix{Float64}, camera_matrix::AbstractMatrix{Float64}, obj_pose::AbstractArray{Float64}, height::Float64, rot_angle::Float64=0.0)
    T = _set_cam_frame(obj_pose, height)
    c, s = cos(rot_angle/180 * π), sin(rot_angle/180 * π)
    C = camera_matrix
    x2D = zeros(2, size(x, 2))
    @inbounds for j in axes(x, 2)
        X, Y, Z = _to_camera(T, c, s, x[1,j], x[2,j], x[3,j])
        xn, yn = X/Z, Y/Z
        x2D[1,j] = C[1,1]*xn + C[1,2]*yn + C[1,3]*(Z/Z)
        x2D[2,j] = C[2,1]*xn + C[2,2]*yn + C[2,3]*(Z/Z)
    end
    return x2D
end

# Rotation about z by `d_angle` degrees (a view of the object), as in `_rotate_round_z`.
function _rotation_z(d_angle::Float64)
    angle = d_angle/180 * π
    return [cos(angle) -sin(angle) 0; sin(angle) cos(angle) 0; 0 0 1]
end

# A point in camera coordinates: turned about z by the view angle (c, s = its cosine and sine),
# then moved by the 4×4 object-to-camera transform T.
@inline function _to_camera(T::AbstractMatrix{Float64}, c::Float64, s::Float64, x::Float64, y::Float64, z::Float64)
    xr, yr = c*x - s*y, s*x + c*y
    return (T[1,1]*xr + T[1,2]*yr + T[1,3]*z + T[1,4],
            T[2,1]*xr + T[2,2]*yr + T[2,3]*z + T[2,4],
            T[3,1]*xr + T[3,2]*yr + T[3,3]*z + T[3,4])
end

"""
    project_to(x, camera_matrix) -> xProj

Apply the pinhole camera projection to pre-transformed 3D points.

# Arguments
- `x::AbstractMatrix{Float64}`: 3×N matrix of points already in the camera frame.
- `camera_matrix::AbstractMatrix{Float64}`: 3×3 camera intrinsic matrix.

# Returns
- `xProj::Matrix{Float64}`: 3×N homogeneous pixel coordinates.
"""
function project_to(x::AbstractMatrix{Float64}, camera_matrix::AbstractMatrix{Float64})

    nx = size(x,2)
    xNorm = zeros(3,nx)
    xProj = zeros(3,nx)

    iter = 1:nx
    for i in iter
        xNorm[1,i] = x[1,i]/x[3,i]
        xNorm[2,i] = x[2,i]/x[3,i]
        xNorm[3,i] = x[3,i]/x[3,i]

        xProj[:,i] = camera_matrix*xNorm[:,i]
    end

    return xProj
end

"""
    ∇π(x, camera_matrix) -> dπdx

Jacobian of the pinhole projection at a single 3D point.

# Arguments
- `x::Array{Float64}`: length-3 vector `[X, Y, Z]` in the camera frame.
- `camera_matrix::AbstractMatrix{Float64}`: 3×3 camera intrinsic matrix.

# Returns
- `dπdx::Matrix{Float64}`: 3×3 Jacobian matrix `∂π/∂x`.
"""
function ∇π(x::Array{Float64},camera_matrix::AbstractMatrix{Float64})

    dπdx = camera_matrix*[1/x[3] 0 -x[1]/x[3]^2; 0 1/x[3] -x[2]/x[3]^2; 0 0 0]

    return dπdx
end


"""
    fit_curve(; border, borderx, bordery)

Fit a curve to the border nodes of the 2D mesh

# Arguments:
- `border::Matrix{Float64}{2,nbNodes}`: 2D coordinates of the border nodes
- `borderx::Vector{Float64}`: x coordinates of the border nodes
- `bordery::Vector{Float64}`: y coordinates of the border nodes

# Returns:
- `pi::Vector{Float64}`: x coordinates of the fitted curve
- `qi::Vector{Float64}`: y coordinates of the fitted curve
"""
function fit_curve(;border=nothing, borderx=nothing, bordery=nothing, samples=nothing)
    if isnothing(border)
        x = borderx
        y = bordery

        p = CubicSpline(x,y)

        pi = [p(i) for i in samples]
        
        return pi

    elseif isnothing(borderx) && isnothing(bordery)
        x = push!(border[1,:], border[1,1])
        y = push!(border[2,:], border[2,1])

        len = length(x)
        seq = 1:(len)

        p = CubicSpline(x,seq)
        q = CubicSpline(y,seq)
        pi = [p(i) for i in 1:0.1:len]
        qi = [q(i) for i in 1:0.1:len]

        return pi, qi
    else
        throw(AssertionError("No border provided"))
        return nothing
    end
end


"""
    get_height(μ_tp, H_0) -> h

Compute cumulative heights of mesh layers from per-step displacements.

# Arguments
- `μ_tp::Vector{Float64}`: vector of incremental top-plate displacements.
- `H_0::Float64`: initial height of the specimen.

# Returns
- `h::Vector{Float64}`: length `length(μ_tp)+1` vector of cumulative heights,
  where `h[1] == H_0`.
"""
function get_height(μ_tp::Vector{Float64}, H_0::Float64)
    # Get the height of the mesh
    h = H_0*ones(Float64, (length(μ_tp)+1))
    for i in eachindex(μ_tp)
        h[i+1] = h[i] + μ_tp[i]
    end
    return h
end

"""
    _set_cam_frame(obj_pose::AbstractMatrix, height) -> Matrix{Float64}

Object-to-camera transform for a pose that is already a 4×4 rigid transform, as
measured by the marker tracking in the physical experiments: it is used as-is and
`height` is ignored.

This is the distinction between the two data sources. A synthetic pose is only a
camera *position* (a 3-vector), so the orientation has to be synthesised — the
vector method (plotting.jl) aims the optical axis at the specimen's mid-height. A measured
pose already carries the true orientation, including the small camera tilt, which
that synthesis cannot represent and would otherwise discard.
"""
_set_cam_frame(obj_pose::AbstractMatrix, height) = Matrix{Float64}(obj_pose)

"""
    project_to_camera_frame(x, cam_pose, height) -> Matrix{Float64}

Rotate 3D points into the camera frame (without the translation component),
i.e. apply the rotation block of `_set_cam_frame(cam_pose, height)` to `x`.

# Arguments
- `x`: `(3, N)` or `(N, 3)` matrix of 3D point coordinates.
- `cam_pose`: camera pose used to build the camera frame.
- `height`: current specimen height, passed through to `_set_cam_frame`.

# Returns
- `projected_pts::Matrix{Float64}`: `(3, N)` matrix of points rotated into the camera frame.
"""
function project_to_camera_frame(x, cam_pose, height)

    T_o_c = _set_cam_frame(cam_pose, height)

    rot_mat = T_o_c[1:3, 1:3]
    _x = size(x, 1) == 3 ? x : x' # Ensure x is 3×N
    projected_pts = rot_mat * _x

    return projected_pts
end


function _rotate_round_z(node_list, d_angle::Float64=0.0)

    angle = d_angle/180 * π # convert to radians

    # Create rotation matrix
    R = [cos(angle) -sin(angle) 0;
         sin(angle)  cos(angle) 0;
         0           0          1]
    
    # Apply rotation to each node in the mesh
    rotated_nodes = R * node_list
    
    # Return a new mesh with rotated nodes
    return rotated_nodes
end