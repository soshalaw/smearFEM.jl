using LinearAlgebra
using SparseArrays
using ProgressMeter
using Parameters

# SPARSE_LU_LOCK (UMFPACK is not thread-safe) is defined in sparse_lu.jl.

"""
    StokesBasisCache(mdl::Stokes)

The basis functions of the three Stokes meshes at the same Gauss points (the quadrature depends
on the element shape only, so the meshes must share it), grouped as the Stokes assembly reads them:
`bf_volume = (N_u, ΔN_u, N_p, ΔN_p, N_x, ΔN_x, w)` and `bf_surface` the same on the surface element.
"""
struct StokesBasisCache
    bf_volume::NTuple{7,Any}
    bf_surface::NTuple{7,Any}
end

function StokesBasisCache(mdl::Stokes)
    meshes = (mdl.mesh_u, mdl.mesh_p, mdl.mesh_x)
    allequal(m.volume_element_shape for m in meshes) ||
        throw(ArgumentError("the velocity, pressure and geometry meshes must have one element shape"))
    u, p, x = BasisFunctionCache.(meshes)
    return StokesBasisCache((u.N, u.ΔN, p.N, p.ΔN, x.N, x.ΔN, u.w),
                            (u.N_s, u.ΔN_s, p.N_s, p.ΔN_s, x.N_s, x.ΔN_s, u.w_s))
end

"""
    mesh_volume(mdl::Stokes, cache::StokesBasisCache) -> Float64

Volume of the geometry mesh at its current nodes: Σ w |det J| over the volume quadrature, the `vol`
that `assemble_system_A` accumulates (so curved P2 elements count as curved).
"""
mesh_volume(mdl::Stokes, cache::StokesBasisCache)::Float64 =
    mesh_volume(mdl.mesh_x.NodeList, mdl.mesh_x.IEN, cache.bf_volume[6], cache.bf_volume[7])

"""
    mesh_volume(X, IEN, ΔN_x_gp, wpoints) -> Float64

The same sum for nodes `X` (ndim × nNodes) and connectivity `IEN`, with the geometry basis
gradients and weights of a volume quadrature (e.g. a saved VTU mesh).
"""
function mesh_volume(X::AbstractMatrix, IEN::AbstractMatrix, ΔN_x_gp, wpoints)::Float64
    coords = zeros(Float64, size(X, 1), size(IEN, 1))
    Jac = zeros(Float64, size(X, 1), size(X, 1))
    vol = 0.0
    for e in axes(IEN, 2)
        for (a, n) in enumerate(view(IEN, :, e)), i in axes(X, 1)
            coords[i, a] = X[i, n]
        end
        for gp in eachindex(wpoints)
            mul!(Jac, coords, ΔN_x_gp[gp])
            vol += wpoints[gp] * abs(det(Jac))
        end
    end
    return vol
end

"""
    mesh_quality(mdl::Stokes, cache::StokesBasisCache) -> (; mean_ratio, scaled_jacobian)

Shape quality of each geometry-mesh element at its current nodes, from the Jacobian J at the volume
quadrature points; an element's worst point counts. Both are 1 for an ideal element and ≤ 0 for an inverted one:
- `mean_ratio`: 3 det(J)^(2/3) / ‖J‖²_F (Knupp 2001). J maps from the master element, the regular
  tetrahedron or the cube, so the ratio is 1 for that shape and drops towards 0 as the element flattens.
- `scaled_jacobian`: min det J / max det J: below 1 only for curved (P2/Q2) elements, as they distort.
Inverted means against the mesh's dominant orientation (Gmsh meshes may come with det J < 0 throughout).
Sampled at the quadrature points only: a fold between them goes unseen (Johnen et al. 2013 bound it exactly).
"""
mesh_quality(mdl::Stokes, cache::StokesBasisCache) =
    mesh_quality(mdl.mesh_x.NodeList, mdl.mesh_x.IEN, cache.bf_volume[6])

"""
    mesh_quality(X, IEN, ΔN_x_gp) -> (; mean_ratio, scaled_jacobian)

The same for nodes `X` (ndim × nNodes) and connectivity `IEN`, with the geometry basis gradients of a
volume quadrature (e.g. a saved VTU mesh).
"""
function mesh_quality(X::AbstractMatrix, IEN::AbstractMatrix, ΔN_x_gp)
    ndim = size(X, 1)
    coords = zeros(Float64, ndim, size(IEN, 1))
    Jac = zeros(Float64, ndim, ndim)
    ne = size(IEN, 2)
    q_min, q_max = fill(Inf, ne), fill(-Inf, ne)   # signed mean ratio, both ends: the orientation is known last
    d_min, d_max = fill(Inf, ne), fill(-Inf, ne)
    signed_volume = 0.0
    for e in axes(IEN, 2)
        for (a, n) in enumerate(view(IEN, :, e)), i in 1:ndim
            coords[i, a] = X[i, n]
        end
        for gp in eachindex(ΔN_x_gp)
            mul!(Jac, coords, ΔN_x_gp[gp])
            d = det(Jac)
            q = sign(d) * ndim * abs(d)^(2 / ndim) / sum(abs2, Jac)
            q_min[e], q_max[e] = min(q_min[e], q), max(q_max[e], q)
            d_min[e], d_max[e] = min(d_min[e], d), max(d_max[e], d)
            signed_volume += d
        end
    end
    if signed_volume >= 0
        return (; mean_ratio=q_min, scaled_jacobian=d_min ./ d_max)
    end
    return (; mean_ratio=-q_max, scaled_jacobian=d_max ./ d_min)
end

"""
    assemble_system_A(mdl::Stokes, cache::StokesBasisCache)

Assembles the finite element system matrix for the velocity field using pre-computed basis functions.

# Arguments:
- `mdl::Stokes` : Material model
- `cache::StokesBasisCache` : Pre-computed basis functions cache

# Returns:
- `K::SparseMatrixCSC{Float64,Int64}` : Sparse stiffness matrix
"""
function assemble_system_A(mdl::Stokes, cache::StokesBasisCache)::SparseMatrixCSC{Float64,Int64}
    # unpack the model parameters to local variables
    # this is done to avoid the need to pass the model object around
    @unpack ne, ndim, nDof_u = mdl
    @unpack NodeList, IEN, ID, volume_element_shape, basis_order = mdl.mesh_u

    IEN_u_cached::Matrix{Int} = IEN
    ID_cached::Matrix{Int} = ID
    ne_cached::Int = ne
    ndim_cached::Int = ndim
    nDof_u_cached::Int = nDof_u
    element_shape_u_cached, basis_order_u_cached = volume_element_shape, basis_order

    @unpack NodeList, IEN, volume_element_shape, basis_order = mdl.mesh_x

    NodeList_x_cached::Matrix{Float64} = NodeList
    IEN_x_cached::Matrix{Int} = IEN
    element_shape_x_cached, basis_order_x_cached = volume_element_shape, basis_order

    C::Matrix{Float64} = get_c_mat(1.0,0.0,type="standard")
    IEN_u_rows::Int = size(IEN_u_cached,1)
  
    # (I,J,V) vectors for COO sparse matrix
    if nDof_u_cached == 1
        E = zeros(  Int64, ne_cached*IEN_u_rows^2)
        J = zeros(  Int64, ne_cached*IEN_u_rows^2)
        V = zeros(Float64, ne_cached*IEN_u_rows^2)
    else
        ID_rows::Int = size(ID_cached,1)
        E = zeros(  Int64, ne_cached*((ID_rows*IEN_u_rows)^2))
        J = zeros(  Int64, ne_cached*((ID_rows*IEN_u_rows)^2))
        V = zeros(Float64, ne_cached*((ID_rows*IEN_u_rows)^2))  
    end

    # Unpack pre-computed basis functions from cache
    N_u_gp, ΔN_u_gp, N_p_gp, ΔN_p_gp, N_x_gp, ΔN_x_gp, wpoints = cache.bf_volume
    
    # initialize the Jacobian matrix
    Jac = zeros(Float64, ndim_cached, ndim_cached)  # Jacobian matrix
    vol::Float64 = 0.0
    e_iter = 1:ne_cached # iterator for elements loop 
    gpiter = 1:length(wpoints) # iterator for integration loop
    
    # integration loop - use pre-computed basis functions
    for gp::Int in gpiter
        N_u = N_u_gp[gp]
        ΔN_u = ΔN_u_gp[gp]
        N_x, ΔN_x = N_x_gp[gp], ΔN_x_gp[gp]

        dNdX_u = zeros(Float64, size(N_u, 1), ndim_cached) # Gradient of basis functions
        if nDof_u_cached == 2
            B = zeros(Float64, ndim_cached*length(N_u), 3)
        elseif nDof_u_cached == 3
            B = zeros(Float64, ndim_cached*length(N_u), 6)
        end

        szB::Int = size(B, 1)  # Number of basis functions
        Ke = zeros(Float64, szB, szB)  # Element stiffness matrix
        Ke_row::Int, Ke_col::Int = szB, szB
        Ke_len::Int = length(Ke) 

        # element loop
        for e::Int in e_iter
            coords::Matrix{Float64} = NodeList_x_cached[:, IEN_x_cached[:, e]]

            mul!(Jac, coords, ΔN_x)  # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta]
            w::Float64 = wpoints[gp] * abs(det(Jac))
            vol = vol + w
            dNdX_u .= ΔN_u / Jac 

            if nDof_u_cached == 1
                szN::Int = size(N_u, 1)  # Number of basis functions
                # Loop between basis functions of the element
                @inbounds @fastmath for i::Int in 1:szN
                    for j::Int in 1:szN
                        inz::Int = (szN)^2 * (e - 1) + szN * (i - 1) + j  # Index for the COO sparse matrix
                        E[inz] = IEN_u_cached[i, e]  # Row index
                        J[inz] = IEN_u_cached[j, e]  # Column index
                        V[inz] += w * dot(dNdX_u[i, :], dNdX_u[j, :])  # Inner product of the gradient of the basis functions
                    end
                end
            else
                if nDof_u_cached == 2
                    B .= 0.0
                    B[1:nDof_u_cached:end, 1] = dNdX_u[:, 1]
                    B[2:nDof_u_cached:end, 2] = dNdX_u[:, 2]
                    B[1:nDof_u_cached:end, 3] = dNdX_u[:, 2]
                    B[2:nDof_u_cached:end, 3] = dNdX_u[:, 1]
                elseif nDof_u_cached == 3
                    B .= 0.0
                    B[1:nDof_u_cached:end, 1] = dNdX_u[:, 1]
                    B[2:nDof_u_cached:end, 2] = dNdX_u[:, 2]
                    B[3:nDof_u_cached:end, 3] = dNdX_u[:, 3]
                    B[2:nDof_u_cached:end, 4] = dNdX_u[:, 3]
                    B[3:nDof_u_cached:end, 4] = dNdX_u[:, 2]
                    B[1:nDof_u_cached:end, 5] = dNdX_u[:, 3]
                    B[3:nDof_u_cached:end, 5] = dNdX_u[:, 1]
                    B[1:nDof_u_cached:end, 6] = dNdX_u[:, 2]
                    B[2:nDof_u_cached:end, 6] = dNdX_u[:, 1]
                end
                mul!(Ke, 2*w*B, C*B')  # Element stiffness matrix

                # Loop between basis functions of the element
                iNodes = 1:div(Ke_row, nDof_u_cached)
                jNodes = 1:div(Ke_col, nDof_u_cached)
                iDofs = 1:ID_rows
                jDofs = 1:ID_rows
                
                @inbounds @fastmath for iNode::Int in iNodes
                    for jNode::Int in jNodes
                        for iDof::Int in iDofs
                            for jDof::Int in jDofs
                                i::Int = (iNode - 1) * nDof_u_cached + iDof
                                j::Int = (jNode - 1) * nDof_u_cached + jDof
                                inz::Int = Ke_len * (e - 1) + (iNode - 1) * nDof_u_cached * Ke_col + (jNode - 1) * nDof_u_cached^2 + (iDof - 1) * nDof_u_cached + jDof  # Index for the COO sparse matrix
                                E[inz] = ID_cached[iDof, IEN_u_cached[iNode, e]]  # Row index
                                J[inz] = ID_cached[jDof, IEN_u_cached[jNode, e]]  # Column index
                                V[inz] += Ke[i, j]
                            end
                        end
                    end
                end
            end
        end
    end
    K = sparse(E,J,V)
    return K
end

"""
    assemble_system_B(mdl::Stokes, cache::StokesBasisCache)

Assembles the pressure-velocity coupling matrix (B matrix) for the Stokes system using pre-computed basis functions.

# Arguments:
- `mdl::Stokes` : Material model
- `cache::StokesBasisCache` : Pre-computed basis functions cache

# Returns:
- `K::SparseMatrixCSC{Float64,Int64}` : Sparse coupling matrix relating velocity and pressure degrees of freedom
"""
function assemble_system_B(mdl::Stokes, cache::StokesBasisCache)::SparseMatrixCSC{Float64,Int64}
    # unpack the model parameters to local variables
    # this is done to avoid the need to pass the model object around
    @unpack ne, ndim, nDof_u = mdl
    @unpack IEN, volume_element_shape, basis_order = mdl.mesh_p

    IEN_p_cached::Matrix{Int} = IEN
    element_shape_p_cached, basis_order_p_cached = volume_element_shape, basis_order

    @unpack NodeList, IEN, ID, volume_element_shape, basis_order = mdl.mesh_u

    IEN_u_cached::Matrix{Int} = IEN
    nodeList_cached::Matrix{Float64} = NodeList
    ID_cached::Matrix{Int} = ID
    ne_cached::Int = ne
    ndim_cached::Int = ndim
    nDof_u_cached::Int = nDof_u
    element_shape_u_cached, basis_order_u_cached = volume_element_shape, basis_order

    @unpack NodeList, IEN, volume_element_shape, basis_order = mdl.mesh_x

    NodeList_x_cached::Matrix{Float64} = NodeList
    IEN_x_cached::Matrix{Int} = IEN
    element_shape_x_cached, basis_order_x_cached = volume_element_shape, basis_order

    # (I,J,V) vectors for COO sparse matrix
    IEN_u_rows::Int = size(IEN_u_cached,1)
    IEN_p_rows::Int = size(IEN_p_cached,1)
    ID_u_rows::Int = size(ID_cached,1)

    if nDof_u_cached == 1
        E = zeros(  Int64, ne_cached*IEN_u_rows*IEN_p_rows)
        J = zeros(  Int64, ne_cached*IEN_u_rows*IEN_p_rows)
        V = zeros(Float64, ne_cached*IEN_u_rows*IEN_p_rows)
    else
        E = zeros(  Int64, ne_cached*(ID_u_rows*IEN_u_rows)*IEN_p_rows)
        J = zeros(  Int64, ne_cached*(ID_u_rows*IEN_u_rows)*IEN_p_rows)
        V = zeros(Float64, ne_cached*(ID_u_rows*IEN_u_rows)*IEN_p_rows)  
    end

    # Unpack pre-computed basis functions
    N_u_gp, ΔN_u_gp, N_p_gp, ΔN_p_gp, N_x_gp, ΔN_x_gp, wpoints = cache.bf_volume
    
    # initialize the Jacobian matrix
    Jac = zeros(Float64, ndim_cached, ndim_cached)  # Jacobian matrix

    e_iter = 1:ne_cached    # iterator for elements loop
    gpiter = 1:length(wpoints)  # iterator for integration loop
    
    vol = 0.0
    # integration loop - use pre-computed basis functions
    for gp::Int in gpiter
        N_u = N_u_gp[gp]
        ΔN_u = ΔN_u_gp[gp]
        N_p = N_p_gp[gp]
        ΔN_p = ΔN_p_gp[gp]
        N_x, ΔN_x = N_x_gp[gp], ΔN_x_gp[gp]
        
        dNdX_u = zeros(Float64, size(ΔN_u, 1), ndim_cached) # Gradient of basis functions
        Be = zeros(Float64, 1, 3*size(dNdX_u, 1)) # Gradient of basis functions
        colB::Int = size(Be, 2)  # Number of basis functions
        rowNp::Int = size(N_p, 1)  # Number of basis functions
        Ke = zeros(Float64, rowNp, colB)  # Element stiffness matrix
        Ke_row::Int, Ke_col::Int = rowNp, colB

        # element loop
        for e::Int in e_iter

            coords::Matrix{Float64} = NodeList_x_cached[:, IEN_x_cached[:, e]]

            mul!(Jac, coords, ΔN_x)  # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta]
            w::Float64 = wpoints[gp] * abs(det(Jac))
            vol = vol + w
            dNdX_u .= ΔN_u / Jac  # Compute ΔN_u * inv(Jac) via right division

            if nDof_u_cached == 1
                szN = size(N_u,1) # number of basis functions
                # loop between basis functions of the element
                @inbounds @fastmath for i::Int in 1:szN
                    for j::Int in 1:szN
                        inz::Int = (szN)^2*(e-1) + szN*(i-1) + j # index for the COO sparse matrix
                        E[inz] = IEN_u_cached[i,e] # row index 
                        J[inz] = IEN_u_cached[j,e] # column index
                        V[inz] += w*dot(dNdX_u[i,:],dNdX_u[j,:])# inner product of the gradient of the basis functions
                    end
                end
            else  
                Be .= 0.0
                Be[1:nDof_u_cached:end] = dNdX_u[:,1]
                Be[2:nDof_u_cached:end] = dNdX_u[:,2]
                Be[3:nDof_u_cached:end] = dNdX_u[:,3]
                # Ke = -w*N_p*Be # element stiffness matrix
                mul!(Ke, -w*N_p, Be) # element stiffness matrix

                # loop between basis functions of the element
                iNodes = 1:div(Ke_col,nDof_u_cached)  # column node index
                iDofs = 1:ID_u_rows # column dof index
                jNodes = 1:Ke_row # row index

                @inbounds @fastmath for iNode::Int in iNodes 
                    for jNode::Int in jNodes 
                        for iDof::Int in iDofs
                            i::Int = (iNode-1)*nDof_u_cached + iDof
                            j::Int = jNode
                            inz::Int = length(Ke)*(e-1) + (jNode-1)*Ke_col + (iNode-1)*nDof_u_cached + iDof # index for the COO sparse matrix
                            E[inz] = ID_cached[iDof,IEN_u_cached[iNode,e]] # row index 
                            J[inz] = IEN_p_cached[jNode,e] # column index
                            V[inz] += Ke[j,i] 
                        end
                    end
                end
            end
        end
    end
    K = sparse(E,J,V)
    return K
end

"""
    apply_boundary_conditions(mdl::Stokes, cache::StokesBasisCache)

Apply the Neumann slip boundary conditions to the global stiffness matrix.

# Arguments:
- `mdl::Stokes` : Material model
- `cache::StokesBasisCache` : Pre-computed basis functions cache

# Returns:
- `K::SparseMatrixCSC{Float64,Int64}` : Sparse stiffness matrix with boundary conditions applied
"""
function apply_boundary_conditions(mdl::Stokes, cache::StokesBasisCache)::SparseMatrixCSC{Float64,Int64}
    @unpack ne, ndim, nDof_u = mdl
    @unpack NodeList, IEN_top, IEN_bottom, ID, volume_element_shape, basis_order = mdl.mesh_u

    NodeList_u_cached::Matrix{Float64} = NodeList
    IEN_u_top_cached::Matrix{Int} = IEN_top
    IEN_u_btm_cached::Matrix{Int} = IEN_bottom
    ID_cached::Matrix{Int} = ID
    ne_cached::Int = ne
    ndim_cached::Int = ndim
    nDof_u_cached::Int = nDof_u
    element_shape_u_cached, basis_order_u_cached = volume_element_shape, basis_order

    @unpack NodeList, IEN_top, IEN_bottom, ID, volume_element_shape, basis_order = mdl.mesh_x

    NodeList_x_cached::Matrix{Float64} = NodeList
    IEN_x_top_cached::Matrix{Int} = IEN_top
    IEN_x_btm_cached::Matrix{Int} = IEN_bottom
    element_shape_x_cached, basis_order_x_cached = volume_element_shape, basis_order

    ID_u_rows::Int = size(ID_cached,1)
    IEN_btm_rows::Int = size(IEN_u_btm_cached,1)

    ne_surface = size(IEN_u_top_cached, 2) # number of elements on the surface
    E = zeros(  Int64, ne_surface*(ID_u_rows*IEN_btm_rows)^2*2) # *2 because we have two surfaces
    J = zeros(  Int64, ne_surface*(ID_u_rows*IEN_btm_rows)^2*2) # *2 because we have two surfaces
    V = zeros(Float64, ne_surface*(ID_u_rows*IEN_btm_rows)^2*2) # *2 because we have two surfaces
    sz = size(NodeList_x_cached,2)*ID_u_rows # size of the global stiffness matrix = number of nodes x number of dofs

    # Unpack pre-computed surface basis functions
    N_u_surf_gp, ΔN_u_surf_gp, N_p_surf_gp, ΔN_p_surf_gp, N_x_surf_gp, ΔN_x_surf_gp, wpoints = cache.bf_surface
    
    e_iter = 1:size(IEN_u_top_cached, 2)   # iterator for elements loop
    gpiter = 1:length(wpoints) # iterator for integration loop

    A_btm = 0
    A_top = 0
    # integration loop
    for gp::Int in gpiter
        # Use pre-computed basis functions
        N_u_top = N_u_surf_gp[gp]
        ΔN_u_top = ΔN_u_surf_gp[gp]
        N_u_btm = N_u_top
        ΔN_u_btm = ΔN_u_top
        N_x_top = N_u_top
        ΔN_x_top = ΔN_u_top
        N_x_btm = N_u_btm
        ΔN_x_btm = ΔN_u_btm
            
        M_top = zeros(Float64, 3, ndim_cached*length(N_u_top))
        M_btm = zeros(Float64, 3, ndim_cached*length(N_u_top))
        rowM::Int = size(M_top,2)
        be_row::Int, be_col::Int = rowM, rowM
        be_top = zeros(Float64, be_col, be_row)
        be_btm = zeros(Float64, be_col, be_row)
        len_be::Int = length(be_top)

        for e::Int in e_iter
            coords_top::Matrix{Float64} = NodeList_x_cached[:,IEN_x_top_cached[:,e]]
            coords_btm::Matrix{Float64} = NodeList_x_cached[:,IEN_x_btm_cached[:,e]]

            dxdξ_top = coords_top*ΔN_x_top         # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta; dz/dxi dz/deta]
            dxdξ_btm = coords_btm*ΔN_x_btm         # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta; dz/dxi dz/deta]

            w_top::Float64 = wpoints[gp]*norm(cross(dxdξ_top[:,1],dxdξ_top[:,2]))     # weight of the quadrature point top surface
            w_btm::Float64 = wpoints[gp]*norm(cross(dxdξ_btm[:,1],dxdξ_btm[:,2]))     # weight of the quadrature point bottom surface
            
            A_top += w_top
            A_btm += w_btm

            M_top .= 0.0
            M_top[1,1:nDof_u_cached:end] = N_u_top 
            M_top[2,2:nDof_u_cached:end] = N_u_top
            M_top[3,3:nDof_u_cached:end] = zeros(Float64, size(N_u_top)) # slip boundary condition only affects the tangential components of the velocity   

            M_btm .= 0.0
            M_btm[1,1:nDof_u_cached:end] = N_u_btm
            M_btm[2,2:nDof_u_cached:end] = N_u_btm
            M_btm[3,3:nDof_u_cached:end] = zeros(Float64, size(N_u_btm)) # slip boundary condition only affects the tangential components of the velocity 

            mul!(be_btm,M_btm',M_btm)
            mul!(be_top,M_top',M_top)

            # loop between basis functions of the element
            iNodes = 1:be_row÷nDof_u_cached
            jNodes = 1:be_col÷nDof_u_cached
            iDofs = 1:ID_u_rows
            jDofs = 1:ID_u_rows

            @inbounds @fastmath for iNode::Int in iNodes
                for jNode::Int in jNodes
                    for iDof::Int in iDofs
                        for jDof::Int in jDofs
                            i::Int = (iNode-1)*nDof_u_cached + iDof
                            j::Int = (jNode-1)*nDof_u_cached + jDof
                            
                            inz_btm::Int = len_be*(e-1) + (iNode-1)*nDof_u_cached*be_col + (jNode-1)*nDof_u_cached^2 + (iDof-1)*nDof_u_cached + jDof # index for the COO sparse matrix
                            inz_top::Int = len_be*ne_surface + len_be*((e-1)) + (iNode-1)*nDof_u_cached*be_col + (jNode-1)*nDof_u_cached^2 + (iDof-1)*nDof_u_cached + jDof # index for the COO sparse matrix
                            
                            E[inz_top] = ID_cached[iDof,IEN_u_top_cached[iNode,e]]    # row index 
                            J[inz_top] = ID_cached[jDof,IEN_u_top_cached[jNode,e]]   # column index
                            V[inz_top] += w_top*be_top[i,j] 

                            E[inz_btm] = ID_cached[iDof,IEN_u_btm_cached[iNode,e]]    # row index 
                            J[inz_btm] = ID_cached[jDof,IEN_u_btm_cached[jNode,e]]   # column index
                            V[inz_btm] += w_btm*be_btm[i,j] 

                        end
                    end
                end
            end
        end
    end
    K = sparse(E,J,V,sz,sz)
    return  K
end

"""
    apply_boundary_conditions_dense(mdl::Stokes, cache::StokesBasisCache)

Applies the Neumann slip boundary conditions to the global stiffness matrix (dense format).

# Arguments:
- `mdl::Stokes` : Material model
- `cache::StokesBasisCache` : Pre-computed basis functions cache

# Returns:
- `K::Matrix{Float64}` : Dense stiffness matrix with boundary conditions applied
"""
function apply_boundary_conditions_dense(mdl::Stokes, cache::StokesBasisCache)::Matrix{Float64}
    @unpack ne, ndim, nDof_u = mdl
    @unpack NodeList, IEN_top, IEN_bottom, ID, volume_element_shape, basis_order = mdl.mesh_u

    NodeList_u_cached::Matrix{Float64} = NodeList
    IEN_u_top_cached::Matrix{Int} = IEN_top
    IEN_u_btm_cached::Matrix{Int} = IEN_bottom
    ID_cached::Matrix{Int} = ID
    ne_cached::Int = ne
    ndim_cached::Int = ndim
    nDof_u_cached::Int = nDof_u
    element_shape_u_cached, basis_order_u_cached = volume_element_shape, basis_order

    @unpack NodeList, IEN_top, IEN_bottom, ID, volume_element_shape, basis_order = mdl.mesh_x

    NodeList_x_cached::Matrix{Float64} = NodeList
    IEN_x_top_cached::Matrix{Int} = IEN_top
    IEN_x_btm_cached::Matrix{Int} = IEN_bottom
    element_shape_x_cached, basis_order_x_cached = volume_element_shape, basis_order

    ID_u_rows::Int = size(ID_cached,1)
    IEN_btm_rows::Int = size(IEN_u_btm_cached,1)
    ne_surface = size(IEN_u_top_cached, 2) # number of elements on the surface
    nNodes_cached = size(NodeList_x_cached, 2)

    sz = nDof_u_cached*nNodes_cached
    K = zeros(Float64, sz,sz)

    # Unpack pre-computed surface basis functions
    N_u_surf_gp, ΔN_u_surf_gp, N_p_surf_gp, ΔN_p_surf_gp, N_x_surf_gp, ΔN_x_surf_gp, wpoints = cache.bf_surface
    
    e_iter = 1:size(IEN_u_top_cached, 2)   # iterator for elements loop
    gpiter = 1:length(wpoints) # iterator for integration loop
    A_btm = 0
    A_top = 0
    # integration loop
    for gp::Int in gpiter
        # Use pre-computed basis functions
        N_u_top = N_u_surf_gp[gp]
        ΔN_u_top = ΔN_u_surf_gp[gp]
        N_u_btm = N_u_top
        ΔN_u_btm = ΔN_u_top
        N_x_top = N_u_top
        ΔN_x_top = ΔN_u_top
        N_x_btm = N_u_btm
        ΔN_x_btm = ΔN_u_btm
        # element loop
        for e::Int in e_iter
            coords_top::Matrix{Float64} = NodeList_x_cached[:,IEN_x_top_cached[:,e]]
            coords_btm::Matrix{Float64} = NodeList_x_cached[:,IEN_x_btm_cached[:,e]]

            M_top = zeros(Float64, 3, ndim_cached*length(N_u_top))
            M_btm = zeros(Float64, 3, ndim_cached*length(N_u_top))
            rowM::Int = size(M_top,2)
            be_row::Int, be_col::Int = rowM, rowM
            be_top = zeros(Float64, be_col, be_row)
            be_btm = zeros(Float64, be_col, be_row)
            len_be::Int = length(be_top)

            dxdξ_top = coords_top*ΔN_x_top         # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta; dz/dxi dz/deta]
            dxdξ_btm = coords_btm*ΔN_x_btm         # Jacobian matrix [dx/dxi dx/deta; dy/dxi dy/deta; dz/dxi dz/deta]

            w_top::Float64 = wpoints[gp]*norm(cross(dxdξ_top[:,1],dxdξ_top[:,2]))     # weight of the quadrature point top surface
            w_btm::Float64 = wpoints[gp]*norm(cross(dxdξ_btm[:,1],dxdξ_btm[:,2]))     # weight of the quadrature point bottom surface
            
            A_top += w_top
            A_btm += w_btm

            M_top .= 0.0
            M_top[1,1:nDof_u_cached:end] = N_u_top
            M_top[2,2:nDof_u_cached:end] = N_u_top
            M_top[3,3:nDof_u_cached:end] = N_u_top

            M_btm .= 0.0
            M_btm[1,1:nDof_u_cached:end] = N_u_btm
            M_btm[2,2:nDof_u_cached:end] = N_u_btm
            M_btm[3,3:nDof_u_cached:end] = N_u_btm

            # be = M'*M
            mul!(be_btm,M_btm',M_btm)
            mul!(be_top,M_top',M_top)

            # loop between basis functions of the element
            iNodes = 1:be_row÷nDof_u_cached
            jNodes = 1:be_col÷nDof_u_cached
            iDofs = 1:ID_u_rows
            jDofs = 1:ID_u_rows
            for iNode in iNodes
                for jNode in jNodes
                    for iDof in iDofs
                        for jDof in jDofs
                            i = (iNode-1)*nDof_u_cached + iDof
                            j = (jNode-1)*nDof_u_cached + jDof
                            
                            K[ID_cached[iDof,IEN_u_top_cached[iNode,e]] ,ID_cached[jDof,IEN_u_top_cached[jNode,e]]] += w_top*be_top[i,j] 
                            K[ID_cached[iDof,IEN_u_btm_cached[iNode,e]] ,ID_cached[jDof,IEN_u_btm_cached[jNode,e]]] += w_btm*be_btm[i,j] 
                        end
                    end
                end
            end
        end
    end
    return  K
end

"""
    set_boundary_cond(mdl::Stokes; DENSE::Bool=false)

Set the Dirichlet boundary conditions for the problem.

# Arguments:
- `mdl::Stokes` : Material model
- `DENSE::Bool` : Flag to use dense matrices or sparse matrices

# Returns:
- `q_upper::Vector{Float64}` : Dirichlet boundary conditions upper surface
- `q_side::Vector{Float64}` : Dirichlet boundary conditions side surface
- `q_lower::Vector{Float64}` : Dirichlet boundary conditions lower surface
- `C_uc::SparseMatrixCSC{Float64,Int64}` : Constraint matrix
"""
function set_boundary_cond(mdl::Stokes; DENSE::Bool=false)

    @unpack ndim, nDof_u = mdl
    @unpack NodeList, nNodes, ID = mdl.mesh_u

    nodeList_cached::Matrix{Float64} = NodeList
    ID_cached::Matrix{Int} = ID
    ndim_cached::Int = ndim
    nDof_u_cached::Int = nDof_u
    nNodes_cached::Int = nNodes    
    rCol = Array{Int}(undef,0)

    if DENSE                # initialize the vector of the Neumann boundary conditions (for ndof = 1) / Dirichlet boundary conditions lower surface (for ndof > 1)
        C = Matrix{Float64}(I,nDof_u_cached*nNodes_cached,nDof_u_cached*nNodes_cached)
        
        q_upper = zeros(Float64, nDof_u_cached*nNodes_cached,1)                  # initialize the vector of the Dirichlet boundary conditions (for ndof = 1) / Dirichlet boundary conditions upper surface (for ndof > 1)
        q_lower = zeros(Float64, nDof_u_cached*nNodes_cached,1)                  # initialize the vector of the Neumann boundary conditions (for ndof = 1) / Dirichlet boundary conditions lower surface (for ndof > 1)
        q_side = zeros(Float64, nDof_u_cached*nNodes_cached,1) 
    else                 # initialize the vector of the Neumann boundary conditions (for ndof = 1) / Dirichlet boundary conditions lower surface (for ndof > 1)
        C = sparse(I,nDof_u_cached*nNodes_cached,nDof_u_cached*nNodes_cached)
        
        q_upper = spzeros(nDof_u_cached*nNodes_cached,1)                  # initialize the vector of the Dirichlet boundary conditions (for ndof = 1) / Dirichlet boundary conditions upper surface (for ndof > 1)
        q_lower = spzeros(nDof_u_cached*nNodes_cached,1)                  # initialize the vector of the Neumann boundary conditions (for ndof = 1) / Dirichlet boundary conditions lower surface (for ndof > 1)
        q_side = spzeros(nDof_u_cached*nNodes_cached,1) 
    end

    if nDof_u_cached == 1
        if ndim_cached == 3
            Dbound1 = 0
            Dbound2 = 1
            iter = 1:size(nodeList_cached,2)
            for n::Int in iter
                coord = nodeList_cached[:,n] # get the coordinates of the node
                if coord[3] == Dbound1 # bottom boundary
                    q_upper[n] = 0
                    push!(rCol, n)
                elseif coord[3] == Dbound2 # top boundary
                    q_upper[n] = -1
                    push!(rCol, n)
                end
            end
        elseif ndim_cached == 2
            Dbound1 = 0
            Dbound2 = 1
            iter = 1:size(nodeList_cached,2)
            for n::Int in iter
                coord = nodeList_cached[:,n]
                if coord[2] == Dbound1
                    q_upper[n] = 0
                    push!(rCol, n)
                elseif coord[2] == Dbound2
                    q_upper[n] = -1
                    push!(rCol, n)
                end
            end
        elseif ndim_cached == 1
            Dbound1 = 0
            Dbound2 = 1
            iter = 1:size(nodeList_cached,2)
            for n::Int in iter
                coord = nodeList_cached[:,n]
                if coord[1] == Dbound1
                    q_upper[n] = 0
                    push!(rCol, n)
                elseif coord[1] == Dbound2
                    q_upper[n] = -1
                    push!(rCol, n)
                end
            end
        end

        C_uc = C[:,setdiff(1:size(C,2),rCol)]

    else
        z0Bound = 0
        z1Bound = maximum(mdl.mesh_u.NodeList[ndim_cached, :])

        iter = 1:size(nodeList_cached,2)
        for nNode::Int in iter
            coord = nodeList_cached[:,nNode]
            if coord[ndim_cached] == z1Bound
                q_upper[ID_cached[ndim_cached,nNode]] = 1
                push!(rCol,ID_cached[ndim_cached,nNode])
            elseif coord[ndim_cached] == z0Bound
                q_lower[ID_cached[ndim_cached,nNode]] = 1
                push!(rCol,ID_cached[ndim_cached,nNode])
            end
        end

        C_uc = C[:,setdiff(1:size(C,2),rCol)]

    end
    return q_upper, q_side, q_lower, C_uc
end

"""
    simulate(mdl, scene, conditions; sensitivities=true)

Time-step a squeeze-flow simulation, returning the deformed state and the analytic parameter
sensitivities at every step. The sensitivities `∂q/∂η` and `∂q/∂β` are carried through the solve
rather than finite-differenced afterwards, which is what lets `fit_model` run Gauss-Newton
directly on the forward solve.

The top plate moves rigidly. Each of its directions — normal (n) and, with a sheared plate,
the two tangential ones (t1 = x, t2 = y) — is driven by its row of `scene.cParam` according to
`scene.control`: under `"force"` the row is the plate force in that direction and the plate
velocity is an unknown; under `"velocity"` the row is the plate velocity itself. Without shear
(`shear_active(scene)` false: a vector `cParam`) the plate is held tangentially and only the
normal direction is driven, exactly the squeeze flow of every result before the shear model.
The top face slips on the plate with traction β_top P_t (U - u), U the plate velocity; the
bottom face with -β P_t u.

Each step assembles the saddle-point system into a fixed sparsity pattern and solves it by
iterative refinement against a factorization reused across steps (refactorized once it has gone
stale), starting from an extrapolation of the previous steps. Results agree with a direct solve
to a relative residual of 1e-9 (state) and 1e-8 (sensitivities).

Everything is in 3D; `project_contours` turns the result into what a camera sees.

Output written to `conditions.filepath` is controlled by the flags on `conditions`: `WRITEVTK`
for ParaView scenes, `ANIMATE` for GIFs of the deforming mesh.

# Arguments
- `mdl::Stokes`: Model holding the velocity, pressure and geometry meshes.
- `scene::SqueezeFlow`: Scenario supplying `β`, the control history, the viscosity law and the
  time grid.
- `conditions::Conditions`: Output flags and directory.
- `μu_btm::Real`, `μu_side::Real`: prescribed velocity multipliers for the bottom plate and the
  lateral surface. Only the default `0.0` — a stationary bottom plate and a free side, the
  configuration every result to date was produced with — is supported; anything else throws
  an `ArgumentError`.
- `sensitivities::Bool`: Compute the parameter sensitivities. `false` skips their solve — for
  prediction only — and leaves `gradList_3d` holding only its initial entry.
- `frozen_geometry::Bool`: `false` (default) gives the exact sensitivities of the node positions:
  each step also accounts for the velocity changing because the parameters changed the shape
  (one extra solve per parameter and step). `true` drops that term, as paper 1 did: exact after
  the first step only; under shear it is off by ~10 % after 1 s.

# Returns
- `output::Vector{Float64}`: Top-plate displacement per time step.
- `displacement`: Nodal displacements per time step.
- `surface_pts_3D`: Side-surface node positions per time step.
- `pos3D`: Nodal positions per time step.
- `velocity`: Nodal velocities per time step.
- `pressure`: Nodal pressures per time step.
- `gradList_3d`: Nodal sensitivities per time step: `∂x/∂η`, `∂x/∂β` along the third
  dimension, or `∂x/∂η`, `∂x/∂β_top`, `∂x/∂β` when `scene.β_top` is set.
- `volume::Vector{Float64}`: Geometry-mesh volume (`mesh_volume`) before the first step and
  after each step.
- `quality`: Element quality (`mesh_quality`) at the same instants, one named tuple each:
  `min_mean_ratio`, `median_mean_ratio`, `min_scaled_jacobian` (worst element, typical element, ≤ 0 = inverted).
- `plate::Matrix{Float64}`: Top-plate displacement per time step, 3 × n_steps (rows n, t1, t2);
  the first row equals `output`, the others are zero without shear.
"""
function simulate(mdl::Stokes, scene::SqueezeFlow, conditions::Conditions;
                  μu_btm::Real=0.0, μu_side::Real=0.0, sensitivities::Bool=true,
                  frozen_geometry::Bool=false)

    reset_model!(mdl)

    IEN_u_cached::Matrix{Int} = mdl.mesh_u.IEN
    side_node_list_cached::Vector{Int} = mdl.mesh_u.side_nodes

    NodeList_p_cached::Matrix{Float64} = mdl.mesh_p.NodeList

    @unpack η = mdl
    η_cached::Any = η

    @unpack β, viscosity_type, t_steps, sim_time, control = scene
    β_cached::Any = β
    viscosity_type_cached::String = viscosity_type
    t_steps_cached::Float64 = t_steps
    sim_time_cached::Float64 = sim_time
    control_cached::Vector{String} = control
    cParam_cached::Matrix{Float64} = scene.cParam
    β_top_cached::Vector{Float64} = isempty(scene.β_top) ? β_cached : scene.β_top
    tied_β = isempty(scene.β_top)

    nodeList_cached::Matrix{Float64} = mdl.mesh_x.NodeList
    time = collect(Float64, range(start=t_steps_cached, stop=sim_time_cached, step=t_steps_cached))
    len_t = length(time)

    if conditions.filepath != ""
        isnothing(conditions.filepath) && throw(AssertionError("Please provide a filepath to write the data"))
        set_file(conditions.filepath)
    end

    velocity = AbstractArray[zeros(Float64,size(nodeList_cached,1),size(nodeList_cached,2))]
    pressure = AbstractArray[zeros(Float64,size(nodeList_cached,1),1)]
    displacement = AbstractArray[zeros(Float64,size(nodeList_cached,1),size(nodeList_cached,2))]
    surface_pts_3D = AbstractArray[nodeList_cached[:,side_node_list_cached]']
    gradList_3d = AbstractArray[zeros(Float64, size(nodeList_cached,1),size(nodeList_cached,2),
                                      isempty(scene.β_top) ? 2 : 3)] # the initial state is θ-independent
    pos3D = AbstractArray[nodeList_cached]
    output = Float64[]
    plate = zeros(Float64, PLATE_DIRECTIONS, len_t)   # plate displacement per step: n, t1, t2

    dNodeList_dη = zeros(Float64, size(nodeList_cached))
    nβ = tied_β ? 1 : 2                 # slip parameters: β, or (β_top, β)
    dNodeList_dβ = [zeros(Float64, size(nodeList_cached)) for _ in 1:nβ]

    iter::Int = 1
    ctrl_label = shear_active(scene) ? join(control_cached, "/") : control_cached[1]
    pr = progress_guard(len_t; desc="Simulating with prescribed $(ctrl_label) ...", showspeed=true)
    
    # Pre-compute basis functions before time loop and create cache
    cache = StokesBasisCache(mdl)

    size(cParam_cached, 2) >= len_t ||
        throw(DimensionMismatch("cParam has $(size(cParam_cached, 2)) steps, the time grid $len_t"))
    (μu_btm == 0 && μu_side == 0) ||
        throw(ArgumentError("the solver assumes an undriven bottom plate and sides (μu_btm = μu_side = 0)"))

    sys = _cached_squeeze_system(mdl, scene)
    nf, np, nplate = sys.nf, sys.np, sys.nplate
    n = size(sys.K, 1)
    prange = (nf + 1):(nf + np)
    plate_idx = [_plate_index(sys, d) for d in 1:nplate]
    # Without shear the plate is held tangentially (velocity zero), so only its normal direction
    # is an unknown or a control.
    vel_dirs = [d for d in 1:nplate if control_cached[d] == "velocity"]
    prescribed = plate_idx[vel_dirs]
    any(d -> control_cached[d] == "force", 2:nplate) && any(<=(0), β_top_cached) &&
        throw(ArgumentError("a force-controlled tangential direction needs a positive top slip β_top (or β)"))
    # One unit response per plate direction that is driven at some step (the normal one always):
    # a unit force under force control, a unit velocity under velocity control. Each depends on
    # the geometry alone, so it extrapolates well in time even when the control signal is noisy,
    # and the step's solution is their sum weighted by the step's controls.
    dirs = [d for d in 1:nplate if d == 1 || any(!iszero, view(cParam_cached, d, 1:len_t))]
    is_vel = [control_cached[d] == "velocity" for d in dirs]
    nd = length(dirs)
    rhs_z = [zeros(Float64, n) for _ in 1:nd]
    for (k, d) in enumerate(dirs)
        is_vel[k] || (rhs_z[k][plate_idx[d]] = 1.0)
    end
    z = [zeros(Float64, n) for _ in 1:nd]
    w = [[zeros(Float64, n) for _ in 1:nβ] for _ in 1:nd]     # ∂z/∂β (or ∂z/∂β_top, ∂z/∂β)
    z_hist = [[zeros(Float64, n) for _ in 1:4] for _ in 1:nd]
    w_hist = [[[zeros(Float64, n) for _ in 1:4] for _ in 1:nβ] for _ in 1:nd]
    dKdβs = tied_β ? (sys.dKdβ,) : (sys.dKdβ_top, sys.dKdβ_btm)
    # M ∂z/∂β = -(∂M/∂β) z. A velocity-controlled plate column of ∂M/∂β times its z entry is the
    # right-hand side's own derivative, and the prescribed rows stay fixed.
    rhs_w!(r, z, b) = (mul!(r, dKdβs[b], z, -1.0, 0.0); r[prescribed] .= 0.0; r)
    rhs_w1!(r, z) = rhs_w!(r, z, 1)
    rhs_w2 = zeros(Float64, n)
    spare_rhs = zeros(Float64, n)
    sol = zeros(Float64, n)
    # the solution and its β-derivatives of the force- and of the velocity-driven responses apart:
    # ∂/∂η follows from ∂/∂β by a different homogeneity rule in each (see below)
    grp_sol = [zeros(Float64, n) for _ in 1:2]
    grp_dβ = [[zeros(Float64, n) for _ in 1:nβ] for _ in 1:2]
    grp_used = falses(2)
    dsoldη = zeros(Float64, n)
    dsoldη_v = zeros(Float64, n)
    dsoldβ = [zeros(Float64, n) for _ in 1:nβ]
    # Exact sensitivities (default): the velocity also changes because the parameters changed the
    # shape, K ∂x/∂X·S = -(∂K/∂X·S) x with S = dX/dθ so far (shape_sensitivity.jl). One solve per
    # parameter and step; `frozen_geometry=true` drops it (paper 1's approximation).
    geometric = sensitivities && !frozen_geometry
    nθ = 1 + nβ
    shape_bufs = geometric ? ShapeProductBuffers(sys, mdl, nθ) : nothing
    rhs_g = [zeros(Float64, n) for _ in 1:nθ]
    geo_sol = [zeros(Float64, n) for _ in 1:nθ]
    g_hist = [[zeros(Float64, n) for _ in 1:4] for _ in 1:nθ]
    n_ghist = 0
    dvdη = zeros(Float64, size(sys.node_dofs))
    dvdβ = zeros(Float64, size(sys.node_dofs))
    # z's velocity part scales as η^(a-1) and its pressure as η^a, w = ∂z/∂β one power of η
    # lower; a = 0 for a unit force, 1 for a unit velocity. The history is kept at unit
    # viscosity, where it varies only with the geometry and β/η — bulk viscosity changes η every step.
    volume = [mesh_volume(mdl, cache)]   # geometry-mesh volume, before each step and after the last
    quality = [_quality_summary(mesh_quality(mdl, cache))]   # at the same instants

    for t in time
        η_t = viscosity_type_cached == "bulk_viscosity" ? η_cached[iter] : η_cached[1]
        β_t = viscosity_type_cached == "bulk_viscosity" && length(β_cached) > 1 ? β_cached[iter] : β_cached[1]
        βtop_t = viscosity_type_cached == "bulk_viscosity" && length(β_top_cached) > 1 ? β_top_cached[iter] :
                 β_top_cached[1]
        _assemble_squeeze_system!(sys, mdl, cache, η_t, β_t, βtop_t)
        for d in vel_dirs
            k = findfirst(==(d), dirs)
            _prescribe_plate!(sys, d, k === nothing ? spare_rhs : rhs_z[k])
        end
        for (k, d) in enumerate(dirs)      # no response moves another prescribed direction
            is_vel[k] && for j in prescribed
                j != plate_idx[d] && (rhs_z[k][j] = 0.0)
            end
        end
        # a factorization left over from an earlier call would make results depend on it
        iter == 1 && _refactor!(sys)

        n_hist = min(iter - 1, 4)
        for k in 1:nd
            a = is_vel[k] ? 1 : 0
            _scale_unknowns!(_extrapolate!(z[k], z_hist[k], n_hist), sys, η_t^(a - 1), η_t^a)
            if sensitivities
                for b in 1:nβ
                    _scale_unknowns!(_extrapolate!(w[k][b], w_hist[k][b], n_hist), sys,
                                     η_t^(a - 2), η_t^(a - 1))
                end
                _lagged_solve!(sys, z[k], rhs_z[k], w[k][1], rhs_w1!)
                nβ == 2 && _lagged_solve!(sys, w[k][2], rhs_w!(rhs_w2, z[k], 2))
                for b in 1:nβ
                    _scale_unknowns!(_push_history!(w_hist[k][b], w[k][b])[1], sys, η_t^(2 - a), η_t^(1 - a))
                end
            else
                _lagged_solve!(sys, z[k], rhs_z[k])
            end
            _scale_unknowns!(_push_history!(z_hist[k], z[k])[1], sys, η_t^(1 - a), η_t^(-a))
        end

        # the step's solution: each response times its direction's control (plate force, or
        # plate velocity), summed per group
        fill!(grp_used, false)
        for (k, d) in enumerate(dirs)
            g = is_vel[k] ? 2 : 1
            c_t = cParam_cached[d, iter]
            if grp_used[g]
                @. grp_sol[g] += c_t * z[k]
                sensitivities && for b in 1:nβ
                    @. grp_dβ[g][b] += c_t * w[k][b]
                end
            else
                @. grp_sol[g] = c_t * z[k]
                sensitivities && for b in 1:nβ
                    @. grp_dβ[g][b] = c_t * w[k][b]
                end
                grp_used[g] = true
            end
        end
        both = all(grp_used)
        g1 = grp_used[1] ? 1 : 2
        both ? (@. sol = grp_sol[1] + grp_sol[2]) : copyto!(sol, grp_sol[g1])
        μ_tp = sol[plate_idx[1]]
        for d in 1:nplate
            plate[d, iter] = sol[plate_idx[d]] * t_steps_cached
        end
        p = sol[prange]'   # a copy: sol is reused next step
        velocity_field = _nodal_velocity(sol, sys)
        motion = velocity_field*t_steps_cached
        nodeList_cached = nodeList_cached + motion

        if sensitivities
            for b in 1:nβ
                both ? (@. dsoldβ[b] = grp_dβ[1][b] + grp_dβ[2][b]) : copyto!(dsoldβ[b], grp_dβ[g1][b])
            end
            # M = ηĀ + β_top b_top + β b_btm + (θ-free divergence blocks), so scaling (η, β's) by s
            # scales the velocity by 1/s under force control and the pressure by s under velocity
            # control: η ∂z/∂η + Σ β ∂z/∂β = -[u; 0] or [0; p]. That gives ∂/∂η without a second solve.
            βs = tied_β ? (β_t,) : (βtop_t, β_t)
            if both
                _dsol_dη!(dsoldη, grp_sol[1], grp_dβ[1], βs, η_t, prange, false)
                _dsol_dη!(dsoldη_v, grp_sol[2], grp_dβ[2], βs, η_t, prange, true)
                dsoldη .+= dsoldη_v
            else
                _dsol_dη!(dsoldη, grp_sol[g1], grp_dβ[g1], βs, η_t, prange, g1 == 2)
            end
            if geometric && iter > 1          # S = 0 before the first step
                Ws = [dNodeList_dη, dNodeList_dβ...]
                _shape_products!(rhs_g, sys, mdl, cache, Ws, sol, η_t, β_t, tied_β ? β_t : βtop_t, shape_bufs)
                for j in 1:nθ
                    rhs_g[j] .*= -1
                    rhs_g[j][prescribed] .= 0.0
                    _extrapolate!(geo_sol[j], g_hist[j], min(n_ghist, 4))
                    _lagged_solve!(sys, geo_sol[j], rhs_g[j])
                    _push_history!(g_hist[j], geo_sol[j])
                end
                n_ghist += 1
                dsoldη .+= geo_sol[1]
                for b in 1:nβ
                    dsoldβ[b] .+= geo_sol[1 + b]
                end
            end

            _nodal_velocity!(dvdη, dsoldη, sys)
            mat_nan_inf_check(dvdη)
            @. dNodeList_dη += dvdη * t_steps_cached
            for b in 1:nβ
                _nodal_velocity!(dvdβ, dsoldβ[b], sys)
                mat_nan_inf_check(dvdβ)
                @. dNodeList_dβ[b] += dvdβ * t_steps_cached
            end
            push!(gradList_3d, cat(dNodeList_dη, dNodeList_dβ..., dims=3))
        end
        mdl.mesh_x.NodeList = nodeList_cached
        push!(volume, mesh_volume(mdl, cache))
        push!(quality, _quality_summary(mesh_quality(mdl, cache)))

        push!(output, μ_tp*t_steps_cached)
        push!(velocity, velocity_field)
        push!(pressure, p)
        push!(displacement, motion)
        push!(surface_pts_3D, nodeList_cached[:,side_node_list_cached]')
        push!(pos3D, nodeList_cached)

        iter += 1
        next!(pr, showvalues = [(:iterations,iter),(:time,string(t," seconds"))])
    end

    if conditions.WRITEVTK
        # write_scene(string(conditions.filepath,"/data"), NodeList_p_cached, mdl.mesh_p.IEN, mdl.ne, mdl.ndim, pressure, ID=ID_cached, FunctionClass=mdl.mesh_p.FunctionClass)
        write_stokes_scene(string(conditions.filepath,"/data"), mdl.mesh_u.NodeList, mdl.mesh_u.IEN, NodeList_p_cached, mdl.mesh_p.IEN, mdl.ne, mdl.ndim, velocity, pressure, pos3D=pos3D,
            element_shape_u=mdl.mesh_u.volume_element_shape, basis_order_u=mdl.mesh_u.basis_order,
            element_shape_p=mdl.mesh_p.volume_element_shape, basis_order_p=mdl.mesh_p.basis_order)
    end

    if conditions.ANIMATE
        plate_drawn = [plate_frames(pos3D[1], vec(mdl.mesh_x.IEN_top), plate),
                       bottom_plate_frame(pos3D[1], vec(mdl.mesh_x.IEN_bottom))]
        animate_fields(filepath = string(conditions.filepath,"/Results/images/"), Nodes=pos3D , IEN=IEN_u_cached,
                       plate=plate_drawn)
        # surface_pts_3D holds one point per row; the animation takes one per column
        animate_fields(filepath = string(conditions.filepath,"/Results/images/surface"),
                       Nodes=[permutedims(p) for p in surface_pts_3D], plate=plate_drawn)
    end

    return output, displacement, surface_pts_3D, pos3D, velocity, pressure, gradList_3d, volume, quality,
           plate
end

# ∂sol/∂η from the β-derivatives by homogeneity (see `simulate`): with s the solution of the
# force-driven (or velocity-driven) responses and dβ its derivatives to βs,
# force:    η ∂s/∂η = -s - Σ β ∂s/∂β, pressure part without the -s;
# velocity: η ∂s/∂η = -Σ β ∂s/∂β, pressure part plus s.
# One β is written as the squeeze flow always computed it, so its results do not change.
function _dsol_dη!(out, s, dβ, βs, η, prange, velocity::Bool)
    if length(βs) == 1
        β, d = βs[1], dβ[1]
        if velocity
            @. out = -β * d / η
            @views @. out[prange] += s[prange] / η
        else
            @. out = -(s + β * d) / η
            @views @. out[prange] = -β * d[prange] / η
        end
    else
        (β1, β2), (d1, d2) = βs, dβ
        if velocity
            @. out = -(β1 * d1 + β2 * d2) / η
            @views @. out[prange] += s[prange] / η
        else
            @. out = -(s + β1 * d1 + β2 * d2) / η
            @views @. out[prange] = -(β1 * d1[prange] + β2 * d2[prange]) / η
        end
    end
    return out
end

# Both plates in every view and frame, as `_animate_2d` draws them: [view][frame] -> [(outline, edges)].
function _projected_plates(mdl::Stokes, pos3D::AbstractVector, conditions::Conditions, h::Float64,
                           plate::Union{Nothing,AbstractMatrix})
    X0 = pos3D[1]
    top = unique(vec(mdl.mesh_x.IEN_top))
    if isnothing(plate)
        z = [maximum(X[3, top]) for X in pos3D]
        plate = [diff(z)'; zeros(2, length(z) - 1)]
    end
    plates = (plate_frames(X0, top, plate), bottom_plate_frame(X0, vec(mdl.mesh_x.IEN_bottom)))
    @unpack camera_matrix, obj_pose, viewing_angles = conditions
    return [[[_slab_2d(back_project(_slab_corners(pl, t), camera_matrix, obj_pose, h, Float64(angle)))
              for pl in plates] for t in eachindex(pos3D)] for angle in viewing_angles]
end

# Worst and median element of a `mesh_quality` result: what `simulate` keeps per step.
_quality_summary(q) = (min_mean_ratio=minimum(q.mean_ratio), median_mean_ratio=median(q.mean_ratio),
                       min_scaled_jacobian=minimum(q.scaled_jacobian))

"""
    project_contours(mdl, pos3D, conditions; grad3D=nothing, plate=nothing)

Project every state of a simulation into each camera view and extract the object's border
contour: what `fit_model` compares with measured contours. With `grad3D`, the contours'
parameter sensitivities are projected too.

Output written to `conditions.filepath` is controlled by the flags on `conditions`:
`WRITECONTOUR` for the spline-resampled 2D contours, `ANIMATE` for GIFs of the projections.

# Arguments
- `mdl::Stokes`: The simulated model (its side-surface nodes and initial height).
- `pos3D`: Nodal positions per time step, as returned by `simulate`.
- `conditions::Conditions`: Camera model, viewing angles and output flags.
- `grad3D`: Nodal sensitivities per time step (`gradList_3d` from `simulate`), or `nothing` to
  skip the contour sensitivities.
- `plate`: Top-plate displacement per step (`simulate`'s 10th output), for the plates drawn in the
  `ANIMATE` GIFs. `nothing` follows the top face's height, exact without shear.

# Returns
- `borderPts2DList`: Border points per time step, one entry per view.
- `gradList`: Their sensitivities per time step, one entry per view; empty without `grad3D`.
- `pos2D`: Projected side-surface points per time step, one entry per view.
"""
function project_contours(mdl::Stokes, pos3D::AbstractVector, conditions::Conditions;
                          grad3D::Union{Nothing,AbstractVector}=nothing,
                          plate::Union{Nothing,AbstractMatrix}=nothing)
    GRAD = !isnothing(grad3D)
    GRAD && length(grad3D) != length(pos3D) && throw(DimensionMismatch(
        "grad3D has $(length(grad3D)) time steps, pos3D $(length(pos3D)): was simulate run with sensitivities=false?"))
    h = hasproperty(mdl.mesh_x, :h) ? mdl.mesh_x.h : mdl.mesh_x.lz
    side_nodes = mdl.mesh_u.side_nodes
    @unpack camera_matrix, obj_pose, viewing_angles = conditions

    n = length(pos3D)
    borderPts2DList = Vector{AbstractArray}(undef, n)
    gradList = Vector{AbstractArray}(undef, GRAD ? n : 0)
    pos2D = Vector{AbstractArray}(undef, n)
    obs_border_pts = Vector{Vector{Matrix{Float64}}}(undef, n)
    # the time steps are independent
    Threads.@threads for t in 1:n
        if GRAD
            borderPts2DList[t], gradList[t], pos2D[t], _, obs_border_pts[t] = _get_2D_data(pos3D[t], camera_matrix, obj_pose, h; BorderNodesList=side_nodes, GRAD=true, dqdθ=grad3D[t], angles=viewing_angles, FIT=conditions.WRITECONTOUR)
        else
            borderPts2DList[t], pos2D[t], obs_border_pts[t] = _get_2D_data(pos3D[t], camera_matrix, obj_pose, h; BorderNodesList=side_nodes, angles=viewing_angles, FIT=conditions.WRITECONTOUR)
        end
    end

    if conditions.WRITECONTOUR
        write_2d_data(string(conditions.filepath,"/data/sim_data/contour_data"), obs_border_pts)
    end
    if conditions.ANIMATE
        plates_2d = _projected_plates(mdl, pos3D, conditions, h, plate)
        animate_fields(filepath = string(conditions.filepath,"/Results/images/"), sim_border_nodes_2d=borderPts2DList,
                       sim_pts_2d=pos2D, plates_2d=plates_2d)
    end
    return borderPts2DList, gradList, pos2D
end
