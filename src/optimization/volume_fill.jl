# The volume update with hole filling (claud_docs/specs/2026-12-01-occlusion-fill-design.md), in the owner's
# four steps: (1) a visibility v per free-surface node from the patch test, (2) v = 1 nodes move onto their
# match and v = 0 nodes keep the prediction, (3) nodes in between are filled by diffusing the displacement,
# (4) the interior follows.

# v of a node whose patch holds surface but no gated match: a label only, the diffusion places it.
const _IN_BETWEEN = 0.5

# Displacement of x onto the plane through the observed point c along its normal n: (n̂·(c − x)) n̂.
function _onto_plane(x::AbstractVector, c::AbstractVector, n::AbstractVector)
    n̂ = n / norm(n)
    return dot(n̂, c - x) * n̂
end

# Grow the patch of the nodes in `grow` that hold no point: accept the nearest point when it lies within
# `cap` (as a half-edge for the cube patch, a radius for the ball), then gate it.
function _grow!(m, cost::GatedClosestPointCost, sim_t::AbstractMatrix{Float64}, sim_n::AbstractMatrix{Float64},
                obs_t::AbstractMatrix{Float64}, obs_n::AbstractMatrix{Float64}, grow::AbstractVector{Bool},
                cap::Real)
    min_cos = cosd(cost.max_angle_deg)
    for i in axes(sim_t, 2)
        j = m.nearest[i]
        (grow[i] && !m.seen[i] && j > 0) || continue
        δ = view(obs_t, :, j) - view(sim_t, :, i)
        (isnothing(cost.patch) ? norm(δ) : maximum(abs, δ)) <= cap || continue
        m.seen[i] = true
        _normals_agree(view(sim_n, :, i), view(obs_n, :, j), min_cos) && (m.matched[i] = j)
    end
    return m
end

# v and target of the nodes `idx` from the patch matches `m` (indexed like idx) against points/normals.
function _assign!(v, u_obs, idx, m, x, points, normals)
    for (k, i) in enumerate(idx)
        if m.matched[k] > 0
            v[i] = 1.0
            j = m.matched[k]
            u_obs[:, i] = _onto_plane(view(x, :, i), view(points, :, j), view(normals, :, j))
        elseif m.seen[k]
            v[i] = max(v[i], _IN_BETWEEN)
        end
    end
    return v, u_obs
end

"""
    _visibility(cost, x, n̂, field, probe, contact, cap) -> (v, u_obs)

Step 1 of the fill: v of each candidate node (columns of `x`, outward normals `n̂`) from the patch test
against the field's zero crossings, the patch grown up to `cap` where φ_s at the node is defined, then,
while `contact`, against the probe surface (`probe = (; points, normals)` in the world frame, normals
outward; nodes already matched to a crossing keep it). v is 1 (gated match; `u_obs` onto the plane through
it), `_IN_BETWEEN` (surface in the patch, none gated) or 0 (nothing; `u_obs` stays 0).
"""
function _visibility(cost::GatedClosestPointCost, x::AbstractMatrix{Float64}, n̂::AbstractMatrix{Float64},
                     field, probe, contact::Bool, cap::Real)
    v, u_obs = zeros(size(x, 2)), zeros(3, size(x, 2))
    crossings, crossing_normals = zero_crossings(field.phi, field.grid)
    cam = _patch_matches(cost, x, n̂, crossings, crossing_normals)
    if cap > 0
        # grow only where the cameras measured surface near the node: a hidden node keeps the prediction
        defined = .!isnan.(sample_field(field.phi, field.grid, x))
        _grow!(cam, cost, x, n̂, crossings, crossing_normals, defined, cap)
    end
    _assign!(v, u_obs, axes(x, 2), cam, x, crossings, crossing_normals)
    if contact && !isnothing(probe)
        open = findall(<(1), v)
        # the material's outward normal faces into the probe
        m = _patch_matches(cost, x[:, open], n̂[:, open], probe.points, -probe.normals)
        _assign!(v, u_obs, open, m, x, probe.points, probe.normals)
    end
    return v, u_obs
end
