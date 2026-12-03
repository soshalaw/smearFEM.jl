# The owner's sticking rule (2026-12-03): the dough the indentor touched sticks to it on the way out until it
# is back where it was before the contact. It adds to step 1 of the fill (`volume_update!(...; stick)`): a
# held node that no camera matches goes back toward its place before contact, as far as the indentor lets it.

# [mm] the way back is tested for the probe every _STICK_STEP, then halved down to _STICK_BISECT
const _STICK_STEP = 0.25
const _STICK_BISECT = 1e-3
# [mm] a held node this close to its place before contact is back there
const _STICK_HOME = 1e-6

"""
    StickState(; touch=0.25)

What the sticking rule (owner, 2026-12-03: the dough the indentor touched sticks to it on the way out until it
is back where it was before contact) carries from one `volume_update!` to the next. Make one per run and pass
it at every step (`stick=state`).

A contact starts at the first step with `contact`: every node's position as that step gets it is kept (`x0`).
At the end of each step with contact (and a probe pose), the candidate nodes inside the probe or within
`touch` of its surface are held (`held`; the corners only under `edges=:straight` and `:curved`). In every
step after, a held node that no camera matches and that is not inside the probe moves toward its `x0` along
the straight segment, as far as the probe lets it, so it stays against the probe; the fill fixes it there
with v = 1, in place of a probe match. Back at `x0`, it stays there: the dough is back as it was. The probe's
pose is used with the contact flag on or off; without a pose the held nodes stay. A camera match lets a held
node go (what the cameras see wins). The contact is over, and every node let go, when the flag is off and
every held node is back at `x0`; `x0` is emptied, and the next contact keeps new positions.

# Arguments
- `touch::Real`: `[not decided]` How close to the probe's surface a node counts as touched, in mm (> 0).
"""
mutable struct StickState
    touch::Float64
    x0::Matrix{Float64}       # every node's position when the contact started; 3 × 0 outside a contact
    held::BitVector           # per node; empty outside a contact
    function StickState(; touch::Real=0.25)
        touch > 0 || throw(ArgumentError("touch must be positive, got $touch"))
        return new(Float64(touch), zeros(3, 0), falses(0))
    end
end

# A contact starts: keep every node's position as the step gets it.
function _stick_start!(stick::StickState, contact::Bool, X::AbstractMatrix{Float64})
    if contact && isempty(stick.x0)
        stick.x0 = copy(X)
        stick.held = falses(size(X, 2))
    end
    return stick
end

"""
    _stick_moves(stick, cand, x, probe) -> (; k, u)

The rule's moves in this step: each held candidate (`k`, indices into `cand`, whose positions are the columns
of `x`) that is not inside the probe goes toward its x0 as far as the probe lets it (`_segment_reach`); `u`
the moves. One inside the probe is left out: the probe match pushes it out in contact, else it keeps the
prediction. Without a probe pose (`probe` nothing) every held candidate stays (u = 0).
"""
function _stick_moves(stick::StickState, cand::AbstractVector{Int}, x::AbstractMatrix{Float64}, probe)
    k = isempty(stick.held) ? Int[] : findall(a -> stick.held[a], cand)
    (isempty(k) || isnothing(probe)) && return (; k, u=zeros(3, length(k)))
    tree = KDTree(probe.points)
    k = k[.!_inside_probe(probe, x[:, k]; tree).inside]
    from = x[:, k]
    return (; k, u=_segment_reach(probe, from, stick.x0[:, cand[k]]; tree) - from)
end

"""
    _segment_reach(probe, from, to; tree=KDTree(probe.points)) -> Matrix{Float64}

For each segment from a column of `from` (outside the probe) to the same column of `to`, the farthest point
toward `to` before the segment first enters the probe: `to` itself when the probe is clear of it. The segment
is tested every `_STICK_STEP` mm (`_inside_probe`, any probe shape), then halved down to `_STICK_BISECT` mm;
the point returned is outside the probe.
"""
function _segment_reach(probe, from::AbstractMatrix{Float64}, to::AbstractMatrix{Float64};
                        tree=KDTree(probe.points))
    n = size(from, 2)
    reach = copy(to)
    n == 0 && return reach
    d = to - from
    steps = [max(1, ceil(Int, norm(view(d, :, j)) / _STICK_STEP)) for j in 1:n]
    owner = reduce(vcat, [fill(j, steps[j]) for j in 1:n])
    t = reduce(vcat, [(1:steps[j]) ./ steps[j] for j in 1:n])
    inside = _inside_probe(probe, from[:, owner] + d[:, owner] .* t'; tree).inside
    # along each segment: the last t outside before the first t inside (NaN: never inside)
    lo, hi = zeros(n), fill(NaN, n)
    for i in eachindex(t)                   # each segment's samples come in order
        j = owner[i]
        isnan(hi[j]) || continue
        inside[i] ? (hi[j] = t[i]) : (lo[j] = t[i])
    end
    blocked = findall(!isnan, hi)
    for _ in 1:ceil(Int, log2(_STICK_STEP / _STICK_BISECT))
        isempty(blocked) && break
        mid = (lo[blocked] + hi[blocked]) / 2
        in_mid = _inside_probe(probe, from[:, blocked] + d[:, blocked] .* mid'; tree).inside
        hi[blocked[in_mid]] = mid[in_mid]
        lo[blocked[.!in_mid]] = mid[.!in_mid]
    end
    reach[:, blocked] = from[:, blocked] + d[:, blocked] .* lo[blocked]'
    return reach
end

"""
    _stick_update!(stick, cand, Y, seen, contact, probe) -> (; held, released)

The end of a step: let go the held candidates that a camera matched (`seen`, per candidate); then, in contact
with a probe pose (`probe`), hold the candidates inside the probe or within `touch` of its surface. The
contact is over when the flag is off and every held node is back at x0 (`Y`: every node's position after the
step): all are let go. Returns how many nodes are held now and how many were let go.
"""
function _stick_update!(stick::StickState, cand::AbstractVector{Int}, Y::AbstractMatrix{Float64},
                        seen::AbstractVector{Bool}, contact::Bool, probe)
    isempty(stick.x0) && return (; held=0, released=0)
    before = copy(stick.held)
    stick.held[cand[seen]] .= false
    if contact && !isnothing(probe)
        stick.held[cand[_inside_probe(probe, Y[:, cand]).distance .< stick.touch]] .= true
    end
    home(a) = norm(view(Y, :, a) - view(stick.x0, :, a)) <= _STICK_HOME
    if !contact && all(home, findall(stick.held))
        stick.x0, stick.held = zeros(3, 0), falses(0)
        return (; held=0, released=count(before))
    end
    return (; held=count(stick.held), released=count(before .& .!stick.held))
end
