# Analytic perception-like fields for the tests: f sampled at voxel centres from `lo` to `hi`
# (spacing δ), NaN outside the truncation band |φ| > μ and wherever `hidden(x, y, z)` holds.

using smearFEM

function test_field(f, lo, hi, δ; μ=3δ, hidden=(x, y, z) -> false)
    shape = round.(Int, (hi .- lo) ./ δ) .+ 1
    grid = PerceptionGrid(Float64.(collect(lo)), Float64(δ), [0, 0, 0], collect(shape))
    xs = ntuple(a -> lo[a] .+ δ .* (0:shape[a]-1), 3)
    phi = [hidden(x, y, z) ? NaN : f(x, y, z) for x in xs[1], y in xs[2], z in xs[3]]
    phi[abs.(phi) .> μ] .= NaN
    return (; phi, grid)
end
