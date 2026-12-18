# Compares two folders written by reference_runs.jl: prints the largest absolute difference per case and output.
#
#   julia --project experiments/integration/compare_reference.jl DIR_A DIR_B

using JLD2

# Largest |a - b| over an output; Inf if the shapes differ or NaNs sit in different places.
function output_difference(a::AbstractArray, b::AbstractArray)
    size(a) == size(b) || return Inf
    isequal(isnan.(a), isnan.(b)) || return Inf
    keep = .!isnan.(a)
    return any(keep) ? Float64(maximum(abs.(a[keep] .- b[keep]))) : 0.0
end

"""
    compare_reference(a, b) -> Bool

Prints the largest difference of every output of every case found in `a` or `b`; true when all are exactly 0.
"""
function compare_reference(a::String, b::String)
    cases = sort(union(filter(endswith(".jld2"), readdir(a)), filter(endswith(".jld2"), readdir(b))))
    same = true
    for file in cases
        if !(isfile(joinpath(a, file)) && isfile(joinpath(b, file)))
            println("$file: only in one folder")
            same = false
            continue
        end
        A = load(joinpath(a, file), "outputs")
        B = load(joinpath(b, file), "outputs")
        worst = 0.0
        for key in sort(collect(union(keys(A), keys(B))))
            d = haskey(A, key) && haskey(B, key) ? output_difference(A[key], B[key]) : Inf
            worst = max(worst, d)
            d > 0 && println("  $file  $key: max diff $d")
        end
        println("$file: $(length(union(keys(A), keys(B)))) outputs, largest difference $worst")
        same &= worst == 0
    end
    println(same ? "EXACT: all differences are 0" : "DIFFERENT")
    return same
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(compare_reference(ARGS[1], ARGS[2]) ? 0 : 1)
end
