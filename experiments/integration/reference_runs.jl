# Reference runs for the integration (claud_docs plan 2026-12-18): a few short, fixed cases whose every output is
# written to one JLD2 per case. `compare_reference.jl` then tells whether a merge changed any number. Run it twice
# on the same code first: the two folders must agree exactly (Pardiso with iparm(34) is bit-reproducible).
#
#   julia -O3 --threads=auto --project experiments/integration/reference_runs.jl OUT_DIR

using smearFEM
using JLD2

include(joinpath(@__DIR__, "..", "stokes", "probe_meshes.jl"))

const _SIMULATE_OUTPUTS = (:output, :displacement, :surface_pts, :pos3D, :velocity, :pressure, :gradList,
                           :volume, :quality, :plate)

# Everything numeric in `x` as "name/sub/..." => array (nothing and non-numeric entries are dropped).
function flatten_outputs!(d::Dict{String,Array}, name::String, x)
    if x isa AbstractArray{<:Number}
        d[name] = Array(x)
    elseif x isa Number
        d[name] = [x]
    elseif x isa NamedTuple
        foreach(k -> flatten_outputs!(d, "$name/$k", x[k]), keys(x))
    elseif x isa Tuple || x isa AbstractVector
        foreach(i -> flatten_outputs!(d, "$name/$i", x[i]), eachindex(x))
    end
    return d
end

function flatten_outputs(x)
    d = Dict{String,Array}()
    for k in keys(x)
        flatten_outputs!(d, string(k), x[k])
    end
    return d
end

# ---- the cases: each takes the output folder (for Gmsh meshes) and returns a NamedTuple of outputs ----

const _PAPER1 = (r=25.0, h=40.0, η=100.0, β=100.0, F=-9518.61, dt=0.1)

function plate_squeeze_tet(out)
    p, n = _PAPER1, 20
    model, scene = def_problem(Cylinder(p.r, p.h), 6, p.η, :Tet, 2, 3, :Tet, 1, 1, :Tet, 2, p.β,
                               fill(p.F, n), "force", "constant", n * p.dt, p.dt)
    return NamedTuple(zip(_SIMULATE_OUTPUTS, simulate(model, scene, Conditions())))
end

# force_controlled_shear: tangential force on the plate, top slip different from the bottom
function shear_hex(out)
    p, n = _PAPER1, 20
    cparam = [fill(p.F, 1, n); fill(2000.0, 1, n); fill(-700.0, 1, n)]
    model, scene = def_problem(Cylinder(p.r, p.h), 6, p.η, :Hex, 2, 3, :Hex, 1, 1, :Hex, 2, p.β,
                               cparam, "force", "constant", n * p.dt, p.dt; GMESH_MESH=false, β_top=[250.0])
    return NamedTuple(zip(_SIMULATE_OUTPUTS, simulate(model, scene, Conditions())))
end

# simulate_probe on a probe_meshes.jl case; free-top blobs get their Gmsh mesh pinned to a folder under `out`
function probe_case(out, mesh, probe, R, force, n; sensitivities)
    if mesh in FREE_TOP && !haskey(_BLOBS, mesh)
        elem_size = mesh === :obs_cylinder ? 5.0 : 4.0
        _BLOBS[mesh] = blob_stokes(mesh, elem_size, PAPER1.η; out_dir=mkpath(joinpath(out, "meshes", string(mesh))))
    end
    model, scene, x_p, _ = setup(mesh, probe, R, n, force)
    kw = x_p === nothing ? (;) : (; x_p)
    return simulate_probe(model, scene, probe; kw..., sensitivities)
end

sphere25_z_xy10(mesh) = out -> probe_case(out, mesh, SphereProbe(25.0), (25.0, 25.0, 25.0), _force("z_xy10"), 10;
                                         sensitivities=true)
flat_dome(out) = probe_case(out, :blob_dome, FlatProbe(), nothing, _force("z"), 5; sensitivities=false)

const REF_CASES = [
    "plate_squeeze_tet_nz6" => plate_squeeze_tet,
    "shear_hex_nz6" => shear_hex,
    "probe_sphere25_cyl_tet" => sphere25_z_xy10(:cyl_tet),
    "probe_sphere25_box_hex" => sphere25_z_xy10(:box_hex),
    "probe_sphere25_cyl_hex" => sphere25_z_xy10(:cyl_hex),
    "probe_flat_blob_dome" => flat_dome,
    # after Task 2: volume_update! on occlusion-fill's smallest fill test fixture
]

"""
    reference_runs(out; cases=REF_CASES) -> String

Runs every case and writes `out/<name>.jld2` (all outputs, flattened to name => array). Returns `out`.
"""
function reference_runs(out::String; cases=REF_CASES)
    mkpath(out)
    for (name, run_case) in cases
        @info "reference case" name
        jldsave(joinpath(out, "$name.jld2"); outputs=flatten_outputs(run_case(out)))
    end
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    reference_runs(only(ARGS))
end
