# Short version of experiments/stokes/probe_stress.jl: the rigid probe with the level-set contact update under force
# control in all three directions, on every stress-test mesh (cylinder and box, Gmsh Tet and structured Hex, an
# observed-style cylinder and two play-dough blobs meshed from analytic fields with a free top) and every probe shape,
# paper 1's extreme slips on probe and table, and the sensitivities on a blob against finite differences.
using smearFEM
using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "experiments", "stokes", "probe_meshes.jl"))

function _stress_run(mesh, probe, R, frac; n=3, sensitivities=false)
    model, scene, x_p, _ = setup(mesh, probe, R, n, frac)
    kw = x_p === nothing ? (;) : (; x_p)
    return model, scene, kw, simulate_probe(model, scene, probe; kw..., sensitivities)
end

@testset "probe stress" begin
    @testset "$mesh" for mesh in MESHES
        SLIP[] = (βc=PM.β, βb=PM.β, F=PM.F)
        for (pname, probe, R) in PROBES, (fname, frac) in FORCES[[1, 3]]
            _, _, _, res = _stress_run(mesh, probe, R, frac)
            P = res.probe_position
            @test length(res.velocity) == 3
            # the prescribed force in x, y, z (res.force rows) from the scene rows (z, x, y)
            @test maximum(abs.(res.force .- PM.F .* frac[[2, 3, 1]])) <= 1e-9 * PM.F
            @test abs(res.volume[end] / res.volume[1] - 1) < 1e-3
            @test !isempty(res.contact_nodes) && length(res.contact_nodes) >= length(res.contact_history[1])
            @test P[3, end] < P[3, 1]
            # a sideways force moves the probe that way (z-only drifts are tiny, or follow a lopsided blob)
            frac[2] != 0 && @test (P[1, end] - P[1, 1]) * frac[2] > 0
            frac[3] != 0 && @test (P[2, end] - P[2, 1]) * frac[3] > 0
        end
    end

    @testset "paper-1 slip extremes on probe and table" begin
        _, probe, R = _probe("sphere_R25")
        frac = _force("z_xy10")
        drift = Dict{Tuple{Float64,Float64},Float64}()
        for βc in (0.01, 1000.0), βb in (0.01, 1000.0)
            SLIP[] = (; βc, βb, F=f_ext(βc))
            _, _, _, res = _stress_run(:cyl_tet, probe, R, frac)
            @test maximum(abs.(res.force .- SLIP[].F .* frac[[2, 3, 1]])) <= 1e-9 * SLIP[].F
            drift[(βc, βb)] = norm(res.probe_position[1:2, end] - res.probe_position[1:2, 1])
            # a near-frictionless table lets the whole body slide under the sideways force
            βb == 0.01 && @test norm(res.probe_position[1:2, end] - res.probe_position[1:2, 1]) > 10.0
        end
        # on a sticky table the sideways drift is small, and a slippery probe slides further than a sticky one
        @test drift[(0.01, 0.01)] > 10 * drift[(0.01, 1000.0)]
        @test drift[(1000.0, 0.01)] > 10 * drift[(1000.0, 1000.0)]
        @test drift[(0.01, 1000.0)] > drift[(1000.0, 1000.0)]
        SLIP[] = (βc=PM.β, βb=PM.β, F=PM.F)
    end

    @testset "sensitivities on a blob vs finite differences" begin
        SLIP[] = (βc=PM.β, βb=PM.β, F=PM.F)
        _, probe, R = _probe("sphere_R25")
        model, scene, kw, res = _stress_run(:blob_dome, probe, R, _force("z_xy10"); n=4, sensitivities=true)
        S = res.sensitivity
        θ0 = (PM.η, PM.β, PM.β)
        set!(j, v) = j == 1 ? (model.η = [v]) : j == 2 ? (scene.β_top = [v]) : (scene.β = [v])
        for j in 1:3
            ε = 1e-5 * θ0[j]
            rp, rm = map((θ0[j] + ε, θ0[j] - ε)) do v
                set!(j, v); simulate_probe(model, scene, probe; kw...)
            end
            set!(j, θ0[j])
            @test rp.contact_history == res.contact_history == rm.contact_history
            fd = (rp.pos3D[end] - rm.pos3D[end]) / 2ε
            @test norm(S.pos3D[end][:, :, j] - fd) <= 1e-5 * norm(fd)
            fdp = (rp.probe_position - rm.probe_position) / 2ε
            @test norm(S.probe_position[:, j, :] - fdp) <= 1e-5 * norm(fdp)
        end
    end
end
