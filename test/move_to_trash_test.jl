using smearFEM
using Test

@testset "move_to_trash" begin
    home, trash = mktempdir(), mktempdir()
    dir = joinpath(home, "a", "case")
    mkpath(dir)
    write(joinpath(dir, "x.txt"), "first")

    moved = move_to_trash(dir; trash, home)
    @test moved == joinpath(trash, "a", "case")          # path below home kept
    @test !ispath(dir)
    @test read(joinpath(moved, "x.txt"), String) == "first"

    mkpath(dir)                                          # same path again: no overwrite
    write(joinpath(dir, "x.txt"), "second")
    moved2 = move_to_trash(dir; trash, home)
    @test moved2 != moved
    @test read(joinpath(moved, "x.txt"), String) == "first"
    @test read(joinpath(moved2, "x.txt"), String) == "second"
end

@testset "move_to_trash: files, outside home, trailing slash, guards" begin
    home, trash = mktempdir(), mktempdir()

    file = joinpath(home, "b", "f.txt")                  # a file, not a folder
    mkpath(dirname(file))
    write(file, "x")
    @test move_to_trash(file; trash, home) == joinpath(trash, "b", "f.txt")
    @test !ispath(file) && read(joinpath(trash, "b", "f.txt"), String) == "x"

    elsewhere = joinpath(mktempdir(), "case")            # outside home: the full path is kept
    mkpath(elsewhere)
    expected = joinpath(trash, smearFEM._without_root(realpath(elsewhere)))
    @test move_to_trash(elsewhere; trash, home) == expected
    @test !ispath(elsewhere)

    slashed = joinpath(home, "c", "case")
    mkpath(slashed)
    @test move_to_trash(slashed * "/"; trash, home) == joinpath(trash, "c", "case")

    @test_throws ArgumentError move_to_trash(home; trash, home)
    @test isdir(home)
    inside = joinpath(home, "d")
    mkpath(joinpath(inside, "to_delete"))
    @test_throws ArgumentError move_to_trash(inside; trash=joinpath(inside, "to_delete"), home)
    @test isdir(inside)
end

@testset "move_to_trash: target selection and collisions" begin
    full = "/media/ssd/SMEAR-DataFiles/experiments/case"
    # same disk as the trash: under it, relative to home, or with the full path outside home
    @test smearFEM.trash_target("/home/u/a/b", true, "/"; home="/home/u", trash="/home/u/to_delete") ==
          "/home/u/to_delete/a/b"
    @test smearFEM.trash_target("/data/x", true, "/"; home="/home/u", trash="/home/u/to_delete") ==
          "/home/u/to_delete/data/x"
    @test smearFEM._without_root(abspath("/data/x")) == joinpath("data", "x")   # also drops a Windows drive
    # another disk: its own to_delete at the mount root, never the home trash
    @test smearFEM.trash_target(full, false, "/media/ssd"; home="/home/u", trash="/home/u/to_delete") ==
          "/media/ssd/to_delete/SMEAR-DataFiles/experiments/case"

    mktempdir() do d                                    # _free_target: stamp, then a counter
        t = joinpath(d, "case")
        @test smearFEM._free_target(t; stamp="S") == t
        mkpath(t)
        @test smearFEM._free_target(t; stamp="S") == t * "_S"
        mkpath(t * "_S")
        @test smearFEM._free_target(t; stamp="S") == t * "_S_1"
        mkpath(t * "_S_1")
        @test smearFEM._free_target(t; stamp="S") == t * "_S_2"
    end

    home, trash = mktempdir(), mktempdir()               # real moves onto an existing suffixed entry
    targets = String[]
    for k in 1:3
        dir = joinpath(home, "case")
        mkpath(dir)
        write(joinpath(dir, "x.txt"), string(k))
        push!(targets, move_to_trash(dir; trash, home))
    end
    @test length(unique(targets)) == 3
    @test sort([read(joinpath(t, "x.txt"), String) for t in targets]) == ["1", "2", "3"]

    @test smearFEM._mount_root(joinpath(home, "a", "b")) == smearFEM._mount_root(home)
    @test_throws ArgumentError move_to_trash(joinpath(home, "not_there"); trash, home)

    ssd = "/media/soshala/ZX20"
    if isdir(ssd) && smearFEM._device(ssd) != smearFEM._device(homedir())
        @testset "a folder on the SSD goes to the SSD's to_delete" begin
            dir = joinpath(ssd, "scratch_t7_test_$(getpid())")
            mkpath(joinpath(dir, "sub"))
            write(joinpath(dir, "sub", "x.txt"), "ssd")
            moved = move_to_trash(dir)                   # default trash: the home one
            @test moved == joinpath(ssd, "to_delete", basename(dir))
            @test !ispath(dir)
            @test read(joinpath(moved, "sub", "x.txt"), String) == "ssd"
            # the test's own entry stays in to_delete for the owner to clear; nothing else is left outside it
            @test !ispath(joinpath(homedir(), "to_delete", basename(dir)))
        end
    end
end
