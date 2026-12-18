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
    @test move_to_trash(elsewhere; trash, home) == joinpath(trash, lstrip(elsewhere, '/'))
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
