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
