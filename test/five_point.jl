# Optional full-fiber test: julia --project=. test/five_point.jl
using Test
using CertifiedHomotopyTracking

module FivePoint
include("../examples/vision/five_point.jl")
end

# Read only the permutation lists, not the GAP commands in the archived file.
function reference_generators()
    file = joinpath(@__DIR__, "..", "legacy", "examples", "5pt_problem", "5pt_perm_list_20.txt")
    return [parse.(Int, strip.(split(m.captures[1], ',')))
            for m in eachmatch(r"PermList\(\[([0-9, ]+)\]\)", read(file, String))]
end

@testset "Five-point monodromy on full parameter edges" begin
    result = FivePoint.result
    @test result.success
    @test length(result.edges) == 6
    @test all(e -> CertifiedHomotopyTracking._complete_edge(e,20), result.edges)
    edge = make_edge_system(FivePoint.compiled, FivePoint.bp, first(FivePoint.points))
    @test CircuitInput(edge).time_degree == 6
    actual = FivePoint.perms
    expected = reference_generators()
    @test length(actual) == length(expected) == 3
    @test all(isperm, actual) && all(isperm, expected)
    gap = GAP.Globals
    reference = gap.Group([gap.PermList(GAP.Obj(p)) for p in expected]...)
    @test gap.Size(FivePoint.G) == gap.Size(reference) == 1857945600
    @test gap.IsConjugate(gap.SymmetricGroup(20), FivePoint.G, reference)
end
