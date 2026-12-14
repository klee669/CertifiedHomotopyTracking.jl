# Optional integration check. Run separately from the lightweight suite:
# julia --project=. test/ed_monodromy.jl 1 57 4
using Test
using CertifiedHomotopyTracking
using Random

module Demo
include("../examples/irreducible_surface_optimization/surface_optimization.jl")
end

# Parse only permutation lists. Do not execute a stored GAP script.
function historical_permutations()
    file = joinpath(@__DIR__, "..", "legacy", "examples", "irreducible_surface_optimization",
                    "surface_optimization_8.txt")
    perms = [parse.(Int, strip.(split(m.captures[1], ',')))
             for m in eachmatch(r"PermList\(\[([0-9, ]+)\]\)", read(file, String))]
    @assert length(perms) == 6 && all(p -> length(p) == 8 && isperm(p), perms)
    return perms
end

# Products are permutations of just eight letters. Enumerate the small
# reference group independently of GAP and check equality up to relabeling.
function generated_group(gens)
    elements = [collect(1:8)]
    seen = Set(elements)
    for g in elements, p in gens
        h = p[g]
        if !(h in seen)
            push!(seen, h)
            push!(elements, h)
        end
    end
    return seen
end

function relabeling(perms, reference, labels=Int[])
    if length(labels) == 8
        inv = invperm(labels)
        return all(p -> labels[p[inv]] in reference, perms) ? labels : nothing
    end
    for i in 1:8
        i in labels && continue
        found = relabeling(perms, reference, [labels; i])
        isnothing(found) || return found
    end
    return nothing
end

function check_group(seed, reference)
    if seed == 1
        result = Demo.result
    else
        rng = MersenneTwister(seed)
        vertices = [vertex(Demo.bp, Demo.x0)]
        for _ in 1:4
            push!(vertices, vertex([cis(2pi*rand(rng)) for _ in 1:3]))
        end
        result = solve_monodromy(Demo.compiled, vertices; max_roots=8,
                                  posteriori_options=(; max_depth=20))
    end
    @test result.success
    @test length(result.vertices) == 5 && all(v -> length(v.solutions) == 8, result.vertices)
    @test length(result.edges) == 10
    for e in result.edges
        @test sort(first.(e.correspondence12)) == collect(1:8)
        @test sort(last.(e.correspondence12)) == collect(1:8)
        @test sort(reverse.(e.correspondence12)) == sort(e.correspondence21)
    end
    # For generic u, let w=(x^2+y^2)/z, h=(1-3*lambda*w^8)*w^2.
    # h^2=u1^2+u2^2 and 3w^4+2w^2-3u3*w-2h=0: two blocks of four.
    G = build_gap_group(8, result)
    gap = GAP.Globals
    W = gap.WreathProduct(gap.SymmetricGroup(4),gap.SymmetricGroup(2))
    @test gap.Size(G) == 1152 && gap.IsTransitive(G)
    @test gap.IsConjugate(gap.SymmetricGroup(8),G,W)
    perms = get_permutations(8, result)
    @test length(perms) == 6 && all(isperm,perms)
    @test length(generated_group(perms)) == length(reference) == 1152
    labels = relabeling(perms, reference)
    @test !isnothing(labels)
    println("seed ", seed, ": new to historical labels = ", labels)
end

reference = generated_group(historical_permutations())
for seed in (isempty(ARGS) ? [1] : parse.(Int, ARGS))
    @testset "ED graph seed $seed" begin
        check_group(seed, reference)
    end
end
