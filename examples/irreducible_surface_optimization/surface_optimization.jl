using CertifiedHomotopyTracking
using Random

# ED critical points on z^4 = (x^2 + y^2)^3. The supplied seed is approximate.
function surface_monodromy(; seed=4, show_progress=true)
    @variables x y z λ u1 u2 u3
    s = x^2 + y^2
    F = [2*(x-u1)-6*λ*s^2*x, 2*(y-u2)-6*λ*s^2*y,
         2*(z-u3)+4*λ*z^3, z^4-s^3]
    compiled = compile_edge_homotopy(F, [x,y,z,λ], [u1,u2,u3])
    bp = [0.09868+0.675389im, 0.423238+0.713082im, 0.592351+0.144969im]
    x0 = [1.23836-0.422501im, 1.19574-1.0474im, 2.08916+1.85256im, -0.0126777+0.0505892im]
    rng = MersenneTwister(seed)
    vertices = [vertex(bp, x0)]
    for _ in 1:4
        push!(vertices, vertex([cis(2pi*rand(rng)) for _ in 1:3]))
    end
    result = solve_monodromy(compiled, vertices; max_roots=8, show_progress,
                              posteriori_options=(; max_depth=20))
    println(result, " ", result.diagnostics)
    println("Fiber counts: ", length.(getproperty.(vertices,:solutions)))
    @assert result.success
    @assert all(v -> length(v.solutions) == 8, vertices)
    for e in result.edges
        @assert sort(first.(e.correspondence12)) == collect(1:8)
        @assert sort(last.(e.correspondence12)) == collect(1:8)
        @assert sort(reverse.(e.correspondence12)) == sort(e.correspondence21)
    end
    perms = get_permutations(8, result)
    @assert length(perms) == 6 && all(isperm,perms)
    G = build_gap_group(8, result)
    gap = GAP.Globals
    W = gap.WreathProduct(gap.SymmetricGroup(4),gap.SymmetricGroup(2))
    println("Order = ", gap.Size(G), ", generators = ", perms)
    @assert gap.Size(G) == 1152 && gap.IsTransitive(G)
    @assert gap.IsConjugate(gap.SymmetricGroup(8),G,W)
    println("Verified S4 wr S2 on eight sheets")
    return result, G
end

if abspath(PROGRAM_FILE) == @__FILE__
    surface_monodromy(;seed=parse(Int,get(ENV,"CHT_ED_SEED","4")))
end
