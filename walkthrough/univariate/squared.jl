using CertifiedHomotopyTracking
using Random
import HomotopyContinuation as HC

# Even powers with selected coefficients squared, d = 4, 6 or 8. Change d and run the rest again.
d = 4
bp = Dict(4 => [10//3, 1//3, 5//4], 6 => [10//3, 1//3, 5//4, 1//2],
          8 => [1//2, 9//7, 9//7, 45//7, 45//56])[d]
@variables x
c = [Symbolics.variable(Symbol("c", j)) for j in eachindex(bp)]
squared = d == 8 ? [1,4,5] : [1,length(c)]
coeffs = [j in squared ? c[j]^2 : c[j] for j in eachindex(c)]
F = [sum(coeffs[j+1]*x^(2j) for j in 0:d÷2)]
compiled = compile_edge_homotopy(F, [x], c)

# Get approximate starting roots at the chosen coefficients. CHT isolates them.
fiber = posteriori_hc_system(prepare_posteriori_tracker(compiled));
numerical = HC.solve(fiber; target_parameters=ComplexF64.(bp),
                     start_system=:total_degree, seed=UInt32(42), show_progress=false)
starts = HC.solutions(numerical);
length(starts)
first(starts)

rng = MersenneTwister(1)
# More vertices provide more loops. Inspect the generated subgroup below.
points = [[cis(2pi*rand(rng)) for _ in bp] for _ in 1:7];
vertices = [vertex(bp, starts); vertex.(points)]
result = solve_monodromy(compiled, vertices; max_roots=d, posteriori_options=(; max_depth=16))

result.success
[length(v.solutions) for v in vertices]
perms = get_permutations(d, result)
G = build_gap_group(d, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
