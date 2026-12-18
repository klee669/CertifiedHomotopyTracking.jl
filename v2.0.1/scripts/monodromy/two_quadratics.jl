using CertifiedHomotopyTracking
using Random

@variables x y p q
F = [p*x^2 + 3y - 4, y^2 + q]
compiled = compile_edge_homotopy(F, [x, y], [p, q])

# Start with one root. Choose the edges explicitly instead of a complete graph.
bp = [1, -1]
x0 = [1, 1]
rng = MersenneTwister(7)
points = [[cis(2pi*rand(rng)) for _ in 1:2] for _ in 1:5];
vertices = [vertex(bp, x0); vertex.(points)]
edges = build_edges(vertices, [(1,2), (2,3), (3,1), (3,4), (4,5), (5,3), (5,6), (6,1)])
result = solve_monodromy(compiled, vertices, edges; max_roots=4)

result.success
vertices[1].solutions
edges[1].correspondence12
perms = get_permutations(4, result)
G = build_gap_group(4, result)
GAP.Globals.StructureDescription(G)
galois_width(G)
