using CertifiedHomotopyTracking

# The degree-23 Belyi polynomial. Keep the two constants fixed along both loops.
@variables x h g τ
P2 = (8*g^3 + 16*g^2 - 20*g + 20)*x^2 - (7*g^3 + 17*g^2 - 7*g + 76)*x + (-13*g^3 + 25*g^2 - 107*g + 596)
P3 = 8*(31*g^3 + 405*g^2 - 459*g + 333)*x^3 + (941*g^3 + 1303*g^2 - 1853*g + 1772)*x + (85*g^3 -
     385*g^2 + 395*g - 220)
P4 = 32*(4*g^3 - 69*g^2 + 74*g - 49)*x^4 + 32*(21*g^3 + 53*g^2 - 68*g + 58)*x^3 - 8*(97*g^3 +
     95*g^2 - 145*g + 148)*x^2 + 8*(41*g^3 - 89*g^2 - g + 140)*x + (-123*g^3 + 391*g^2 - 93*g +
     3228)
f = P2^2 * P4^4 * P3
compiled = compile_edge_homotopy([f - τ*h], [x], [h, g, τ])

# Refine the chosen root of g^4 + g^3 + 9g^2 - 10g + 8 at high precision.
g0 = big"0.549472304541888876273331" + big"0.67565033576789561392800491"*im
g0 = g0 - (g0^4 + g0^3 + 9g0^2 - 10g0 + 8)/(4g0^3 + 3g0^2 + 18g0 - 10)
tau = 2^38 * (3^17 * (47323g0^3 - 1084897g0^2 + 7751g0 - 711002) / 23^3)

bp = [0.5, g0, tau]
starts = include(joinpath(@__DIR__, "data", "mathieu_starts.jl"));
length(starts)
points = [[t, g0, tau] for t in [2+im, 2-im, -1+im, -1-im]]
# Each pair of outer vertices defines a triangle with the base vertex.
vertices = [vertex(bp, starts); vertex.(points)]
edges = build_edges(vertices, [(1,2), (2,3), (3,1), (1,4), (4,5), (5,1)])
result = solve_monodromy(compiled, vertices, edges; max_roots=23, posteriori_options=(; max_depth=16))

result.success
result.diagnostics
perms = get_permutations(23, result)
G = build_gap_group(23, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
