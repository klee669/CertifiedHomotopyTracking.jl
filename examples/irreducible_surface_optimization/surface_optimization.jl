using CertifiedHomotopyTracking
using Random

# ED critical points on z^4 = (x^2 + y^2)^3.
@variables x y z λ u1 u2 u3
s = x^2 + y^2
F = [
    2*(x-u1) - 6*λ*s^2*x,
    2*(y-u2) - 6*λ*s^2*y,
    2*(z-u3) + 4*λ*z^3,
    z^4 - s^3,
]
compiled = compile_edge_homotopy(F, [x, y, z, λ], [u1, u2, u3])

# Start with one approximate solution in the first fiber.
bp = [0.09868+0.675389im, 0.423238+0.713082im, 0.592351+0.144969im]
x0 = [1.23836-0.422501im, 1.19574-1.0474im, 2.08916+1.85256im, -0.0126777+0.0505892im]

# Change the seed here. Recreate the vertices before each solve.
rng = MersenneTwister(1)
points = [[cis(2pi*rand(rng)) for _ in 1:3] for _ in 1:4];
vertices = [vertex(bp, x0); vertex.(points)]
result = solve_monodromy(compiled, vertices; max_roots=8, posteriori_options=(; max_depth=20))

# Inspect one fiber and one edge, then the group on eight sheets.
result.success
[length(v.solutions) for v in vertices]
vertices[1].solutions
result.edges[1].correspondence12
perms = get_permutations(8, result)
G = build_gap_group(8, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
