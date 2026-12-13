using CertifiedHomotopyTracking
using LinearAlgebra
using Random

# The two image planes have five corresponding points each.
@variables X Y Z
@variables x11 x21 x31 x41 x51 x12 x22 x32 x42 x52
@variables y11 y21 y31 y41 y51 y12 y22 y32 y42 y52
params = [x11,x21,x31,x41,x51,x12,x22,x32,x42,x52,y11,y21,y31,y41,y51,y12,y22,y32,y42,y52]
x = [[params[i], params[i+5], 1] for i in 1:5]
y = [[params[i+10], params[i+15], 1] for i in 1:5]

# Scaled rotation, mapping the second camera frame into the first.
R = [
    (1+X^2-Y^2-Z^2)  2*(X*Y+Z)      2*(X*Z-Y)
    2*(X*Y-Z)        (1-X^2+Y^2-Z^2) 2*(Y*Z+X)
    2*(X*Z+Y)        2*(Y*Z-X)       (1-X^2-Y^2+Z^2)
]
a, b = x[1], x[2]
A, B = y[1], y[2]
F = [
    dot(cross(a,R*A),x[i]) * dot(b,R*cross(B,y[i])) -
    dot(a,R*cross(A,y[i])) * dot(cross(b,R*B),x[i])
    for i in 3:5
]
compiled = compile_edge_homotopy(F, [X,Y,Z], params)

# Twenty approximate solutions at the reference camera pair.
bp = [
    0.831187-0.555993im, -0.077487+0.996993im, -0.031994-0.999488im, 0.019587+0.999808im,
    0.949892-0.312579im, -0.881637+0.471928im, 0.203765+0.97902im, -0.819274+0.573402im,
    -0.973777-0.227505im, -0.972427-0.233208im, 0.192661-0.981265im, -0.856378-0.516349im,
    0.296842-0.954927im, 0.525122-0.851027im, -0.999761-0.021852im, -0.679705-0.733486im,
    -0.583596+0.812044im, 0.875249+0.483673im, 0.43059-0.902548im, 0.438152+0.898901im
]
starts = include(joinpath(@__DIR__, "data", "five_point_starts.jl"));
first(starts)
rng = MersenneTwister(1)
# Move only image points x[3:5]. Each equation is affine in these data.
moving = [3, 4, 5, 8, 9, 10]
points = [[j in moving ? cis(2pi*rand(rng)) : bp[j] for j in eachindex(bp)] for _ in 1:3]
# To vary both cameras instead, use the following (slower) choice:
# points = [[cis(2pi*rand(rng)) for _ in bp] for _ in 1:3];
vertices = [vertex(bp, starts); vertex.(points)]
result = solve_monodromy(compiled, vertices; max_roots=20, posteriori_options=(; max_depth=16))

result.success
[length(v.solutions) for v in vertices]
perms = get_permutations(20, result)
G = build_gap_group(20, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
