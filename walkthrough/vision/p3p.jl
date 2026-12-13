using CertifiedHomotopyTracking
using Random

# The three unknowns are distances along the three viewing rays.
@variables l1 l2 l3 q11 q12 q13 q21 q22 q23 q31 q32 q33 s1 s2 s3 t1 t2 t3
q = [[q11,q12,q13], [q21,q22,q23], [q31,q32,q33]]
s = [s1, s2, s3]
t = [t1, t2, t3]
u = [s[i]^2 + t[i]^2 for i in 1:3]
l = [l1, l2, l3]
point_pairs = [(1,2), (1,3), (2,3)]

# Multiply each distance equation by its stereographic denominators.
F = [
    (1+u[i])*(1+u[j]) * (l[i]^2 + l[j]^2 - sum((q[i] .- q[j]).^2)) -
    2*l[i]*l[j]*((1-u[i])*(1-u[j]) + 4*(s[i]*s[j]+t[i]*t[j]))
    for (i,j) in point_pairs
]
params = [q11,q12,q13,q21,q22,q23,q31,q32,q33,s1,s2,s3,t1,t2,t3]
compiled = compile_edge_homotopy(F, l, params)

bp = [
    0.270068+0.532815im, 0.129503+0.548293im, 0.729218+0.155703im, 0.460448+0.958873im,
    0.328835+0.775259im, 0.905749+0.894876im, 0.134297+0.167251im, 0.631094+0.501936im,
    0.665883+0.424237im, -2.03834+0.958792im, -0.188008-0.382981im, -0.175895-0.311196im,
    2.16464+3.20521im, 0.717423+1.54981im, 0.92379+1.40997im
]
x0 = [1.87511+1.49219im, 2.80363+2.17955im, 2.50678+1.50539im]
rng = MersenneTwister(1)
points = [[cis(2pi*rand(rng)) for _ in bp] for _ in 1:3];
vertices = [vertex(bp, x0); vertex.(points)]
result = solve_monodromy(compiled, vertices; max_roots=8, posteriori_options=(; max_depth=16))

result.success
[length(v.solutions) for v in vertices]
perms = get_permutations(8, result)
G = build_gap_group(8, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
