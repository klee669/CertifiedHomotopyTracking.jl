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

# An exact ED solution for the data (1/4, 0, 3/2).
bp = [1//4, 0, 3//2]
pt = [1, 0, 1, 1//4]
rng = MersenneTwister(1)
target = [cis(2pi*rand(rng)) for _ in bp]
H = make_edge_system(compiled, bp, target)
input = CircuitInput(H);

# Compare the same parameter segment with and without chart changes.
affine = track_path(input, pt; chart=:affine)
projected = track_path(input, pt; chart=:projective)
affine.statistics
projected.statistics
solution(affine)
solution(projected)
post = certify_posteriori(input, pt; max_depth=20)
post.certification_chart
post.statistics
solution(post)
