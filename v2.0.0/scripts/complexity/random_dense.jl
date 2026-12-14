using CertifiedHomotopyTracking
using Random

n = 6
rng = MersenneTwister(42)
x = [Symbolics.variable(Symbol("x", j)) for j in 1:n]
quadratic = [x[i]*x[j] for i in 1:n for j in i:n]
basis = [1; x; quadratic]
F = [sum(randn(rng)*term for term in basis) for _ in 1:n]
G = x.^2 .- 1
H = straight_line_homotopy(F, G, x; gamma=0.5+0.5im)
starts = [collect(signs) for signs in Iterators.product(fill((-1,1), n)...)];
pt = first(starts)

tracker = prepare_tracker(H);
certifier = prepare_certifier(H);
direct = track_path(tracker, pt)
post = certify_posteriori(certifier, pt)
direct.statistics
post.statistics
solution(direct)
solution(post)

# Optional: inspect variation across all starts.
# results = [track_path(tracker, p) for p in starts]
# [r.accepted_steps for r in results if success(r)]
