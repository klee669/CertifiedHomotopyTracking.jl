using CertifiedHomotopyTracking

# Use n = 3, 5, 6 or 9. The unknowns are indexed from 0 to n-1.
n = 6
x = [Symbolics.variable(Symbol("x", j)) for j in 0:n-1]
normalization = x[1] + 2*sum(x[2:end]) - 1
quadratics = [
    sum(x[abs(j)+1]*x[abs(i-j)+1] for j in i-n+1:n-1) - x[i+1]
    for i in 0:n-2
]
F = [normalization; quadratics]
G = [x[1]-1; x[2:end].^2 .- 1]
H = straight_line_homotopy(F, G, x; gamma=0.5+0.5im)

# Each of the last n-1 coordinates is a sign. Inspect one start first.
starts = [Int[1, signs...] for signs in Iterators.product(fill((-1,1), n-1)...)];
pt = first(starts)
input = CircuitInput(H);
tracker = prepare_tracker(input);
certifier = prepare_certifier(input);

direct = track_path(tracker, pt)
direct.statistics
projected = track_path(input, pt; chart=:projective)
projected.statistics
post = certify_posteriori(certifier, pt)
post.statistics
solution(post)

# Optional: run the entire start fiber with the prepared certifier.
# results = [certify_posteriori(certifier, p) for p in starts]
# count(success, results)
