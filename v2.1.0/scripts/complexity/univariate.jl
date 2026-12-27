using CertifiedHomotopyTracking

# The positive root moves from 1 to sqrt(m) along the real axis.
@variables x
m = 10_000
H = straight_line_homotopy([x^2-m], [x^2-1], [x]; gamma=1)
pt = [1]
direct = track_path(H, pt)
post = certify_posteriori(H, pt)

solution(direct)
solution(post)
direct.statistics
post.statistics
direct.accepted_steps / (sqrt(m)-1)
post.total_boxes / (sqrt(m)-1)
