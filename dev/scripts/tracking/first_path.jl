using CertifiedHomotopyTracking

@variables x y
F = [x^2 + 3y - 4, y^2 + 3]
G = [x^2 - 1, y^2 - 1]
H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im)
pt = [1, -1]

# Certify each step during tracking.
direct = track_path(H, pt)
direct.status
direct.statistics
solution(direct)
certified_region(direct)

# Certify an entire numerical trace after tracking.
post = certify_posteriori(H, pt)
post.status
post.statistics
solution(post)
certified_region(post)
