using CertifiedHomotopyTracking

@variables x y
F = [
    x^3/y + y - 1,
    x*y - 1//3,
]
G = [x^2 - 1, y^2 - 1]

H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im)

point = [1, 1]

direct = track_path(H, point)
direct.status
direct.statistics
solution(direct)
certified_region(direct)

post = certify_posteriori(H, point)
post.status
post.statistics
solution(post)
