using CertifiedHomotopyTracking

@variables x y z

F = [
    0.37*x^3 - 0.21*x*y + 0.48*z^2 + y - 1,
    -0.15*y^3 + 0.62*x*z + 0.18*x^2 - z + 0.25,
    0.41*z^3 + 0.12*x*y*z - 0.77*y + x - 0.5,
]
G = [x^3 - 1, y^3 - 1, z^3 - 1]

H = straight_line_homotopy(F, G, [x, y, z]; gamma=0.5+0.5im)

point = [1, 1, 1]

direct = track_path(H, point; chart=:projective)
direct.status
direct.statistics
solution(direct)
projective_solution(direct)
