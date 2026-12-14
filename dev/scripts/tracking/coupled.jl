using CertifiedHomotopyTracking

@variables w x y z

F = [
    w^2 + 1/3*x*y - z + 1//5,
    4/5*x^2 + y*z - w - 2//7,
    y^2 + z*w - x + 3//11,
    z^2 + w*x - y - 1//13,
]
G = [w^2 - 1, x^2 - 1, y^2 - 1, z^2 - 1]

H = straight_line_homotopy(F, G, [w, x, y, z]; gamma=1+im)

point = [1, -1, 1, -1]

affine = track_path(H, point)
solution(affine)
direct = track_path(H, point; chart=:projective)
direct.status
direct.statistics
solution(direct)
projective_solution(direct)
