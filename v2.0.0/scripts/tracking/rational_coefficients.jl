using CertifiedHomotopyTracking

@variables x y

F = [
    (1//2)*x^2 + (2//3)*y - 1,
    y^2 - (3//5),
]
G = [x^2 - 1, y^2 - 1]

H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im)

point = [1, 1]

direct = track_path(H, point; chart=:projective)
direct.status
direct.statistics
solution(direct)
projective_solution(direct)
