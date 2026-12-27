using CertifiedHomotopyTracking

@variables x y

F = [x^2 + y^2 - 2, x*y - 1//2]
G = [x^2 - 1, y^2 - 1]

H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im)

rough_point = [1.0+1e-11, 1.0-1e-11]

direct = track_path(H, rough_point; chart=:projective)
direct.status
direct.statistics
solution(direct)
projective_solution(direct)
input_start(direct)
refined_start(direct)
