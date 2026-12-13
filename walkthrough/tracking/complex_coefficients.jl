using CertifiedHomotopyTracking

@variables x y
pt = [1, -1]
G = [x^2 - 1, y^2 - 1]
gamma = 0.5 + 0.5im

# Inspect the Jacobian at the starting root.
F = [(1+im)*x^2 + 3y - 4, y^2 + 3]
H = straight_line_homotopy(F, G, [x, y]; gamma)
direct = track_path(H, pt)
evaluate_H(H, input_start(direct), H.CC(0))
evaluate_Jac(H, input_start(direct), H.CC(0))
solution(direct)
evaluate_H(H, certified_region(direct), H.CC(1))

# Complex coefficient on y, then a complex constant as well.
F1 = [(1+im)*x^2 + 3im*y - 4, y^2 + 3]
H1 = straight_line_homotopy(F1, G, [x, y]; gamma)
first_path = track_path(H1, pt)
solution(first_path)

F2 = [(1+im)*x^2 + 3im*y - 4im, y^2 + 3]
H2 = straight_line_homotopy(F2, G, [x, y]; gamma)
second_path = track_path(H2, pt)
solution(second_path)

# A variable denominator stays in the circuit.
F3 = [(1+im)*x^3/y + 3im*y - 4, y^2 + 3]
H3 = straight_line_homotopy(F3, G, [x, y]; gamma)
third_path = track_path(H3, pt)
solution(third_path)
