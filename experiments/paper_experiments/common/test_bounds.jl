using Test
include("higher_order_predictor.jl")

@testset "Paper step bounds" begin
    CC = AcbField()
    @test _box_operator_bound([CC(1) CC(1,1); CC(0) CC(0)]) >= 3
    @test _box_operator_bound([CC(1) CC(1,1); CC(0) CC(0)]) ≈ 3
    R, (x, y) = CC["x", "y"]
    _, t = R["t"]
    H = [(1+t)*x^3-1, y-1+zero(t)]
    point = [CC(1), CC(1)]
    A = inv(evaluate_matrix(jac(_system_at(H, 0)), point))
    for q in (1, 3, 6)
        coeffs = _predictor_coefficients(H, 0, point, A, q)
        M = _M_norms(H, 0, point, 0.01, A, coeffs)
        @test length(M) == 2*q + 1
        @test M[end] > 0
        q == 1 && @test M[3] ≈ 1/9
    end
    @test_throws ErrorException _bounded_step(0.5, eps(0.5)/4)
    @test _bounded_step(0.75,0.25) == (1.0,0.25)
end
