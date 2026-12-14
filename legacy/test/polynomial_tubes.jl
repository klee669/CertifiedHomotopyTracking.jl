@testset "Polynomial tube candidates" begin
    CH = CertifiedHomotopyTracking
    @variables x y z u t
    C = AcbField(256)
    plan_for(F, xs) = CH.TubePlan(PolynomialInput(compile_homotopy(F, xs, t), C))
    function node(plan, time, point)
        result = CH._certify_trace_node(plan.input.system,
            (; t=big(time)//1, x=C.(point)); node_refinement_radius=1e-8,
            tau=0.125, diagnostics=nothing, compact=true)
        @test result !== nothing
        return result
    end

    @testset "Linear system, internal nodes and plan isolation" begin
        line = plan_for([x-t], [x])
        a, b = node(line, 0, [0]), node(line, 1, [1])
        mid = node(line, 1//2, [1//2])
        @test Nemo.contains(real(CH._tube_time(C, 1//3)), 1//3)
        first = CH.tube_candidate(line, a, b, [mid])
        @test first.ok && first.g == 2 && isempty(first.chosen)
        @test first.r == [2.0002e-8]
        @test_throws ArgumentError CH.tube_candidate(line, b, a)
        @test_throws ArgumentError CH.tube_candidate(line, a, b, [b])
        bad = (; t=a.t, x=a.x, radius=a.radius, A=a.A, v=AcbFieldElem[])
        @test_throws ArgumentError CH.tube_candidate(line, bad, b)

        other = plan_for([x^2-1], [x])
        c, d = node(other, 0, [1]), node(other, 1, [1])
        @test CH.tube_candidate(other, c, d).ok
        wrong_branch = node(other, 1//2, [-1])
        rejected = CH.tube_candidate(other, c, d, [wrong_branch])
        @test !rejected.ok && only(rejected.fl) > 2
        # Endpoints are individually regular; their interpolant crosses x=0.
        singular_sample = CH.tube_candidate(other, c, node(other, 1, [-1]))
        @test !singular_sample.ok && isempty(singular_sample.r)
        repeated = CH.tube_candidate(line, a, b, [mid])
        @test repeated.ok && repeated.r == first.r && repeated.fl == first.fl
    end

    @testset "A proposal is not a certificate" begin
        # The partial model for H = x + 1000x^3 has zero defect at x=0.
        # The full bound must still reject r=0.1 (1000r^3 > r).
        plan = plan_for([x + 1000x^3], [x])
        a, b = node(plan, 0, [0]), node(plan, 1, [0])
        p, T = CH._tube_curve(plan, a, b)
        work = CH._TubeWork(plan, p, T)
        Q = CH._quadratic_inverse(plan, p, T, a, b)
        R = plan.input.system.RR
        Y, D = [R(0)], fill(R(0),1,1)
        K = fill(R(0), 1, length(plan.betas))
        ids = plan.quadratic
        partial = CH._RadiusModel(Y, D, plan.betas[ids], view(K,:,ids))
        fl = [0.1]
        r = CH.propose_radius(partial, fl)
        @test only(r) > only(fl)
        @test !applicable(CH.validate_radius, partial, fl, r)
        full = CH._FullTubeBound(plan, work, p, Q, Y, D, K)
        @test !CH.validate_radius(full, fl, r)
        @test CH.validate_radius(full, [1e-4], [1e-3])
        @test !CH.validate_radius(full, [1e-3], [1e-3])
        @test !CH.validate_radius(full, fl, [Inf])
    end

    @testset "Cubic inverse rescues the quadratic trial" begin
        # J = I - 8tS, where S^4 = 0. The exact inverse is cubic.
        plan = plan_for([x-8t*y, y-8t*z, z-8t*(u-x), u-8t*y], [x,y,z,u])
        a, b = node(plan, 0, zeros(4)), node(plan, 1, zeros(4))
        result = CH.tube_candidate(plan, a, b)
        @test result.ok && result.g == 3
        @test all(result.r .> result.fl)
    end

    @testset "Archived coupled example" begin
        f = 18x^2 - 48x^3 + 54x^4 - 36x^5 + 12x^6
        plan = plan_for([x-t, 5y+5y^2+f], [x,y])
        a, b = node(plan, 0, [0,0]), node(plan, 1, [1,0])
        result = CH.tube_candidate(plan, a, b)
        @test result.ok && result.g == 2
        @test result.r ≈ [2.0002e-8, 0.40203087942639476] rtol=1e-13
    end
end
