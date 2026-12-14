@testset "Polynomial tubes with nonlinear time" begin
    CH = CertifiedHomotopyTracking
    @variables x y t
    C = AcbField(128)

    # Highest possible degree 3*3 + 6 + 3 after shift and preconditioning.
    F = [(1+t^2+t^6)*x^2*y - 1, y - t^4*x]
    input = CircuitInput(compile_homotopy(F, [x,y], t), C)
    @test input isa PolynomialInput && input.time_degree == 6
    plan = TubePlan(input)
    v, P = plan.v, plan.ring
    p, q, T = 1+v^3, 2-v^3, 1+2v
    work = CH._TubeWork(plan, [p,q], T)
    for (s, (i,j)) in pairs(plan.betas)
        a = i <= 2 && j <= 1 ? (1+T^2+T^6)*binomial(2,i)*p^(2-i)*q^(1-j) : P()
        (i,j) == (0,0) && (a -= 1)
        b = (i,j) == (0,0) ? q-T^4*p : (i,j) == (0,1) ? P(1) : (i,j) == (1,0) ? -T^4 : P()
        @test CH._raw_column!(plan,work,s) == [a,b]
    end
    top = v^3 * (1+T^2+T^6)*p^2*q
    @test Nemo.degree(top) == 18
    @test CH._bernstein_upper(plan,top,work.bern) >= abs(Nemo.evaluate(top,C(1)))

    line = PolynomialInput(compile_homotopy([x-1-t^2], [x], t), C)
    chart = CH._chart_plan(line,2).node_system
    # X=1 chart: 1 - (1+t^2) X0.
    @test only(evaluate_H(chart,[C(2)],C(1//2))) == C(-3//2)
    @test only(evaluate_Jac(chart,[C(2)],C(1//2))) == C(-5//4)
    @test only(evaluate_dt(chart,[C(2)],C(1//2))) == C(-2)
    tr = (; success=true, trace=[(;t=s,x=ComplexF64[1+s^2]) for s in 0:0.125:1])
    post = certify_posteriori(line,[1]; trace=tr, chart=:affine)
    @test post.success && post.method === :rouche && all(post.links)
    io = IOBuffer()
    save_certificate(post,io)
    check = verify_certificate(line,[1],seekstart(io))
    @test check.success && check.tubes == post.total_boxes && check.links == length(post.links)
    for path in (certify_projective_posteriori(line,[1]; trace=tr, projective_chart=2),
                 track_path(line,[1]; chart=:projective, precision=128))
        @test path.success
        @test Nemo.contains(real(only(certified_region(path))),2)
    end

    # H(0,t) vanishes identically but J vanishes at t=1/2. Replacing
    # t^2 with t would falsely turn this into the constant Jacobian 1.
    singular = PolynomialInput(compile_homotopy([(1-4t+4t^2)*x],[x],t),C)
    pair = (;success=true,trace=[(;t=s,x=ComplexF64[0]) for s in (0.0,1.0)])
    @test !certify_posteriori(singular,[0]; trace=pair, chart=:affine, max_depth=0).success
end
