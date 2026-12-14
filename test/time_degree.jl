@testset "Polynomial tubes with nonlinear time" begin
    CH = CertifiedHomotopyTracking
    @variables x y t
    C = AcbField(128)

    # Highest possible degree 3*3 + 6 + 3 after shift and preconditioning.
    F = [(1+t^2+t^6)*x^2*y - 1, y - t^4*x]
    input = CircuitInput(compile_homotopy(F, [x,y], t), C)
    @test input isa PolynomialInput && input.time_degree == 6
    plan = prepare_certifier(input)
    @test plan isa TubePlan
    @test length(plan.betas) == binomial(2 + input.degree, 2)
    v, P = plan.v, plan.ring
    p, q, T = 1+v^3, 2-v^3, 1+2v
    work = CH._TubeWork(plan, [p,q], T)
    for (s, (i,j)) in pairs(plan.betas)
        a = i <= 2 && j <= 1 ? (1+T^2+T^6)*binomial(2,i)*p^(2-i)*q^(1-j) : P()
        (i,j) == (0,0) && (a -= 1)
        b = (i,j) == (0,0) ? q-T^4*p : (i,j) == (0,1) ? P(1) : (i,j) == (1,0) ? -T^4 : P()
        @test CH._raw_column!(plan,work,s) == [a,b]
    end
    # A higher time degree must not bypass the shared spatial shift.
    @test CH._raw_column!(plan,work,1) === work.columns[1]
    @test CH._tail_upper!(plan,work,[p,q]) === CH._tail_upper!(plan,work,[p,q])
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

@testset "High time powers in optimized polynomial evaluators" begin
    CH = CertifiedHomotopyTracking
    @variables x y t a
    C = AcbField(128)
    h = a^6 * (x^2 + y^2)
    compiled = compile_edge_homotopy([x*h + y, y*h - x], [x,y], [a])
    input = CircuitInput(make_edge_system(compiled,[C(2)],[C(3)]))
    plan = prepare_certifier(input)
    @test plan isa TubePlan && plan.input.time_degree == 6
    @test plan.node_system !== input.system
    @test isnothing(CH._chart_time_slots(filter(r -> r[2] <= 1, input.terms)))
    @test CH._chart_time_slots(input.terms).powers == collect(2:6)
    for f in (evaluate_H, evaluate_Jac, evaluate_dt)
        point = [C("0.5 +/- 0.01"),C(1,2)]
        @test all(isequal.(f(input.system,point,C(0.25)),f(plan.node_system,point,C(0.25))))
    end

    # X=1 chart. Compare cached powers to a direct expansion of each
    # specialized monomial, including the full Tail4 remainder.
    terms = CH._chart_terms(input,2)
    sys = CH._chart_system(C,terms)
    function reference(z,u)
        H, J, dt = [zero(u) for _ in 1:2], [zero(u) for _ in 1:2, _ in 1:2], [zero(u) for _ in 1:2]
        function monomial(c,k,b)
            v = u isa CH.Tail4 ? CH._tail_scalar(u,c) : C(c)
            k > 0 && (v *= u^k)
            for i in 1:2
                b[i] > 0 && (v *= z[i]^b[i])
            end
            v
        end
        for (i,k,b,c) in terms
            H[i] += monomial(c,k,b)
            k > 0 && (dt[i] += monomial(c*k,k-1,b))
            for j in 1:2
                b[j] == 0 && continue
                J[i,j] += monomial(c*b[j],k,Base.setindex(b,b[j]-1,j))
            end
        end
        (H,J,dt)
    end
    same(a,b) = a isa CH.Tail4 ? isequal(a.c,b.c) && isequal(a.d,b.d) : isequal(a,b)
    for s in (0.125,0.75)
        jet = CH.Tail4((C(s),C(1),C(0),C(0),C(0)),C("0 +/- 0.125"))
        for u in (C(s),jet)
            z = [u+1,u-2]
            for (f,ref) in zip((evaluate_H,evaluate_Jac,evaluate_dt),reference(z,u))
                @test all(same.(f(sys,z,u),ref))
            end
        end
    end
end

@testset "Independent replay reuses powers only within a tube" begin
    CH = CertifiedHomotopyTracking
    C = AcbField(128)
    P, v = Nemo.polynomial_ring(C, "v"; cached=false)
    S, (u, a, b) = Nemo.polynomial_ring(C, ["u","a","b"]; cached=false)
    equations = [(1+u+u^6)*a*b + u^6*a, u^6*b + u^2]
    p, q = 1+v^3, 2-v^3
    for T in (v, 1+2v, v)
        columns = CH._replay_columns(equations, (;p=[p,q], T), P, Val(2))
        f = 1+T+T^6
        @test columns[(0,0)] == [f*p*q+T^6*p, T^6*q+T^2]
        @test columns[(1,0)] == [f*q+T^6, P()]
        @test columns[(0,1)] == [f*p, T^6]
        @test columns[(1,1)] == [f, P()]
    end
end
