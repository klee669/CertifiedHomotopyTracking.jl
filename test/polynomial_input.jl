@testset "One polynomial input for nodes, HC and tubes" begin
    @variables x y t a b
    cc = AcbField(256)
    function check_values(input, z, time)
        sys = input.system
        v = evaluate_H(sys, z, cc(time))
        H = posteriori_hc_homotopy(input)
        out = zeros(ComplexF64, length(z))
        hc_time = sys.source.kind === :edge ? 1 - time : time
        HomotopyContinuation.evaluate!(out, H, ComplexF64.(z), hc_time)
        @test out ≈ ComplexF64.(v)
        values = [cc(0) for _ in z]
        for (i,k,e,c) in input.terms
            values[i] += c * cc(time)^k * prod(z[j]^e[j] for j in eachindex(e))
        end
        @test all(Nemo.overlaps.(values, cc.(v)))
    end

    edge = compile_edge_homotopy([x^2 - a + (1 + 2im)*y, x*y + b], [x,y], [a,b])
    sys = make_edge_system(edge, [cc(1),cc(2)], [cc(3),cc(4)])
    p = PolynomialInput(sys)
    @test p.degree == 2
    @test p.system.compiled === sys.compiled
    @test p.system.p_start[1] !== sys.p_start[1]
    sys.p_start = (cc(5), cc(6))
    @test p.system.p_start[1] == 1
    check_values(p, [cc(2),cc(3,1)], 0.25)

    direct = compile_homotopy([x^2 + (1//3)*x*t - 1], [x], t)
    q = PolynomialInput(direct, cc)
    check_values(q, [cc(2)], 0.25)
    @test Nemo.contains(real(evaluate_H(q.system, [cc(1)], cc(1))[1]), 1//3)
    @test Nemo.contains(real(evaluate_dt(q.system, [cc(1)], cc(1))[1]), 1//3)
    @test Nemo.contains(real(evaluate_Jac(q.system, [cc(1)], cc(1))[1,1]), 7//3)
    @test Nemo.contains(real(only(c for (i,k,e,c) in q.terms if k==1 && e==(1,))), 1//3)
    @test length(p.terms) == 7

    line = straight_line_homotopy([x^2-2], [x^2-1], [x]; CCRing=cc, gamma=1//3 + im)
    r = PolynomialInput(line)
    @test all(term -> term[2] in (0,1), r.terms)
    @test Nemo.contains(real(evaluate_H(r.system, [cc(0)], cc(0))[1]), -1//3)
    check_values(r, [cc(2)], 0.25)

    other = compile_homotopy([x-t], [x], t)
    @test_throws ArgumentError PolynomialInput(SpecializedHomotopy(other, cc; source=direct.source))
    @test PolynomialInput(other, cc).degree == 1
    dyadic = compile_homotopy([(3//8)*x + t], [x], t)
    @test PolynomialInput(dyadic, cc).system.compiled === dyadic
    scalar = compile_edge_homotopy([x-a], [x], [a])
    approx = cc(0.1)
    frozen = PolynomialInput(make_edge_system(scalar, [approx], [cc(1)]))
    @test isequal(only(frozen.system.p_start), approx)
    @test !Nemo.contains(real(only(frozen.system.p_start)), 1//10)
    @test_throws DimensionMismatch PolynomialInput(SpecializedHomotopy(scalar, cc))
    @test_throws ArgumentError PolynomialInput(edge, cc)
    edge6 = compile_edge_homotopy([x^2 - a^3*b^3, y - a*b], [x,y], [a,b])
    high = PolynomialInput(make_edge_system(edge6, cc.([1,2]), cc.([2,4])))
    @test (high.degree, high.time_degree) == (2,6)
    check_values(high, [cc(2),cc(3,1)], 0.25)
    @test_throws ArgumentError PolynomialInput(compile_homotopy([x+sin(t)], [x], t), cc)
    @test_throws DimensionMismatch PolynomialInput(compile_homotopy([x+y+t], [x,y], t), cc)
    @test_throws ArgumentError PolynomialInput(compile_homotopy([x+t], [x], t; projective=true), cc)
end

@testset "Shared coefficient basis on a large parameter edge" begin
    @variables x y b
    params = [Symbolics.variable(Symbol("c", i)) for i in 1:64]
    basis = (x + 2*y)^2
    F = [sum(params[2i-1]*basis + params[2i]*x for i in r) + b
         for r in (1:16, 17:32)]
    cp = compile_edge_homotopy(F, [x,y], params; const_vars=[b])
    for direction in (1, -1)
        start = collect(1:64)
        stop = start .+ direction
        sys = make_edge_system(cp, start, stop, [3])
        plan = prepare_certifier(sys)
        C = sys.CC
        z = [C(2,1), C(1,-1)]
        s = z[1] + 2*z[2]
        t = C(1//4)
        a = [sum(start[r]) + 16*direction*t for r in (1:2:31, 33:2:63)]
        expected = [v*s^2 + (v+16)*z[1] + 3 for v in a]
        jac = hcat([2*v*s + v+16 for v in a], [4*v*s for v in a])
        dt = fill(16*direction*(s^2+z[1]), 2)
        for model in (sys, plan.node_system)
            @test evaluate_H(model,z,t) == expected
            @test evaluate_Jac(model,z,t) == jac
            @test evaluate_dt(model,z,t) == dt
        end
        values = [C(0), C(0)]
        for (row,k,e,c) in plan.input.terms
            values[row] += c*t^k*z[1]^e[1]*z[2]^e[2]
        end
        @test values == expected
    end
end
