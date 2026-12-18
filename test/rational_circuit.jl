function check_rational_paths(CH, finite, pole, coupled, curved, hit)
    samples(f, grid) = (; success=true,
        trace=[(; t=s, x=ComplexF64[f(s)...]) for s in grid])
    tr = samples(s -> [s], 0:1//8:1)
    @test CH.certify_posteriori(finite, [0]; trace=tr).node_policy === :lazy
    for policy in (:lazy, :eager)
        result = CH.certify_posteriori(finite, [0]; trace=tr, node_policy=policy)
        @test result.success && result.method === :rouche_circuit
        @test result.counts.accepted > 1 && result.counts.splits == 0
        @test all(result.links) && length(result.links) == result.counts.accepted-1
        @test all(e -> all(e.bounds .< e.r) && all(e.r .> e.fl), result.tubes)
        @test Nemo.contains(real(only(CH.certified_region(result))), 1)
        @test_throws ArgumentError CH.save_certificate(result, IOBuffer())
    end
    @test CH.certify_posteriori(finite, [1]; trace=tr).status === :start_mismatch
    # Endpoints solve the equation. The curve through them hits a denominator
    # zero at t=1/3, which is not a node or an inverse interpolation site.
    pair = samples(s -> [s], [0,1])
    failed = CH.certify_posteriori(pole, [0]; trace=pair, max_depth=0)
    @test !failed.success && failed.status === :max_depth
    @test isempty(CH.certified_region(failed))
    @test !CH.certify_posteriori(pole, [0]; trace=pair, max_depth=2).success
    @test !CH.certify_posteriori(hit, [0]; trace=tr).success
    tr1 = samples(s -> [4/(2-s)-2], 0:1//8:1)
    branch = CH.certify_posteriori(curved, [0]; trace=tr1)
    @test branch.success && all(branch.links)
    @test Nemo.contains(real(only(CH.certified_region(branch))), 2)
    tr2 = samples(s -> [s, 1+s], 0:1//8:1)
    path = CH.certify_posteriori(coupled, [0,1]; trace=tr2)
    @test path.success && all(path.links)
    @test all(Nemo.contains.(real.(CH.certified_region(path)), [1,2]))
end

function check_circuit_tail(CH, C)
    P, z = Nemo.polynomial_ring(C,"z"; cached=false)
    R = parent(real(C(0)))
    a = CH._CircuitJet(z, [P(1)], R(0))
    # a^11 loses its center term in time, its linear coefficient is
    # 11 z^10 and the discarded transverse powers weigh 2^11-12.
    f = a^11
    @test iszero(f.center)
    @test Nemo.contains(Nemo.coeff(only(f.linear),10), 11)
    @test Nemo.contains(f.error, 2^11-11)
    @test_throws CH._UnresolvedInverse inv(1+a)
    @test_throws CH._UnresolvedInverse inv(1+CH._CircuitJet(P(), [P(1)], R(0)))
    @test CH._circuit_norm((3+a)^(-1)) < 2
end

@testset "Automatic circuit input selection" begin
    @variables x t a
    C = AcbField(128)
    cp = compile_homotopy([x^2-1-t], [x], t)
    auto = CircuitInput(cp,C)
    old = PolynomialInput(cp,C)
    @test auto isa CircuitInput{1} && auto isa PolynomialInput
    @test isequal(auto.terms, old.terms)
    @test auto.system.compiled === cp
    @test TubePlan(auto) isa TubePlan
    tr = (; success=true,trace=[(; t=s,x=ComplexF64[sqrt(1+s)]) for s in 0:0.125:1])
    ra,rb = (certify_posteriori(p,[1];trace=tr) for p in (auto,old))
    @test ra.success && rb.success && ra.method == rb.method == :rouche
    @test ra.links == rb.links && ra.counts == rb.counts
    @test isequal([e.r for e in ra.attempts],[e.r for e in rb.attempts])
    @test all(isequal.(ra.endpoint_region,rb.endpoint_region))
    q = CircuitInput(compile_homotopy([x+(1//3)*t],[x],t),C)
    @test q isa PolynomialInput
    @test Nemo.contains(real(only(evaluate_H(q.system,[C(0)],C(1)))),1//3)
    edge = compile_edge_homotopy([x-a],[x],[a])
    @test CircuitInput(make_edge_system(edge,[C(1)],[C(2)])) isa PolynomialInput
    @test_throws ArgumentError CircuitInput(edge,C)
    r = CircuitInput(compile_homotopy([x-1-t^2],[x],t),C)
    @test r isa PolynomialInput && r.time_degree == 2
    tr2=(;success=true,trace=[(;t=s,x=ComplexF64[1+s^2]) for s in 0:0.125:1])
    @test certify_posteriori(r,[1];trace=tr2).success
    @test !(CircuitInput(compile_homotopy([x/(2-t)-1],[x],t),C) isa PolynomialInput)
end

@testset "Affine Rouché circuits" begin
    CH = CertifiedHomotopyTracking
    @variables x y t
    C = AcbField(128)
    raw = compile_homotopy([(x-t)/(2+x)], [x], t)
    @test_throws ArgumentError PolynomialInput(raw, C)
    finite = CircuitInput(raw, C)
    pole = CircuitInput(compile_homotopy([(x-t)/(1-3x)], [x], t), C)
    coupled = CircuitInput(compile_homotopy([(x-t)/(2+y), (y-1-x)*(3+x)^(-1)], [x,y], t), C)
    curved = CircuitInput(compile_homotopy([1/(2+x)-(2-t)*(1//4)], [x], t), C)
    hit = CircuitInput(compile_homotopy([(x-t)/(1-2x)], [x], t), C)
    check_rational_paths(CH, finite, pole, coupled, curved, hit)
    check_circuit_tail(CH, C)
    @test_throws ArgumentError CircuitInput(compile_homotopy([x+sin(t)], [x], t), C)
    auto = certify_posteriori(finite, [0])
    @test auto.success
    @test first(auto.hc_trace.trace).x == ComplexF64[0]
    @test all(auto.links) && length(auto.links) == auto.counts.accepted - 1
    @test Nemo.contains(real(only(CH.certified_region(auto))), 1)
    @test !certify_posteriori(pole, [0]; max_depth=1).success
    failed = (; success=false, trace=NamedTuple[])
    @test certify_posteriori(finite, [0]; trace=failed).status === :hc_failed
end
