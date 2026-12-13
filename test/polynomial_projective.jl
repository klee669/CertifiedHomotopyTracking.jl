function check_projective_paths(CH, C, line, pole, branches, coupled)
    samples(f, grid) = (; success=true,
        trace=[(; t=s, x=ComplexF64[f(s)...]) for s in grid])
    tr = samples(s -> [8s], 0:1//16:1)
    affine = certify_posteriori(line, [0]; trace=tr)
    fixed = certify_projective_posteriori(line, [0]; trace=tr, projective_chart=1)
    @test fixed.success && fixed.affine_certified && fixed.switches == 0
    @test fixed.counts == affine.counts && fixed.links == affine.links
    @test [(e.b.t,e.r) for e in fixed.tubes] == [(e.b.t,e.r) for e in affine.tubes]
    cached = CH.TubePlan(line)
    @test certify_posteriori(cached, [0]; trace=tr).method === :rouche
    @test_throws ArgumentError certify_posteriori(cached, [0]; trace=tr, certification_chart=:bad)

    for policy in (:eager, :lazy)
        path = certify_projective_posteriori(line, [0]; trace=tr, node_policy=policy)
        @test path.success && path.method === :rouche_projective
        @test path.switches == 1 && unique(path.charts) == [1,2]
        @test path.affine_certified && path.endpoint_chart == 2
        @test Nemo.contains(real(only(certified_region(path))), 8)
        @test Nemo.contains(real(only(path.chart_endpoint_region)), 1//8)
        @test all(path.links) && length(path.links) == path.counts.accepted-1
        @test path.counts.trials == path.counts.accepted + path.counts.rejected
        @test path.counts.trials == length(path.attempts)
        strict = certify_posteriori(cached, [0]; trace=tr, certification_chart=:projective,
                                    node_policy=policy)
        @test strict.success && strict.affine_certified && strict.method === :rouche_projective
        @test strict.charts == path.charts && strict.links == path.links && strict.counts == path.counts
        @test [(a.a.t,a.b.t,a.r,a.ok) for a in strict.attempts] ==
              [(a.a.t,a.b.t,a.r,a.ok) for a in path.attempts]
        @test_throws ArgumentError save_certificate(path, IOBuffer())
    end
    @test certify_projective_posteriori(line, [1]; trace=tr).status == :start_mismatch
    bad = certify_projective_posteriori(line, [0]; trace=tr, projective_chart=2)
    @test bad.status === :chart_denominator && isempty(certified_region(bad))
    @test_throws ArgumentError certify_projective_posteriori(line, [0]; trace=tr, projective_chart=3)
    @test_throws ArgumentError certify_projective_posteriori(line, [0]; trace=tr, projective_chart=true)
    nonfinite = samples(s -> [s == 0 ? 0 : Inf], [0,1])
    @test certify_projective_posteriori(line, [0]; trace=nonfinite).status === :nonfinite_trace
    @test_throws DimensionMismatch certify_projective_posteriori(line, [0,0]; trace=tr)
    failed = certify_projective_posteriori(line, [0]; trace=(;success=false, trace=[]))
    @test failed.status === :hc_failed && !failed.affine_certified

    # An affine endpoint exists on both sides of the pole, but not at t=1/2.
    tr = samples(s -> [inv(1-2s)], [0,1//4,3//4,1])
    path = certify_projective_posteriori(pole, [1]; trace=tr, projective_chart=2, max_depth=0)
    @test path.success && !path.affine_certified && path.counts.splits == 0
    @test only(solution(path)) ≈ -1
    @test all(path.links)
    strict = certify_projective_posteriori(pole, [1]; trace=tr, projective_chart=2,
                                            require_affine=true, max_depth=1)
    @test !strict.success && !strict.affine_certified && isempty(certified_region(strict))
    @test strict.status == :max_depth && strict.counts.splits == 1
    auto = certify_posteriori(pole, [1]; trace=tr, certification_chart=:projective, max_depth=1)
    @test !auto.success && isempty(certified_region(auto))
    @test !certify_posteriori(pole, [1]; trace=tr, max_depth=0).success

    # In chart 2, (u,y)=(X0/X1,X2/X1): mixed degrees two and one.
    sys = CH._chart_plan(coupled, 2).node_system
    z = [C(2),C(3)]
    @test evaluate_H(sys, z, C(1)) == [C(-17),C(0)]
    @test evaluate_Jac(sys, z, C(1)) == C.([-21 2; -1 1])
    @test evaluate_dt(sys, z, C(1)) == [C(0),C(-2)]
    grid = 0:1//8:1
    tr = samples(s -> begin
        a = (sqrt(25-4Float64(s))-1)/2
        [a,a+s]
    end, grid)
    path = certify_projective_posteriori(coupled, [2,2]; trace=tr, projective_chart=3)
    @test path.success && all(path.links) && path.affine_certified
    @test solution(path) ≈ last(tr.trace).x

    # A change of coordinates cannot connect different roots at equal time.
    plan = CH.TubePlan(branches)
    other = CH._chart_plan(branches, 2)
    s = big(1)//2
    left = (; b=CH._tube_node(plan, s, [C(1)]), chart=1)
    right(z) = (; a=CH._tube_node(other, s, [C(z)]), chart=2)
    @test CH._projective_link(left, right(1))
    @test !CH._projective_link(left, right(-1))
end

@testset "Projective polynomial tubes" begin
    CH = CertifiedHomotopyTracking
    C = AcbField(128)
    @variables x y t
    line = PolynomialInput(compile_homotopy([x-8t], [x], t), C)
    pole = PolynomialInput(compile_homotopy([(1-2t)*x-1], [x], t), C)
    branches = PolynomialInput(compile_homotopy([x^2-1], [x], t), C)
    coupled = PolynomialInput(compile_homotopy([x^2+y-6, y-x-t], [x,y], t), C)
    check_projective_paths(CH, C, line, pole, branches, coupled)
    live = certify_projective_posteriori(TubePlan(coupled), [2,2]; projective_chart=3,
                                         require_affine=true)
    @test live.hc_trace.success && live.success && all(live.links)
end
