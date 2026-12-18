@testset "Coarsened polynomial paths" begin
    CH = CertifiedHomotopyTracking
    @variables x t p
    C = AcbField(128)
    line = PolynomialInput(compile_homotopy([x-t], [x], t), C)
    sample(s, z) = (; t=s, x=ComplexF64[z])
    trace(points...) = (; success=true, trace=collect(points))
    grid = [k//16 for k in 0:16]
    tr = trace((sample(s,s) for s in grid)...)
    @test CH._nearest_future_node(grid, 1, 3//32) == 2
    @test CH._nearest_future_node(grid, 1, 1//32) == 2

    @testset "Node evaluator ownership" begin
        @variables y
        expr = x^2 + y^2
        compiled = compile_edge_homotopy([p*x*expr + y, p*y*expr - x], [x,y], [p])
        input = PolynomialInput(make_edge_system(compiled, [C(2)], [C(3)]))
        original = CH.TubePlan(input; optimize_nodes=false)
        optimized = CH.TubePlan(input)
        @test original.node_system === input.system
        @test optimized.node_system !== input.system
        z = [C("0.5 +/- 0.01"), C(1,2)]
        time = C(0.25)
        snapshot = deepcopy((z, time, input.system.p_start, input.system.p_end))
        for eval_fn in (evaluate_H, evaluate_Jac, evaluate_dt)
            ref = eval_fn(input.system, z, time)
            actual = eval_fn(optimized.node_system, z, time)
            @test all(isequal.(ref, actual))
            eval_fn(optimized.node_system, reverse(z), time)
            @test all(isequal.(ref, actual))
        end
        @test isequal((z, time, input.system.p_start, input.system.p_end), snapshot)
    end

    @testset "All internal nodes belong to the chain" begin
        result = certify_posteriori(line, [0]; trace=tr, node_policy=:eager)
        @test result.success && result.ok && result.status === :success
        @test result.method == :rouche && result.hc_trace === tr
        @test [e.b.t for e in result.tubes] == [1//8, 3//8, 7//8, 1]
        @test result.counts == (; accepted=4, rejected=0, interior=12, splits=0, trials=4)
        @test result.total_boxes == 4 && result.max_depth == 0
        @test result.links == trues(3)
        @test all(e -> all(e.r .> e.fl), result.tubes)
        @test result.endpoint === last(result.tubes).b
        @test Nemo.contains(real(only(certified_region(result))), 1)
        @test only(solution(result)) ≈ 1
        @test first(result.tubes).inside[1].t == 1//16
        @test result.node_policy === :eager && result.certified_hc_nodes == 17
        lazy = certify_posteriori(line, [0]; trace=tr)
        @test lazy.success && lazy.node_policy === :lazy
        @test lazy.certified_hc_nodes == 5 && lazy.counts.interior == 0
        @test lazy.links == result.links && all(e -> isempty(e.inside), lazy.tubes)
        @test [e.b.t for e in lazy.tubes] == [e.b.t for e in result.tubes]
        @test_throws ArgumentError certify_posteriori(line, [0]; trace=tr, node_policy=:typo)
        @test_throws ArgumentError CH.certify_from_trace(CH.TubePlan(line), [C(0)], tr; node_policy=:typo)

        # The HC time convention is reversed for edge systems.
        edge = compile_edge_homotopy([x-p], [x], [p])
        input = PolynomialInput(make_edge_system(edge, [C(0)], [C(1)]))
        backwards = trace((sample(1-s,s) for s in grid)...)
        rev = certify_posteriori(input, [0]; trace=backwards, node_policy=:eager)
        @test rev.success && rev.counts == result.counts
        @test [e.b.t for e in rev.tubes] == [e.b.t for e in result.tubes]
        @test only(solution(rev)) ≈ 1
        lazy_rev = CH._edge_certificate(CH.TubePlan(input), [C(0)], (; trace=backwards))
        @test lazy_rev.node_policy === :lazy
        @test lazy_rev.success && lazy_rev.certified_hc_nodes == 5
        @test [e.b.t for e in lazy_rev.tubes] == [e.b.t for e in rev.tubes]
    end

    @testset "Split only after an adjacent failure" begin
        fast = PolynomialInput(compile_homotopy([(1+32t)*x - 1], [x], t), C)
        pair = trace(sample(0,1), sample(1,1/33))
        limited = certify_posteriori(fast, [1]; trace=pair, max_depth=0)
        @test !limited.ok && limited.status === :max_depth
        @test limited.counts.rejected == 1 && limited.counts.splits == 0
        @test isempty(certified_region(limited))
        result = certify_posteriori(fast, [1]; trace=pair)
        @test result.ok && result.counts.splits > 0
        @test result.counts.trials == 2*result.counts.splits+1
        @test length(result.links) == result.counts.splits && all(result.links)
        @test all(result.tubes[i].b === result.tubes[i+1].a for i in eachindex(result.links))
        @test Nemo.contains(real(only(certified_region(result))), 1//33)

        # A rejected long candidate can be shortened using an existing point.
        shifted = PolynomialInput(compile_homotopy([(1+32*(1-t))*x - 1], [x], t), C)
        times = [k//64 for k in 0:64]
        fine = trace((sample(s,1/(1+32*(1-s))) for s in times)...)
        retried = certify_posteriori(shifted, [1/33]; trace=fine, node_policy=:eager, max_depth=0)
        @test retried.ok && retried.counts.rejected > 0 && retried.counts.splits == 0
        @test all(e -> e.ok || !isempty(e.inside), retried.attempts)
        lazy = certify_posteriori(shifted, [1/33]; trace=fine, node_policy=:lazy, max_depth=0)
        @test lazy.ok && lazy.counts.rejected > 0
        @test lazy.certified_hc_nodes == 1 + length(unique(e.b.t for e in lazy.attempts))
        for e in lazy.attempts
            @test all(f -> e.b.t != f.b.t || e.b === f.b, lazy.attempts)
        end
        split = certify_posteriori(fast, [1]; trace=pair, node_policy=:eager)
        @test split.ok && split.counts == result.counts && all(split.links)
        @test split.certified_hc_nodes == 2 && split.counts.splits > 0
        @test certify_posteriori(fast, [1]; trace=pair, node_policy=:eager, max_depth=0).status === :max_depth
    end

    @testset "Failures cannot return a certified endpoint" begin
        branches = PolynomialInput(compile_homotopy([x^2-1], [x], t), C)
        jump = trace(sample(0,1), sample(1//4,1), sample(1,-1))
        failed = certify_posteriori(branches, [1]; trace=jump)
        @test failed.status == :midpoint_failed && !failed.success
        @test !isempty(failed.tubes) && isnothing(failed.endpoint)
        @test isempty(certified_region(failed))
        mismatch = certify_posteriori(branches, [-1]; trace=jump)
        @test mismatch.status === :start_mismatch && isempty(mismatch.attempts)
        singular = trace(sample(0,1),sample(1,0))
        @test certify_posteriori(branches, [1]; trace=singular).status === :node_refinement_failed
        @test certify_posteriori(branches, [1]; trace=singular, node_policy=:eager).status === :node_refinement_failed
        @test certify_posteriori(branches, [1]; trace=jump, node_policy=:eager).status === :midpoint_failed
        @test certify_posteriori(branches, [-1]; trace=jump, node_policy=:eager).status === :start_mismatch
        # The second sample is not a candidate boundary. A successful
        # boundary-only chain does not certify membership of that sample.
        wrong = trace((sample(s, s == 1//16 ? -1 : 1) for s in grid)...)
        @test !certify_posteriori(branches, [1]; trace=wrong, node_policy=:eager, max_depth=0).success
        path = certify_posteriori(branches, [1]; trace=wrong)
        @test path.success && only(solution(path)) ≈ 1
        @test path.certified_hc_nodes == 5
        wrong.trace[2] = sample(1//16, 0)
        @test certify_posteriori(branches, [1]; trace=wrong, node_policy=:eager).status === :node_refinement_failed
        @test certify_posteriori(branches, [1]; trace=wrong).success
        wrong.trace[2] = (; t=1//16, x=ComplexF64[])
        @test_throws DimensionMismatch certify_posteriori(branches, [1]; trace=wrong)
        @test certify_posteriori(line, [0]; trace=(;success=false,trace=[])).status === :hc_failed
        @test certify_posteriori(line, [0]; trace=trace(sample(0,0))).status === :incomplete_trace
        @test certify_posteriori(line, [0]; trace=trace(sample(0,0),sample(0.5,0.5))).status === :incomplete_trace
        @test_throws ArgumentError certify_posteriori(line, [0]; trace=tr, max_depth=-1)
        @test_throws DimensionMismatch certify_posteriori(line, [0,0]; trace=tr)
        @test_throws ArgumentError certify_posteriori(line, [0]; trace=trace(sample(0,0),sample(0,0)))
    end
end

@testset "Polynomial path with an actual HC trace" begin
    @variables x t
    C = AcbField(128)
    input = PolynomialInput(compile_homotopy([x^2-1-t], [x], t), C)
    result = certify_posteriori(input, [C(1)]; node_policy=:eager)
    @test result.hc_trace.success && result.success
    @test only(solution(result)) ≈ sqrt(2)
    replay = certify_posteriori(input, [C(1)]; trace=result.hc_trace, node_policy=:eager)
    lazy = certify_posteriori(input, [C(1)])
    @test lazy.success && lazy.hc_trace.success && all(lazy.links)
    @test all(Nemo.overlaps.(certified_region(lazy), certified_region(result)))
    @test replay.success && replay.counts == result.counts
    @test [e.r for e in replay.tubes] == [e.r for e in result.tubes]
    io = IOBuffer()
    save_certificate(result, io)
    check = verify_certificate(input, [C(1)], seekstart(io))
    @test check.success && check.links == length(result.links)
    @test all(Nemo.overlaps.(check.endpoint_region, certified_region(result)))
end
