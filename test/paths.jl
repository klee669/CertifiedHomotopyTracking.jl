@testset "Public paths and native numeric inputs" begin
    CH = CertifiedHomotopyTracking
    @variables x y t p
    cp = compile_homotopy([x^2-1-t,y+1],[x,y],t)
    d = track_path(cp,[1,-1]; precision=128, store_boxes=true)
    @test success(d) && d.final_precision == 128
    @test d.accepted_steps == length(path_boxes(d))
    @test d.statistics.trials >= d.accepted_steps
    @test all(z -> Nemo.contains(z,0), evaluate_H(CircuitInput(cp;precision=128).system,
                                               certified_region(d), AcbField(128)(1)))
    @test isempty(certified_region(track_path(cp,[1,-1];max_steps=0)))
    @test !success(track_path(cp,[3,-1];precision=128))
    singular = track_path(compile_homotopy([x^2-t],[x],t),[0];precision=128)
    @test singular.status == :node_failed && isempty(certified_region(singular))
    plan = prepare_certifier(cp; precision=128)
    tr = collect_hc_trace(plan,[1,-1])
    post = certify_posteriori(plan,[1,-1]; trace=tr)
    full = certify_posteriori(plan,[1,-1]; trace=tr, coarsen=false, store_boxes=true)
    @test success(post) && success(full) && all(post.links)
    @test full.total_boxes >= full.original_segments
    @test CH._node_contains(last(post.tubes).b, 1, get_mid_vec(certified_region(post)))
    @test !CH._node_contains(last(post.tubes).b, 1, [plan.input.system.CC(0),plan.input.system.CC(0)])
    incoming = last(post.tubes)
    box = certified_region(post)
    sys = plan.input.system
    pool = [get_mid_vec(box)] # exercise the strict containment branch with a point enclosure
    @test CH._match_vertex!(sys, pool, box, 1, incoming) == 1
    @test CH._match_vertex!(sys, pool, -box, 1, incoming) === nothing
    @test length(path_boxes(full)) == full.total_boxes
    @test all(Nemo.overlaps.(certified_region(post), certified_region(d)))
    @test !isdefined(CH,:tracking_without_predictor)
    h = straight_line_homotopy([x^2-2,y+1],[x^2-1,y+1],[x,y];gamma=1+im,precision=128)
    @test success(track_path(h,[1,-1]))
    @test success(certify_posteriori(h,[1,-1]))
    edge = make_edge_system(compile_edge_homotopy([x-p],[x],[p]),[1//3],[1//7])
    @test Nemo.contains(real(first(edge.p_start)),1//3)
    @test success(track_path(compile_homotopy([(x-1)/(x+1)-t/4],[x],t),[1]))
    projected = track_path(compile_homotopy([x-4-5t],[x],t),[4];chart=:projective)
    @test success(projected) && projected.statistics.switches > 0
    @test Nemo.contains(real(only(certified_region(projected))),9)
end

@testset "Closed graph" begin
    @variables x p
    cp = compile_edge_homotopy([x^2-p],[x],[p])
    for method in (:posteriori,:direct)
        vs = [vertex([1],[1]), vertex([im]), vertex([-1-im])]
        r = solve_monodromy(cp,vs; max_roots=2,method)
        @test r.success
        @test get_permutations(2,r) == [[2,1]]
    end
end
