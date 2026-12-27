@testset "Blockwise posteriori certification" begin
    CH = CertifiedHomotopyTracking
    @variables x t
    C = AcbField(128)
    plan = TubePlan(PolynomialInput(compile_homotopy([x-t], [x], t), C))
    samples(f, grid) = (; success=true, trace=[(; t=s,x=ComplexF64[f(s)]) for s in grid])
    trace = samples(identity, 0:1//64:1)
    parallel = (; threading=true, ntasks=4)
    expected = min(4,Threads.nthreads())
    short = samples(identity, 0:1//8:1)
    @test certify_posteriori(plan,[0];trace=short,parallel...).blocks == 1
    @test_throws ArgumentError certify_posteriori(plan,[0];trace,threading=true,ntasks=0)
    @test certify_posteriori(plan,[0];trace,parallel...).blocks == expected
    serial = certify_posteriori(plan,[0];trace)
    @test serial.blocks == 1
    @test certify_posteriori(plan,[0];trace,threading=true,ntasks=1).counts == serial.counts

    for policy in (:lazy,:eager)
        path = certify_posteriori(plan,[0];trace,node_policy=policy,parallel...)
        @test path.success && path.discarded_trials == 0 && path.blocks == expected
        @test all(path.links) && all(path.tubes[i].b === path.tubes[i+1].a for i in eachindex(path.links))
        @test first(path.tubes).a.t == 0 && last(path.tubes).b.t == 1
        @test all(k -> any(e -> e.b.t == (k*64 ÷ expected)//64,path.tubes),1:expected-1)
        @test path.certified_hc_nodes == (policy === :eager ? 65 : path.total_boxes+1)
        @test all(Nemo.overlaps.(certified_region(path),certified_region(serial)))
        io = IOBuffer()
        save_certificate(path,io)
        replay = verify_certificate(plan.input,[0],seekstart(io))
        @test replay.success && replay.links == path.total_boxes-1
        full = certify_posteriori(plan,[0];trace,node_policy=policy,coarsen=false,parallel...)
        @test full.success && full.counts.accepted == 64 && all(full.links)
    end

    branches = TubePlan(PolynomialInput(compile_homotopy([x^2-1],[x],t),C))
    jump = samples(s -> s < 1//2 ? 1 : -1, 0:1//64:1)
    failed = certify_posteriori(branches,[1];trace=jump,chart=:affine,max_depth=0,parallel...)
    @test !failed.success && isempty(certified_region(failed))
    @test failed.status === :max_depth && failed.blocks == 1
    @test (failed.discarded_trials > 0) == (expected > 1)
    # An optional lazy boundary on a different branch cannot invalidate
    # the connected chain that the serial selection would have proved.
    wrong = samples(s -> s == 1//2 ? -1 : 1, 0:1//64:1)
    recovered = certify_posteriori(branches,[1];trace=wrong,
                                    threading=true,ntasks=2,max_depth=0)
    @test recovered.node_policy === :lazy
    @test recovered.success && recovered.blocks == 1 && all(recovered.links)
    @test (recovered.discarded_trials > 0) == (Threads.nthreads() > 1)
    @test !certify_posteriori(branches,[1];trace=wrong,node_policy=:eager,max_depth=0,parallel...).success

    line = PolynomialInput(compile_homotopy([x-8t],[x],t),C)
    proj = certify_posteriori(line,[0];trace=samples(s->8s,0:1//64:1),
                             chart=:projective,parallel...)
    @test proj.success && proj.switches == 1 && proj.affine_certified && all(proj.links)
    @test proj.blocks >= expected + 1
    rational = CircuitInput(compile_homotopy([(x-t)/(2+x)],[x],t),C)
    circuit = certify_posteriori(rational,[0];trace,parallel...)
    @test circuit.success && circuit.blocks == expected && all(circuit.links)
    @test only(solution(circuit)) ≈ 1

    @variables p
    cp = compile_edge_homotopy([x^2-p],[x],[p])
    for starts in ([[1]], [[1],[-1]])
        vs = [vertex([1],starts),vertex([im]),vertex([-1-im])]
        graph = solve_monodromy(cp,vs;max_roots=2,threading=true,ntasks=2,
                                posteriori_options=(;threading=true,ntasks=2))
        @test graph.success && get_permutations(2,graph) == [[2,1]]
    end
end
