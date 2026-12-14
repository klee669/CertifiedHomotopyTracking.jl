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
    @testset "Posteriori TikZ geometry" begin
        disks = CH._tikz_tubes(post, (:t,1,(1,:imag)), :tubes)
        sections = CH._tikz_tubes(post, (1,:t,2), :tubes)
        @test all(s -> s.circular, disks)
        @test all(s -> !s.circular, sections)
        for (e, disk, section) in zip(post.tubes, disks, sections)
            @test disk.radii == (0.0, e.r[1], e.r[1])
            @test section.radii == (e.r[1], 0.0, e.r[2])
            c = disk.controls[2]
            m = Nemo.evaluate(e.p[1], parent(e.a.x[1])(1//2))
            @test (c[1]+3c[2]+3c[3]+c[4])/8 ≈ Float64(real(m))
        end
        lo, hi = last(first(disks).controls[1]) .* (0.25, 0.75)
        zoom = only(CH._tube_window(disks, (:t,1,(1,:imag)), (lo,hi)))
        @test zoom.radii == first(disks).radii
        @test first(zoom.controls[1]) ≈ lo && last(zoom.controls[1]) ≈ hi
        for (i,v) in ((1,0.25), (4,0.75))
            e = first(post.tubes)
            @test zoom.controls[2][i] ≈ Float64(real(Nemo.evaluate(e.p[1], parent(e.a.x[1])(v))))
        end
        mktempdir() do dir
            file = joinpath(dir, "view.tex")
            export_path_tikz(post, file)
            plain = read(file, String)
            @test count(" .. controls ", plain) == 3 * post.total_boxes
            @test count("\\draw[black, line width=0.6pt]", plain) == post.total_boxes
            @test !occursin("circle[radius=", plain) && !occursin("dotted", plain)
            export_path_tikz(post, file; show_trace=true)
            points = read(file, String)
            @test count("\\fill[black]", points) == length(tr.trace)
            @test !occursin("dotted", points)
            export_path_tikz(full, file; axes=(:t,1,(1,:imag)), show_trace=true)
            view3 = read(file, String)
            @test count(" .. controls ", view3) == 5 * full.total_boxes
            @test count("\\fill[black]", view3) == length(tr.trace)
            @test !occursin("dotted", view3)
            export_path_tikz(full, file; axes=(1,:t), tspan=(lo,hi), show_trace=true)
            @test count("\\fill[black]", read(file, String)) == count(p -> lo <= p.t <= hi, tr.trace)
            # Both clipping points are synthetic; neither is a numerical sample.
            t1 = tr.trace[2].t
            export_path_tikz(post, file; axes=(1,:t), tspan=(t1/4,3t1/4), connect_trace=true)
            gap = read(file, String)
            @test occursin("densely dotted", gap) && !occursin("circle[radius=", gap)
            @test occursin("\\draw[black, line width=0.6pt]", gap)
            @test_throws ArgumentError export_path_tikz(post, file; tspan=(2,3))
            @test_throws ArgumentError export_path_tikz(d, file; tspan=(0,1))
            export_path_tikz(post, file; geometry=:boxes)
            @test count(" rectangle ", read(file, String)) == post.total_boxes
            export_path_tikz(d, file)
            @test count(" rectangle ", read(file, String)) == d.accepted_steps
            @test_throws ArgumentError export_path_tikz(post, file; axes=(1,2), geometry=:tubes)
        end
    end
    @test !isdefined(CH,:tracking_without_predictor)
    h = straight_line_homotopy([x^2-2,y+1],[x^2-1,y+1],[x,y];gamma=1+im,precision=128)
    @test success(track_path(h,[1,-1]))
    @test success(certify_posteriori(h,[1,-1]))
    edge = make_edge_system(compile_edge_homotopy([x-p],[x],[p]),[1//3],[1//7])
    @test Nemo.contains(real(first(edge.p_start)),1//3)
    edgetrace = CH._path_trace_points(certify_posteriori(edge, [1//3]), nothing)
    @test first(edgetrace).t == 0 && last(edgetrace).t == 1
    @test Float64(real(first(edgetrace).x[1])) ≈ 1/3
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
