@testset "Terminal display" begin
    CH = CertifiedHomotopyTracking
    node(t) = (; t=big(t)//1)
    times = Rational{BigInt}.(0:8)
    buffer = IOBuffer()
    console = IOContext(buffer,:displaysize=>(20,80),:color=>false)
    screen = CH._Screen(console, CH._TraceDisplay())
    state = screen.state
    screen.next = typemax(UInt64)
    CH._hc_display!(screen,0.75,1,0)
    @test state.fraction == 0.25
    CH._trace_display!(screen, times)
    CH._tube_display!(screen,node(0),node(3))
    @test CH._trace_bar(state.slots,32,false) == "[··········][  ][  ][  ][  ][  ]"
    CH._tube_display!(screen,node(0),node(3),false)
    @test all(iszero,state.slots)
    @test occursin("×",first(CH._frame(state,80,10,false,"1s",:max_depth)))
    CH._tube_display!(screen,node(0),node(2),true)
    @test CH._trace_bar(state.slots,32,false) == "[██████][  ][  ][  ][  ][  ][  ]"
    @test CH._trace_bar([1,0,0,0,2,2,0,0],6,false) == "[░·█·]"
    @test occursin("\e[36m",CH._trace_bar(state.slots,32,true))
    # The first half of a split HC interval is not enough to fill the slot.
    CH._tube_display!(screen,node(2),(;t=big(5)//2),true)
    @test state.slots[3] == 0
    CH._tube_display!(screen,(;t=big(5)//2),node(3),true)
    @test state.slots[3] > 0 && state.tubes == 3
    CH._retry_display!(screen, times[3:end], [(;attempts=[(;ok=true),(;ok=true)])])
    @test state.tubes == 1 && all(iszero,state.slots[3:end])
    @sync for i in 2:7
        Threads.@spawn begin
            CH._tube_display!(screen,node(i),node(i+1))
            CH._tube_display!(screen,node(i),node(i+1),true)
        end
    end
    @test all(>(0),state.slots) && state.tubes == 7
    @test !occursin("100.0%",first(CH._frame(state,80,4,false,"1s",nothing)))
    @test occursin("100.0%",first(CH._frame(state,80,4,false,"1s",:success)))
    @test isempty(take!(buffer))
    screen.next = 0
    CH._refresh!(screen)
    CH._refresh!(screen,:success)
    frames = String(take!(buffer))
    @test occursin("\e[1A",frames) && occursin("100.0%",frames)
    @test_throws InterruptException CH._run_display(_ -> throw(InterruptException()),screen)
    @test String(take!(buffer)) == "\n"
    @test CH._with_display(isnothing,false,CH._TraceDisplay)
    graph = CH._GraphDisplay(["1 ↔ 2","2 ↔ 3"],[3,1],5,2)
    @test occursin("4/10",first(CH._frame(graph,80,6,false,"1s",nothing)))
    @test length(CH._frame(graph,80,2,false,"1s",nothing)) == 2
    many = CH._GraphDisplay(fill("1 ↔ 2",10),zeros(Int,10),20,1)
    @test length(CH._frame(many,100,20,false,"1s",nothing)) == 2
    direct = CH._DirectDisplay(0.25,3,64)
    for model in (state,direct,graph,many)
        @test all(1:120) do w
            all(s -> textwidth(s) <= w, CH._frame(model,w,5,false,"300s",:failed))
        end
    end
end

@testset "Display rolls back discarded blocks" begin
    CH = CertifiedHomotopyTracking
    @variables x t
    C = AcbField(128)
    plan = TubePlan(PolynomialInput(compile_homotopy([x^2-1],[x],t),C))
    tr = (;success=true,trace=[(;t=u,x=ComplexF64[u==1//2 ? -1 : 1]) for u in 0:1//64:1])
    screen = CH._Screen(IOBuffer(),CH._TraceDisplay())
    result = CH.certify_from_trace(plan,[C(1)],tr; node_policy=:lazy,workers=2,max_depth=0,screen)
    @test result.success && result.discarded_trials > 0
    @test result.total_boxes == screen.state.tubes && all(>(0),screen.state.slots)
    @test screen.state.blocks == result.blocks == 1
end

@testset "Result summaries and silent solves" begin
    @variables x t p
    cp = compile_homotopy([x^2-1-t],[x],t)
    plan = prepare_certifier(cp;precision=128)
    tr = (;success=true,trace=[(;t=u,x=ComplexF64[sqrt(1+u)]) for u in 0:1//64:1])
    edge_cp = compile_edge_homotopy([x^2-p],[x],[p])
    vs = [vertex([1],[[1],[-1]]),vertex([im]),vertex([-1-im])]
    mktemp() do path, output
        direct,post,graph = redirect_stdout(output) do
            direct = track_path(cp,[1];precision=128,t_end=1//2,show_display=true)
            post = certify_posteriori(plan,[1];trace=tr,threading=true,show_display=true)
            graph = solve_monodromy(edge_cp,vs;threading=true,max_roots=2,show_progress=true)
            direct,post,graph
        end
        flush(output)
        @test isempty(read(path,String))
        @test direct.success && direct.final_t == 0.5
        @test post.success && all(post.links)
        @test graph.success && get_permutations(2,graph) == [[2,1]]
        for (r,field) in ((direct,"final t"),(post,"65"),(graph,"6/6"))
            short = sprint(show,r)
            report = sprint(show,MIME"text/plain"(),r)
            @test !occursin('\n',short)
            @test occursin(field,report) && occursin("success",report)
            @test short == sprint(show,MIME"text/plain"(),r;context=:compact=>true)
        end
    end
end
