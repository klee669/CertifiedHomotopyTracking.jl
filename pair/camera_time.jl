using CertifiedHomotopyTracking, LinearAlgebra
BLAS.set_num_threads(1)
method = Symbol(ARGS[1])
@assert method in (:posteriori,:direct)
path = abspath(joinpath(@__DIR__,"..","walkthrough","vision","five_point.jl"))
prefix = first(split(read(path,String),"vertices = "))
Base.include_string(Main,prefix,path)
function report(args...)
    println(args...)
    flush(stdout)
    if haskey(ENV,"GITHUB_STEP_SUMMARY")
        open(ENV["GITHUB_STEP_SUMMARY"], "a") do io
            println(io,"    ",args...,"\n")
        end
    end
end
function solve(m)
    vs = [vertex(bp, starts); vertex.(points)]
    solve_monodromy(compiled, vs; method=m, max_roots=20, show_progress=true,
        track_options=(;precision=256), posteriori_options=(;max_depth=16))
end
function measure(m)
    input = CircuitInput(make_edge_system(compiled, bp, first(points)))
    @assert input isa PolynomialInput && input.time_degree == 6
    report("backend=", typeof(input), " dx=",input.degree," dt=",input.time_degree)
    # Warm up with a single isolated start, just as at a monodromy vertex.
    seed = CertifiedHomotopyTracking._vertex_root(input.system, first(starts),0;seed=true)
    pt = CertifiedHomotopyTracking.get_mid_vec(seed)
    run() = m == :direct ? track_path(input,pt;precision=256) : certify_posteriori(input,pt;max_depth=16)
    for i in 1:2
        trial = @timed run()
        r = trial.value
        report("first ",m," ",i," ",r.status," ",r.statistics," seconds=",trial.time,
               " jit=",trial.compile_time," bytes=",trial.bytes, " endpoint=",solution(r))
        if m == :posteriori
            report("trace=",length(r.hc_trace.trace)," links=",length(r.links)," all=",all(r.links))
            if r.success && r.certification_chart == :affine
                io = IOBuffer()
                save_certificate(r,io)
                seekstart(io)
                check = verify_certificate(input,pt,io)
                report("check=",check.status)
            end
        end
    end
    GC.gc()
    timed = @timed solve(m)
    result = timed.value
    report("graph ",m," ",result.status," ",result.diagnostics," seconds=",timed.time,
           " jit=",timed.compile_time," gc=",timed.gctime," bytes=",timed.bytes)
    report("correspondences=",length.(getproperty.(result.edges,:correspondence12)))
    @assert result.success
    perms=get_permutations(20,result)
    report("generators=",perms)
    G = build_gap_group(20,result)
    report("order=",GAP.Globals.Size(G)," transitive=",GAP.Globals.IsTransitive(G))
    @assert length(perms)==3 && all(isperm,perms)
end
measure(method)
