using CertifiedHomotopyTracking, LinearAlgebra
const CH = CertifiedHomotopyTracking
BLAS.set_num_threads(1)
@assert Threads.nthreads() == 4
println("Julia=",VERSION," threads=", Threads.nthreads(), " BLAS=",BLAS.get_num_threads())
path = abspath(joinpath(@__DIR__,"..","walkthrough","vision","five_point.jl"))
prefix = first(split(read(path,String),"vertices = "))
Base.include_string(Main,prefix,path)

function solve(audit)
    vs = [vertex(bp, starts); vertex.(points)]
    solve_monodromy(compiled, vs; method=:posteriori, max_roots=20, show_progress=true,
        track_options=(;precision=256), posteriori_options=(;max_depth=16),
        threading=true, ntasks=4, audit)
end

function measure()
    input = CircuitInput(make_edge_system(compiled, bp, first(points)))
    @assert input isa PolynomialInput && input.time_degree == 6
    seed = CH._vertex_root(input.system, first(starts), 0;seed=true)
    pt = CH.get_mid_vec(seed)
    # Same single-path warm-up as the original one-thread measurement.
    for i in 1:2
        trial = @timed certify_posteriori(input,pt;max_depth=16)
        r = trial.value
        println("warmup ",i," ",r.status," ",r.statistics," time=",trial.time)
        @assert r.success && all(r.links)
        if r.certification_chart == :affine
            io = IOBuffer()
            save_certificate(r,io)
            seekstart(io)
            println("check=",verify_certificate(input,pt,io).status)
        end
    end
    audit = NamedTuple[]
    GC.gc()
    timed = @timed solve(audit)
    result = timed.value
    println("graph posteriori ",result.status," ",result.diagnostics," seconds=",timed.time,
        " jit=",timed.compile_time," gc=",timed.gctime," bytes=",timed.bytes)
    println("correspondences=",length.(getproperty.(result.edges,:correspondence12)))
    open("out/paths.tsv","w") do io
        println(io,join(keys(first(audit)),'\t'))
        for row in audit
            println(io,join(values(row),'\t'))
        end
    end
    open("out/vertices.tsv","w") do io
        for (v,vertex) in pairs(result.vertices), (i,box) in pairs(vertex.solutions)
            z = CH.convert_to_double_int.(box)
            println(io,join((v,i,real(z[1]),imag(z[1]),real(z[2]),imag(z[2]),real(z[3]),imag(z[3])),'\t'))
        end
    end
    @assert result.success && length(audit) == result.diagnostics.total_attempted_paths == 120
    @assert all(r -> r.linked && r.links==r.accepted-1 && r.abandoned>=0 && r.forward,audit)
    @assert all(v -> length(v.solutions)==20, result.vertices)
    for k in (:accepted,:trials,:rejected,:abandoned,:links,:hc,:splits,:hc_retries,:chart_retries)
        println(k,"=",sum(r->r[k],audit))
    end
    println("workers=",sort(unique(r.worker for r in audit)))
    perms = get_permutations(20,result)
    println("generators=",perms)
    G = build_gap_group(20,result)
    println("order=",GAP.Globals.Size(G)," transitive=",GAP.Globals.IsTransitive(G))
    @assert length(perms)==3 && all(isperm,perms)
end
measure()
