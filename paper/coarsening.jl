# Run from the repository root with the locked package environment.
import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, Statistics, SHA
BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const OUT = abspath("out")
mkpath(OUT)
const MODES = (:consecutive, :whole, :adaptive)
const ORDERS = ((1,2,3),(3,2,1),(2,3,1),(1,3,2),(3,1,2),(2,1,3))

# Only this controller is experimental. Use the package's candidate, handling
# of failed adjacent intervals, cache, start and endpoint tests in every arm.
function divide!(hist, plan, mesh, i, j)
    a = CH._boundary_node!(plan, mesh, i)
    b = CH._boundary_node!(plan, mesh, j)
    (isnothing(a) || isnothing(b)) && return :node_refinement_failed
    cand = CH._attempt_tube!(hist, plan, a, b)
    cand.ok && return :success
    j == i+1 && return CH._bridge!(hist, plan, cand, 0, 8)
    t = mesh.times
    mid = (t[i]+t[j])/2
    k = searchsortedfirst(t,mid)
    k = clamp(mid-t[k-1] <= t[k]-mid ? k-1 : k, i+1, j-1)
    status = divide!(hist,plan,mesh,i,k)
    status == :success || return status
    return divide!(hist,plan,mesh,k,j)
end

function whole(plan, start, trace)
    hist = CH._TubeHistory()
    hist.blocks = 1
    mesh = CH._tube_mesh(plan, trace)
    a = CH._boundary_node!(plan, mesh, 1)
    status = if isnothing(a)
        :node_refinement_failed
    elseif !all(abs.(a.x-start) .< plan.input.system.RR(a.radius))
        :start_mismatch
    else
        divide!(hist, plan, mesh, 1, length(mesh.times))
    end
    return CH._tube_path_result(plan, trace, mesh.nodes, hist, status, :lazy)
end

function solve(plan,start,tr,mode)
    mode === :whole && return whole(plan,start,tr)
    return CH.certify_from_trace(plan,start,tr; coarsen=mode===:adaptive,
        node_policy=:lazy,max_depth=8,workers=1,retry_projective=false)
end

function checkpath(r, ref, n)
    @assert r.success && r.original_segments == n && r.precision == 256
    c = r.counts
    @assert c.accepted == length(r.links)+1 && all(r.links)
    @assert first(r.tubes).a.t == 0 && last(r.tubes).b.t == 1
    @assert all(isequal.(ref.endpoint_region,r.endpoint_region))
    @assert all(isequal.(first(ref.tubes).a.x,first(r.tubes).a.x))
    return (n,c.accepted,c.trials,r.certified_hc_nodes+c.splits,c.splits,
            c.rejected-c.splits,r.max_depth,length(r.links))
end

function signature(r)
    [(e.a.t,e.b.t,e.ok,e.g,e.r) for e in r.attempts]
end

function measure(plan,start,tr,mode,ref,n,base,round,pos,io,reference)
    GC.gc()
    z = @timed solve(plan,start,tr,mode)
    r = z.value
    metrics = checkpath(r,ref,n)
    @assert signature(r) == reference
    println(io, join((mode,round,pos,metrics...,z.time,z.bytes,z.gctime,z.compile_time),'\t'))
    flush(io)
    if round == 1
        CH.save_certificate(r,base*"-"*string(mode)*".wit")
    end
    return z.time
end

function trials(plan,start,tr,base,n)
    ref = CH.certify_posteriori(plan,start;trace=tr,coarsen=true,node_policy=:lazy,
        certification_chart=:affine,max_depth=8,threading=false,show_display=false)
    refs = Dict{Symbol,Any}()
    times = Dict(m=>Float64[] for m in MODES)
    open(base*".tsv","w") do io
        println(io, "mode\tround\tposition\tN\tB\tT\tC\tD\tW\tdepth\tlinks\ts\tbytes\tgc_s\tjit_s")
        for m in MODES
            r = solve(plan,start,tr,m)
            refs[m] = signature(r)
            m == :adaptive && @assert signature(ref) == refs[m]
            println("WARM ",base," ",m," ",checkpath(r,ref,n))
            flush(stdout)
            measure(plan,start,tr,m,ref,n,base,0,0,io,refs[m])
        end
        for (rd,order) in enumerate(ORDERS), (pos,k) in enumerate(order)
            m = MODES[k]
            push!(times[m],measure(plan,start,tr,m,ref,n,base,rd,pos,io,refs[m]))
        end
    end
    println("MEDIANS ",base," ",[m=>median(times[m]) for m in MODES])
    flush(stdout)
    return ref
end

# Shortest path among accepted pairs of original nodes only. No insertion of
# midpoints and no free choice of curves, matrices, radii or acceptance rules.
function shortest(plan,start,tr,ref,base)
    mesh = CH._tube_mesh(plan,tr)
    @assert CH._certify_all_nodes!(plan,mesh)
    nodes = mesh.nodes
    @assert all(abs.(nodes[1].x-start) .< plan.input.system.RR(nodes[1].radius))
    m = length(nodes)
    dist = fill(m+1,m)
    prev = zeros(Int,m)
    dist[1] = 0
    passed = 0
    open(base*".edges.tsv","w") do io
        println(io,"i\tj\taccepted")
        for j in 2:m, i in 1:j-1
            ok = CH.tube_candidate(plan,nodes[i],nodes[j]).ok
            println(io,i-1,'\t',j-1,'\t',Int(ok))
            passed += ok
            if ok && dist[i]+1 < dist[j]
                prev[j],dist[j] = i,dist[i]+1
            end
        end
    end
    path = Int[]
    if dist[m] < m
        push!(path,m)
        while last(path) != 1
            push!(path,prev[last(path)])
        end
        reverse!(path)
        hist = CH._TubeHistory()
        for (i,j) in zip(path,path[2:end])
            @assert CH._attempt_tube!(hist,plan,nodes[i],nodes[j]).ok
        end
        r = CH._tube_path_result(plan,tr,nodes,hist,:success,:lazy)
        checkpath(r,ref,m-1)
        @assert r.counts.accepted == dist[m]
        CH.save_certificate(r,base*"-shortest.wit")
    end
    ref.counts.splits == 0 && @assert dist[m] <= ref.counts.accepted
    return (binomial(m,2),passed,isempty(path) ? "unreachable" : dist[m],join(path .- 1,','))
end

function bench(sys,start,tag,id)
    plan = CH.prepare_certifier(CH.PolynomialInput(sys))
    @assert precision(plan.input.system.CC) == 256
    base = joinpath(OUT,"$tag-$id")
    tr = CH._tube_hc_trace(plan,start)
    n = length(tr.trace)-1
    @assert tr.success && n == tr.accepted_steps
    snapshot = deepcopy(tr.trace)
    open(base*".trace","w") do io
        println(io,n,'\t',tr.rejected_steps)
        for p in tr.trace
            println(io,join([p.t;real.(p.x);imag.(p.x)],'\t'))
        end
    end
    println("TRACE ",tag," ",id," ",n," ",bytes2hex(sha256(read(base*".trace"))))
    flush(stdout)
    ref = trials(plan,start,tr,base,n)
    @assert isequal(snapshot,tr.trace)
    if n <= 36
        result = shortest(plan,start,tr,ref,base)
        @assert isequal(snapshot,tr.trace)
        println("SHORTEST ",base," ",result)
        open(base*".dag.tsv","w") do io
            println(io,"pairs\tpassed\tminimum\tpath")
            println(io,join(result,'\t'))
        end
    end
    println("DONE ",base)
    flush(stdout)
end

println((;julia=VERSION,hc=pkgversion(CH.HomotopyContinuation),nemo=pkgversion(Nemo),cpu=Sys.CPU_NAME))
for spec in ARGS
    parts = split(spec,":")
    tag = String(first(parts))
    id = length(parts)==2 ? parse(Int,last(parts)) : 1
    loc = joinpath(@__DIR__,"inputs",tag)
    println("START ",tag," ",id)
    flush(stdout)
    model = Base.include(Main,joinpath(loc,"system.jl"))
    initial = Base.include_string(Main,readlines(joinpath(loc,"roots.txt"))[id])
    Base.invokelatest(bench,model,initial,tag,id)
end
