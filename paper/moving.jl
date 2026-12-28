import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, Statistics, SHA
BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const OUT = abspath("out")
mkpath(OUT)
const POLICIES = (:fixed, :linear, :quadratic, :adaptive)
const ORDERS = ((1,2,4,3),(2,3,1,4),(3,4,2,1),(4,1,3,2))

function archived(file,d)
    rows = readlines(file)
    n, rejected_steps = parse.(Int,split(first(rows)))
    trace = map(rows[2:end]) do line
        q = parse.(Float64,split(line))
        @assert length(q) == 2d+1 && all(isfinite,q)
        (;t=q[1], x=complex.(q[2:d+1],q[d+2:end]))
    end
    @assert length(trace) == n+1
    return (;trace, accepted_steps=n, rejected_steps, success=true)
end

function path(plan,start,tr)
    CH.certify_from_trace(plan,start,tr; coarsen=true, node_policy=:lazy,
        max_depth=8,workers=1,retry_projective=false)
end

function compare(plan,start,tr,ref,mode)
    if mode === :path
        return path(plan,start,tr)
    end
    # No change to nodes, Hermite data or endpoint radii. No carry-over
    # of the old tube radii. Each call includes the new radius search.
    es = NamedTuple[]
    for e in ref.attempts
        push!(es,CH.tube_candidate(plan,e.a,e.b))
    end
    return (;attempts=es)
end

fingerprint(r) = [(e.a.t,e.b.t,e.ok,e.g,e.r) for e in r.attempts]
function metrics(mode,r,ref,n)
    es = r.attempts
    B = count(e->e.ok,es)
    cubics = count(e->e.ok && e.g==3,es)
    T = length(es)
    if mode === :frozen
        @assert T == length(ref.attempts)
        for (u,v) in zip(es,ref.attempts)
            @assert u.a === v.a && u.b === v.b && u.fl==v.fl
            @assert all(isequal.(u.p,v.p))
        end
        kept = count(i->ref.attempts[i].ok && es[i].ok,eachindex(es))
        return (:tested,n,B,T,T-B,-1,-1,-1,-1,cubics,kept,B-kept)
    end
    @assert r.original_segments == n && r.precision == 256
    c = r.counts
    @assert (B,T,T-B) == (c.accepted,c.trials,c.rejected)
    @assert all(r.links)
    if r.success
        @assert first(r.tubes).a.t==0 && last(r.tubes).b.t==1 && length(r.links)+1==B
        @assert all(isequal.(ref.endpoint_region,r.endpoint_region))
        @assert all(isequal.(first(ref.tubes).a.x,first(r.tubes).a.x))
    end
    return (r.status,n,B,T,T-B,r.certified_hc_nodes+c.splits,c.splits,r.max_depth,
        length(r.links),cubics,-1,-1)
end

function detail(base,mode,policy,r,ref)
    open("$base.$mode.$policy.edges","w") do f
        println(f,"a\tb\taccepted\tdegree\tradii")
        for e in r.attempts
            println(f,join((e.a.t,e.b.t,Int(e.ok),e.g,join(e.r,',')),'\t'))
        end
    end
    if mode === :path && r.success
        CH.save_certificate(r,"$base.$policy.wit")
    end
    if policy === :adaptive
        @assert fingerprint(r) == fingerprint(ref)
    end
end

function measure(io,plan,start,tr,ref,mode,policy,rd,pos,expected)
    GC.gc()
    z = @timed compare(plan,start,tr,ref,mode)
    r = z.value
    @assert fingerprint(r) == expected
    u = metrics(mode,r,ref,tr.accepted_steps)
    println(io,join((mode,policy,rd,pos,u...,z.time,z.bytes,z.gctime,z.compile_time),'\t'))
    flush(io)
    println("TRIAL ",mode," ",policy," ",rd," ",u," ",z.time)
    flush(stdout)
end

function bench(sys,start,tag,id)
    orig = CH.prepare_certifier(CH.PolynomialInput(sys))
    @assert precision(orig.input.system.CC)==256
    plans = [CH._inverse_variant(orig,j) for j in 0:3]
    base = joinpath(OUT,"$tag-$id")
    source = joinpath(@__DIR__,"preconditioning","frozen","$tag-$id")
    tr = archived(source*".trace",length(start))
    snap = deepcopy(tr.trace)
    ref = path(orig,start,tr)
    @assert ref.success
    buf = IOBuffer()
    CH.save_certificate(ref,buf)
    witness = take!(buf)
    @assert witness == read(source*"-adaptive.wit")
    println("ARCHIVED ",tag," ",ref.counts," ",bytes2hex(sha256(witness)))
    flush(stdout)
    open(base*".tsv","w") do io
        println(io,"mode\tpolicy\tround\tposition\tstatus\tN\tB\tT\tR\tC\tD\tdepth\tlinks\tcubic\tkept\trescued\ts\tbytes\tgc_s\tjit_s")
        for mode in (:frozen,:path)
            expected = Dict{Symbol,Any}()
            for k in (4,3,2,1)
                m = POLICIES[k]
                r = compare(plans[k],start,tr,ref,mode)
                expected[m] = fingerprint(r)
                println("WARM ",tag," ",mode," ",m," ",metrics(mode,r,ref,tr.accepted_steps))
                flush(stdout)
                detail(base,mode,m,r,ref)
            end
            for (rd,order) in enumerate(ORDERS), (pos,k) in enumerate(order)
                m = POLICIES[k]
                measure(io,plans[k],start,tr,ref,mode,m,rd,pos,expected[m])
            end
        end
    end
    @assert isequal(snap,tr.trace)
    open(base*".check","w") do f
        println(f,"policy\tstatus\ttubes\tlinks\tmax_q\tfailed_tube\tsame_end")
        for m in POLICIES
            file = "$base.$m.wit"
            isfile(file) || continue
            v = CH.verify_certificate(orig.input,start,file)
            same = v.success && all(isequal.(v.endpoint_region,ref.endpoint_region))
            println(f,join((m,v.status,v.tubes,v.links,v.max_q,v.failed_tube,same),'\t'))
            flush(f)
        end
    end
    println("DONE ",tag)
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
