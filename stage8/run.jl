# Stage 8. Usage: julia --project=/path/to/CHT -t1 run.jl gl1[:1,2] ...
const archive = get(ENV,"ARCHIVE",joinpath(@__DIR__,"..","rouche_baseline_a63d333c"))
const mode = get(ENV,"MODE","package")
const out = joinpath(@__DIR__,"raw",get(ENV,"RUN_ID",mode))
const rounds = parse(Int,get(ENV,"ROUNDS","2"))
const t0 = time_ns()
if mode == "package"
    import CertifiedHomotopyTracking as CH
elseif mode in ("light","saved")
    runner=joinpath(archive,"compare_light.jl")
    ENV["CHECK_PATH"]=mode=="saved" ? "nodes" : "tests"
    include_string(Main,first(split(read(runner,String), "if get(ENV,\"CHECK_PATH\",\"\") in (\"tests\",\"nodes\"")),runner)
else
    error("unknown MODE")
end
using Symbolics, Nemo, LinearAlgebra, SHA
BLAS.set_num_threads(1)
@assert Threads.nthreads()==1 && rounds>=1
const C=AcbField(256)
mkpath(out)
println((;mode,rounds,julia=VERSION,machine=Sys.MACHINE,load=(time_ns()-t0)/1e9,rss=Sys.maxrss()))
flush(stdout)

function savedtrace(tag,id,n)
    if tag=="seed4-m5" && id==1
        points=map(readlines(joinpath(archive,"..","posteriori_seed4_m5_points.csv"))) do line
            f=split(line,',')
            v=parse.(Float64,f[2:end])
            (;t=1-parse(Rational{BigInt},f[1]),x=complex.(v[1:2:end],v[2:2:end]))
        end
    else
        lines=readlines(joinpath(archive,"lazy","live","$tag-$id.trace"))
        points=map(lines[2:end]) do line
            v=parse.(Float64,split(line,'\t'))
            @assert length(v)==1+2n
            (;t=v[1],x=complex.(v[2:n+1],v[n+2:end]))
        end
    end
    (;success=true,trace=points)
end
function makehc(plan,x,tag,id)
    if mode=="saved"
        return (value=savedtrace(tag,id,length(x)),time=NaN,bytes=0,compile_time=0.0,gctime=0.0)
    end
    @timed CH._tube_hc_trace(plan,x)
end
function proof(r)
    buf=IOBuffer()
    CH.save_certificate(r,buf)
    take!(buf)
end
function pair(plan,x,tr,pol)
    z=@timed CH.certify_posteriori(plan,x;trace=tr,node_policy=pol,max_depth=8)
    r=z.value
    r.success || error("certificate creation: $(r.status), $(r.counts)")
    @assert all(r.links) && length(r.links)+1==r.total_boxes
    w=@timed proof(r)
    v=@timed CH.verify_certificate(plan.input,x,IOBuffer(w.value))
    q=v.value
    @assert q.success && q.tubes==r.total_boxes && q.links==length(r.links)
    @assert all(isequal.(q.endpoint_region,r.endpoint_region))
    (;z,w,v)
end
const header="system root round order mode policy N C B R W D depth links replay_nodes hc_s cert_s total_s hc_bytes cert_bytes gc_s compile_s witness_bytes write_s replay_s replay_bytes replay_compile_s rss_B sha256"
function runroot(plan,tag,id,x,warm)
    stem=joinpath(out,"$tag-$id")
    if warm
        h=makehc(plan,x,tag,id)
        @assert h.value.success
        println((;tag,id,first_hc=h.time,hc_jit=h.compile_time))
        flush(stdout)
        for p in (:eager,:lazy)
            y=pair(plan,x,h.value,p)
            println((;tag,id,p,warmup=y.z.time,jit=y.z.compile_time,verify=y.v.time,rss=Sys.maxrss()))
            flush(stdout)
        end
    end
    # The interrupted GL6 batch has one complete pair and only half of round 2.
    # Keep the first pair verbatim. Round 2 needs a shared fresh HC trace.
    resume = tag == "gl6" && id == 30 && haskey(ENV, "GL6_PREFIX")
    prior = resume ? readlines(ENV["GL6_PREFIX"]) : String[]
    if resume
        @assert rounds == 2 && length(prior) == 4 && prior[1] == replace(header," "=>"\t")
        @assert startswith(prior[2],"gl6\t30\t1\t1\tpackage\tlazy\t")
        @assert startswith(prior[3],"gl6\t30\t1\t2\tpackage\teager\t")
    end
    pending = stem * (resume ? ".resuming" : ".partial")
    open(pending,"w") do f
        println(f,replace(header," "=>"\t"))
        if resume
            println(f,prior[2])
            println(f,prior[3])
        end
        for rep=(resume ? 2 : 1):rounds
            GC.gc()
            h=makehc(plan,x,tag,id)
            tr=h.value
            @assert tr.success
            endpoint=nothing
            order=isodd(rep+id) ? (:lazy,:eager) : (:eager,:lazy)
            for (k,p) in enumerate(order)
                GC.gc()
                z,w,v=pair(plan,x,tr,p)
                r=z.value
                c=r.counts
                isnothing(endpoint) || @assert all(isequal.(r.endpoint_region,endpoint))
                endpoint=r.endpoint_region
                digest=bytes2hex(sha256(w.value))
                if resume
                    @assert digest == last(split(prior[p === :lazy ? 2 : 3],'\t'))
                end
                file=stem*"-$p-$digest.wit"
                if !isfile(file)
                    write(file,w.value)
                end
                @assert read(file)==w.value
                row=(tag,id,rep,k,mode,p,r.original_segments,r.certified_hc_nodes,c.accepted,
                     c.rejected,c.trials,c.splits,r.max_depth,length(r.links),v.value.nodes,
                     h.time,z.time,h.time+z.time,h.bytes,z.bytes,z.gctime+h.gctime,z.compile_time+h.compile_time,
                     length(w.value),w.time,v.time,v.bytes,v.compile_time,Sys.maxrss(),digest)
                @assert length(row)==length(split(header))
                println(f,join(row,'\t'))
                flush(f)
                println((;tag,id,rep,p,N=r.original_segments,B=c.accepted,R=c.rejected,
                    links=length(r.links),hc=h.time,cert=z.time,replay=v.time,jit=z.compile_time+h.compile_time))
                flush(stdout)
            end
        end
    end
    mv(pending,stem*".tsv")
end
function run_system(spec)
    fields=split(spec,':')
    tag=first(fields)
    dir=joinpath(archive,"snapshot","inputs",tag)
    lines=readlines(joinpath(dir,"roots.txt"))
    ids=length(fields)==1 ? collect(eachindex(lines)) : parse.(Int,split(fields[2],','))
    if length(fields)==3
        ids=collect(first(ids):parse(Int,last(fields)))
    end
    todo=filter(i->!isfile(joinpath(out,"$tag-$i.tsv")),ids)
    isempty(todo) && return
    sys0=@timed Base.include(Main,joinpath(dir,"system.jl"))
    prep=@timed CH.TubePlan(CH.PolynomialInput(sys0.value))
    println((;tag,setup=sys0.time,plan=prep.time,rss=Sys.maxrss()))
    flush(stdout)
    for (i,id) in enumerate(todo)
        x=Base.include_string(Main,lines[id])
        try
            Base.invokelatest(runroot,prep.value,tag,id,x,i==1)
        catch e
            e isa InterruptException && rethrow()
            open(joinpath(out,"$tag-$id.error"),"w") do io
                showerror(io,e,catch_backtrace())
            end
            println(stderr,tag,"-",id,": ",sprint(showerror,e))
            i==1 && rethrow()
        end
    end
end
for spec in ARGS
    run_system(spec)
    GC.gc()
end
