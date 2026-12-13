import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA
BLAS.set_num_threads(1)
const C = AcbField(256)
const tag = ARGS[1]
const src = joinpath(@__DIR__,"snapshot","inputs",tag)
include(joinpath(src,"system.jl"))
const input = CH.PolynomialInput(sys)

const starts = [include_string(Main,line) for line in readlines(joinpath(src,"roots.txt"))]
const dir = "replay"
const archive = joinpath("saved",startswith(tag,"kat") ? "katsura" : tag=="seed4-m5" ? "first" : "ed")
@assert Threads.nthreads()==1 && precision(C)==256
@assert length(starts)==(tag=="kat7" ? 128 : tag=="kat6" ? 64 : 1)

module Original
import CertifiedHomotopyTracking: PolynomialInput, _PathWitness, _coefficient_value,
    _endpoint_enclosure_x, evaluate_H, evaluate_Jac, evaluate_dt, get_mid_vec, get_mid,
    load_certificate
using Nemo, LinearAlgebra
include("original_reference.jl")
end

module Current
import CertifiedHomotopyTracking: PolynomialInput, _PathWitness, _coefficient_value,
    _endpoint_enclosure_x, evaluate_H, evaluate_Jac, evaluate_dt, get_mid_vec, get_mid,
    load_certificate
using Nemo, LinearAlgebra
include("current_reference.jl")
end


function fixture(id,policy)
    lines=readlines(joinpath(archive,"$tag-$id.tsv"))
    rows=[Dict(zip(split(lines[1],'\t'),split(line,'\t'))) for line in lines[2:end]]
    records=filter(r->r["policy"]==policy,rows)
    sha=only(unique(r["sha256"] for r in records))
    data=read(joinpath(archive,"$tag-$id-$policy-$sha.wit"))
    @assert bytes2hex(sha256(data))==sha
    counts=only(unique((parse(Int,r["B"]),parse(Int,r["links"]),parse(Int,r["replay_nodes"])) for r in records))
    (;id,policy,data,sha,counts)
end

function check(mode,anchor,source)
    mode==:original && return Original.verify_certificate(input,anchor,source)
    mode==:current && return Current.verify_certificate(input,anchor,source)
    mode==:scratch && return CH.verify_certificate(input,anchor,source)
    error(mode)
end

function controls(f,methods)
    w=CH.load_certificate(input,IOBuffer(f.data))
    anchor=starts[f.id]
    for m in methods
        @assert check(m,anchor .+ 2,w).status==:start_mismatch
        narrow=deepcopy(w)
        narrow.tubes[1].radii[1]=nextfloat(0.0)
        @assert check(m,anchor,narrow).status==:containment_failed
        wide=deepcopy(w)
        wide.tubes[1].radii .= 1.0e6
        @assert check(m,anchor,wide).status==:bound_failed
        reordered=deepcopy(w)
        reordered.tubes[2]=reordered.tubes[1]
        @assert check(m,anchor,reordered).status==:time_order
    end
end


const methods3 = (:original,:current,:scratch)
const orders = [methods3,reverse(methods3),(:current,:scratch,:original),(:original,:scratch,:current)]
function sample(m,f)
    @timed check(m,starts[f.id],IOBuffer(f.data))
end
function validate(q,f,ref)
    @assert q.success && q.status==:success && q.failed_tube==0 && q.max_q < 1
    @assert (q.tubes,q.links,q.nodes)==f.counts
    old=get!(ref,f.sha,q)
    @assert all(isequal.(old.endpoint_region,q.endpoint_region))
    @assert isequal(q.max_q,old.max_q)
end

function runblock(io,m,k,kind,cases,ref)
    GC.gc()
    result=NamedTuple[]
    for (pos,f) in enumerate(cases)
        tm=sample(m,f)
        q=tm.value
        validate(q,f,ref)
        push!(result,(;m,k,kind,pos,f.id,f.policy,f.sha,tm.time,tm.bytes,tm.gctime,
                       tm.compile_time,pauses=tm.gcstats.pause,full=tm.gcstats.full_sweep,
                       q.tubes,q.links,q.nodes,q.max_q))
    end
    # A separate diagnostic: never silently subtract GC or hide deferred cleanup.
    drain=@timed GC.gc()
    for row in result
        println(io,join((tag,values(row)...,drain.time,drain.gctime,Sys.maxrss()),'\t'))
    end
    flush(io)
    println((;tag,m,k,kind,n=length(cases),seconds=sum(x.time for x in result),drain=drain.time))
    flush(stdout)
end

function bench()
    ed=startswith(tag,"seed")
    id=ed ? 1 : tag=="kat6" ? 40 : 47
    target=fixture(id,tag=="kat7" ? "lazy" : "eager")
    ref=Dict{String,Any}()
    open(joinpath(dir,tag*".tsv"),"w") do io
        println(io,"tag\tmethod\tround\tkind\tpos\troot\tpolicy\tsha256\tseconds\tbytes\tgc_s\tcompile_s\tpauses\tfull\ttubes\tlinks\tnodes\tmax_q\tdrain_s\tdrain_gc_s\tmaxrss")
        for m in methods3
            runblock(devnull,m,0,:warm,[target],ref)
        end
        # No other witness has yet been read or verified.
        for k in 1:(ed ? 2 : 6), m in orders[mod1(k,4)]
            runblock(io,m,k,:isolated,[target],ref)
        end
        if !ed
            # Change position, not membership. Include eager and lazy neighbors.
            cases=[fixture(i,s) for i in (id-6):(id+6) for s in ("eager","lazy")]
            sequences=(cases,reverse(cases),circshift(cases,7),circshift(reverse(cases),-7))
            for (k,seq) in enumerate(sequences), m in orders[k]
                runblock(io,m,k,:mixed,seq,ref)
            end
            # Hold the witness fixed; allow allocations to accumulate between calls.
            for k in 1:2, m in orders[k]
                runblock(io,m,k,:repeat,fill(target,14),ref)
            end
        end
    end
    controls(target,methods3)
    println("PASS ",tag," ",length(ref))
end
bench()
