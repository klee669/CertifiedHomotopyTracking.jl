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

module Flat
import CertifiedHomotopyTracking: PolynomialInput, _PathWitness, _coefficient_value,
    _endpoint_enclosure_x, evaluate_H, evaluate_Jac, evaluate_dt, get_mid_vec, get_mid,
    load_certificate
using Nemo, LinearAlgebra
include("flat_reference.jl")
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
    mode==:flat && return Flat.verify_certificate(input,anchor,source)
    mode==:shift && return CH.verify_certificate(input,anchor,source)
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

function bench()
    cases=[fixture(i,s) for i in eachindex(starts) for s in ("eager","lazy")]
    order=(:original,:flat,:shift)
    ref=Dict{String,Any}()
    for m in order
        @assert check(m,starts[1],IOBuffer(first(cases).data)).success
    end
    open(joinpath(dir,tag*".tsv"),"w") do io
        println(io,"system\troot\tpolicy\tsha256\tround\tmethod\tseconds\tbytes\tgc_s\tcompile_s\ttubes\tlinks\tnodes\tmax_q\tendpoint_equal")
        for k in 1:2, m in (k==1 ? order : reverse(order))
            GC.gc()
            elapsed=0.0
            allocated=0
            for f in cases
                tm=@timed check(m,starts[f.id],IOBuffer(f.data))
                q=tm.value
                @assert q.success && q.status==:success && q.failed_tube==0 && isfinite(q.max_q) && q.max_q<1 (tag,m,f.id,q.status,q.failed_tube)
                @assert (q.tubes,q.links,q.nodes)==f.counts
                if k==1 && m==:original
                    ref[f.sha]=q.endpoint_region
                end
                same=all(isequal.(ref[f.sha],q.endpoint_region))
                @assert same
                println(io,join((tag,f.id,f.policy,f.sha,k,m,tm.time,tm.bytes,tm.gctime,tm.compile_time,
                                q.tubes,q.links,q.nodes,q.max_q,same),'\t'))
                elapsed+=tm.time
                allocated+=tm.bytes
            end
            flush(io)
            println((;tag,k,m,elapsed,allocated));flush(stdout)
        end
    end
    controls(first(cases),order)
    println("PASS ",tag," ",length(cases));flush(stdout)
end
bench()
