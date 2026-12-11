include("../benchmark/row/tail4_row_path.jl")
include("../bench_family/register_kernel.jl")
import CertifiedHomotopyTracking as CH
using Symbolics: @variables
const tag=only(ARGS)
const dir=joinpath(@__DIR__,"fixtures",tag)
include(joinpath(dir,"system.jl")); include(joinpath(dir,"jac.jl"))
include("../bench_dense/post/live36support.jl")
const ps,root=make_system(C)
const n36=length(root)
const terms36=map(readlines(joinpath(dir,"terms"))) do l
    s=split(l);rat(z)=parse(Rational{BigInt},replace(z,"/"=>"//"))
    (parse(Int,s[1]),parse(Int,s[2]),Tuple(parse.(Int,s[3:end-2])),C(rat(s[end-1]),rat(s[end])))
end
const DEG=maximum(sum(z[3]) for z in terms36)
include("../bench_dense/post/ndshift.jl")
include("../bench_dense/post/certified_path.jl")
include("tracker.jl")
function optimized(f)
    rg=parentmodule(typeof(f));ex=transform(rg.get_expression(f))
    Core.eval(parentmodule(typeof(f).parameters[3]),ex)
end
function rebuilt(s)
    cp=s.compiled
    c=CH.CompiledHomotopy((j<=3 ? optimized(getfield(cp,j)) : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
    v=deepcopy(s);v.compiled=c;v
end
const ns=rebuilt(ps)
node(t,x)=CH._certify_trace_node(ns,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
const problem=(system=ps,homotopy=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(ps)),node=node)
firstops[]=ndplan()
function tracksys(bits)
    s,x=make_system(AcbField(bits)); cc=s.CC; cp=s.compiled
    @assert all(iszero,CH.evaluate_H(s,x,cc(0)))
    for (v,t) in ((x,cc(0)),(cc.(1:n36),cc(.5)))
        @assert all(Nemo.overlaps.(cc.(CH.evaluate_Jac(s,v,t)),orderedjac(v,t)))
        f=[sum((c*C(t)^u*prod(C(v[k])^e[k] for k=1:n36) for (i,u,e,c) in terms36 if i==j);init=C(0)) for j=1:n36]
        @assert all(Nemo.overlaps.(f,CH.evaluate_H(s,v,t)))
    end
    s.compiled=typeof(cp)((j==2 ? orderedjac : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
    s
end
const ds=tracksys(53)
const ev=evaluator(Reuse,Val(:plain),nothing,(s,x,t)->orderedjac(x,t),row_defect)
const starts=isfile(joinpath(dir,"starts.tsv")) ? map(readlines(joinpath(dir,"starts.tsv"))) do l
    s=parse.(Int,split(l));(id=s[1],x=[C(s[j],s[j+1]) for j=2:2:length(s)])
end : [(id=1,x=root)]
record(fields...)=open(io->println(io,join(fields,'\t')),"measure.tsv","a")

function cp_run(x,tr)
    v=kcert(ds,ev,ds.CC.(x),tr); calls=v.c.calls; rej=v.c.rejects
    v.ok && return (;v,calls,rej,bits=53)
    s=tracksys(85)
    z=kcert(s,ev,s.CC.(x),tr)
    (;v=z,calls=calls+z.c.calls,rej=rej+z.c.rejects,bits=85)
end
function measure(method,id,x,k,tr,hc)
    GC.gc();start=time_ns()
    try
        if method===:direct
            q=Reuse.arb_direct(ds,ds.CC.(x);max_bits=133,evaluator=ev);s=(time_ns()-start)*1e-9
            record(tag,id,k,method,q.status==:success,q.accepted,s,s,0,q.builds,q.bits_used,0)
            return q.status===:success ? C.(q.rootbox) : nothing
        elseif method===:kpost
            z=cp_run(x,tr);v=z.v;s=(time_ns()-start)*1e-9
            record(tag,id,k,method,v.ok,length(v.tubes),s,s+hc,z.rej,z.calls,z.bits,max(length(v.tubes)-1,0))
        else
            v=certify_from_trace(problem,x,tr);s=(time_ns()-start)*1e-9
            record(tag,id,k,method,v.ok,length(v.tubes),s,s+hc,v.counts.v[2],v.counts.v[6],256,length(v.links))
        end
        v.ok || return nothing
        b=C.(v.endpoint.x);unit=C(R("0 +/- 1"),R("0 +/- 1"))
        return b.+unit*C(v.endpoint.radius)
    catch err
        s=(time_ns()-start)*1e-9
        record(tag,id,k,method,false,-1,s,s+(method===:direct ? 0 : hc),-1,-1,-1,-1)
        showerror(stderr,err,catch_backtrace());println(stderr)
        return nothing
    end
end
function checkend(x,k,id,boxes)
    any(isnothing,values(boxes)) && return
    mid=CH.get_mid_vec(boxes[:rouche])
    for _=1:3
        mid=CH.get_mid_vec(mid-CH.compute_preconditioner(ps,mid,C(1))*CH.evaluate_H(ps,mid,C(1)))
    end
    n=CH._certify_trace_node(ps,(;t=1,x=mid);node_refinement_radius=1e-22,tau=.125,diagnostics=nothing,compact=true)
    ok= !isnothing(n) && all(all(contains.(b,n.x.+C(R("0 +/- 1"),R("0 +/- 1"))*C(n.radius))) for b in values(boxes))
    record(tag,id,k,:endpoint,ok,0,0,0,0,0,0,0)
end
function main()
    trbad=(;success=false)
    @assert !kcert(ds,ev,ds.CC.(root),trbad).ok
    for k=0:2, (idx,z) in enumerate(k==0 ? starts[1:1] : starts)
        GC.gc();a=time_ns();tr=trace_from_root(problem,z.x); hc=(time_ns()-a)*1e-9
        record(tag,z.id,k,:hc,tr.success,length(tr.trace),hc,hc,0,0,0,0)
        order=circshift([:direct,:kpost,:rouche],mod(idx,3)); iseven(k) && reverse!(order)
        boxes=Dict(m=>measure(m,z.id,z.x,k,tr,hc) for m in order)
        checkend(z.x,k,z.id,boxes)
        println(tag," ",z.id," round ",k);flush(stdout)
    end
end
main()
