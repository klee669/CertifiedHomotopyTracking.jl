include("../benchmark/row/tail4_row_path.jl")
include("../bench_family/register_kernel.jl")
using Symbolics: @variables
import CertifiedHomotopyTracking as CH
const tag=only(ARGS)
const dir=abspath("results",tag)
include(joinpath(dir,"system.jl"))
include(joinpath(dir,"jac.jl"))
include("post/live36support.jl")
const ps,root=make_system(C)
const n36=length(root)
const terms36=map(readlines(joinpath(dir,"terms"))) do l
    s=split(l); rat(z)=parse(Rational{BigInt},replace(z,"/"=>"//"))
    (parse(Int,s[1]), parse(Int,s[2]), Tuple(parse.(Int,s[3:end-2])), C(rat(s[end-1]),rat(s[end])))
end
const DEG=maximum(sum(z[3]) for z in terms36)
include("post/ndshift.jl")
include("post/certified_path.jl")
function optimized(f)
    rg=parentmodule(typeof(f));ex=transform(rg.get_expression(f))
    Core.eval(parentmodule(typeof(f).parameters[3]),ex)
end
function rebuild(s)
    cp=s.compiled
    nc=CH.CompiledHomotopy((j<=3 ? optimized(getfield(cp,j)) : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
    ns=deepcopy(s);ns.compiled=nc;ns
end
const ns=rebuild(ps)
node(t,x)=CH._certify_trace_node(ns,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
const problem=(system=ps,homotopy=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(ps)),node=node)
firstops[]=ndplan()
const ds,xx=make_system(AcbField(53))
let cp=ds.compiled,cc=ds.CC
    @assert all(iszero,Reuse.evaluate_H(ds,xx,cc(0)))
    for (x,t) in ((xx,cc(0)),(cc.(1:n36),cc(.5)))
        @assert all(Nemo.overlaps.(cc.(Reuse.evaluate_Jac(ds,x,t)),orderedjac(x,t)))
        f=[sum((c*C(t)^u*prod(C(x[k])^e[k] for k=1:n36) for (i,u,e,c) in terms36 if i==j);init=C(0)) for j=1:n36]
        @assert all(Nemo.overlaps.(f,Reuse.evaluate_H(ds,x,t)))
    end
    ds.compiled=typeof(cp)((j==2 ? orderedjac : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
end
const ev=evaluator(Reuse,Val(:plain),nothing,(s,x,t)->orderedjac(x,t),row_defect)
function out(fields...)
    open(io->println(io,join(fields,'\t')),joinpath(dir,"times.tsv"),"a")
end
function one(method,k)
    GC.gc()
    if method==:direct
        tm=@timed Reuse.arb_direct(ds,xx;max_bits=133,evaluator=ev);v=tm.value
        out(method,k,v.status,v.accepted,v.bits_used,tm.time,tm.bytes)
        @assert v.status===:success && v.t==1
        return v.rootbox
    elseif method==:post
        ti=time_ns()
        trace=trace_from_root(problem,root)
        th=time_ns()
        r=certify_from_trace(problem,root,trace)
        te=time_ns()
        out(method,k,r.ok,length(r.tubes),length(r.links),(te-ti)*1e-9,(te-th)*1e-9,(th-ti)*1e-9,length(trace.trace),length(r.attempts))
        @assert r.ok && length(r.links)==length(r.tubes)-1 && r.endpoint.t==1
        return r.endpoint
    else
        file=joinpath(dir,"input.json")
        s=read(`$(ENV["RUST_EXE"]) --jobs 1 --stats --arithmetic arb $file`,String)
        write(joinpath(dir,"rust-$k.log"),s)
        cap(p)=only(match(p,s).captures)
        @assert cap(r"\"failures\":(\d+)")=="0"
        out(method,k,"success",cap(r"\"steplist\":\[(\d+)\]"),cap(r"\"maxpreclist\":\[(\d+)\]"),cap(r"\"time\":([.0-9eE+-]+)"),cap(r"\"overheadtime\":([.0-9eE+-]+)"))
    end
end
function runpaired()
    order=(:rust,:direct,:post)
    cache=Dict{Symbol,Any}()
    for (k,seq) in enumerate((order,order,reverse(order),(:direct,:post,:rust),(:rust,:post,:direct)))
        for method in seq
            cache[method]=one(method,k-1)
        end
        p=cache[:post]; j=cache[:direct]
        unit=C(R("0 +/- 1"),R("0 +/- 1"))
        bb=[v+unit*C(p.radius) for v in p.x]
        out(:crosscheck,k-1,all(Nemo.overlaps.(C.(j),bb)),all(contains.(C.(j),bb)))
        println(tag," round ",k-1," done");flush(stdout)
    end
end
if haskey(ENV,"BEZOUT_FIVE")
    include("five.jl")
else
    runpaired()
end
