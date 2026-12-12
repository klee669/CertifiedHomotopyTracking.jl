using CertifiedHomotopyTracking, Nemo, LinearAlgebra
import CertifiedHomotopyTracking as CH
include("../benchmark/row/tail4_row_path.jl")
include("../bench_family/register_kernel.jl")
include("../bench_dense/post/live36support.jl")
const tag=ARGS[1];const dir=abspath("results",tag)
include(joinpath(dir,"system.jl"))
ARGS[2]=="post" || include(joinpath(dir,"charts.jl"))
const starts=include_string(Main,"["*join(readlines(joinpath(dir,"roots.txt")),",\n")*"]")
const n36=length(first(starts))
const terms36=map(readlines(joinpath(dir,"terms"))) do line
    f=split(line);q(s)=parse(Rational{BigInt},replace(s,"/"=>"//"))
    (parse(Int,f[1]),parse(Int,f[2]),Tuple(parse.(Int,f[3:end-2])),C(q(f[end-1]),q(f[end])))
end
@assert all(x->x[2] in (0,1),terms36)
const DEG=maximum(sum(x[3]) for x in terms36)
include("../bench_dense/post/ndshift.jl")
include("../bench_dense/post/certified_path.jl")
include("projective.jl")
firstops[]=ndplan()

function optimized(f)
    rg=parentmodule(typeof(f));ex=transform(rg.get_expression(f))
    Core.eval(parentmodule(typeof(f).parameters[3]),ex)
end
function withkernels(s,h,j,dt)
    q=deepcopy(s);cp=s.compiled
    q.compiled=CH.CompiledHomotopy(h,j,dt,(getfield(cp,i) for i=4:fieldcount(typeof(cp)))...)
    q
end
function setup(mode; slp_H=false)
    if mode=="post"
        cp=sys.compiled
        s=withkernels(sys,optimized(cp.func_H),optimized(cp.func_Jx),optimized(cp.func_dt))
        node(t,x)=CH._certify_trace_node(s,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        return (;system=sys,homotopy=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(sys)),node)
    end
    s=CH.system_with_precision(sys,53); cp=s.compiled
    atlas=[withkernels(s,i==1 && !slp_H ? cp.func_H : compiled_f[i],compiled_j[i],i==1 ? cp.func_dt : compiled_dt[i]) for i=1:n36+1]
    pt=s.CC.(starts[1]);t=s.CC(.375)
    @assert all(Nemo.overlaps.(s.CC.(CH.evaluate_Jac(s,pt,t)),compiled_j[1](pt,t)))
    @assert all(Nemo.overlaps.(s.CC.(CH.evaluate_H(s,pt,t)),compiled_f[1](pt,t)))
    atlas
end
function trial(prep,mode,i)
    x=starts[i];unit=C(R("0 +/- 1"),R("0 +/- 1"))
    if mode=="post"
        hc=@timed trace_from_root(prep,x)
        cert=@timed certify_from_trace(prep,x,hc.value)
        v=cert.value
        b=v.ok ? v.endpoint.x .+unit*C(v.endpoint.radius) : nothing
        return (;ok=v.ok,steps=length(v.tubes),s=hc.time+cert.time,hc=hc.time,cert=cert.time,
                bytes=hc.bytes+cert.bytes,certbytes=cert.bytes,detail=length(v.links),box=b)
    end
    tm=@timed direct_path(prep,prep[1].CC.(x),mode=="jl-on");v=tm.value
    (;ok=v.ok,steps=v.steps,s=tm.time,hc=0.,cert=tm.time,bytes=tm.bytes,certbytes=tm.bytes,
      detail=string(v.status,":",v.switches),box=v.box)
end
function batch(mode,prep)
    count=length(starts);file=joinpath(dir,mode*".tsv")
    open(file,"w") do out
        println(out,"root\tok\tsteps\tseconds\thc_s\tcert_s\tbytes\tcert_bytes\tstatus_or_links")
        flush(out)
        warm=@elapsed try trial(prep,mode,1) catch e;showerror(stderr,e,catch_backtrace());println(stderr);end
        println("warmup ",mode," ",warm);flush(stdout)
        work=0.;boxes=Vector{Vector{AcbFieldElem}}();exempt=tag=="dense5d4"
        ids=unique(vcat(1,cld(count,2),count,collect(1:count)))
        for (pos,i) in enumerate(ids)
            t=time();GC.gc(false)
            try
                r=trial(prep,mode,i);work+=r.s
                println(out,join((i,r.ok,r.steps,r.s,r.hc,r.cert,r.bytes,r.certbytes,r.detail),'\t'))
                if r.ok
                    push!(boxes,C.(r.box))
                end
            catch e
                work+=time()-t
                println(out,join((i,false,-1,time()-t,NaN,NaN,-1,-1,replace(sprint(showerror,e),'\n'=>' ','\t'=>' ')),'\t'))
                showerror(stderr,e,catch_backtrace());println(stderr)
            end
            flush(out)
            if !exempt && pos>=3 && pos<count && (work>3600 || work/pos*count>3600)
                println("budget skip ",tag," ",mode," measured ",pos," projected ",work/pos*count);break
            end
        end
        distinct=all(!all(Nemo.overlaps.(boxes[i],boxes[j])) for i in eachindex(boxes) for j=1:i-1)
        println("endpoint audit ",tag," ",mode," certified ",length(boxes),"/",count," pairwise disjoint ",distinct)
        open(io->println(io,length(boxes),'\t',count,'\t',distinct),joinpath(dir,mode*".audit"),"w")
    end
end
# Node evaluators are installed with Core.eval. Enter the latest world once,
# outside the warmup and path timers, not once per evaluation.
if abspath(PROGRAM_FILE)==@__FILE__
    Base.invokelatest(batch,ARGS[2],setup(ARGS[2]))
end
