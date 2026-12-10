using CertifiedHomotopyTracking
import Nemo
const CH=CertifiedHomotopyTracking
include("live36support.jl")
const dir=joinpath(@__DIR__,"..","coarse_inputs","gl11")
include(joinpath(dir,"system.jl"))
const root=open(joinpath(dir,"roots.txt")) do io
    for i=1:100;readline(io);end
    Core.eval(Main,Meta.parse(readline(io)))
end
const srcmode=ARGS[1]
const prof=length(ARGS)>1 && ARGS[2]=="profile"
const stats=zeros(3,3)
function wrapped(f,j)
    function measured(args...)
        t=time_ns();c=Base.cumulative_compile_time_ns()[1]
        z=Base.invokelatest(f,args...)
        stats[j,1]+=(time_ns()-t)*1e-9
        stats[j,2]+=(Base.cumulative_compile_time_ns()[1]-c)*1e-9
        stats[j,3]+=1
        z
    end
end
function evaluators(s)
    cp=s.compiled
    fs=map(1:3) do i
        f=getfield(cp,i)
        if srcmode=="rebuilt"
            ex=transform(parentmodule(typeof(f)).get_expression(f))
            f=Core.eval(parentmodule(typeof(f).parameters[3]),ex)
        end
        prof ? wrapped(f,i) : f
    end
    if srcmode=="original" && !prof;return s;end
    z=deepcopy(s)
    z.compiled=CH.CompiledHomotopy((i<=3 ? fs[i] : getfield(cp,i) for i=1:fieldcount(typeof(cp)))...)
    z
end
const s=@time evaluators(sys)
const hom=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(sys))
const st=CH._refine_start_for_hc_trace(sys,root,0;radius=1e-8,tau=.125)
const tr=CH.collect_hc_trace(hom,ComplexF64.(st))
@assert tr.success
const p=first(CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source)))
const input=(t=Rational{BigInt}(p.t),x=p.x)
@assert input.t==0
function dumpball(x)
    ptr=ccall((:arb_dump_str,Nemo.libflint),Ptr{UInt8},(Ref{ArbFieldElem},),x)
    try unsafe_string(ptr) finally ccall((:flint_free,Nemo.libflint),Cvoid,(Ptr{Cvoid},),ptr) end
end
function signature(n)
    join([string(n.t),bitstring(n.radius),
          [dumpball(h(z)) for v in (input.x,n.x,n.A,n.v) for z in v for h in (real,imag)]...],"|")
end
cert()=CH._certify_trace_node(s,input;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
function measure(rep)
    GC.gc();fill!(stats,0)
    now=time_ns(); c0=Base.cumulative_compile_time_ns()[1]
    n=Base.invokelatest(cert)
    c1=Base.cumulative_compile_time_ns()[1]; t=time_ns()
    @assert n!==nothing && n.t==0 && length(n.v)==2
    println("NODE ",rep," ",(t-now)*1e-9," ",(c1-c0)*1e-9)
    for (j,k) in enumerate(("H","J","dt"))
        prof && println("EVAL ",rep," ",k," ",join(stats[j,:]," "))
    end
    println("SIG ",signature(n));flush(stdout)
end
Base.cumulative_compile_timing(true)
for rep=0:5;measure(rep);end
