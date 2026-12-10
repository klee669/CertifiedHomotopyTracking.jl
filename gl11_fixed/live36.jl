# The parent reads /proc while Julia waits here; no profiler in the measured process.
function mark(name)
    if haskey(ENV,"PC_INPUT")
        println("STAMP ",name);flush(stdout);return
    end
    println("RSS_STAGE ",name);flush(stdout);readline(stdin)=="go" || error("monitor")
end
mark("julia")
using CertifiedHomotopyTracking
import Nemo
const CH=CertifiedHomotopyTracking
mark("package")
include("live36support.jl")
const dir=joinpath(@__DIR__,"..","coarse_inputs",get(ENV,"PC_INPUT","gl36"))
mark("functions_fields")
include(joinpath(dir,"system.jl"))
const root36=open(joinpath(dir,"roots.txt")) do io
    for _ in 2:parse(Int,get(ENV,"PC_ROOT","1"));readline(io);end
    Core.eval(Main,Meta.parse(readline(io)))
end
const n36=length(root36)
const terms36=map(readlines(joinpath(dir,"terms"))) do l
    s=split(l);rat(z)=parse(Rational{BigInt},replace(z,"/"=>"//"))
    (parse(Int,s[1]),parse(Int,s[2]),Tuple(parse.(Int,s[3:end-2])),C(rat(s[end-1]),rat(s[end])))
end
const DEG=maximum(sum(t[3]) for t in terms36)
mark("input_system")
include("ndshift.jl")
function optimized(f)
    rg=parentmodule(typeof(f))
    ex=transform(rg.get_expression(f))
    Core.eval(parentmodule(typeof(f).parameters[3]),ex)
end
function node_system(s, mode=:rebuilt)
    mode===:original && return s
    mode===:rebuilt || throw(ArgumentError("expected original or rebuilt node evaluators"))
    cp=s.compiled
    nc=CH.CompiledHomotopy((j<=3 ? optimized(getfield(cp,j)) : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
    ns=deepcopy(s);ns.compiled=nc;ns
end
const ns36=node_system(sys,Symbol(get(ENV,"NODE_EVALUATOR","rebuilt")))
node(t,x)=CH._certify_trace_node(ns36,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
mark("node_evaluators")
const owner=CH.prepare_posteriori_tracker(sys)
const hom=CH.posteriori_hc_homotopy(owner)
if get(ENV,"PC_PROFILE","0")=="1"
    include("jit101.jl")
end
function certify36()
    empty!(event);c=TrialCounts(zeros(Int,6))
    st=CH._refine_start_for_hc_trace(sys,root36,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hom,ComplexF64.(st));tr.success || error("HC failed")
    firstops[]=ndplan()
    n=certify_from_trace(root36,c,tr)
    n!==nothing && n.t==1 || error("uncertified")
    (n,c)
end
mark("hc_ready")
function measure_path(rep)
    rep>0 && GC.gc()
    start=time_ns()
    n,c=get(ENV,"PC_PROFILE","0")=="1" ? profile101() : certify36()
    elapsed=(time_ns()-start)*1e-9
    rep==0 && mark("first")
    if get(ENV,"PC_PROFILE","0")=="1"
        for (phase,wall,comp,recomp) in samples
            println("PHASE ",rep," ",phase," ",wall," ",comp," ",recomp)
        end
    end
    w=filter(e->e.ok,event)
    @assert length(w)==c.v[1] && first(w).a.t==0 && last(w).b===n
    @assert all(w[j].b===w[j+1].a for j=1:length(w)-1)
    if rep==0 && haskey(ENV,"TUBE_AUDIT")
        audit_tubes(n)
    end
    println("PATH ",rep," ",elapsed," ",c.v[1]," ",c.v[2]," ",length(w)-1," ",n.t)
    flush(stdout)
end
if haskey(ENV,"TUBE_AUDIT")
    include("tube_audit.jl")
end
if haskey(ENV,"GL_BATCH")
    include("fiber_new.jl")
elseif haskey(ENV,"PC_INPUT")
    for rep in 0:4;measure_path(rep);end
else
    certify36();mark("first");certify36();mark("second")
end
