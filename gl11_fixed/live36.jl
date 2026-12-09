# The parent reads /proc while Julia waits here; no profiler in the measured process.
function mark(name)
    println("RSS_STAGE ",name);flush(stdout);readline(stdin)=="go" || error("monitor")
end
mark("julia")
using CertifiedHomotopyTracking
import Nemo
const CH=CertifiedHomotopyTracking
mark("package")
include("live36support.jl")
const dir=joinpath(@__DIR__,"..","coarse_inputs","gl36")
mark("functions_fields")
include(joinpath(dir,"system.jl"))
const root36=Core.eval(Main,Meta.parse(only(readlines(joinpath(dir,"roots.txt")))))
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
function node_system(s)
    cp=s.compiled
    nc=CH.CompiledHomotopy((j<=3 ? optimized(getfield(cp,j)) : getfield(cp,j) for j=1:fieldcount(typeof(cp)))...)
    ns=deepcopy(s);ns.compiled=nc;ns
end
const ns36=node_system(sys)
node(t,x)=CH._certify_trace_node(ns36,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
mark("node_evaluators")
const owner=CH.prepare_posteriori_tracker(sys)
const hom=CH.posteriori_hc_homotopy(owner)
function certify36()
    empty!(event);c=TrialCounts(zeros(Int,6))
    st=CH._refine_start_for_hc_trace(sys,root36,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hom,ComplexF64.(st));tr.success || error("HC failed")
    firstops[]=ndplan()
    n=certify_from_trace(root36,c,tr)
    n!==nothing && n.t==1 || error("uncertified")
    println("CERT t=",n.t," counts=",c.v)
    nothing
end
mark("hc_ready")
certify36()
mark("first")
certify36()
mark("second")
