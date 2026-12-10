const samples=Tuple{Symbol,Float64,Float64,Float64}[]
start101()=CH._refine_start_for_hc_trace(sys,root36,0;radius=1e-8,tau=.125)
trace101(x)=CH.collect_hc_trace(hom,ComplexF64.(x))
function nodes101(tr)
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    [node(Rational{BigInt}(p.t),p.x) for p in pts]
end
# Use the original coarsening loop verbatim, including endpoint and interior checks.
const original101=read(joinpath(@__DIR__,"live36support.jl"),String)
const suffix101=split(split(original101,"function certify_from_trace(x,c,tr)";limit=2)[2],
                      "    any(isnothing,ns)";limit=2)[2]
include_string(Main,"function tubes101(x,c,ns)\n    any(isnothing,ns)"*
               first(split(suffix101,"\nfm(p)=";limit=2)))
function phase101(label,@nospecialize(f),args...)
    start=time_ns(); c0,r0=Base.cumulative_compile_time_ns()
    result=Base.invokelatest(f,args...)
    c1,r1=Base.cumulative_compile_time_ns();stop=time_ns()
    push!(samples,(label,(stop-start)*1e-9,(c1-c0)*1e-9,(r1-r0)*1e-9))
    result
end
function profile101()
    empty!(samples);empty!(event);c=TrialCounts(zeros(Int,6))
    x=phase101(:start,start101)
    tr=phase101(:hc,trace101,x);@assert tr.success
    firstops[]=phase101(:shiftplan,ndplan)
    ns=phase101(:nodes,nodes101,tr)
    n=phase101(:tubes,tubes101,root36,c,ns)
    @assert n!==nothing && n.t==1
    n,c
end
Base.cumulative_compile_timing(true)
