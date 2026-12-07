# Isolated benchmark using the archived Float64 preconditioner and direct proof.
cases=copy(ARGS);empty!(ARGS)
include("fasttube.jl")
function install_hybrid()
    src=read(joinpath(@__DIR__,"fasttube.jl"),String)
    head=slice(src,"function fp(S,a,b;other=nothing)","    r=fill(max(1e-12")
    body=slice(src,"    A=cc.(M)","    if !isnothing(other)")
    Base.include_string(Main,subst(head,"function fp(S,a,b;other=nothing)","function hybrid(S,a,b)")*body*"""
        r=max.(max(1e-12,a.radius,b.radius),4 .* CHT._box_norm.(R) ./ 0.875)
        proof(S,a,b,x,t,A,R,B,I0,r)
    end
    """)
end
install_hybrid()
function hybrid_attempt(S,a,b,P)
    if mode[]===:hybrid
        hit=trackprobe(hybrid,S,a,b)
        isnothing(hit) || return hit
    end
    old(S,a,b,P)
end
Base.include_string(Main,subst(subst(s,"benchcert(","hybrid_cert("),"hit=attempt(","hit=hybrid_attempt("))
function fullrun(tag,P)
    hc=CHT.posteriori_hc_homotopy(CHT.prepare_posteriori_tracker(P.S))
    trace()=CHT.collect_hc_trace(hc,ComplexF64.(P.start))
    tr=trace();@assert tr.success
    pts=CHT._prepare_trace_points(P.S,tr.trace;time_map=CHT._posteriori_default_time_map(P.S.source))
    @assert pts[1].t==0 && pts[end].t==1
    hct=median([(@elapsed begin z=trace();@assert z.trace==tr.trace end) for _=1:7])
    ep=tree=nothing
    for (i,m) in enumerate((:base,:arb,:hybrid, :base,:hybrid,:arb, :hybrid,:arb,:base, :arb,:base,:hybrid))
        mode[]=m;empty!(times);empty!(counts);GC.gc()
        v=@timed hybrid_cert(P,pts,1);r,e=v.value
        @assert all(x->all(last,x),r)
        isnothing(ep) || @assert all(isequal.(ep,e))
        if isnothing(tree);tree=r;ep=e;end
        println("ROW ",join((tag,i,m,length(pts),sum(length,r),hct,v.time,v.bytes,get(counts,:hit,0),get(counts,:miss,0),get(times,:hit,0)/1e9,get(times,:miss,0)/1e9)," "))
        println("CHECK ",tag," ",i," ",m," endpoint_equal=true tree_equal=",isequal(tree,r)," gc_s=",v.gctime)
        flush(stdout)
    end
end
for tag in cases
    println("BEGIN ",tag);flush(stdout)
    P=setup(tag);Base.invokelatest(fullrun,tag,P)
end
