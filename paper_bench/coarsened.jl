include("dense36.jl")

node(t,x)=CH._certify_trace_node(sys,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
struct TrialCounts
    v::Vector{Int}  # accepted, rejected, skipped certified nodes, node failures, depth splits, verifier calls
end
mutable struct PhaseTimes
    trace_start::UInt64
    trace_end::UInt64
    cert_end::UInt64
end
function certify_interval(a,b,interior,c)
    r=Float64[];c.v[6]+=1
    ok,_=dense_edge(a,b,r)
    if ok && !isempty(interior)
        p=herm(a,b)
        for n in interior
            u=C((n.t-a.t)/(b.t-a.t))
            if !all(up(abs(evaluate(p[j],u)-n.x[j])+2R(n.radius))<r[j] for j in eachindex(r))
                ok=false;break
            end
        end
    end
    if ok;c.v[1]+=1;c.v[3]+=length(interior);else;c.v[2]+=1;end
    ok
end
function bridge(a,b,c,depth)
    # Parent already failed: do not perform the same test twice.
    depth>=8 && return nothing
    p=herm(a,b);m=node((a.t+b.t)/2,[evaluate(q,C(1//2)) for q in p])
    if isnothing(m);c.v[4]+=1;return nothing;end
    c.v[5]+=1
    for (l,r) in ((a,m),(m,b))
        certify_interval(l,r,(),c) || !isnothing(bridge(l,r,c,depth+1)) || return nothing
    end
    b
end
function post(x,c,phases)
    phases.trace_start=time_ns()
    hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(sys))
    st=CH._refine_start_for_hc_trace(sys,x,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hc,ComplexF64.(st))
    phases.trace_end=time_ns()
    tr.success || return nothing
    try
        return certify_from_trace(x,c,tr)
    finally
        phases.cert_end=time_ns()
    end
end
function certify_from_trace(x,c,tr)
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    ns=[node(Rational{BigInt}(p.t),p.x) for p in pts]
    any(isnothing,ns) && return nothing
    @assert ns[1].t==0 && ns[end].t==1
    all(abs.(ns[1].x-x).<R(ns[1].radius)) || return nothing
    i=1;h=Rational{BigInt}(.1)
    times=[n.t for n in ns]
    while i<length(ns)
        target=min(1,times[i]+h);k=clamp(searchsortedfirst(times,target),i+1,length(ns))
        j=k>i+1 && target-times[k-1]<=times[k]-target ? k-1 : k
        step=times[j]-times[i]
        if certify_interval(ns[i],ns[j],@view(ns[i+1:j-1]),c)
            i=j;h=2step
        elseif j>i+1
            h=min(step/2,times[j-1]-times[i])
        else
            isnothing(bridge(ns[i],ns[j],c,0)) && return nothing
            i=j;h=step
        end
    end
    ns[end]
end
function advance(a,t)
    h=C(t-a.t);v=C(t);x=CH.get_mid_vec(a.x+h.*a.v)
    for _ in 1:12
        dx=CH.compute_preconditioner(sys,x,v)*CH.evaluate_H(sys,x,v)
        all(isfinite,dx) || return nothing
        x=CH.get_mid_vec(AcbFieldElem[x[j]-dx[j] for j in eachindex(x)])
        maximum(up(abs(z)) for z in dx)<2.0^-44 && break
    end
    node(t,x)
end
function online(x,c)
    h=Rational{BigInt}(.1);a=node(zero(h),x)
    isnothing(a) && return nothing
    all(abs.(a.x-x).<R(a.radius)) || return nothing
    for _ in 1:4096
        a.t==1 && return a
        h<1//2^25 && return nothing
        step=min(h,1-a.t);b=nothing
        try
            m=advance(a,a.t+step/2)
            if !isnothing(m)
                b=advance(m,a.t+step)
            end
            if isnothing(b)
                c.v[4]+=1
            elseif certify_interval(a,b,(m,),c)
                a=b;h=2step;continue
            end
        catch e
            e isa DomainError || e isa DivideError || e isa LinearAlgebra.SingularException || rethrow()
            c.v[4]+=1
        end
        h=step/2
    end
    nothing
end

roots=[Core.eval(Main,Meta.parse(l)) for l in readlines(joinpath(dir,"roots.txt"))]
mode=ENV["GL_MODE"]
@assert mode in ("online","post")
ids=haskey(ENV,"GL_IDS") ? parse.(Int,split(ENV["GL_IDS"],',')) : collect(1:length(roots))
for k in [0;ids]
    GC.gc();c=TrialCounts(zeros(Int,6));println("BEGIN ",k);flush(stdout)
    try
        x=roots[k==0 ? first(ids) : k];phase=PhaseTimes(0,0,0)
        m=@timed (mode=="post" ? post(x,c,phase) : online(x,c));b=m.value
        println("DONE ",k," ",!isnothing(b)," ",join(c.v," ")," ",m.time," ",m.bytes)
        if mode=="post" && phase.cert_end!=0
            println("PHASE_NS ",k," ",phase.trace_end-phase.trace_start," ",phase.cert_end-phase.trace_end)
        end
        if !isnothing(b)
            @assert b.t==1
            println("EP ",k," ",join([string(real(z)," ",imag(z)) for z in ComplexF64.(b.x)]," "))
        end
    catch e
        e isa InterruptException && rethrow()
        println("ERROR ",k," ",sprint(showerror,e))
        e isa Union{BoundsError,MethodError,UndefVarError,KeyError,OutOfMemoryError} && rethrow()
    end
    flush(stdout)
end
