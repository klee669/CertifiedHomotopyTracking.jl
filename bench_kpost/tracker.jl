# Offline frontend for the direct tracker's Tail4 evaluator. Numerical
# guesses do not authorize a tube or a link.
function ktube(sys,ev,a,b,inside,stats)
    cc,rr=sys.CC,sys.RR; tm=CH.TaylorModel3
    dt=b.t-a.t; dt>0 || error("unordered nodes")
    h=rr(1); delta=cc(dt); B=cc(rr("0 +/- 1"),rr("0 +/- 1"))
    X=map(eachindex(a.x)) do i
        x=a.x[i]; dx=b.x[i]-x; v=a.v[i]*delta; w=b.v[i]*delta
        tm(CH.get_mid(x),CH.get_mid(v),CH.get_mid(3dx-2v-w),CH.get_mid(v+w-2dx),cc(0),h)
    end
    T=tm(cc(a.t),delta,cc(0),cc(0),cc(0),h)
    pt(u)=[Reuse.arb_range(q,cc(u)) for q in X]
    A=CH.get_mid.(CH.compute_preconditioner(sys,pt(1//2),cc((a.t+b.t)/2)))
    # Contain every certified node square, not just its center; all operations
    # up to the final directed conversion enclose the exact polynomial value.
    floor=maximum((a,inside...,b)) do n
        dd=pt((n.t-a.t)/dt)-n.x
        maximum(z->Float64(max(abs(real(z)),abs(imag(z)))+rr(n.radius),RoundUp),dd)
    end
    # Get a scale for the residual with a few point evaluations. On rejection
    # retry using the direct tracker's full-domain Tail4 residual.
    norm(x)=CH.norm_inf(x)
    y=maximum((1//4,1//2,3//4)) do u
        norm(A*CH.evaluate_H(sys,pt(u),cc(a.t+dt*u)))
    end
    test(r)=begin
        isfinite(r) && r>floor || return false
        stats.calls+=1
        !isnothing(ev(sys,X,T,A,cc(r),B,h,(1,)))
    end
    r0=max(2floor,4y)
    test(r0) && return (;a,b,inside,X,r=r0,floor)
    dom=CH._tm_real_interval(cc,h)
    lift(q)=Reuse.Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),dom)
    f=CH.evaluate_H(sys,lift.(X),lift(T))
    Y=norm([Reuse.value(reduce(+, (f[j]*A[i,j] for j in eachindex(f))),dom) for i in eachindex(f)])
    tried=Set([r0])
    for s in (4.,1.5,12.)
        r=max(1.25floor,s*Y)
        r in tried && continue
        push!(tried,r)
        test(r) && return (;a,b,inside,X,r,floor)
    end
    nothing
end
mutable struct KCounts
    calls::Int
    rejects::Int
    nodes::Int
end

function kcert(sys,ev,start,tr;maxdepth=8)
    tubes=NamedTuple[]; c=KCounts(0,0,0)
    result(ok,endpoint=nothing)=(;ok,endpoint,tubes,c)
    tr.success || return result(false)
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    function node(t,x)
        c.nodes+=1
        CH._certify_trace_node(sys,(;t,x);node_refinement_radius=1e-8,tau=.125,compact=true,diagnostics=nothing)
    end
    ns=[node(Rational{BigInt}(p.t),p.x) for p in pts]
    any(isnothing,ns) && return result(false)
    first(ns).t==0 && last(ns).t==1 || return result(false)
    all(abs.(first(ns).x-start).<sys.RR(first(ns).radius)) || return result(false)
    function attempt(a,b,inside)
        q=ktube(sys,ev,a,b,inside,c)
        if isnothing(q);c.rejects+=1;return false;end
        isempty(tubes)||tubes[end].b===a||error("disconnected certificates")
        push!(tubes,q);true
    end
    function split(a,b,d)
        d>=maxdepth && return false
        h=sys.CC(b.t-a.t)
        x=(a.x+b.x)./2+(a.v-b.v).*(h/8)
        m=node((a.t+b.t)/2,x); isnothing(m) && return false
        for (l,r) in ((a,m),(m,b))
            attempt(l,r,()) || split(l,r,d+1) || return false
        end
        true
    end
    times=[n.t for n in ns];i=1;h=Rational{BigInt}(.1)
    while i<length(ns)
        target=min(1,times[i]+h);k=clamp(searchsortedfirst(times,target),i+1,length(ns))
        j=k>i+1 && target-times[k-1]<=times[k]-target ? k-1 : k
        step=times[j]-times[i]
        if attempt(ns[i],ns[j],@view(ns[i+1:j-1]))
            i=j;h=2step
        elseif j>i+1
            h=min(step/2,times[j-1]-times[i])
        else
            split(ns[i],ns[j],0) || return result(false)
            i=j;h=step
        end
    end
    result(!isempty(tubes) && tubes[1].a===first(ns) && tubes[end].b===last(ns),last(ns))
end
