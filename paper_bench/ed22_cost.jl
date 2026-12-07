include("ed_pending.jl")

# Subdivide the Bernstein polynomial, not its entrywise absolute bound.
function halfbounds(q)
    c=bern(q,:fast); left=up(abs(first(c)));right=up(abs(last(c)));n=length(c)
    for j=n-1:-1:1
        for i=1:j;c[i]=(c[i]+c[i+1])*C(1//2);end
        left=max(left,up(abs(c[1])));right=max(right,up(abs(c[j])))
    end
    (R(left),R(right))
end
function halfcheck(u)
    hs=halfbounds.(u.defect)
    d1=first.(hs);d2=last.(hs)
    y,_,bs,k=u.M;Y=up.(y);D1=up.(d1);D2=up.(d2);K=up.(k)
    for target in (.999,prevfloat(1.))
        r=1.0001 .* u.fl
        for _=1:600
            _,l,nl=parts(Y,D1,bs,K,r)
            z=Y+max.(l,D2*r)+nl
            if maximum(z./r)<=target*(1+1.e-10)
                rr=R.(r)
                q=map((d1,d2)) do d
                    a,b,c=parts(y,d,bs,k,rr)
                    maximum(up.((a+b+c)./rr))
                end
                all(r.>u.fl) && maximum(q)<1 && return (;ok=true,q,r,d1,d2)
                break
            end
            r=max.(r,z./target)
            (!all(isfinite,r)||maximum(r)>1000) && break
        end
    end
    (;ok=false,q=(Inf,Inf),r=Float64[],d1,d2)
end
function split22(S,m,a,b,u)
    t=(a.t+b.t)/2
    x=[evaluate(q,C(1//2)) for q in u.p]
    mid=CH._certify_trace_node(S,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    isnothing(mid) && return (;mid=false,count=0,q=(Inf,Inf))
    hits=map(((a,mid),(mid,b))) do (l,r)
        signed_attempt(S,m,l,r).h
    end
    (;mid=true,count=count(h->h.ok,hits),q=map(h->h.q,hits))
end
function strategy(mode,S,m,a,b,u)
    tic=time_ns();probe=0.;half=false
    if mode==:retry
        h=halfcheck(u);probe=(time_ns()-tic)*1.e-9;half=h.ok
        half && return (;half,probe,mid=false,count=1,q=h.q,wall=(time_ns()-tic)*1.e-9)
    end
    s=split22(S,m,a,b,u)
    (;half,probe,s...,wall=(time_ns()-tic)*1.e-9)
end
function study22()
    S,x,m=edsystem("seed4-m5");pts=fixedpoints(S,x,"seed4-m5")[22:23]
    a,b=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    u=signed_attempt(S,m,a,b);@assert !u.h.ok
    h=halfcheck(u)
    # Rigorous lower/upper Collatz bounds for row-wise max of the two maps.
    for (name,d1,d2) in (("parent",u.M[2],u.M[2]),("left",h.d1,h.d1),("right",h.d2,h.d2),("shared",h.d1,h.d2))
        v=ones(4)
        for _=1:160;w=max.(up.(d1)*v,up.(d2)*v);v=w./maximum(w);end
        ratio=[max(sum(d1[i,j]*R(v[j]) for j=1:4),sum(d2[i,j]*R(v[j]) for j=1:4))/R(v[i]) for i=1:4]
        println("LINEAR ",name," ",minimum(down.(ratio))," ",maximum(up.(ratio)))
    end
    println("HALF ",h.ok," ",h.q," ",h.r)
    for mode in (:direct,:retry);println("WARM ",mode," ",strategy(mode,S,m,a,b,u));end
    for i=1:20
        for mode in (isodd(i) ? (:direct,:retry) : (:retry,:direct))
            GC.gc();s=strategy(mode,S,m,a,b,u)
            println("RUN ",i," ",mode," ",s.probe," ",s.wall," ",s.count," ",s.mid," ",s.half," ",s.q)
        end
    end
end
study22()
