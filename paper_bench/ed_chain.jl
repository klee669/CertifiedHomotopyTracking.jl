include("ed_first.jl")
function fixedpoints(S,start,tag)
    if tag=="seed4-m5"
        return map(readlines(joinpath(@__DIR__,"seed4-fixed.csv"))) do l
            f=split(l,",");(;t=parse(Rational{BigInt},first(f)),x=[C(parse(Float64,f[i]),parse(Float64,f[i+1])) for i=2:2:8])
        end
    end
    archive="results/seed1-fixed.tsv"
    readhc(path)=map(readlines(path)) do row
        v=parse.(Float64,split(row));(;t=v[1],x=[complex(v[i],v[i+1]) for i=2:2:8])
    end
    prefix=readhc("/tmp/prefix.tsv")
    @assert length(prefix)==3
    if !isfile(archive)
        # The prefix contains coordinates, not the tracker's adaptive state.
        H=CH.HomotopyContinuation; h=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(S))
        x=CH._refine_start_for_hc_trace(S,start,0;radius=1e-8,tau=.125)
        opt=H.TrackerOptions(;automatic_differentiation=1,max_steps=10000,max_step_size=Inf,
            max_initial_step_size=Inf,extended_precision=true,parameters=:default)
        tr=copy(prefix); tracker=H.Tracker(h;options=opt)
        for (i,(x,t)) in enumerate(H.iterator(tracker,ComplexF64.(x),1.,0.))
            p=(t=CH._hc_trace_time(t),x=CH._hc_trace_x(x))
            if i<=3; @assert p==prefix[i]; else; push!(tr,p); end
        end
        @assert H.is_success(H.status(tracker)) && length(tr)==53 && tr[end].t==0
        open(archive,"w") do io
            for (t,x) in tr;println(io,join([t;reduce(vcat,([real(z),imag(z)] for z in x))],"\t"));end
        end
    end
    tr=readhc(archive);@assert tr[1:3]==prefix && length(tr)==53
    CH._prepare_trace_points(S,tr;time_map=CH._posteriori_default_time_map(S.source))
end
function setupedge(S,m,a,b)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:4,j=1:4]
    floors=[maximum(linkfloor([p[i]],(;x=[n.x[i]],radius=n.radius),v,true) for (n,v) in ((a,0),(b,1))) for i=1:4]
    M=model(edexpand(p,T,A,S,m),:rouche)
    M,floors
end
function chooser(M,floors)
    y,d,bs,k=M;F=(up.(y),up.(d),bs,up.(k))
    # Seek a strict witness first; a narrow margin may require more iterations.
    for target in (.999,prevfloat(1.0))
        r=fp(F...,floors,target);isnothing(r) && continue
        a,b,c=parts(M...,R.(r))
        q=maximum(up.((a+b+c)./R.(r)))
        q<1 && all(r.>floors) && return (;ok=true,r,q)
    end
    (;ok=false,r=Float64[],q=Inf)
end
function diagnostic(M,fl)
    y,d,bs,k=M;F=(up.(y),up.(d),bs,up.(k))
    best=1.001 .* fl
    a,b,c=parts(F...,best);hi=1.01*maximum((a+b+c)./best);lo=0.
    for _=1:30
        t=(lo+hi)/2;r=fp(F...,fl,t)
        if isnothing(r);lo=t;else;hi=t;best=r;end
    end
    report("first",M,best,1.,fl)
    println("FULL_UNSAT ",impossible(M,fl,1.))
    # Detect a positive lower barrier from the linear defect alone using
    # Collatz inequalities (D nonnegative); the multiplication is rigorous.
    v=ones(4)
    for _=1:100
        w=up.(d)*v; v=w./maximum(w)
    end
    coll=[sum(d[i,j]*R(v[j]) for j=1:4)/R(v[i]) for i=1:4]
    println("LINEAR_SPECTRAL ",minimum(down.(coll))," ",maximum(up.(coll)))
    for (name,z,l) in (("without_linear",zero.(d),k),("without_tail",d,zero.(k)))
        r=fp(up.(y),up.(z),bs,up.(l),fl,.999)
        if !isnothing(r)
            a,b,c=parts(y,z,bs,l,R.(r));println("DROP ",name," ",maximum(up.((a+b+c)./R.(r))))
        else
            println("DROP ",name," no-witness")
        end
    end
end
function chain(S,m,pts,tag;detail=false)
    tic=time_ns()
    ns=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    rows=NamedTuple[];search_s=0.;firstbad=nothing
    for i=1:length(ns)-1
        M,fl=setupedge(S,m,ns[i],ns[i+1]);s=time_ns()
        hit=chooser(M,fl);search_s+=(time_ns()-s)*1e-9
        push!(rows,hit)
        !hit.ok && isnothing(firstbad) && (firstbad=(i,M,fl))
    end
    sec=(time_ns()-tic)*1e-9
    bits=[h.ok for h in rows]
    println("SUMMARY ",tag," ",length(rows)," ",count(identity,bits)," ",count(bits[1:end-1].&bits[2:end])," ",something(findfirst(!,bits),length(bits)+1)-1," ",sec," ",search_s)
    if detail
        for (i,h) in enumerate(rows);println("EDGE ",tag," ",i," ",h.ok," ",h.q," ",join(h.r,","));end
        if !isnothing(firstbad)
            i,M,fl=firstbad;println("DIAG ",tag," ",i," ",ns[i].t," ",ns[i+1].t)
            diagnostic(M,fl)
        end
    end
    flush(stdout);bits
end
function chain_study(tag)
    S,x,m=edsystem(tag);pts=fixedpoints(S,x,tag)
    @assert length(pts)==(tag=="seed1-m7" ? 53 : 40) && first(pts).t==0 && last(pts).t==1 && issorted([p.t for p in pts])
    # Warm this certificate on just one edge. Timed paths include all nodes,
    # setup, radius searches and independent Arb verification.
    chain(S,m,pts[1:2],"warm")
    ref=nothing
    for rep=1:3
        GC.gc();r=chain(S,m,pts,tag;detail=rep==1)
        isnothing(ref) || @assert r==ref
        ref=r
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    foreach(chain_study,ARGS)
end
