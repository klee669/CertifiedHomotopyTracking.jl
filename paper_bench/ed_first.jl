include("bern.jl")
function endpoints(S,start,tag)
    if tag=="seed4-m5"
        return map(readlines(joinpath(@__DIR__,"edge5.csv"))) do l
            f=split(l,",");(;t=parse(Rational{BigInt},first(f)),x=[C(parse(Float64,f[i]),parse(Float64,f[i+1])) for i=2:2:8])
        end
    end
    H=CH.HomotopyContinuation
    h=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(S))
    x=CH._refine_start_for_hc_trace(S,start,0;radius=1e-8,tau=.125)
    opt=H.TrackerOptions(;automatic_differentiation=1,max_steps=10000,max_step_size=Inf,
        max_initial_step_size=Inf,extended_precision=true,parameters=:default)
    tr=CH.HCTracePoint[]
    for (x,t) in H.iterator(H.Tracker(h;options=opt),ComplexF64.(x),1.,0.)
        push!(tr,(t=CH._hc_trace_time(t),x=CH._hc_trace_x(x)))
        length(tr)==3 && break
    end
    @assert length(tr)==3
    open("results/seed1-prefix.tsv","w") do io
        for (t,x) in tr;println(io,join([t;reduce(vcat,([real(z),imag(z)] for z in x))],"\t"));end
    end
    CH._prepare_trace_points(S,tr[2:3];time_map=CH._posteriori_default_time_map(S.source))
end
# Preserve the previous unsigned polynomial majorant before applying A;
# keep each transverse monomial instead of collapsing its multi-index to degree.
function model(f,mode)
    disk=mode==:rouche;norm=disk ? :abs : :one
    M=[R(controls(p,:fast,norm)) for p in f.p]
    W=[R(controls(f.A[i,j],:fast,norm)) for i=1:4,j=1:4]
    Y=[R(controls(p,:fast,disk ? :abs : :y)) for p in f.AF]
    D=[R(controls(f.D[i,j],:fast,norm)) for i=1:4,j=1:4]
    m=f.m
    terms=Dict{NTuple{4,Int},Vector{ArbFieldElem}}()
    function monomial(row,c,alpha)
        for I in CartesianIndices(ntuple(j->0:alpha[j],4))
            b=Tuple(I);k=sum(b);k<2 && continue
            v=R(c)*(disk ? 1 : k*2^(k-1))
            for j=1:4
                v*=binomial(alpha[j],b[j])*M[j]^(alpha[j]-b[j])
            end
            a=get!(()->[R(0) for j=1:4],terms,b)
            for i=1:4;a[i]+=W[i,row]*v;end
        end
    end
    for j=0:m-1
        monomial(1,2m*binomial(m-1,j),(2j+1,2(m-1-j),0,1))
        monomial(2,2m*binomial(m-1,j),(2j,2(m-1-j)+1,0,1))
    end
    monomial(3,4,(0,0,3,1));monomial(4,1,(0,0,4,0))
    for j=0:m;monomial(4,binomial(m,j),(2j,2(m-j),0,0));end
    bs=sort!(collect(keys(terms)))
    K=hcat([terms[b] for b in bs]...)
    Y,D,bs,K
end
function parts(y,d,bs,k,r)
    p=[v^j for v in r,j=0:maximum(maximum,bs)]
    mons=[prod(p[j,b[j]+1] for j in eachindex(r)) for b in bs]
    lin=[sum(d[i,j]*r[j] for j in eachindex(r)) for i in eachindex(r)]
    nl=[sum(k[i,j]*mons[j] for j in eachindex(bs)) for i in eachindex(r)]
    return y,lin,nl
end
function fp(y,d,bs,k,floor,t)
    r=1.0001 .*floor
    for _=1:600
        a,b,c=parts(y,d,bs,k,r)
        z=a+b+c
        maximum(z./r)<=t*(1+1e-10) && return r
        r=max.(r,z./t)
        (!all(isfinite,r) || maximum(r)>1000) && break
    end
    nothing
end
function report(label,model,r,limit,lower)
    y,b,c=parts(model...,R.(r)); q=up.((y+b+c)./R.(r))
    for i=1:4
        println("PART ",join((label,i,r[i],up(y[i]/R(r[i])),up(b[i]/R(r[i])),up(c[i]/R(r[i])),q[i])," "))
    end
    println("CHECK ",label," ",maximum(q)," ",all(r.>lower)," ",all(r.>lower)&&maximum(q)<limit)
    maximum(q)
end
function impossible(M,lower,limit)
    y,d,bs,k=M
    # Every feasible vector obeys k[i,2e_i]*r_i^2 < limit*r_i.
    caps=fill(Inf,length(y))
    for i in eachindex(y)
        idx=findfirst(==(ntuple(j->2*Int(i==j),length(y))),bs)
        if !isnothing(idx) && k[i,idx]>0;caps[i]=up(R(limit)/k[i,idx]);end
    end
    r=zeros(length(y)) # no imposed cap or link floor used in the exclusion
    for j=1:500
        a,b,c=parts(M...,R.(r)); r=max.(r,down.((a+b+c)./R(limit)))
        if any(r.>caps)
            println("EXCLUSION ",j," ",r," ",caps);return true
        end
        !all(isfinite,r) && break
    end
    false
end
function probe(tag)
    S,start,m=edsystem(tag);pts=endpoints(S,start,tag)
    a,b=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:4,j=1:4]
    f=edexpand(p,T,A,S,m)
    for mode in (:moving,:rouche)
        limit=mode==:moving ? .875 : 1.
        floor=[maximum((linkfloor([p[i]],(;x=[n.x[i]],radius=n.radius),v,mode==:rouche) for (n,v) in ((a,0),(b,1)))) for i=1:4]
        bd=edbounds(f,mode,:fast); rc,q=search(bd,maximum(floor),mode,4)
        ref=tag=="seed1-m7" ? (mode==:moving ? 1.4707762101480393 : 1.066666982371518) : (mode==:moving ? 1.9690562761459747 : 1.0546141494686088)
        println("EDGE ",tag," ",mode," ",a.t," ",b.t," ",rc," ",q," ",ref)
        @assert isapprox(ref,q;rtol=1e-7)
        M=model(f,mode)
        qc=report("common",M,fill(rc,4),limit,floor)
        @assert isapprox(q,qc;rtol=1e-12)
        y,d,bs,k=M; F=(up.(y),up.(d),bs,up.(k))
        lo=0.;hi=qc*1.01; best=fill(rc,4)
        for _=1:20
            t=(lo+hi)/2;v=fp(F...,floor,t)
            if isnothing(v);lo=t;else;hi=t;best=v;end
        end
        qv=report("vector",M,best,limit,floor)
        qv>=limit && println("NO_WITNESS exclusion=",impossible(M,floor,limit))
        flush(stdout)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    foreach(probe,ARGS)
end
