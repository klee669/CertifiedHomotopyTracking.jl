include("ed20_signed.jl")

function cached(tag,n)
    old=Dict{Int,Vector{Float64}}()
    seen=Int[]
    for line in readlines("/tmp/chains.log")
        startswith(line,"EDGE $tag ") || continue
        f=split(line); i=parse(Int,f[3]);push!(seen,i)
        if f[4]=="true"
            @assert parse(Float64,f[5])<1
            old[i]=parse.(Float64,split(f[6],","))
        end
    end
    @assert seen==collect(1:n)
    if tag=="seed1-m7"
        lines=readlines("/tmp/ed20.log")
        @assert "RESULT tubes=1 splits=0" in lines && any(startswith("ENDPOINT true true "),lines)
        parts=[split(l) for l in lines if startswith(l,"PART new_radius_new ")]
        @assert parse.(Int,[p[3] for p in parts])==1:4
        old[20]=[parse(Float64,p[4]) for p in parts]
    end
    old
end
bounds(p,a,b)=[linkfloor([p[i]],(;x=[n.x[i]],radius=n.radius),v,true) for i=1:4,(n,v) in ((a,0),(b,1))]
function signed_attempt(S,m,a,b)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:4,j=1:4]
    endpoints=bounds(p,a,b); fl=vec(maximum(endpoints;dims=2))
    start=time_ns()
    f=edexpand(p,T,A,S,m)
    Y=[R(controls(q,:fast,:abs)) for q in f.AF]
    D=[R(controls(q,:fast,:abs)) for q in f.D]
    startK=time_ns()
    M=signed_model(f,(Y,D,nothing,nothing))
    startR=time_ns()
    h=chooser(M,fl)
    stop=time_ns()
    if h.ok
        @assert all(h.r.>endpoints[:,1]) && all(h.r.>endpoints[:,2])
    end
    (;M,fl,h,p,defect=f.D,coeff=(startR-start)*1.e-9,k=(startR-startK)*1.e-9,search=(stop-startR)*1.e-9)
end
function study(tag)
    S,x,m=edsystem(tag)
    @assert isfile("results/seed1-fixed.tsv")
    pts=fixedpoints(S,x,tag); n=length(pts)-1
    old=cached(tag,n); todo=setdiff(1:n,keys(old))
    @assert todo==collect(tag=="seed1-m7" ? (21:35) : (13:39))
    ns=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    for (i,r) in old
        a,b=ns[i:i+1]; ep=bounds(herm(a,b),a,b)
        @assert all(r.>ep[:,1]) && all(r.>ep[:,2])
    end
    function batch(detail)
        bits=[haskey(old,i) for i=1:n]; coeff=k=search=0.; bad=nothing
        t0=time_ns()
        for i in todo
            u=signed_attempt(S,m,ns[i],ns[i+1]);bits[i]=u.h.ok
            coeff+=u.coeff;k+=u.k;search+=u.search
            !u.h.ok && isnothing(bad) && (bad=(i,u.M,u.fl))
            detail && println("EDGE ",tag," ",i," ",u.h.ok," ",u.h.q," ",join(u.h.r,","))
        end
        total=(time_ns()-t0)*1.e-9
        println("TIMES ",tag," coeff=",coeff," signedK=",k," search=",search," batch=",total)
        if detail
            println("CHAIN ",tag," cached=",length(old)," added=",count(bits[todo])," accepted=",count(bits)," joins=",count(bits[1:end-1].&bits[2:end])," fail=",join(findall(!,bits),","))
            if !isnothing(bad)
                i,M,fl=bad; println("DIAG ",tag," ",i," ",ns[i].t," ",ns[i+1].t);diagnostic(M,fl)
            end
        end
        flush(stdout);bits
    end
    signed_attempt(S,m,ns[first(todo)],ns[first(todo)+1])
    ref=batch(true)
    for _=1:3;GC.gc();@assert ref==batch(false);end
end
if abspath(PROGRAM_FILE)==@__FILE__
    study("seed1-m7");study("seed4-m5")
end
