ENV["ND_DRIVER"]="1"
include("coeffhd.jl")
include("ndshift.jl")
const generic_on=Ref(true)
# Only the archived A/B harness records results in its legacy event sink.
function ndtube(a,b,inside,rout)
    e=tube_candidate(sys,a,b,inside)
    push!(event,e)
    e.ok && append!(rout,e.r)
    e.ok,false
end
include_string(Main,replace(srcU,"ok,_=dense_edge(a,b,r)"=>"ok,_=ndtube(a,b,interior,r)","function certify_interval("=>"function ndinterval("))
function certify_interval(a,b,i,c)
    generic_on[] ? ndinterval(a,b,i,c) : coeffinterval(a,b,i,c)
end
function runnd(id)
    empty!(event);c=TrialCounts(zeros(Int,6))
    h=@timed trace_for(starts[id]);@assert h.value.success
    cert_start=time_ns()
    firstops[]=ndplan()
    if !generic_on[];path_plan[]=plan();end
    n=certify_from_trace(starts[id],c,h.value)
    (;n,c,hc=h.time,cert=(time_ns()-cert_start)*1e-9)
end
function verify(v)
    w=filter(e->e.ok,event);@assert !isnothing(v.n) && v.n.t==1 && first(w).a.t==0 && last(w).b===v.n
    @assert length(w)==v.c.v[1] && all(w[i].b===w[i+1].a for i=1:length(w)-1)
    for e in w
        p=herm(e.a,e.b)
        @assert all(up(abs(evaluate(p[j],C((u.t-e.a.t)/(e.b.t-e.a.t)))-u.x[j])+2R(u.radius))<e.r[j]
            for u in (e.a,e.inside...,e.b) for j=1:NN)
    end
    [(e.ok,e.a.t,e.b.t,e.r) for e in event]
end
function algebra()
    # Exact dyadic substitution test on the complete polynomial in (v,w).
    # Input coefficients may be balls: check enclosure overlap, not midpoint equality.
    firstops[]=ndplan()
    p=[PR([C(j//4),C(1//2),C(0),C(-1//8)]) for j=1:NN];T=PR([C(1//8),C(3//8)])
    h,pow=prefixshift(p,T);work=CoefWork()
    # Independent Cartesian-binomial expansion for every coefficient.
    direct=expand36(p,T)
    for e in betas
        z=ndraw(h,pow,e,work);ref=get(direct,e,[PR(0) for i=1:NN])
        for i=1:NN,k=0:max(Nemo.degree(ref[i]),Nemo.degree(z[i]))
            @assert overlaps(coeff(z[i],k),coeff(ref[i],k))
        end
    end
    println("REFERENCE n=",NN," beta=",length(betas))
end
function rss(key)
    m=match(Regex("(?m)^"*key*":\\s*([0-9]+)"),read("/proc/self/status",String))
    parse(Int,m.captures[1])
end
function testpaths()
    mask[]=15;sel[]=1;shift_mode[]=1;reuse_both[]=true
    algebra()
    id=1;v=runnd(id);s=verify(v)
    if NN==2
        generic_on[]=false;u=runnd(id);t=verify(u)
        @assert s==t && u.c.v==v.c.v && matmatch(u.n.x,v.n.x) && u.n.radius==v.n.radius
        println("BIVARIATE REGRESSION ",v.c.v);return
    end
    GC.gc()
    open("results/cht.tsv","w") do f
        println(f,"rep\tid\tok\ttime\thc\tcert\ttubes\treject\tlinks\tbytes")
        for rep=1:4,id in eachindex(starts)
            GC.gc()
            m=@timed runnd(id);v=m.value
            if isnothing(v.n)
                println(f,join((rep,id,false,m.time,v.hc,v.cert,v.c.v[1],v.c.v[2],-1,m.bytes),'\t'))
            else
                verify(v);println(f,join((rep,id,true,m.time,v.hc,v.cert,v.c.v[1],v.c.v[2],v.c.v[1]-1,m.bytes),'\t'))
            end
            flush(f)
        end
    end
end
testpaths()
