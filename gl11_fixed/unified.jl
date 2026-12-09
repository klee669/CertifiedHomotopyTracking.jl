include("three.jl")
include("path_reuse.jl")
const reuse_both=Ref(false)
const path_plan=Ref{Vector{Tuple{Int,Int,Int,Int,Int,AcbFieldElem}}}()
const event=NamedTuple[]
const factored=Ref(false)
const profileU=Ref(false)
const counters=zeros(Float64,4)
function factor_shift(p,T)
    h=Dict{Tuple{Int,Int,Int},Poly}();timepart=empty(h)
    powers=[[x^k for k=0:DEG] for x in p]
    for (row,k,(a,b),c) in terms36
        bucket=k==0 ? h : timepart
        for i=0:a
            key=(row,i,b);v=powers[1][a-i+1]*(c*binomial(a,i))
            bucket[key]=haskey(bucket,key) ? bucket[key]+v : v
        end
    end
    for (key,v) in timepart;h[key]=get(h,key,PR(0))+T*v;end
    h,powers[2]
end
const ku=[s for s in eachindex(BETA) if sum(BETA[s])>=2]
function united(a,b,inside,rout)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    fl=[maximum(up(abs(evaluate(p[j],C((v.t-a.t)/(b.t-a.t)))-v.x[j])+2R(v.radius))
           for v in (a,inside...,b)) for j=1:2]
    tic=time_ns()
    h,pow=reuse_both[] ? cachedshift(p,T,path_plan[]) : (factored[] ? factor_shift(p,T) : firstshift(p,T))
    profileU[] && (counters[1]+=(time_ns()-tic)*1e-9)
    tic=time_ns()
    M=fm(p[2]);mp=[M^k for k=0:DEG];mh=reuse_both[] ? mh1(h) : Dict(key=>fm(v) for (key,v) in h)
    U=[sum((mh[row,i,b2]*binomial(b2,j)*mp[b2-j+1] for b2=j:DEG-i if haskey(mh,(row,i,b2)));init=R(0))
       for row=1:2,(i,j) in BETA]
    profileU[] && (counters[2]+=(time_ns()-tic)*1e-9)
    cache=Dict{Tuple{Int,Int},Vector{Poly}}()
    raw(s)=get!(() -> second(h,pow,BETA[s]),cache,BETA[s])
    for g=2:3
        A=make_degree(sys,p,T,a,b,g);W=fm.(A)
        coeffs(s)=signedcoef(raw(s),BETA[s],A)
        y=coeffs(INDEX[(0,0)]);d=hcat(coeffs(INDEX[(1,0)]),coeffs(INDEX[(0,1)]))
        K=[sum(W[i,j]*U[j,s] for j=1:2) for i=1:2,s in eachindex(BETA)]
        chosen=[s for s in ku if sum(BETA[s])==2]
        remaining=setdiff(ku,chosen)
        for s in chosen;K[:,s]=coeffs(s);end
        while true
            sm=(y,d,BETA[chosen],K[:,chosen]);test=chooser(sm,fl)
            if !test.ok
                (isempty(remaining) || impossible(sm,fl,1.0)) && break
                r=1.001 .*fl
            else
                r=test.r;ww=weights(r)
                bound=[y[i]+sum(d[i,j]*R(r[j]) for j=1:2)+sum(K[i,s]*ww[s] for s in ku) for i=1:2]
                if score(bound,r)<1
                    append!(rout,r);push!(event,(;ok=true,g,k=3+length(chosen),a,b,inside,r));return true,false
                end
                # Try the conservative complete majorant too, without expanding.
                hi=chooser((y,d,BETA[ku],K[:,ku]),fl)
                if hi.ok
                    append!(rout,hi.r);push!(event,(;ok=true,g,k=3+length(chosen),a,b,inside,r=hi.r));return true,false
                end
                isempty(remaining) && break
            end
            ww=weights(r);sort!(remaining;by=s->-score(K[:,s].*ww[s],r))
            take=min(length(remaining),max(1,length(chosen)))
            for s in @view remaining[1:take];K[:,s]=coeffs(s);push!(chosen,s);end
            deleteat!(remaining,1:take)
        end
    end
    push!(event,(;ok=false,g=3,k=length(cache),a,b,inside,r=Float64[]));false,false
end
# Use the same coarsening scheduler, not the recorded list of candidates.
srcU=excerpt("coarsened.jl","function certify_interval","function bridge")
include_string(Main,replace(srcU,"ok,_=dense_edge(a,b,r)"=>"ok,_=united(a,b,interior,r)"))
function pathU()
    dest=joinpath(@__DIR__,"results");tr,hc=deserialize(joinpath(dest,"gl11-root1-trace.jls"))
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    nn=[node(Rational{BigInt}(v.t),v.x) for v in pts[1:2]]
    certify_interval(nn...,(),TrialCounts(zeros(Int,6)));empty!(event)
    c=TrialCounts(zeros(Int,6));GC.gc();m=@timed certify_from_trace(start36,c,tr)
    ok=!isnothing(m.value) && m.value.t==1
    w=filter(v->v.ok,event)
    if ok
        @assert length(w)==c.v[1] && last(w).b===m.value && first(w).a.t==0
        @assert all(w[i].b===w[i+1].a for i=1:length(w)-1)
        for e in w
            p=herm(e.a,e.b)
            @assert all(up(abs(evaluate(p[j],C((n.t-e.a.t)/(e.b.t-e.a.t)))-n.x[j])+2R(n.radius))<e.r[j]
                for n in (e.a,e.inside...,e.b) for j=1:2)
        end
    end
    open(joinpath(dest,"unified.tsv"),"w") do f
        println(f,"left\tright\tok\tg\tcoeffs\tinterior")
        for e in event;println(f,join((e.a.t,e.b.t,e.ok,e.g,e.k,length(e.inside)),'\t'));end
    end
    vals=(ok,c.v...,m.time,hc,m.time+hc,m.bytes)
    open(joinpath(dest,"unified-path.tsv"),"w") do f
        println(f,"ok\ttubes\treject\tskipped\tnodefail\tsplits\tcalls\tcert_s\thc_s\ttotal_s\tbytes")
        println(f,join(vals,'\t'))
    end
    println("UNIFIED ",vals)
end
if abspath(PROGRAM_FILE)==@__FILE__
    pathU()
end
