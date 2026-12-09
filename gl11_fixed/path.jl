# GL11 root one: use the published coarsener, replacing only its tube callback.
include(joinpath(@__DIR__,"..","paper_bench","dense36.jl"))
include("circuit.jl")
const trees1=fixedtrees(terms36,n36)
const searching=Ref(0.0)
const fbtime=Ref(0.0)
const history=NamedTuple[]
const phase=Ref(:old)
const gated_witnesses=NamedTuple[]
const gated_counts=zeros(Int,2)
const benchdir=joinpath(@__DIR__,"..","paper_bench")
function excerpt(file,a,b)
    s=read(joinpath(benchdir,file),String)
    i=first(findfirst(a,s));j=first(findnext(b,s,i))
    s[i:prevind(s,j)]
end
# Instrument the existing radius chooser, including its final rigorous check.
include_string(Main,replace(excerpt("ed_chain.jl","function chooser","function diagnostic"),
    "function chooser("=>"function original_chooser("))
function chooser(M,fl)
    t=time_ns();res=original_chooser(M,fl);searching[]+=(time_ns()-t)*1e-9;res
end

# At each Horner gate save time-uniform bounds on constant and gradient.
# The nonlinear remainder circuit can then be reevaluated at many radii.
function circuitmodel(p,T,A)
    left=Int[];right=Int[];ops=Int[]
    cm=ArbFieldElem[];gm=Vector{ArbFieldElem}[]
    n=length(p)
    function gate(c,g,k,i=0,j=0)
        push!(ops,k);push!(left,i);push!(right,j);push!(cm,fm(c));push!(gm,fm.(g))
        (;c,g,id=length(ops))
    end
    x=[gate(p[j],[PR(Int(i==j)) for i=1:n],0) for j=1:n]
    function walk(q,j)
        if j>n
            return gate(sum(k==0 ? PR(c) : T^k*c for (k,c) in q),[PR(0) for _=1:n],0)
        end
        z=walk(last(q),j+1);v=x[j]
        for k in length(q)-1:-1:1
            z=gate(z.c*v.c,[z.c*v.g[i]+v.c*z.g[i] for i=1:n],2,z.id,v.id)
            if !isnothing(q[k])
                w=walk(q[k],j+1);z=gate(z.c+w.c,z.g+w.g,1,z.id,w.id)
            end
        end
        z
    end
    h=[walk(q,1) for q in trees1]
    y=[fm(sum(A[i,j]*h[j].c for j=1:n)) for i=1:n]
    d=[fm(PR(Int(i==k))-sum(A[i,j]*h[j].g[k] for j=1:n)) for i=1:n,k=1:n]
    (;left,right,ops,cm,gm,outs=[z.id for z in h],y,d,w=fm.(A))
end
function rhs(m,r)
    l=[sum(g[j]*r[j] for j in eachindex(r)) for g in m.gm]
    e=similar(m.cm);z=zero(first(r))
    for k in eachindex(e)
        i,j=m.left[k],m.right[k]
        e[k]=m.ops[k]==0 ? z : m.ops[k]==1 ? e[i]+e[j] :
            (m.cm[i]+l[i]+e[i])*e[j]+e[i]*(m.cm[j]+l[j])+l[i]*l[j]
    end
    [m.y[i]+sum(m.d[i,j]*r[j] for j in eachindex(r))+
       sum(m.w[i,j]*e[m.outs[j]] for j in eachindex(r)) for i in eachindex(r)]
end
function propose(m,fl)
    f=merge(m,(;cm=up.(m.cm),gm=[up.(g) for g in m.gm],y=up.(m.y),d=up.(m.d),w=up.(m.w)))
    r=1.0001 .*fl
    for _=1:80
        u=rhs(f,r)
        if maximum(u./r)<0.9995
            return all(up.(rhs(m,R.(r))./R.(r)).<1) && all(r.>fl) ? r : nothing
        end
        r=max.(r,u./0.999)
        all(isfinite,r) && maximum(r)<1000 || break
    end
    nothing
end
function checkededge(a,b,inside,r)
    fast=false;fallback=false;ok=false
    if phase[] in (:new,:gated)
        p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)]);A=make_degree(sys,p,T,a,b,2)
        fl=[maximum(up(abs(evaluate(p[j],C((v.t-a.t)/(b.t-a.t)))-v.x[j])+2R(v.radius))
             for v in (a,inside...,b)) for j in eachindex(p)]
        m=circuitmodel(p,T,A);tic=time_ns();rr=propose(m,fl);searching[]+=(time_ns()-tic)*1e-9
        if !isnothing(rr);append!(r,rr);ok=true;fast=true;else;fallback=true;end
    end
    if !fast
        t=time_ns()
        if phase[]==:gated && last(screen(a,b))>0
            gated_counts[1]+=1
        else
            phase[]==:gated && (gated_counts[2]+=1)
            ok,_=dense_edge(a,b,r)
        end
        fallback && (fbtime[]+=(time_ns()-t)*1e-9)
    end
    push!(history,(;left=string(a.t),right=string(b.t),interior=length(inside),fast,fallback,edgeok=ok))
    if phase[]==:gated
        ok && push!(gated_witnesses,(;a,b,inside,r))
        length(history)%15==0 && (println("CANDIDATES ",length(history)," screened/full ",gated_counts);flush(stdout))
    end
    ok,false
end
src=excerpt("coarsened.jl","node(t,x)","function advance")
include_string(Main,replace(src,"ok,_=dense_edge(a,b,r)"=>"ok,_=checkededge(a,b,interior,r)"))
function trace1(h)
    x=CH._refine_start_for_hc_trace(sys,start36,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(h,ComplexF64.(x));@assert tr.success;tr
end
using Serialization
function experiment()
    cached=joinpath(@__DIR__,"results","gl11-root1-trace.jls")
    if isfile(cached)
        tr,hctime=deserialize(cached)
    else
        global hcowner=CH.prepare_posteriori_tracker(sys)
        global hcone=CH.posteriori_hc_homotopy(hcowner)
        trace1(hcone)
        hc=@timed trace1(hcone);tr=hc.value;hctime=hc.time
        serialize(cached,(tr,hctime))
    end
    println("TRACE ",length(tr.trace)," ",hctime);flush(stdout)
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    a,b=[node(Rational{BigInt}(v.t),v.x) for v in pts[1:2]]
    for mode in (:old,:new)
        phase[]=mode;certify_interval(a,b,(),TrialCounts(zeros(Int,6)))
    end
    out=joinpath(@__DIR__,"results");root=nothing
    open(joinpath(out,"path-summary.tsv"),"w") do f
      open(joinpath(out,"path-edges.tsv"),"w") do g
        println(f,"rep\tmode\tnodes\tok\ttubes\treject\tskipped\tsplits\tcalls\tfast\tfallback\tfallback_seconds\tsearch_seconds\thc_seconds\tcert_seconds\tbytes")
        println(g,"rep\tmode\tleft\tright\tinterior\tfast\tfallback\tedgeok")
        # Warm the full dispatch chain by compiling its top-level method before timing.
        precompile(certify_from_trace,(typeof(start36),TrialCounts,typeof(tr)))
        for (rep,mode) in enumerate((:old,:new))
            phase[]=mode;c=TrialCounts(zeros(Int,6));empty!(history);searching[]=0;fbtime[]=0
            GC.gc();m=@timed certify_from_trace(start36,c,tr)
            n=m.value;ok=!isnothing(n) && n.t==1
            if ok
                if isnothing(root);root=n;else;@assert root.radius==n.radius && all(isequal.(root.x,n.x));end
            end
            row=(rep,mode,length(pts),ok,c.v[1],c.v[2],c.v[3],c.v[5],c.v[6],
                count(h->h.fast,history),count(h->h.fallback,history),fbtime[],searching[],hctime,m.time,m.bytes)
            println(f,join(row,'\t'));flush(f);println("PATH ",row);flush(stdout)
            for h in history;println(g,join((rep,mode,values(h)...),'\t'));end;flush(g)
        end
      end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    experiment()
end
