include("degree_ab.jl")
using SHA
function frozen(S,x,tag)
    file="results/"*(tag=="seed1-m7" ? "seed1-fixed" : tag)*".tsv"
    if !isfile(file)
        @assert tag!="seed1-m7"
        hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(S))
        tr=CH.collect_hc_trace(hc,ComplexF64.(x));@assert tr.success
        open(file,"w") do io
            for (t,v) in tr.trace
                println(io,join([t;reduce(vcat,([real(z),imag(z)] for z in v))],"\t"))
            end
        end
    end
    raw=map(readlines(file)) do l
        v=parse.(Float64,split(l));(;t=v[1],x=[complex(v[i],v[i+1]) for i=2:2:8])
    end
    pts=CH._prepare_trace_points(S,raw;time_map=CH._posteriori_default_time_map(S.source))
    @assert first(pts).t==0 && last(pts).t==1
    println("TRACE ",tag," ",length(pts)," ",bytes2hex(sha256(read(file))))
    pts
end
function rescue(S,m,a,b,p,T,fl)
    mat=make_degree(S,p,T,a,b,3);f=edexpand(p,T,mat,S,m)
    y=[R(controls(q,:fast,:abs)) for q in f.AF];d=[R(controls(q,:fast,:abs)) for q in f.D]
    small=signed_model(f,(y,d,nothing,nothing);maxord=2)
    if !chooser(small,fl).ok && impossible(small,fl,1.)
        return :exclude
    end
    hi=signed_model(f,(y,d,nothing,nothing);minord=3)
    bs=vcat(small[3],hi[3]);perm=sortperm(bs)
    M=(y,d,bs[perm],hcat(small[4],hi[4])[:,perm])
    chooser(M,fl).ok ? :save : :miss
end
function walk!(c,leaves,S,m,a,b,gate,depth)
    h=edge_degree(S,m,a,b,2)
    if !h.ok
        p=herm(a,b)
        if gate
            T=PR([C(a.t),C(b.t-a.t)]);fl=vec(maximum(bounds(p,a,b);dims=2))
            res=rescue(S,m,a,b,p,T,fl);c[res]+=1
            if res==:save
                push!(leaves,(a,b,depth,true));return
            end
        end
        if depth<8
            x=[evaluate(q,C(1//2)) for q in p]
            mid=CH._certify_trace_node(S,(;t=(a.t+b.t)/2,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
            if !isnothing(mid)
                c[:split]+=1
                walk!(c,leaves,S,m,a,mid,gate,depth+1)
                walk!(c,leaves,S,m,mid,b,gate,depth+1)
                return
            end
        end
    end
    push!(leaves,(a,b,depth,h.ok))
end
function path(S,m,pts,gate)
    s=time_ns()
    ns=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    c=Dict(k=>0 for k in (:split,:save,:exclude,:miss));leaves=Tuple[]
    for i=1:length(ns)-1;walk!(c,leaves,S,m,ns[i],ns[i+1],gate,0);end
    @assert leaves[1][1]===ns[1] && leaves[end][2]===ns[end] && all(leaves[i][2]===leaves[i+1][1] for i=1:length(leaves)-1)
    ep=CH._endpoint_enclosure_x(S,ns[end]);ms=(time_ns()-s)*1e-6
    n=count(last,leaves);ok=n==length(leaves)
    @assert length(leaves)==length(pts)-1+c[:split]
    (;ms,ep,row=(ok,n,c[:split],maximum(z[3] for z in leaves),length(leaves)-n,c[:save],c[:exclude],c[:miss]))
end
function case_study(tag)
    S,x,m=edsystem(tag);pts=frozen(S,x,tag)
    path(S,m,pts[1:2],false)
    refs=Dict();ep=nothing
    for i=0:4,gate in (iseven(i) ? (false,true) : (true,false))
        GC.gc();r=path(S,m,pts,gate)
        isnothing(ep) || @assert all(isequal.(r.ep,ep))
        ep=r.ep
        haskey(refs,gate) && @assert refs[gate]==r.row
        refs[gate]=r.row
        println("RUN ",tag," ",i," ",gate," ",r.ms," ",join(r.row," "));flush(stdout)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    foreach(case_study,ARGS)
end
