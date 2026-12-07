include("degree_ab.jl")
dir=abspath(only(ARGS));include(joinpath(dir,"system.jl"))
const start36=Core.eval(Main,Meta.parse(only(readlines(joinpath(dir,"roots.txt")))))
const n36=length(start36)
const terms36=map(readlines(joinpath(dir,"terms"))) do l
    s=split(l);rat(z)=parse(Rational{BigInt},replace(z,"/"=>"//"));(parse(Int,s[1]),parse(Int,s[2]),Tuple(parse.(Int,s[3:end-2])),C(rat(s[end-1]),rat(s[end])))
end
function expand36(p,T)
    n=length(p);tb=Dict{NTuple{n,Int},Vector{Poly}}()
    pow=[[PR(1);[p[j]^k for k=1:maximum(u[3][j] for u in terms36)]] for j=1:n]
    for (i,k,a,c) in terms36
        for I in CartesianIndices(ntuple(j->0:a[j],n))
            beta=Tuple(I);q=(k==0 ? PR(c) : T*c)
            for j=1:n
                a[j]==beta[j] && continue
                q=q*binomial(a[j],beta[j])*pow[j][a[j]-beta[j]+1]
            end
            row=get!(()->[PR(0) for _=1:n],tb,beta);row[i]+=q
        end
    end
    tb
end
function try36(a,b,p,T,fl,raw,g)
    n=length(p);A=make_degree(sys,p,T,a,b,g)
    pc(i,beta)=sum(A[i,j]*raw[beta][j] for j=1:n)
    y=[R(controls(pc(i,ntuple(j->0,n)),:fast,:abs)) for i=1:n]
    d=[R(controls(PR(Int(i==j))-pc(i,ntuple(k->Int(k==j),n)),:fast,:abs)) for i=1:n,j=1:n]
    bs=sort!([b for b in keys(raw) if sum(b)>=2])
    makek(B)=[R(controls(pc(i,beta),:fast,:abs)) for i=1:n,beta in B]
    if g==3
        low=filter(b->sum(b)==2,bs);hi=filter(b->sum(b)>2,bs);kl=makek(low);sm=(y,d,low,kl)
        !chooser(sm,fl).ok && impossible(sm,fl,1.) && return false
        isempty(hi) && return chooser(sm,fl).ok
        allb=vcat(low,hi);perm=sortperm(allb)
        return chooser((y,d,allb[perm],hcat(kl,makek(hi))[:,perm]),fl).ok
    end
    h=chooser((y,d,bs,makek(bs)),fl)
    if h.ok && get(ENV,"PROOF_OUT","")!=""
        @assert g==2
        line(x)=join([string(real(z)," ",imag(z)) for z in ComplexF64.(vec(collect(x)))]," ")
        pack(n)=join((string(n.t),string(n.radius),line(n.x),line(n.v),line([n.A[i,j] for i=1:n36,j=1:n36]))," ")
        firstedge=!isfile(ENV["PROOF_OUT"])
        open(ENV["PROOF_OUT"],"a") do io
            firstedge && println(io,pack(a))
            println(io,join(h.r," ")," ",line([evaluate(A[i,j],C(1//2)) for i=1:n36,j=1:n36]))
            println(io,pack(b))
        end
    end
    h.ok
end
function dense_run()
    tic=time_ns();hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(sys))
    x=CH._refine_start_for_hc_trace(sys,start36,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hc,ComplexF64.(x));@assert tr.success
    points=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    tt=time_ns()
    ns=CH._prepare_certified_trace_nodes(sys,points;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    @assert first(ns).t==0 && last(ns).t==1
    leaves=Tuple[];splits=0;cubics=0
    function visit(a,b,depth)
        p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
        fl=[max(linkfloor([p[i]],(;x=[a.x[i]],radius=a.radius),0,true),linkfloor([p[i]],(;x=[b.x[i]],radius=b.radius),1,true)) for i=1:n36]
        raw=expand36(p,T);ok=try36(a,b,p,T,fl,raw,2)
        if !ok;cubics+=1;ok=try36(a,b,p,T,fl,raw,3);end
        if !ok && depth<8
            mid=CH._certify_trace_node(sys,(t=(a.t+b.t)/2,x=[evaluate(q,C(1//2)) for q in p]);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
            if !isnothing(mid);splits+=1;visit(a,mid,depth+1);visit(mid,b,depth+1);return;end
        end
        push!(leaves,(a,b,ok))
    end
    for (a,b) in zip(ns,ns[2:end]);visit(a,b,0);end
    @assert all(leaves[i][2]===leaves[i+1][1] for i=1:length(leaves)-1)
    stop=time_ns()
    println("ROW ",join((all(last,leaves),length(points)-1,count(last,leaves),splits,cubics,(tt-tic)*1e-6,(stop-tt)*1e-6,(stop-tic)*1e-6)," "))
    println("EP ",join([string(real(z)," ",imag(z)) for z in ComplexF64.(ns[end].x)]," "))
    flush(stdout)
end
if get(ENV,"PROOF_OUT","")==""
    for rep=0:3;GC.gc();dense_run();end
else
    dense_run()
end
