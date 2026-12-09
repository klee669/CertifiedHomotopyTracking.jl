# Standalone verifier: no tracker, system compilation, or radius search.
using Nemo, LinearAlgebra, Statistics
function srcpart(file,a,b)
    s=read(file,String);i=first(findfirst(a,s));j=first(findnext(b,s,i));s[i:prevind(s,j)]
end
const bench=joinpath(@__DIR__,"..","paper_bench")
include_string(Main,srcpart(joinpath(bench,"bern.jl"),"const C=AcbField","function herm("))
dir=abspath(only(ARGS));const n36=2
include_string(Main,srcpart(joinpath(bench,"dense36.jl"),"const terms36=","function expand36"))
fm(p)=R(controls(p,:fast,:abs))
include_string(Main,srcpart(joinpath(@__DIR__,"three.jl"),"const DEG=","function fullscore"))
include_string(Main,srcpart(joinpath(@__DIR__,"group101.jl"),"const low6=","function frozen"))
function ball(s)
    z=R(0)
    @assert ccall((:arb_load_str,Nemo.libflint),Cint,(Ref{ArbFieldElem},Cstring),z,s)==0
    z
end
function loadfrozen()
    rows=split.(readlines("archive/101-witness.tsv"),'\t')
    map(1:7) do id
        poly=Dict{Tuple{String,Int},Vector{AcbFieldElem}}();nodes=NamedTuple[]
        r=Float64[];aa=bb=big(0)//1
        for s in rows
            parse(Int,s[1])==id || continue
            if s[2]=="interval"
                aa,bb=parse.(Rational{BigInt},s[3:4]);@assert parse(Int,s[5])==precision(C)==256
                append!(r,reinterpret(Float64,parse.(UInt64,s[6:7];base=16)))
            elseif s[2]=="node"
                push!(nodes,(;t=parse(Rational{BigInt},s[4]),r=parse(Float64,s[5]),x=[C(0),C(0)]))
            else
                j,k=parse.(Int,s[3:4]);c=C(ball(s[5]),ball(s[6]))
                if s[2]=="x";nodes[j].x[k]=c
                else
                    a=get!(() -> AcbFieldElem[],poly,(s[2],j))
                    @assert k==length(a);push!(a,c)
                end
            end
        end
        getp(k,j)=PR(get(poly,(k,j),[C(0)]))
        p=[getp("p",j) for j=1:2];A=reshape([getp("A",j) for j=1:4],2,2);T=getp("T",1)
        @assert length(r)==2 && aa==nodes[1].t && bb==nodes[end].t
        @assert all(up(abs(evaluate(p[j],C((n.t-aa)/(bb-aa)))-n.x[j])+2R(n.r))<r[j] for n in nodes for j=1:2)
        (;p,T,A,r,nodes)
    end
end
# Only input-system constants are precomputed; all tube-dependent products
# remain in the timed region. The cache key is (time power, first power).
plan()=[(row,i,b,k,a-i,c*binomial(a,i)) for (row,k,(a,b),c) in terms36 for i=0:a]
function cachedshift(p,T,plan)
    h=Dict{Tuple{Int,Int,Int},Poly}()
    xp=[p[1]^k for k=0:DEG];tp=[T*v for v in xp]
    for (row,i,b,k,j,c) in plan
        key=(row,i,b);v=(k==0 ? xp : tp)[j+1]*c
        h[key]=haskey(h,key) ? h[key]+v : v
    end
    h,[p[2]^k for k=0:DEG]
end
bweights()=[[fact[i+1]*ifact[n+1] for i=0:n] for n=0:3DEG+1]
function fastfm(f,weight)
    n=max(0,Nemo.degree(f));n==0 && return R(up(abs(coeff(f,0))))
    g=PR([coeff(f,j)*fact[n-j+1] for j=0:n])
    h=Nemo.mullow(g,kernels[n+1],n+1)
    R(maximum(up(abs(coeff(h,i)*weight[n+1][i+1])) for i=0:n))
end
function rest(v,h,pow,mh)
    ww=[R(v.r[1])^i*R(v.r[2])^j for (i,j) in low6]
    signed=[signedcoef(second(h,pow,b),b,v.A) for b in low6]
    low=[sum(c[row]*w for (c,w) in zip(signed,ww)) for row=1:2]
    c=(;mh,M=fm(v.p[2]),W=fm.(v.A),low,r=v.r)
    q=grouped(c)
    q<1 ? (q,false) : (table(c),true)
end
mh0(h)=Dict(k=>fm(u) for (k,u) in h)
function main()
    w=loadfrozen()
    @assert all(w[i].nodes[end].t==w[i+1].nodes[1].t &&
       w[i].nodes[end].r==w[i+1].nodes[1].r &&
       all(isequal.(w[i].nodes[end].x,w[i+1].nodes[1].x)) for i=1:6)
    ref=[parse(Float64,split(l,'\t')[3]) for l in readlines("archive/101-tubes.tsv")[2:end]]
    @assert [grouped(common(v)) for v in w]==ref
    profile()=map(w) do v
        a=@timed firstshift(v.p,v.T);h,pow=a.value
        b=@timed mh0(h);c=@timed rest(v,h,pow,b.value)
        (;sec=(a.time,b.time,c.time),bytes=(a.bytes,b.bytes,c.bytes))
    end
    profile();mkpath("results")
    ss=Float64[];bs=Float64[]
    open("results/stages.tsv","w") do f
        println(f,"rep\tshift_s\tbern_s\trest_s\tshift_bytes\tbern_bytes\trest_bytes")
        for rep=1:5
            GC.gc();z=profile()
            t=[sum(x.sec[i] for x in z) for i=1:3];s=[sum(x.bytes[i] for x in z) for i=1:3]
            println(f,join((rep,t...,s...),'\t'));push!(ss,t[1]);push!(bs,t[2])
        end
    end
    shift=median(ss)>median(bs)
    prepare()=shift ? plan() : bweights()
    prepare();prep=@timed prepare();P=prep.value
    println("TARGET ",shift ? "shift" : "bern")
    complete(alt)=map(w) do v
        h,pow=(alt && shift) ? cachedshift(v.p,v.T,P) : firstshift(v.p,v.T)
        mh=alt && !shift ? Dict(k=>fastfm(u,P) for (k,u) in h) : mh0(h)
        rest(v,h,pow,mh)
    end
    base=complete(false);new=complete(true);@assert first.(base)==ref
    if shift
        for v in w
            h,o=firstshift(v.p,v.T);g,n=cachedshift(v.p,v.T,P)
            @assert keys(h)==keys(g) && all(overlaps(coeff(h[k],j),coeff(g[k],j)) for k in keys(h) for j=0:max(Nemo.degree(h[k]),Nemo.degree(g[k])))
        end
    end
    open("results/bounds.tsv","w") do f
        println(f,"id\tbaseline\tnew\tfallback");for i=1:7;println(f,join((i,base[i][1],new[i]...),'\t'));end
    end
    open("results/times.tsv","w") do f
        println(f,"rep\talt\tseconds\tbytes")
        for rep=1:8,alt in (isodd(rep) ? (false,true) : (true,false))
            GC.gc();m=@timed complete(alt);@assert m.value==(alt ? new : base)
            println(f,join((rep,alt,m.time,m.bytes),'\t'))
        end
    end
    open("results/plan.txt","w") do f;println(f,shift ? "shift" : "bern"," prep=",prep.time,"s bytes=",prep.bytes);end
    open("results/new-stage.tsv","w") do f
        println(f,"rep\tseconds\tbytes")
        for rep=1:5
            GC.gc()
            z=map(w) do v
                if shift;return @timed cachedshift(v.p,v.T,P);end
                h,_=firstshift(v.p,v.T)
                @timed Dict(k=>fastfm(u,P) for (k,u) in h)
            end
            println(f,join((rep,sum(a.time for a in z),sum(a.bytes for a in z)),'\t'))
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
