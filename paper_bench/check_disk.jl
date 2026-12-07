# Standalone verifier for the rational monomial input and compact quadratic-A
# certificate. No HC, CHT, predictor selection, search, or trusted bound cache.
using Nemo, Statistics, SHA
const RF=ArbField(256); const CF=AcbField(256); const P,U=polynomial_ring(CF,"u")
rat(s)=parse(Rational{BigInt},replace(s,r"(?<!/)/(?!/)"=>"//"))
function loadcase(dir,cert,n)
    terms=map(eachline(joinpath(dir,"terms"))) do l
        v=split(l);@assert length(v)==n+4
        (parse(Int,v[1]),parse(Int,v[2]),Tuple(parse.(Int,v[3:end-2])),CF(rat(v[end-1]),rat(v[end])))
    end
    lines=readlines(cert); @assert isodd(length(lines)) && length(lines)>=3
    nodes=map(lines[1:2:end]) do l
        s=split(l);t=rat(s[1]);v=parse.(Float64,s[2:end]);@assert all(isfinite,v) && v[1]>0 && length(v)==1+4n+2n*n
        z=[CF(v[i],v[i+1]) for i=2:2:length(v)]
        (;t,r=v[1],x=z[1:n],s=z[n+1:2n],a=reshape(z[2n+1:end],n,n))
    end
    edges=map(lines[2:2:end]) do l
        v=parse.(Float64,split(l));@assert all(isfinite,v) && length(v)==n+2n*n && all(>(0),v[1:n])
        (;r=v[1:n],m=reshape([CF(v[i],v[i+1]) for i=n+1:2:length(v)],n,n))
    end
    @assert nodes[1].t==0 && nodes[end].t==1 && all(nodes[i].t<nodes[i+1].t for i in eachindex(edges))
    (;nodes,edges,terms,n)
end
# Direct binomial Bernstein transform; independent of producer's convolution.
function bound(f)
    d=max(0,degree(f));maximum(0:d) do i
        Float64(abs(sum(coeff(f,k)*CF(binomial(big(i),k)//binomial(big(d),k)) for k=0:i)),RoundUp)
    end
end
function proof(terms,n,p,T,A,r)
    h=Dict{NTuple{n,Int},Vector{typeof(U)}}()
    for (i,nt,alpha,c) in terms
        for I in CartesianIndices(ntuple(j->0:alpha[j],n))
            b=Tuple(I);s=P(c)*T^nt
            for j=1:n
                b[j]==alpha[j] || (s*=binomial(alpha[j],b[j])*p[j]^(alpha[j]-b[j]))
            end
            row=get!(()->[P(0) for _=1:n],h,b);row[i]+=s
        end
    end
    costs=[RF(0) for _=1:n];r=RF.(r)
    for (b,vec) in h
        factor=prod(r[j]^b[j] for j=1:n)
        for i=1:n
            f=sum(A[i,j]*vec[j] for j=1:n)
            if sum(b)==1 && b[i]==1; f-=1;end
            costs[i]+=RF(bound(f))*factor
        end
    end
    for i=1:n
        e=ntuple(j->Int(j==i),n);haskey(h,e) || (costs[i]+=r[i])
    end
    all(costs.<r) || error("inclusion failure")
    n*length(h)
end
function node(s,j)
    a=s.nodes[j];proof(s.terms,s.n,P.(a.x),P(CF(a.t)),P.(a.a),fill(a.r,s.n))
end
function edge(s,j)
    a=s.nodes[j];b=s.nodes[j+1];e=s.edges[j];dt=CF(b.t-a.t)
    @assert all(e.r.>a.r) && all(e.r.>b.r)
    # Exact Hermite endpoints algebraically equal the stored node centers.
    p=[(1-3U^2+2U^3)*a.x[i]+(3U^2-2U^3)*b.x[i]+(U-2U^2+U^3)*dt*a.s[i]+(U^3-U^2)*dt*b.s[i] for i=1:s.n]
    A=[(1-U)*(1-2U)*a.a[i,k]+4U*(1-U)*e.m[i,k]+U*(2U-1)*b.a[i,k] for i=1:s.n,k=1:s.n]
    proof(s.terms,s.n,p,P(CF(a.t))+U*dt,A,e.r)
end
function replay(dir,file,n,anchor)
    s=loadcase(dir,file,n)
    @assert length(anchor)==n && all(abs.(s.nodes[1].x.-anchor).<RF(s.nodes[1].r))
    N=length(s.nodes); counts=zeros(Int,N+length(s.edges))
    Threads.@threads for j in eachindex(counts)
        counts[j]=j<=N ? node(s,j) : edge(s,j-N)
    end
    sum(counts),N-1
end
if abspath(PROGRAM_FILE)==@__FILE__
    dir,file,nstr=ARGS;n=parse(Int,nstr)
    # Trusted input anchor; do not execute the producer or evaluate certificate code.
    anchor=map(eachline(joinpath(dir,"anchor"))) do l
        u,v=split(l);CF(rat(u),rat(v))
    end
    for i=0:4
        GC.gc();a=@timed replay(dir,file,n,anchor)
        println("REPLAY ",Threads.nthreads()," ",i," ",a.time," ",a.bytes," ",a.value," bytes=",filesize(file))
    end
    s=loadcase(dir,file,n)
    for (label,fun) in (("tiny_radius",()->(s.edges[1].r .*= 1e-20;edge(s,1))),("bad_node",()->(s.nodes[2].x[1]+=CF(100);node(s,2))))
        rejected=try fun();false catch;true end
        println("TAMPER ",label," ",rejected);@assert rejected
    end
end
