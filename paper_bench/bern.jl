using CertifiedHomotopyTracking, Statistics, LinearAlgebra
import Nemo
const CH=CertifiedHomotopyTracking
const C=AcbField(256)
const R=ArbField(256)
const PR,V=polynomial_ring(C,"v")
const Poly=typeof(V)
BLAS.set_num_threads(1)
const fact=C.([factorial(big(i)) for i=0:128])
const ifact=inv.(fact)
const kernels=[PR(ifact[1:n+1]) for n in 0:128]
const extra_kernels=Dict{Int,Poly}()
const mweights=Dict{Int,Vector{Vector{AcbFieldElem}}}()
const grid=sort([ldexp(1+m/8,-e) for e=0:30 for m=0:7 if ldexp(1+m/8,-e)>2e-8])
up(x)=Float64(x,RoundUp)
down(x)=Float64(x,RoundDown)
mag1(x)=abs(real(x))+abs(imag(x))
magmax(x)=max(up(abs(real(x))),up(abs(imag(x))))
function bern(f,method)
    n=max(0,Nemo.degree(f))
    a=[coeff(f,j) for j=0:n]
    n==0 && return a
    if method==:direct
        weights=get!(mweights,n) do
            [[C(binomial(big(i),j)//binomial(big(n),j)) for j=0:i] for i=0:n]
        end
        return [sum(a[j]*weights[i][j] for j=1:i) for i=1:n+1]
    end
    # b_i = i!/n! * [z^i] (sum_j a_j (n-j)! z^j) exp(z).
    while length(fact)<=n
        f=C(factorial(big(length(fact))));push!(fact,f);push!(ifact,inv(f))
    end
    g=PR([a[j+1]*fact[n-j+1] for j=0:n])
    kernel=n<length(kernels) ? kernels[n+1] : get!(() -> PR(ifact[1:n+1]),extra_kernels,n)
    h=Nemo.mullow(g,kernel,n+1)
    [coeff(h,i)*fact[i+1]*ifact[n+1] for i=0:n]
end
function controls(f,method,norm)
    c=bern(f,method)
    norm==:y && return maximum(magmax,c)
    norm==:one && return maximum(x->up(mag1(x)),c)
    norm==:abs && return maximum(x->up(abs(x)),c)
    dir=c[1]+c[end]
    contains_zero(abs(dir)) && return 0.
    minimum(x->down(real(conj(dir)*x)/abs(dir)),c)
end
function herm(a,b)
    h=C(b.t-a.t)
    [let d=b.x[i]-a.x[i], s=h*a.v[i], u=h*b.v[i]
        PR([a.x[i],s,3*d-2*s-u,s+u-2*d])
    end for i in eachindex(a.x)]
end
function linkfloor(p,n,v,disk)
    maximum(eachindex(p)) do i
        off=evaluate(p[i],C(v))-n.x[i]
        # Certify containment of the entire endpoint square of the node.
        up((disk ? abs(off)+R(2)*R(n.radius) : max(abs(real(off)),abs(imag(off)))+R(n.radius)))
    end
end
function expand1(p,T,A,d,mode)
    # Coefficient of w^k is sum_j binomial(j,k)*d_j(t)*p^(j-k).
    pw=[PR(1)]
    for k=1:length(d)-1;push!(pw,pw[end]*p);end
    coef=[PR(a)+T*b for (a,b) in d]
    f=[sum(binomial(j,k)*(coef[j+1]*pw[j-k+1]) for j=k:length(d)-1) for k=0:length(d)-1]
    if mode==:moving
        f=[A*q for q in f];f[2]=PR(1)-f[2]
    end
    f
end
function bounds1(f,mode,bm)
    if mode==:rouche
        return [(controls(f[1],bm,:abs),controls(f[2],bm,:lower),[controls(x,bm,:abs) for x in f[3:end]])]
    end
    [(controls(f[1],bm,:y),controls(f[2],bm,:one),[k*R(controls(f[k+1],bm,:one)) |> up for k=2:length(f)-1])]
end
function search(bd,floor,mode,n)
    # Float arithmetic ranks radii only; independently recompute the whole
    # winning bound at 256 bits using outward bounds from the coefficients.
    function score(r,strict)
        rr=strict ? R(r) : r
        acc=0.
        for (y,z,tail) in bd
            w=mode==:moving ? 2rr : rr
            b=zero(rr)
            for c in Iterators.reverse(tail);b=b*w+c;end
            v=if n==1 && mode==:rouche
                z<=0 && return Inf
                (y/rr+b*rr)/z
            else
                y/rr+z+b*w
            end
            acc=max(acc,strict ? up(v) : v)
        end
        acc
    end
    feasible=filter(>(floor),grid)
    isempty(feasible) && return (0.,Inf)
    r=argmin(r->score(r,false),feasible)
    r,score(r,true)
end
include("bern_ed.jl")
function certify(S,pts,mode,d,bm)
    ns=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    n=length(ns[1].x); out=Tuple{Bool,Float64,Float64}[]
    ex=be=rs=0.
    for (a,b) in zip(ns,ns[2:end])
        tic=time_ns()
        p=herm(a,b); T=PR([C(a.t),C(b.t-a.t)])
        A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:n,j=1:n]
        floor=max(linkfloor(p,a,0,mode==:rouche),linkfloor(p,b,1,mode==:rouche))
        f=n==1 ? expand1(p[1],T,A[1,1],d,mode) : edexpand(p,T,A,S,d)
        ex+=(time_ns()-tic)*1e-9;tic=time_ns()
        bd=n==1 ? bounds1(f,mode,bm) : edbounds(f,mode,bm)
        be+=(time_ns()-tic)*1e-9;tic=time_ns()
        r,q=search(bd,floor,mode,n)
        rs+=(time_ns()-tic)*1e-9
        push!(out,(r>floor && q<(mode==:moving ? .875 : 1.),r,q))
    end
    (;out,ex,be,rs)
end
function measure(S,start,pts,d,label,hc)
    prev=Dict(); modes=label=="12" ? [(:direct,:moving),(:fast,:rouche),(:fast,:moving),(:direct,:rouche)] : [(:fast,:moving),(:fast,:rouche)]
    for rep=0:3
        for (bm,mode) in (isodd(rep) ? reverse(modes) : modes)
            GC.gc()
            s=@timed certify(S,pts,mode,d,bm);z=s.value
            bits=first.(z.out); valid=count(identity,bits)
            key=(bm,mode)
            haskey(prev,key) && @assert prev[key]==z.out
            prev[key]=z.out
            joins=count(i->bits[i] && bits[i+1],1:length(bits)-1)
            println("ROW ",join((label,rep,bm,mode,length(bits),valid,joins,hc,s.time,z.ex,z.be,z.rs,s.bytes), " "))
            if rep==1
                println("DETAIL ",label," ",bm," ",mode," ",join([string(i,":",x[2],":",x[3]) for (i,x) in enumerate(z.out)],";"))
            end
            flush(stdout)
        end
    end
end
function points(S,start,label)
    hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(S))
    function make()
        t0=CH._posteriori_default_time_map(S.source)(1.)
        x=CH._refine_start_for_hc_trace(S,start,t0;radius=1e-8,tau=.125)
        trace=CH.collect_hc_trace(hc,ComplexF64.(x))
        @assert trace.success
        trace.trace
    end
    tr=make();hcsecs=median([(@elapsed @assert make()==tr) for _=1:3])
    if label=="12"
        frozen=map(readlines("/tmp/input/trace.tsv")) do l
            t,re,im=parse.(Float64,split(l));(;t,x=[complex(re,im)])
        end
        println("FROZEN_MATCH ",tr==frozen);tr=frozen
    end
    pts=CH._prepare_trace_points(S,tr;time_map=CH._posteriori_default_time_map(S.source))
    @assert pts[1].t==0 && pts[end].t==1
    pts,hcsecs
end
if abspath(PROGRAM_FILE)==@__FILE__
tag=only(ARGS)
if tag=="d20"
    include("/tmp/input/system.jl");include("/tmp/input/coeff.jl")
    f0=equation(V,0);dp=equation(V,1)-f0
    d=[(coeff(f0,k),coeff(dp,k)) for k=0:20]
    starts=[Core.eval(Main,Meta.parse(l)) for l in readlines("/tmp/input/roots.txt")]
    for i in [12;setdiff(1:20,[12])]
        pts,hc=points(sys,starts[i],string(i))
        measure(sys,starts[i],pts,d,string(i),hc)
    end
else
    S,start,m=edsystem(tag)
    pts,hc=points(S,start,tag)
    measure(S,start,pts,m,tag,hc)
end
end
