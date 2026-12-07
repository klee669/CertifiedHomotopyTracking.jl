using CertifiedHomotopyTracking: @variables, track_path
using Nemo, Statistics
import CertifiedHomotopyTracking as CH
using LinearAlgebra: SingularException

include("../disk_complexity_dec8/gl36/paper_bench/check_disk.jl")
const C = CF
const R = RF
const u = U
const nr = 2.0^-40

# For each multi-index beta, bound the signed coefficient in w-AH.
function model(terms,p,T,A)
    n=length(p)
    raw=Dict{NTuple{n,Int},Vector{typeof(u)}}()
    for (i,k,alpha,c) in terms
        for I in CartesianIndices(ntuple(j->0:alpha[j],n))
            b=Tuple(I); q=P(C(c))*T^k
            for j=1:n
                alpha[j]==b[j] || (q*=binomial(alpha[j],b[j])*p[j]^(alpha[j]-b[j]))
            end
            get!(()->[P(0) for _=1:n],raw,b)[i]+=q
        end
    end
    for i=1:n
        get!(()->[P(0) for _=1:n],raw,ntuple(j->Int(i==j),n))
    end
    [(b,[bound(sum(A[i,j]*v[j] for j=1:n)-Int(sum(b)==1 && b[i]==1)) for i=1:n]) for (b,v) in raw]
end
function cost(M,r)
    out=zero.(r)
    for (b,c) in M
        f=prod(r[j]^b[j] for j in eachindex(r))
        for i in eachindex(r); out[i]+=c[i]*f; end
    end
    out
end
function radii(M,n)
    r=fill(2nr,n)
    for _=1:80
        y=cost(M,r)
        if all(y.<r) && all(cost(M,R.(r)).<R.(r)); return r; end
        r=max.(r,1.05.*y)
        all(isfinite,r) || break
    end
    nothing
end
function node(S,terms,t,guess)
    x=CH.get_mid_vec(guess); T=C(t)
    for _=1:12
        A=CH.compute_preconditioner(S,x,T); dx=A*CH.evaluate_H(S,x,T)
        all(isfinite,dx) || return nothing
        x=CH.get_mid_vec(AcbFieldElem[x[i]-dx[i] for i in eachindex(x)])
        maximum(Float64(abs(z),RoundUp) for z in dx)<nr/16 && break
    end
    A=map(CH.get_mid,CH.compute_preconditioner(S,x,T))
    all(isfinite,A) || return nothing
    M=model(terms,P.(x),P(T),P.(A)); r=fill(R(nr),length(x))
    all(cost(M,r).<r) || return nothing
    (;x,t,A,s=CH.get_mid_vec(AcbFieldElem[z for z in CH.compute_velocity(S,x,T,A)]))
end
function tube(S,terms,a,b)
    h=C(b.t-a.t); T=P(C(a.t))+u*h
    p=[(1-3u^2+2u^3)*a.x[i]+(3u^2-2u^3)*b.x[i]+
       h*((u-2u^2+u^3)*a.s[i]+(u^3-u^2)*b.s[i]) for i in eachindex(a.x)]
    m=map(CH.get_mid,CH.compute_preconditioner(S,[evaluate(q,C(1//2)) for q in p],evaluate(T,C(1//2))))
    all(isfinite,m) || return nothing
    A=[(1-u)*(1-2u)*a.A[i,j]+4u*(1-u)*m[i,j]+u*(2u-1)*b.A[i,j] for i in eachindex(p),j in eachindex(p)]
    radii(model(terms,p,T,A),length(p))
end
function online(S,terms,start;initial_h=1//8)
    a=node(S,terms,zero(initial_h),start)
    isnothing(a) && error("uncertified start")
    @assert all(abs.(start-a.x).<R(nr))
    h=initial_h; acc=rej=0
    while a.t<1
        (h>=1//2^25 && acc+rej<4096) || error("step budget at $(a.t)")
        h=min(h,1-a.t)
        candidate=try
            b=node(S,terms,a.t+h,[z+C(h)*s for (z,s) in zip(a.x,a.s)])
            isnothing(b) || isnothing(tube(S,terms,a,b)) ? nothing : b
        catch err
            err isa SingularException || err isa DivideError || rethrow()
            nothing
        end
        if isnothing(candidate); rej+=1; h/=2
        else; a=candidate; acc+=1; h*=2; end
    end
    (;root=a.x,acc,rej)
end
function run_case(name,terms,start,endpoint)
    n=length(start)
    @variables xs[1:n] t
    vs=collect(xs)
    F=[sum(c*t^k*prod(vs[j]^a[j] for j=1:n) for (row,k,a,c) in terms if row==i) for i=1:n]
    S=CH.SpecializedHomotopy(CH.compile_homotopy(F,vs,t),C)
    start=C.(start); target=C.(endpoint)
    function trial(mode)
        if mode==:disk
            v=online(S,terms,start)
            @assert all(abs.(v.root-target).<R(nr))
            return v.acc,v.rej
        end
        v=track_path(S,start;adaptive_precision=false,h_init=0.125,store_boxes=false)
        @assert v.success && v.final_t==1 && all(abs.(v.root-target).<R(v.final_radius))
        v.accepted_steps,v.rejected_steps
    end
    for rep=0:6, mode in (iseven(rep) ? (:disk,:cht) : (:cht,:disk))
        GC.gc(); m=@timed trial(mode)
        println(join((name,rep,mode,m.value...,m.time*1000,m.bytes),',')); flush(stdout)
    end
    if name=="sqrt"
        a=node(S,terms,0//1,start); wrong=node(S,terms,1//1,-target)
        @assert !isnothing(wrong) && isnothing(tube(S,terms,a,wrong))
        println("opposite_branch_rejected=true")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
run_case("sqrt",[(1,0,(2,),1),(1,0,(0,),-1),(1,1,(0,),-15)],[1],[4])
run_case("coupled",[(1,0,(2,0),1),(1,0,(0,2),1),(1,0,(0,0),-5),(1,1,(0,0),-24),
    (2,0,(1,1),1),(2,0,(0,0),-2),(2,1,(0,0),-8)],[2,1],[5,2])
run_case("near",[(1,0,(2,),1),(1,0,(0,),-1),(1,1,(0,),255//64),(1,2,(0,),-255//64)],[1],[1])
end
