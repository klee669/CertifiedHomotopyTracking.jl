# From paper_bench/bern.jl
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

# From paper_bench/bern.jl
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

# From paper_bench/ed_first.jl
function parts(y,d,bs,k,r)
    p=[v^j for v in r,j=0:maximum(maximum,bs)]
    mons=[prod(p[j,b[j]+1] for j in eachindex(r)) for b in bs]
    lin=[sum(d[i,j]*r[j] for j in eachindex(r)) for i in eachindex(r)]
    nl=[sum(k[i,j]*mons[j] for j in eachindex(bs)) for i in eachindex(r)]
    return y,lin,nl
end
function fp(y,d,bs,k,floor,t)
    r=1.0001 .*floor
    for _=1:600
        a,b,c=parts(y,d,bs,k,r)
        z=a+b+c
        maximum(z./r)<=t*(1+1e-10) && return r
        r=max.(r,z./t)
        (!all(isfinite,r) || maximum(r)>1000) && break
    end
    nothing
end

# From paper_bench/ed_first.jl
function impossible(M,lower,limit)
    y,d,bs,k=M
    # Every feasible vector obeys k[i,2e_i]*r_i^2 < limit*r_i.
    caps=fill(Inf,length(y))
    for i in eachindex(y)
        idx=findfirst(==(ntuple(j->2*Int(i==j),length(y))),bs)
        if !isnothing(idx) && k[i,idx]>0;caps[i]=up(R(limit)/k[i,idx]);end
    end
    r=zeros(length(y)) # no imposed cap or link floor used in the exclusion
    for j=1:500
        a,b,c=parts(M...,R.(r)); r=max.(r,down.((a+b+c)./R(limit)))
        if any(r.>caps)
            println("EXCLUSION ",j," ",r," ",caps);return true
        end
        !all(isfinite,r) && break
    end
    false
end

# From paper_bench/ed_chain.jl
function chooser(M,floors)
    y,d,bs,k=M;F=(up.(y),up.(d),bs,up.(k))
    # Seek a strict witness first; a narrow margin may require more iterations.
    for target in (.999,prevfloat(1.0))
        r=fp(F...,floors,target);isnothing(r) && continue
        a,b,c=parts(M...,R.(r))
        q=maximum(up.((a+b+c)./R.(r)))
        q<1 && all(r.>floors) && return (;ok=true,r,q)
    end
    (;ok=false,r=Float64[],q=Inf)
end

# From paper_bench/degree_ab.jl
function make_degree(S,p,T,a,b,deg)
    n=length(p)
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:n,j=1:n]
    at(v)=CH.compute_preconditioner(S,[evaluate(q,v) for q in p],evaluate(T,v))
    mid=C(1//2); imid=at(mid)
    Q=[A[i,j]+4V*(1-V)*(imid[i,j]-evaluate(A[i,j],mid)) for i=1:n,j=1:n]
    deg==2 && return Q
    s=C(1//4); ins=at(s); g=V*(1-V)*(V-C(1//2)); L=g*inv(evaluate(g,s))
    [Q[i,j]+L*(ins[i,j]-evaluate(Q[i,j],s)) for i=1:n,j=1:n]
end

# From gl11_fixed/path_reuse.jl
struct BernWork
    g::Poly
    h::Poly
    a::AcbFieldElem
    b::AcbFieldElem
    mag::ArbFieldElem
end
BernWork()=BernWork(PR(0),PR(0),C(0),C(0),R(0))
function reusefm(f,w)
    n=max(0,Nemo.degree(f));n==0 && return fm(f)
    n<length(kernels) || return fm(f)
    prec=precision(C)
    ccall((:acb_poly_zero,Nemo.libflint),Cvoid,(Ref{Poly},),w.g)
    for i=0:n
        ccall((:acb_poly_get_coeff_acb,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{Poly},Int),w.a,f,i)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.b,w.a,fact[n-i+1],prec)
        ccall((:acb_poly_set_coeff_acb,Nemo.libflint),Cvoid,(Ref{Poly},Int,Ref{AcbFieldElem}),w.g,i,w.b)
    end
    ccall((:acb_poly_mullow,Nemo.libflint),Cvoid,(Ref{Poly},Ref{Poly},Ref{Poly},Int,Int),w.h,w.g,kernels[n+1],n+1,prec)
    hi=0.0
    for i=0:n
        ccall((:acb_poly_get_coeff_acb,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{Poly},Int),w.a,w.h,i)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.b,w.a,fact[i+1],prec)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.a,w.b,ifact[n+1],prec)
        ccall((:acb_abs,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Ref{AcbFieldElem},Int),w.mag,w.a,prec)
        hi=max(hi,up(w.mag))
    end
    R(hi)
end
function mh1(h)
    w=BernWork() # private to this tube; included in the timed path
    Dict(k=>reusefm(u,w) for (k,u) in h)
end

# From gl11_fixed/node101.jl
opname(f)=f isa GlobalRef ? f.name : f isa Symbol ? f : f isa Function ? nameof(f) : nothing
op(e)=e isa Expr && e.head===:call ? opname(e.args[1]) : nothing
const arith=(:+, :*, :-, :^)
const countsJ=zeros(Int,4)
function count_expr!(d,e)
    e isa Expr || return
    if op(e) in arith;d[e]=get(d,e,0)+1;end
    foreach(c->count_expr!(d,c),e.args)
end
function ownedmul(x::AcbFieldElem,y::AcbFieldElem);Nemo.mul!(x,x,y);end
ownedmul(x,y)=x*y
function ownedadd(x::AcbFieldElem,y::AcbFieldElem);Nemo.add!(x,x,y);end
ownedadd(x,y)=x+y
function rewrite_scalar(e,d,seen)
    e isa Expr || return e,false
    o=op(e)
    if o in arith && haskey(seen,e)
        countsJ[1]+=1; o===:^ && (countsJ[2]+=1);return seen[e],false
    end
    if e.head!==:call;return e,false;end
    sub=[rewrite_scalar(c,d,seen) for c in e.args[2:end]]
    y=Expr(:call,e.args[1],(s[1] for s in sub)...)
    # Only a fresh, unshared sum/product may be overwritten. Powers and
    # arbitrary getters may return an input reference; never mutate those.
    own=o in (:+,:*) && length(sub)>=2
    if length(sub)==2 && own && sub[1][2]
        y=Expr(:call,GlobalRef(Main,o===:* ? :ownedmul : :ownedadd),sub[1][1],sub[2][1])
        countsJ[3]+=1
    end
    if o in arith && get(d,e,0)>1
        tmp=gensym(:common);seen[e]=tmp
        return Expr(:(=),tmp,y),false
    end
    y,own
end
function transform(e)
    e isa Expr || return e
    if op(e)===:create_array
        d=Dict{Expr,Int}();seen=Dict{Expr,Symbol}()
        foreach(c->count_expr!(d,c),e.args[6:end])
        countsJ[4]+=1
        return Expr(:call,e.args[1:5]...,(rewrite_scalar(c,d,seen)[1] for c in e.args[6:end])...)
    end
    Expr(e.head,(transform(c) for c in e.args)...)
end

# From gl11_fixed/coeffhd.jl
mutable struct CoefWork
    bern::BernWork
    a::Poly
    b::Poly
    fac::Dict{Int,Poly}
end
CoefWork()=CoefWork(BernWork(),PR(0),PR(0),Dict{Int,Poly}())

# From paper_bench/coarsened.jl
struct TrialCounts
    v::Vector{Int}  # accepted, rejected, skipped certified nodes, node failures, depth splits, verifier calls
end

# From paper_bench/coarsened.jl
const lazy_upper=get(ENV,"UPPER_POLICY","lazy")=="lazy"
function certify_interval(problem,a,b,interior,c,attempts)
    c.v[6]+=1
    e=tube_candidate(problem.system,a,b,interior;lazy=lazy_upper)
    ok=e.ok
    ok && !all(e.r .> e.fl) && error("invalid tube containment witness")
    push!(attempts,e)
    if ok;c.v[1]+=1;c.v[3]+=length(interior);else;c.v[2]+=1;end
    ok
end
function bridge(problem,a,b,c,attempts,depth)
    # Parent already failed: do not perform the same test twice.
    depth>=8 && return nothing
    p=herm(a,b);m=problem.node((a.t+b.t)/2,[evaluate(q,C(1//2)) for q in p])
    if isnothing(m);c.v[4]+=1;return nothing;end
    c.v[5]+=1
    for (l,r) in ((a,m),(m,b))
        certify_interval(problem,l,r,(),c,attempts) || !isnothing(bridge(problem,l,r,c,attempts,depth+1)) || return nothing
    end
    b
end

# From paper_bench/coarsened.jl
function certified_nodes(problem,tr)
    pts=CH._prepare_trace_points(problem.system,tr.trace;time_map=CH._posteriori_default_time_map(problem.system.source))
    [problem.node(Rational{BigInt}(p.t),p.x) for p in pts]
end

function coarsen_nodes(problem,x,ns,c,attempts)
    any(isnothing,ns) && return nothing
    @assert ns[1].t==0 && ns[end].t==1
    all(abs.(ns[1].x-x).<R(ns[1].radius)) || return nothing
    i=1;h=Rational{BigInt}(.1)
    times=[n.t for n in ns]
    while i<length(ns)
        target=min(1,times[i]+h);k=clamp(searchsortedfirst(times,target),i+1,length(ns))
        j=k>i+1 && target-times[k-1]<=times[k]-target ? k-1 : k
        step=times[j]-times[i]
        if certify_interval(problem,ns[i],ns[j],@view(ns[i+1:j-1]),c,attempts)
            i=j;h=2step
        elseif j>i+1
            h=min(step/2,times[j-1]-times[i])
        else
            isnothing(bridge(problem,ns[i],ns[j],c,attempts,0)) && return nothing
            i=j;h=step
        end
    end
    ns[end]
end
fm(p)=R(controls(p,:fast,:abs))
score(z,r)=maximum(up.(z./R.(r)))
