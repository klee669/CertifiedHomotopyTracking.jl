# Prefix indices are transverse powers already shifted; suffix indices are
# ordinary monomial powers. The last coordinate stays lazy.
const NN=n36
const MI=NTuple{NN,Int}
const zeroMI=ntuple(_->0,NN)
unitMI(j)=ntuple(i->Int(i==j),NN)
function simplex(n,d)
    out=NTuple{n,Int}[];a=zeros(Int,n)
    function visit(j,left)
        j>n && (push!(out,Tuple(a));return)
        for k=0:left;a[j]=k;visit(j+1,left-k);end
    end
    visit(1,d);out
end
const betas=simplex(NN,DEG)
const ix=Dict(b=>i for (i,b) in enumerate(betas))
const higher=findall(b->sum(b)>=2,betas)
const firstops=Ref{Vector{Tuple{Int,MI,Int,Int,AcbFieldElem}}}()
chooseint(n,k)=n<=66 ? binomial(n,k) : binomial(big(n),k)
function ndplan()
    NN==1 && return Tuple{Int,MI,Int,Int,AcbFieldElem}[]
    [(row,Base.setindex(e,k,1),t,e[1]-k,c*chooseint(e[1],k)) for (row,t,e,c) in terms36 for k=0:e[1]]
end
function prefixshift(p,T)
    h=Dict{Tuple{Int,MI},Poly}();xp=[[v^k for k=0:DEG] for v in p];tp=[T*v for v in xp[1]]
    scalar=PR(0);tmp=PR(0);u=PR(0)
    function acc!(h,key,l,r)
        if haskey(h,key)
            dst=h[key];Nemo.mul!(tmp,l,r);Nemo.add!(dst,dst,tmp)
        else
            dst=PR(0);Nemo.mul!(dst,l,r);h[key]=dst
        end
    end
    if NN==1
        # Keep the only axis unshifted here: ndraw handles the last axis.
        for (row,t,e,c) in terms36
            Nemo.setcoeff!(scalar,0,c);acc!(h,(row,e),t==0 ? xp[1][1] : T,scalar)
        end
        return h,xp[1]
    end
    for (row,e,t,j,c) in firstops[]
        Nemo.setcoeff!(scalar,0,c);acc!(h,(row,e),(t==0 ? xp[1] : tp)[j+1],scalar)
    end
    factors=Dict{Int,Poly}()
    for axis=2:NN-1
        out=empty(h)
        for ((row,e),v) in sort!(collect(h);by=first)
            for k=0:e[axis]
                c=get!(() -> PR(binomial(e[axis],k)),factors,binomial(e[axis],k))
                Nemo.mul!(u,v,c)
                acc!(out,(row,Base.setindex(e,k,axis)),u,xp[axis][e[axis]-k+1])
            end
        end
        h=out
    end
    h,xp[end]
end
function ndraw(h,pow,b,w)
    z=[PR(0) for _=1:NN]; j=b[end]
    for row=1:NN,k=j:DEG-sum(b)+j
        key=(row,Base.setindex(b,k,NN));haskey(h,key)||continue
        f=chooseint(k,j);c=f isa Int ? get!(() -> PR(f),w.fac,f) : PR(f)
        Nemo.mul!(w.a,h[key],c);Nemo.mul!(w.b,w.a,pow[k-j+1]);Nemo.add!(z[row],z[row],w.b)
    end
    z
end
function ndweights(r)
    [prod(R(r[j])^b[j] for j in eachindex(r)) for b in betas]
end
const degree2_ids=findall(b->sum(b)==2,betas)
const tail_ids=findall(b->sum(b)>2,betas)

function cubic_upgrade(S,p,T,Q)
    s=C(1//4)
    ins=CH.compute_preconditioner(S,[evaluate(q,s) for q in p],evaluate(T,s))
    g=V*(1-V)*(V-C(1//2));L=g*inv(evaluate(g,s))
    [Q[i,j]+L*(ins[i,j]-evaluate(Q[i,j],s)) for i=1:NN,j=1:NN]
end

function tail_upper(h,p)
    isempty(tail_ids) && return Matrix{ArbFieldElem}(undef,NN,0)
    M=fm(p[end]);mp=[M^k for k=0:DEG];mh=mh1(h)
    [sum((mh[row,Base.setindex(e,k,NN)]*chooseint(k,e[end])*mp[k-e[end]+1]
        for k=e[end]:DEG-sum(e)+e[end] if haskey(mh,(row,Base.setindex(e,k,NN))));init=R(0))
        for row=1:NN,e in betas[tail_ids]]
end
# The selected columns omit or underestimate the full tail. A witness here
# proposes a radius only; failure may still drive the existing pruning rule.
propose_radius(partial, floors) = chooser(partial, floors)

function certify_full_radius(y, d, K, floors, r)
    weights = ndweights(r)
    bound = [y[i]+sum(d[i,j]*R(r[j]) for j=1:NN)+sum(K[i,s]*weights[s] for s in higher) for i=1:NN]
    score(bound,r)<1 && return r
    witness = chooser((y,d,betas[higher],K[:,higher]), floors)
    return witness.ok ? witness.r : nothing
end

function tube_candidate(system,a,b,inside;lazy=true)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    fl=[maximum(up(abs(evaluate(p[j],C((v.t-a.t)/(b.t-a.t)))-v.x[j])+2R(v.radius))
           for v in (a,inside...,b)) for j=1:NN]
    h,pow=prefixshift(p,T); U=lazy ? nothing : tail_upper(h,p)
    w=CoefWork();cache=Dict{MI,Vector{Poly}}()
    Q=make_degree(system,p,T,a,b,2)
    for g=2:3
        A=g==2 ? Q : cubic_upgrade(system,p,T,Q)
        function coeffs(s)
            e=betas[s];raw=get!(() -> ndraw(h,pow,e,w),cache,e)
            [reusefm(PR(Int(e==unitMI(i)))-sum(A[i,j]*raw[j] for j=1:NN),w.bern) for i=1:NN]
        end
        y=coeffs(ix[zeroMI]);d=hcat((coeffs(ix[unitMI(j)]) for j=1:NN)...)
        K=Matrix{ArbFieldElem}(undef,NN,length(betas))
        chosen=copy(degree2_ids);remaining=copy(tail_ids);tail_ready=false
        for s in chosen;K[:,s]=coeffs(s);end
        while true
            sm=(y,d,betas[chosen],K[:,chosen]);test=propose_radius(sm,fl)
            if !test.ok
                (isempty(remaining)||impossible(sm,fl,1.0)) && break
            end
            if !tail_ready
                if !isempty(tail_ids)
                    isnothing(U) && (U=tail_upper(h,p))
                    W=fm.(A)
                    for (sidx,s) in enumerate(tail_ids), i=1:NN
                        K[i,s]=sum(W[i,j]*U[j,sidx] for j=1:NN)
                    end
                end
                tail_ready=true
            end
            if !test.ok
                r=1.001 .*fl
            else
                r=test.r
                certified=certify_full_radius(y,d,K,fl,r)
                if certified !== nothing
                    return (;ok=true,g,k=1+NN+length(chosen),a,b,inside,p,fl,r=certified,chosen)
                end
                isempty(remaining) && break
            end
            ww=ndweights(r);sort!(remaining;by=s->-score(K[:,s].*ww[s],r))
            take=min(length(remaining),max(1,length(chosen)))
            for s in @view remaining[1:take];K[:,s]=coeffs(s);push!(chosen,s);end
            deleteat!(remaining,1:take)
        end
    end
    (;ok=false,g=3,k=length(cache),a,b,inside,p,fl,r=Float64[])
end
