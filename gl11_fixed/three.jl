include("path.jl")
const DEG=maximum(sum(t[3]) for t in terms36)
@assert (n36==2 || get(ENV,"ND_DRIVER","")=="1") && all(t->t[2] in (0,1),terms36)
const BETA=[(i,j) for i=0:DEG for j=0:DEG-i]
const INDEX=Dict(b=>s for (s,b) in enumerate(BETA))
# Shift the first variable, leaving powers of the second variable unexpanded.
function firstshift(p,T)
    h=Dict{Tuple{Int,Int,Int},Poly}();powers=[[x^k for k=0:DEG] for x in p]
    for (row,k,(a,b),c) in terms36
        u=k==0 ? PR(c) : T*c
        for i=0:a
            key=(row,i,b)
            v=u*binomial(a,i)*powers[1][a-i+1]
            h[key]=haskey(h,key) ? h[key]+v : v
        end
    end
    h,powers[2]
end
function second(h,pow,(i,j))
    [sum((h[(row,i,b)]*binomial(b,j)*pow[b-j+1] for b=j:DEG-i if haskey(h,(row,i,b)));init=PR(0)) for row=1:2]
end
function shifted(p,T)
    h,pow=firstshift(p,T);Dict(b=>second(h,pow,b) for b in BETA)
end
function signedcoef(raw,b,A)
    [fm(PR(Int(b==(ntuple(z->Int(z==i),2))))-sum(A[i,j]*raw[j] for j=1:2)) for i=1:2]
end
function weights(r)
    [R(r[1])^i*R(r[2])^j for (i,j) in BETA]
end
score(z,r)=maximum(up.(z./R.(r)))
function fullscore(raw,A,r)
    w=weights(r); z=[R(0),R(0)]
    for (s,b) in enumerate(BETA); z+=signedcoef(raw[b],b,A).*w[s];end
    score(z,r)
end
# Before expanding a second-variable coefficient, bound it in absolute value.
# Replacing this term by a signed preconditioned bound is always sound.
function adaptive(p,T,A,r)
    h,pow=firstshift(p,T);M=fm(p[2]);W=fm.(A);ww=weights(r)
    mh=Dict(key=>fm(v) for (key,v) in h)
    mp=[M^k for k=0:20]
    caps=map(BETA) do (i,j)
        v=[sum((mh[row,i,b]*binomial(b,j)*mp[b-j+1] for b=j:20-i if haskey(mh,(row,i,b)));init=R(0)) for row=1:2]
        [sum(W[row,c]*v[c] for c=1:2)+Int((i,j)==ntuple(k->Int(k==row),2)) for row=1:2]
    end
    # Pick the largest remaining upper contributions, independent of labels.
    order=sort(collect(eachindex(BETA));by=s->sum(BETA[s])<=2 ? -Inf : -score(caps[s].*ww[s],r))
    suffix=[[R(0),R(0)] for _=1:length(order)+1]
    for k in reverse(eachindex(order));s=order[k];suffix[k]=suffix[k+1]+caps[s].*ww[s];end
    exact=[R(0),R(0)];q=Inf;at6=Inf;firstq=Inf
    for (k,s) in enumerate(order)
        exact+=signedcoef(second(h,pow,BETA[s]),BETA[s],A).*ww[s]
        k<6 && continue
        q=score(exact+suffix[k+1],r)
        k==6 && (at6=q)
        q<1 && return (;q,k,at6)
        # Lower bound on this representation's fixed-radius score, not on
        # the true residual and not an all-radii impossibility test.
        maximum(down.(exact./R.(r)))>=1 && return (;q,k,at6)
    end
    (;q,k=length(order),at6)
end

# Taylor model c(v)+E on a complex polydisc, |E|<=e. Horner multiply
# by p_j+w_j. Keep the common v polynomial even in the Jacobian circuit.
function tmrow(tree,j,p,M,r,T)
    if j>2
        return (sum(k==0 ? PR(c) : T^k*c for (k,c) in tree),R(0))
    end
    c,e=tmrow(last(tree),j+1,p,M,r,T)
    for k in length(tree)-1:-1:1
        e=e*(M[j]+r[j])+fm(c)*r[j];c=c*p[j]
        if !isnothing(tree[k])
            u,v=tmrow(tree[k],j+1,p,M,r,T);c+=u;e+=v
        end
    end
    c,e
end
const JT=[fixedtrees([(i,k,ntuple(l->a[l]-Int(l==j),2),c*a[j])
    for (i,k,a,c) in terms36 if a[j]>0],2) for j=1:2]
function tmkr(p,T,A,r)
    M=fm.(p);rv=R.(r);W=fm.(A)
    center=[first(tmrow(t,1,p,M,[R(0),R(0)],T)) for t in trees1]
    z=[fm(sum(A[i,j]*center[j] for j=1:2)) for i=1:2]
    for j=1:2
        J=[tmrow(t,1,p,M,rv,T) for t in JT[j]]
        for i=1:2
            z[i]+=(fm(PR(Int(i==j))-sum(A[i,k]*J[k][1] for k=1:2))+
               sum(W[i,k]*J[k][2] for k=1:2))*rv[j]
        end
    end
    score(z,r)
end
function benchone(p,T,A,r,rev)
    old=()->expand36(p,T);new=()->shifted(p,T)
    if rev; n=@timed new();o=@timed old();else;o=@timed old();n=@timed new();end
    @assert keys(o.value)==keys(n.value)
    @assert all(overlaps(coeff(o.value[b][j],k),coeff(n.value[b][j],k))
        for b in BETA for j=1:2 for k=0:max(Nemo.degree(o.value[b][j]),Nemo.degree(n.value[b][j])))
    ox=@timed fullscore(o.value,A,r);nx=@timed fullscore(n.value,A,r)
    ad=@timed adaptive(p,T,A,r);kr=@timed tmkr(p,T,A,r)
    (;old=ox.value,new=nx.value,partial=ad.value.q,k=ad.value.k,q6=ad.value.at6,kr=kr.value,
      oldexpand=o.time,newexpand=n.time,oldbounds=ox.time,newbounds=nx.time,adaptive=ad.time,kraw=kr.time,
      oldbytes=o.bytes+ox.bytes,newbytes=n.bytes+nx.bytes,partialbytes=ad.bytes,krbytes=kr.bytes)
end
function main3()
    dest=joinpath(@__DIR__,"results")
    tr,_=deserialize(joinpath(dest,"gl11-root1-trace.jls"))
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    ns=[node(Rational{BigInt}(v.t),v.x) for v in pts];by=Dict(v.t=>v for v in ns)
    edges=split.(readlines(joinpath(dest,"path-edges.tsv"))[2:end],'\t')
    fast=Dict((s[3],s[4])=>s[6]=="true" for s in edges if s[2]=="new")
    rows=split.(readlines(joinpath(dest,"gated-links.tsv"))[2:end],'\t')
    open(joinpath(dest,"three.tsv"),"w") do f
      for (ix,s) in enumerate(rows)
        a,b=[by[parse(Rational{BigInt},s[j])] for j=1:2]
        r=parse.(Float64,s[5:6]);p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
        @assert all(up(abs(evaluate(p[j],C((u.t-a.t)/(b.t-a.t)))-u.x[j])+2R(u.radius))<r[j]
            for u in ns if a.t<=u.t<=b.t for j=1:2)
        A=make_degree(sys,p,T,a,b,2)
        if ix==1;benchone(p,T,A,r,false);end
        GC.gc();m=benchone(p,T,A,r,iseven(ix));g=2
        if m.old>=1
            @assert !fast[(s[1],s[2])]
            g=3;A=make_degree(sys,p,T,a,b,g);m=benchone(p,T,A,r,iseven(ix))
        end
        @assert m.old<1
        ix==1 && println(f,join(("id","left","right","fast","g",keys(m)...),'\t'))
        println(f,join((ix,s[1],s[2],fast[(s[1],s[2])],g,values(m)...),'\t'));flush(f)
        println("TUBE ",ix," ",g," ",m.k," ",m.kr);flush(stdout)
      end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main3()
end
