# Include after dense36.jl. This file neither builds a trace nor searches radii.
# f(p+w) = c + sum(g_j*w_j) + E, |E| <= e on the fixed polydisc.
struct FixedJet
    c::Poly
    g::Vector{Poly}
    e::ArbFieldElem
    cm::ArbFieldElem
    lm::ArbFieldElem
end
fm(p)=R(controls(p,:fast,:abs))
function jet(c,g,e,r)
    FixedJet(c,g,e,fm(c),sum(fm(g[j])*r[j] for j in eachindex(r)))
end
function jmul(x,y,r)
    e=(x.cm+x.lm+x.e)*y.e + x.e*(y.cm+y.lm) + x.lm*y.lm
    jet(x.c*y.c,[x.c*y.g[j]+y.c*x.g[j] for j in eachindex(r)],e,r)
end
function jadd(x,y,r)
    jet(x.c+y.c,x.g+y.g,x.e+y.e,r)
end
jconst(c,r)=jet(c,[PR(0) for _ in r],R(0),r)

# Compile transverse-variable Horner trees once per input, not per tube.
function fixedtrees(terms,n)
    function tree(rows,j)
        j>n && return [(k,c) for (_,k,_,c) in rows]
        [isempty(sub) ? nothing : tree(sub,j+1)
         for a=0:maximum(u[3][j] for u in rows)
         for sub in [[u for u in rows if u[3][j]==a]]]
    end
    [tree([u for u in terms if u[1]==i],1) for i=1:n]
end
function fixed_circuit(trees,p,T,A,r)
    n=length(p);rv=R.(r)
    x=[jet(p[j],[PR(Int(j==k)) for k=1:n],R(0),rv) for j=1:n]
    function visit(q,j)::FixedJet
        if j>n
            return jconst(sum((k==0 ? PR(c) : T^k*c) for (k,c) in q),rv)
        end
        z=visit(last(q),j+1)
        for k in length(q)-1:-1:1
            z=jmul(z,x[j],rv)
            isnothing(q[k]) || (z=jadd(z,visit(q[k],j+1),rv))
        end
        z
    end
    h=[visit(q,1) for q in trees]
    pc(i,v)=sum(A[i,j]*v[j] for j=1:n)
    y=[fm(pc(i,[v.c for v in h])) for i=1:n]
    d=[fm(PR(Int(i==k))-pc(i,[v.g[k] for v in h])) for i=1:n,k=1:n]
    tail=[sum(fm(A[i,j])*h[j].e for j=1:n) for i=1:n]
    fixed_score(y,d,tail,rv)
end
function fixed_score(y,d,tail,rv)
    lin=[sum(d[i,j]*rv[j] for j in eachindex(rv)) for i in eachindex(rv)]
    score=up.((y+lin+tail)./rv)
    (;y,lin,tail,score,ok=all(<(1),score))
end
function fixed_old(p,T,A,r)
    rv=R.(r);n=length(r);raw=expand36(p,T)
    pc(i,b)=sum(A[i,j]*raw[b][j] for j=1:n)
    y=[fm(pc(i,ntuple(_->0,n))) for i=1:n]
    d=[fm(PR(Int(i==k))-pc(i,ntuple(j->Int(j==k),n))) for i=1:n,k=1:n]
    bs=sort!([b for b in keys(raw) if sum(b)>=2])
    K=[fm(pc(i,b)) for i=1:n,b in bs]
    _,_,tail=parts(y,d,bs,K,rv)
    fixed_score(y,d,tail,rv)
end

# Nodes and floor checks are outside the verifier timers and shared by both.
function compare_witness(trees,p,T,A,r,a,b,inside; repeats=6)
    @assert precision(C)==256 && a.t<b.t && all(>(0),r)
    @assert contains_zero(evaluate(T,C(0))-C(a.t)) && contains_zero(evaluate(T,C(1))-C(b.t))
    for node in (a,inside...,b), j in eachindex(r)
        v=C((node.t-a.t)/(b.t-a.t))
        @assert up(abs(evaluate(p[j],v)-node.x[j])+2R(node.radius))<r[j]
    end
    ref=()->fixed_old(p,T,A,r)
    alt=()->fixed_circuit(trees,p,T,A,r)
    old=ref();new=alt(); @assert old.ok
    timings=NamedTuple[]
    for rep=1:repeats
        for (tag,f) in (isodd(rep) ? ((:old,ref),(:new,alt)) : ((:new,alt),(:old,ref)))
            GC.gc()
            s=@timed f()
            @assert s.value.score==(tag==:old ? old.score : new.score)
            push!(timings,(;rep,tag,seconds=s.time,bytes=s.bytes))
        end
    end
    (;old,new,timings)
end
