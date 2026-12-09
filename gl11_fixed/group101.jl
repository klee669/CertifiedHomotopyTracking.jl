include("all_unified.jl")
const low6=filter(b->sum(b)<=2,BETA)
function common(v)
    h,pow=firstshift(v.p,v.T)
    ww=[R(v.r[1])^i*R(v.r[2])^j for (i,j) in low6]
    signed=[signedcoef(second(h,pow,b),b,v.A) for b in low6]
    low=[sum(c[row]*w for (c,w) in zip(signed,ww)) for row=1:2]
    (;h,mh=Dict(k=>fm(u) for (k,u) in h),M=fm(v.p[2]),W=fm.(v.A),low,r=v.r)
end
function table(c)
    mp=[c.M^k for k=0:DEG];ww=weights(c.r)
    U=[sum((c.mh[row,i,b]*binomial(b,j)*mp[b-j+1] for b=j:DEG-i if haskey(c.mh,(row,i,b)));init=R(0))
       for row=1:2,(i,j) in BETA]
    K=[sum(c.W[row,j]*U[j,s] for j=1:2) for row=1:2,s in eachindex(BETA)]
    score([c.low[row]+sum(K[row,s]*ww[s] for s in eachindex(BETA) if sum(BETA[s])>=3) for row=1:2],c.r)
end
function grouped(c)
    # Horner in b of sum_b P_b(z)*(M+r2*z)^b. The z-degree is
    # total transverse degree. No coefficient bounds indexed by (i,j).
    rp=[R(c.r[1])^i for i=0:DEG];r2=R(c.r[2])
    e=[R(0),R(0)]
    for row=1:2
        acc=[R(0) for _=0:DEG]
        for b=DEG:-1:0
            for i=DEG-b:-1:0
                val=acc[i+1]*c.M+(i==0 ? R(0) : r2*acc[i])
                if haskey(c.mh,(row,i,b));val+=c.mh[row,i,b]*rp[i+1];end
                acc[i+1]=val
            end
        end
        e[row]=sum(@view acc[4:end])
    end
    score([c.low[row]+sum(c.W[row,j]*e[j] for j=1:2) for row=1:2],c.r)
end
function frozen()
    x=starts[101];tr=trace_for(x);@assert tr.success
    empty!(event);counts=TrialCounts(zeros(Int,6));lastnode=certify_from_trace(x,counts,tr)
    w=filter(e->e.ok,event)
    @assert length(w)==7 && counts.v[[1,2,6]]==[7,4,11] && all(e->e.k==6,w)
    @assert first(w).a.t==0 && last(w).b===lastnode && lastnode.t==1 && all(w[k].b===w[k+1].a for k=1:6)
    map(w) do e
        a,b=e.a,e.b;p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)]);A=make_degree(sys,p,T,a,b,e.g)
        @assert all(up(abs(evaluate(p[j],C((u.t-a.t)/(b.t-a.t)))-u.x[j])+2R(u.radius))<e.r[j]
                    for u in (a,e.inside...,b) for j=1:2)
        (;a,b,inside=e.inside,p,T,A,r=copy(e.r))
    end
end
function dumpball(z)
    ptr=ccall((:arb_dump_str,Nemo.libflint),Ptr{UInt8},(Ref{ArbFieldElem},),z)
    try;unsafe_string(ptr);finally;ccall((:flint_free,Nemo.libflint),Cvoid,(Ptr{UInt8},),ptr);end
end
function measure101()
    mkpath("results");w=frozen()
    open("results/101-witness.tsv","w") do f
        for (i,v) in enumerate(w)
            println(f,join((i,"interval",v.a.t,v.b.t,precision(C),string.(reinterpret(UInt64,v.r);base=16)...),'\t'))
            put(k,j,n,z)=println(f,join((i,k,j,n,dumpball(real(z)),dumpball(imag(z))),'\t'))
            for (k,a) in (("p",v.p),("A",vec(v.A)),("T",[v.T])),j in eachindex(a),n=0:Nemo.degree(a[j]);put(k,j,n,coeff(a[j],n));end
            for (j,u) in enumerate((v.a,v.inside...,v.b))
                println(f,join((i,"node",j,u.t,u.radius),'\t'))
                for k in eachindex(u.x);put("x",j,k,u.x[k]);end
            end
        end
    end
    runone(v,alt)=begin
        c=common(v)
        if !alt; return table(c),false;end
        q=grouped(c);q<1 ? (q,false) : (table(c),true)
    end
    foreach(mode->runone(first(w),mode),(false,true))
    open("results/101-tubes.tsv","w") do f
        println(f,"id\told_q\tgroup_q")
        for (i,v) in enumerate(w)
            c=common(v);a=table(c);b=grouped(c);@assert a<1
            println(f,join((i,a,b),'\t'))
        end
    end
    open("results/101-times.tsv","w") do f
        println(f,"round\tmode\tseconds\tbytes\tfallback")
        for rep=1:6,alt in (isodd(rep) ? (false,true) : (true,false))
            GC.gc();m=@timed map(v->runone(v,alt),w)
            @assert all(t->t[1]<1,m.value)
            println(f,join((rep,alt,m.time,m.bytes,count(last,m.value)),'\t'));flush(f)
        end
    end
end
measure101()
