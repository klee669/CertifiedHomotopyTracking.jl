include("ed_chain.jl")

function signed_model(f, old; minord=2, maxord=typemax(Int))
    y,d,bs,_=old
    p,A,m=f.p,f.A,f.m
    raw=Dict{NTuple{4,Int},Vector{Poly}}()
    function add(row,c,alpha)
        for I in CartesianIndices(ntuple(j->0:alpha[j],4))
            b=Tuple(I);minord<=sum(b)<=maxord || continue
            q=PR(c)
            for j=1:4
                q *= binomial(alpha[j],b[j])*p[j]^(alpha[j]-b[j])
            end
            v=get!(()->[PR(0) for i=1:4],raw,b)
            v[row]+=q
        end
    end
    for j=0:m-1
        add(1,-2m*binomial(m-1,j),(2j+1,2(m-1-j),0,1))
        add(2,-2m*binomial(m-1,j),(2j,2(m-1-j)+1,0,1))
    end
    add(3,4,(0,0,3,1));add(4,1,(0,0,4,0))
    for j=0:m;add(4,-binomial(m,j),(2j,2(m-j),0,0));end
    keys_sorted=sort!(collect(keys(raw)))
    isnothing(bs) || @assert keys_sorted==bs
    bs=keys_sorted
    K=[R(controls(sum(A[i,j]*raw[b][j] for j=1:4),:fast,:abs)) for i=1:4,b in bs]
    (y,d,bs,K)
end

function ed20()
    S,_,m=edsystem("seed1-m7")
    pts=map(readlines("/tmp/edge20.tsv")) do row
        v=parse.(Float64,split(row));(;t=v[1],x=[complex(v[i],v[i+1]) for i=2:2:8])
    end
    pts=CH._prepare_trace_points(S,pts;time_map=CH._posteriori_default_time_map(S.source))
    @assert [n.t for n in pts]==[1059060531885755//4503599627370496,1099281216992389//4503599627370496]
    a,b=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    p=herm(a,b); T=PR([C(a.t),C(b.t-a.t)])
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:4,j=1:4]
    floors=[linkfloor([p[i]],(;x=[n.x[i]],radius=n.radius),v,true) for i=1:4,(n,v) in ((a,0),(b,1))]
    fl=vec(maximum(floors;dims=2))
    f=edexpand(p,T,A,S,m);old=model(f,:rouche);new=signed_model(f,old)
    r0=[5.669916024850551e-6,7.284463987568221e-6,1.5066721404765592e-6,5.6192461981686975e-5]
    @assert isapprox(report("archived_radius_old",old,r0,1.,fl),1.6452859864298144;rtol=1e-10)
    hi=report("archived_radius_new",new,r0,1.,fl)
    y,d,bs,k=new;F=(up.(y),up.(d),bs,up.(k))
    best=r0;lo=0.
    for _=1:32
        t=(lo+hi)/2;r=fp(F...,fl,t)
        if isnothing(r);lo=t;else;hi=t;best=r;end
    end
    q=report("new_radius_new",new,best,1.,fl)
    println("ENDPOINT ",all(best.>floors[:,1])," ",all(best.>floors[:,2])," ",floors)
    println("RESULT tubes=",Int(q<1 && all(best.>fl))," splits=0")
    q>=1 && println("EXCLUDED ",impossible(new,fl,1.))
end
if abspath(PROGRAM_FILE)==@__FILE__
    ed20()
end
