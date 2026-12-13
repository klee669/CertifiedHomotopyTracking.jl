# Run with the seed4-native-comparison checkout as the active project.
include("tail4_cse_path.jl")

@inline function storeterm!(dest,p,c,a,first)
    if first
        Nemo.mul!(dest,c,a)
    else
        Nemo.mul!(p,c,a)
        Nemo.add!(dest,dest,p)
    end
end

@inline function dotterm!(m,p,v::Reuse.Tail4,a,first,z)
    for l=1:5
        storeterm!(m[l],p,v.c[l],a,first)
    end
end

@inline function dotterm!(m,p,v,a,first,z)
    # Scalar entries use the same scalar product as the reference dot product.
    prod=v*a
    for l=1:5
        val=l==1 ? prod : z
        if first
            ccall((:acb_set,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem}),m[l],val)
        else
            Nemo.add!(m[l],m[l],val)
        end
    end
end

function row_defect(j,A,B,cc,d)
    n=size(A,1)
    make()=ntuple(_->cc(0),5)
    m=make(); p=cc(0); z=cc(0); one_cc=cc(1)
    rows=Vector{Reuse.Tail4}(undef,n)
    for i=1:n
        out=make()
        for k=1:n
            for b=1:n
                dotterm!(m,p,j[b,k],A[i,b],b==1,z)
            end
            for l=1:5
                Nemo.sub!(m[l],m[l],i==k && l==1 ? one_cc : z)
                storeterm!(out[l],p,m[l],B,k==1)
            end
        end
        rows[i]=Reuse.Tail4(out,d)
    end
    rows
end

mutable struct Meter{F}
    f::F
    bytes::Int
    allocs::Int
    calls::Int
end
function (m::Meter)(args...)
    snap=Base.gc_num(); v=m.f(args...); delta=Base.GC_Diff(Base.gc_num(),snap)
    m.calls+=1; m.bytes+=delta.allocd; m.allocs+=Base.gc_alloc_count(delta)
    v
end

function compare_rows()
    BLAS.set_num_threads(1)
    sys=Reuse.arb_surface(53); start=sys.CC.([1,0,1,.25]); jac=tube_jacobian(sys)
    make(f)=evaluator(Reuse,Val(:plain),nothing,jac,f)
    solve(ev,stop,obs=nothing)=Reuse.arb_direct(sys,start;stop,max_bits=85,evaluator=ev,observe=obs)
    defs=(dense_defect,row_defect); evs=make.(defs)
    for ev in evs
        @assert solve(ev,1/128).status===:success
    end
    function check(r)
        @assert r.status===:success && r.t==1 && r.accepted==19778 && r.builds==19788 && r.bits_used==69
    end
    for order in ((1,2),(2,1))
        results=map(order) do i
            GC.gc()
            t=@timed solve(evs[i],1.)
            r=t.value
            println((;variant=i,seconds=t.time,bytes=t.bytes,gc=t.gctime,r.status,r.accepted,r.builds,r.raises));flush(stdout)
            check(r); r
        end
        matches=isequal.(results[1].rootbox,results[2].rootbox)
        println((;endpoint_exact=matches));flush(stdout)
        @assert length(matches)==4 && all(matches) && results[1].raises==results[2].raises
    end
    traces=[Tuple{Float64,Float64,Float64}[] for _=1:2]
    for i=1:2
        obs=(s,t,x,v,prev,hprev,A,r,B,p,d,ans)->push!(traces[i],(Float64(t),ans.step,r))
        m=Meter(defs[i],0,0,0); ev=make(m); solve(ev,1/128,obs)
        empty!(traces[i]);m.bytes=m.allocs=m.calls=0;GC.gc()
        res=solve(ev,1.,obs);check(res)
        @assert m.calls==res.builds
        println((;variant=i,defect_calls=m.calls,defect_bytes=m.bytes,defect_allocs=m.allocs));flush(stdout)
    end
    @assert length(traces[1])==19778 && traces[1]==traces[2]
    println("All approved (t,h,r) matched.")
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare_rows()
