# Run with the seed4-native-comparison benchmark checkout as the active project.
module Baseline
include(joinpath(dirname(Base.active_project()),"benchmark","frozen_step.jl"))
end
module Reuse
include("frozen_step.jl")
end
using Nemo, Printf, LinearAlgebra

function check_products()
    for bits in (53,61,69)
        cc=AcbField(bits); rr=ArbField(bits)
        d=cc(rr("0.003 +/- 0.003")); e=cc(rr("0.1 +/- 0.017"),rr("-0.4 +/- 0.003"))
        for q in (ntuple(i->e^i,5),ntuple(i->i<3 ? zero(e) : e/i,5))
            p=ntuple(i->q[6-i]/3,5)
            for right in (q,p)
                a=Baseline.Tail4(q,d)*Baseline.Tail4(right,d)
                b=Reuse.Tail4(q,d)*Reuse.Tail4(right,d)
                @assert all(isequal.(a.c,b.c))
                @assert all(x!==y for x in b.c for y in (q...,right...,d))
            end
        end
    end
end

function dense_defect(j,A,B,cc,d)
    n=size(A,1)
    D=[reduce(+,(j[b,k]*A[i,b] for b=1:n))-cc(i==k) for i=1:n,k=1:n]
    [reduce(+,(D[i,k]*B for k=1:n)) for i=1:n]
end

function evaluator(M, ::Val{mode}, counts, jac=M.evaluate_Jac, defect=dense_defect,
                   ::Val{rational}=Val(false)) where {mode,rational}
    function step(sys,X,T,A,r,B,h,steps)
        cc,rr=sys.CC,sys.RR; d=M.AD._tm_real_interval(cc,h)
        tf(q)=M.Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),d)
        x=tf.(X); t=tf(T); n=length(x)
        if rational
            # A derivative may cancel a pole. Check all original division
            # gates on the entire tube, not just the Hermite centerline.
            M.evaluate_H(sys,x .+ B*r,t)
        end
        f=M.evaluate_H(sys,x,t)
        if mode===:time
            tic=time_ns(); j=jac(sys,x .+ B*r,t)
            counts[1]+=time_ns()-tic
        elseif mode===:alloc
            g=Base.gc_num(); j=jac(sys,x .+ B*r,t)
            diff=Base.GC_Diff(Base.gc_num(),g)
            counts[2]+=diff.allocd; counts[3]+=Base.gc_alloc_count(diff)
        else
            j=jac(sys,x .+ B*r,t)
        end
        Y=[reduce(+,(f[b]*(A[i,b]/r) for b=1:n)) for i=1:n]
        Z=defect(j,A,B,cc,d)
        K=Y+Z
        for s in steps
            u=M.AD._tm_real_interval(cc,rr(s))
            k=M.norm_inf(M.value.(K,Ref(u)))
            if k<0.875
                face=[M.arb_range(q,cc(s)) for q in X]
                return (;step=s,face,rootbox=face .+ B*(cc(k)*r),k)
            end
        end
        nothing
    end
end

function run(M,sys,start,mode,stop,observe=nothing)
    counts=zeros(Int,3)
    ev=evaluator(M,Val(mode),counts)
    GC.gc()
    tic=time_ns()
    res=M.arb_direct(sys,start;stop,max_bits=85,observe,evaluator=ev)
    ns=time_ns()-tic
    if stop==1
        @assert res.status===:success && res.t==1 && res.accepted==20670
        @assert res.builds==20680 && res.bits_used==69
        @printf("%s,%s,%d,%d,%d,%d,%d,%d\n",nameof(M),mode,ns,counts...,res.accepted,res.builds)
        flush(stdout)
    end
    res
end

function compare()
    BLAS.set_num_threads(1)
    check_products()
    sys=Baseline.arb_surface(53); start=sys.CC.([1,0,1,.25])
    # Collect path signatures only on the allocation pass, not in the timers.
    trajectories=[Tuple{Float64,Float64,Float64}[] for _=1:2]
    observer(v)=(sys,t,x,speed,prev,hprev,A,r,B,p,d,ans)->push!(v,(Float64(t),r,ans.step))
    modules=(Baseline,Reuse)
    for mode in (:plain,:time,:alloc)
        obs=mode===:alloc ? observer.(trajectories) : (nothing,nothing)
        for (i,M) in pairs(modules)
            run(M,sys,start,mode,1/128,obs[i])
        end
        foreach(empty!,trajectories)
        orders=mode===:alloc ? ((1,2),) : get(ENV,"TAIL4_REPEAT","")=="extra" ?
            ((2,1),(1,2),(2,1)) : ((1,2),(2,1))
        for order in orders
            res=[run(modules[i],sys,start,mode,1.,obs[i]) for i in order]
            @assert res[1].raises==res[2].raises && all(isequal.(res[1].rootbox,res[2].rootbox))
        end
    end
    @assert length(first(trajectories))==20670 && trajectories[1]==trajectories[2]
    println("All steps, radii, precision raises, and endpoint balls matched.")
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare()
