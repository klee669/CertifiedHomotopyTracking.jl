include("tail_path.jl")

mutable struct Counter
    ns::UInt64
    bytes::Int
    allocs::Int
    calls::Int
    gc_ns::Int
end
Counter()=Counter(0,0,0,0,0)
@inline function section(f,c::Counter)
    g=Base.gc_num(); t=time_ns()
    val=f()
    elapsed=time_ns()-t; diff=Base.GC_Diff(Base.gc_num(),g)
    c.ns+=elapsed; c.bytes+=diff.allocd; c.allocs+=Base.gc_alloc_count(diff); c.calls+=1
    c.gc_ns+=diff.total_time
    val
end
@inline function timed_section(f,c::Counter)
    t=time_ns(); val=f(); c.ns+=time_ns()-t; c.calls+=1
    val
end
function stage_run(sys,start,stop,cs,profiled,meter)
    refiner(sys,x,t,r,e,b)=meter(()->arb_refine(sys,x,t,r,e,b),cs[1])
    function evaluator(sys,X,T,A,r,B,h,steps)
        cc,rr=sys.CC,sys.RR; d=AD._tm_real_interval(cc,h)
        tf(q)=Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),d)
        X4=tf.(X); T4=tf(T); n=length(X4)
        f=meter(()->evaluate_H(sys,X4,T4),cs[2])
        j=meter(()->evaluate_Jac(sys,X4 .+ B*r,T4),cs[4])
        Y=meter(()->[reduce(+,(f[b]*(A[i,b]/r) for b=1:n)) for i=1:n],cs[3])
        Z=meter(cs[5]) do
            D=[reduce(+,(j[b,k]*A[i,b] for b=1:n))-cc(i==k) for i=1:n,k=1:n]
            [reduce(+,(D[i,k]*B for k=1:n)) for i=1:n]
        end
        K=Y+Z
        for step in steps
            u=AD._tm_real_interval(cc,rr(step))
            k=norm_inf(value.(K,Ref(u)))
            if k<0.875
                face=[arb_range(q,cc(step)) for q in X]
                return (;step,face,rootbox=face .+ B*(cc(k)*r),k)
            end
        end
        nothing
    end
    arb_direct(sys,start;stop,max_bits=85,
        refiner=profiled ? refiner : arb_refine,evaluator=profiled ? evaluator : tail_step)
end

function profile_path()
    sys=arb_surface(53); start=sys.CC.([1,0,1,.25])
    for (mode,profiled,meter) in ((:plain,false,timed_section),(:time,true,timed_section),(:alloc,true,section))
        stage_run(sys,start,1/128,[Counter() for _=1:5],profiled,meter)
        cs=[Counter() for _=1:6];GC.gc()
        res=section(()->stage_run(sys,start,1.,cs,profiled,meter),cs[6])
        println((;profiled,res.status,res.accepted,res.builds,res.bits_used,res.raises))
        @assert res.status===:success && res.t==1 && res.accepted==20670 && res.builds==20680 && res.bits_used==69
        for (label,c) in zip((:refine,:eval_F,:apply_AF,:eval_J,:apply_AJ,:total),cs)
            println(join(("STAGE",mode,label,c.ns,c.bytes,c.allocs,c.calls,c.gc_ns),","))
        end
        flush(stdout)
    end
end
profile_path()
