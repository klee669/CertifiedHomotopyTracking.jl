include("tail4_row_path.jl")

function profiled(jac,ns)
    function step(sys,X,T,A,r,B,h,steps)
        cc,rr=sys.CC,sys.RR; d=Reuse.AD._tm_real_interval(cc,h)
        tf(q)=Reuse.Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),d)
        x=tf.(X); t=tf(T); n=length(x)
        tic=time_ns(); f=Reuse.evaluate_H(sys,x,t); ns[2]+=time_ns()-tic
        tic=time_ns(); j=jac(sys,x .+ B*r,t); ns[3]+=time_ns()-tic
        tic=time_ns(); Y=[reduce(+,(f[b]*(A[i,b]/r) for b=1:n)) for i=1:n]; ns[2]+=time_ns()-tic
        tic=time_ns(); Z=row_defect(j,A,B,cc,d); ns[3]+=time_ns()-tic
        K=Y+Z
        for s in steps
            u=Reuse.AD._tm_real_interval(cc,rr(s))
            k=Reuse.norm_inf(Reuse.value.(K,Ref(u)))
            if k<0.875
                face=[Reuse.arb_range(q,cc(s)) for q in X]
                return (;step=s,face,rootbox=face .+ B*(cc(k)*r),k)
            end
        end
        nothing
    end
end
function main_native()
    BLAS.set_num_threads(1)
    sys=Reuse.arb_surface(53); start=sys.CC.([1,0,1,.25]); jac=tube_jacobian(sys)
    ns=zeros(UInt64,3); plain=evaluator(Reuse,Val(:plain),nothing,jac,row_defect)
    prof=profiled(jac,ns)
    function refine(s,x,t,r,previous,unit)
        tic=time_ns(); node=Reuse.arb_refine(s,x,t,r,previous,unit); ns[1]+=time_ns()-tic
        node
    end
    run(ev,ref,stop)=Reuse.arb_direct(sys,start;stop,max_bits=85,evaluator=ev,refiner=ref)
    for (ev,ref) in ((plain,Reuse.arb_refine),(prof,refine))
        @assert run(ev,ref,1/128).status===:success
    end
    dense=evaluator(Reuse,Val(:plain),nothing,jac,dense_defect)
    control=run(dense,Reuse.arb_refine,1.)
    @assert control.status===:success && control.t==1
    println((;control=:dense_cse,control.accepted,control.builds,control.raises))
    for mode in (:plain,:time,:plain,:time,:plain,:time)
        ev,ref=mode==:plain ? (plain,Reuse.arb_refine) : (prof,refine)
        GC.gc();fill!(ns,0)
        tic=time_ns(); r=run(ev,ref,1.); elapsed=time_ns()-tic
        println(join(("ROW",mode,r.status,r.t,r.accepted,r.builds,r.bits_used,elapsed,ns...),","));flush(stdout)
        @assert r.status===:success && r.t==1 && r.accepted==control.accepted && r.builds==control.builds
        @assert r.bits_used==control.bits_used && r.raises==control.raises && all(isequal.(control.rootbox,r.rootbox))
    end
end
main_native()
