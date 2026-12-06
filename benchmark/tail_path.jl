include("frozen_step.jl")

function tail_step(sys,X,T,A,r,B,h,steps)
    cc,rr=sys.CC,sys.RR
    d=AD._tm_real_interval(cc,h)
    tf(q)=Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),d)
    Y,Z,_=components(sys,tf.(X),tf(T),A,r,B)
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

function measure(mode,dir)
    evaluator=mode=="tail" ? tail_step : nothing
    sys=arb_surface(53)
    start=sys.CC.([1,0,1,.25])
    ts=Float64[]; hs=Float64[]
    function observe(sys,t,x,v,prev,hprev,A,r,B,p,d,ans)
        push!(ts,Float64(t)); push!(hs,ans.step)
    end
    run(stop)=arb_direct(sys,start;stop,max_bits=85,observe,evaluator)
    run(1/128)
    empty!(ts);empty!(hs);GC.gc()
    seconds=@elapsed res=run(1.)
    println((;mode,seconds,res...));flush(stdout)
    @assert res.status===:success && res.t==1 && length(ts)==res.accepted
    @assert ts[1]==0 && all(ts[2:end].==ts[1:end-1]+hs[1:end-1]) && ts[end]+hs[end]==1
    @assert mode!="base" || res.accepted==58388
    open(joinpath(dir,mode*".csv"),"w") do io
        println(io,"t,h");foreach((t,h)->println(io,t,",",h),ts,hs)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && foreach(mode->measure(mode,first(ARGS)),ARGS[2:end])
