# Experimental affine direct tracker. Run independently of track_path.
using CertifiedHomotopyTracking
const AD = CertifiedHomotopyTracking

function arb_surface(bits)
    @variables x y z l a b d
    cc=AcbField(bits); s=x^2+y^2
    f=[2*(x-a)-10*l*s^4*x,2*(y-b)-10*l*s^4*y,2*(z-d)+4*l*z^3,z^4-s^5]
    # Exact binary64 dyadics from fixtures/algpath_seed4_m5.json.
    ps=[(-2686384388934895//2^52,1807328727607305//2^51),
        (-7156750878902503//2^53,-2734527165340241//2^52),
        (5016216495548121//2^53,-7481123611089287//2^53)]
    make_edge_system(compile_edge_homotopy(f,[x,y,z,l],[a,b,d]),cc.([-0.25,0,1.5]),
        [cc(cc(u)+cc(0,1)*cc(v)) for (u,v) in ps])
end

function arb_refine(sys,center,t,r,previous,unit)
    x=copy(center); cc=sys.CC
    A=get_mid.(AD.compute_preconditioner(sys,x,t))
    for _ in 1:2
        x=get_mid.(x-A*evaluate_H(sys,x,t))
    end
    A=get_mid.(AD.compute_preconditioner(sys,x,t))
    f=evaluate_H(sys,x,t)
    y=norm_inf(A*f)
    for _ in 1:60
        # A is a point matrix; a strict operator bound also proves nonsingularity.
        ok,k=AD.krawczyk_test(sys,x,t,r,A,f;rho=0.25)
        if ok && sys.RR(y)*7 < sys.RR(r)/4
            if !isnothing(previous)
                face,oldr,rootbox=previous
                # Either the old root is in the new uniqueness box, or the new
                # root is in every possible old endpoint fiber.
                norm_inf(rootbox-x) <= r ||
                    norm_inf((x .+ unit*cc(r))-face) <= oldr ||
                    sys.RR(norm_inf(x-face)) + sys.RR(r)*sys.RR(k) < sys.RR(oldr) ||
                    return nothing
            end
            return (;x,A,r)
        end
        sys.RR(y)*7 >= sys.RR(r)/4 && return nothing
        r*=0.5
    end
    nothing
end

arb_range(q,u)=((q.c3*u+q.c2)*u+q.c1)*u+q.c0+q.rem
function arb_extend(sys,t,x,v,prev,hprev,steps,A,r,unit; probe=nothing,evaluator=nothing)
    cc,rr=sys.CC,sys.RR
    h=rr(first(steps)); tm=AD.TaylorModel3
    if prev===nothing
        X=[tm(x[i],v[i],cc(0),cc(0),cc(0),h) for i in eachindex(x)]
    else
        old,w=prev
        raw=AD.construct_hermite_predictor_tm(sys,x,old,v,w,hprev,h)
        # Choose a point polynomial (a proposal, not an enclosure of the root).
        X=[tm(x[i],v[i],get_mid(q.c2),get_mid(q.c3),cc(0),h) for (i,q) in enumerate(raw)]
    end
    T=tm(cc(t),cc(1),cc(0),cc(0),cc(0),h)
    if evaluator!==nothing
        return evaluator(sys,X,T,A,cc(r),unit,h,steps)
    end
    F=evaluate_H(sys,X,T); J=evaluate_Jac(sys,X .+ unit*cc(r),T)
    n=length(x)
    # Keep the shared time variable through preconditioning. Only the final
    # polynomial ranges (including the full-domain remainder) are restricted.
    K=map(1:n) do i
        val=reduce(+, (F[j]*(A[i,j]/cc(r)) for j in 1:n))
        for k in 1:n
            defect=reduce(+, (J[j,k]*A[i,j] for j in 1:n)) - cc(i==k)
            val=val+defect*unit
        end
        val
    end
    if probe!==nothing
        return norm_inf([arb_range(q,AD._tm_real_interval(cc,rr(probe))) for q in K])
    end
    for step in steps
        u=AD._tm_real_interval(cc,rr(step))
        k=norm_inf([arb_range(q,u) for q in K])
        if k<0.875
            face=[arb_range(q,cc(step)) for q in X]
            return (;step,face,rootbox=face .+ unit*(cc(k)*cc(r)),k)
        end
    end
    nothing
end

function arb_direct(sys,start;stop=1.,max_steps=500_000,max_bits=precision(sys.CC),observe=nothing,evaluator=nothing,refiner=arb_refine, chart_hook=nothing, certified_start=false)
    # Dyadic time labels are exact at all tested precisions (>=53 bits).
    scale=2^46; goal=round(Int,stop*scale); tick=0; stride=scale
    unit=sys.CC(sys.RR("0 +/- 1"),sys.RR("0 +/- 1"))
    x=start; r=1.; prev=nothing; endpoint=nothing; hprev=1.
    accepted=0; builds=0; raises=Tuple{Float64,Int}[]
    result(status)=(;status,t=tick/scale,accepted,builds,bits_used=precision(sys.CC),raises,
        endpoint,rootbox=isnothing(endpoint) ? nothing : endpoint[3])
    if certified_start
        # Prove isolation at fixed time. The first refinement must contain
        # this same root, not merely converge to a nearby zero.
        cc=sys.CC; rr=2.0^-28; A=get_mid.(AD.compute_preconditioner(sys,x,cc(0)))
        ok,k=AD.krawczyk_test(sys,x,cc(0),rr,A,evaluate_H(sys,x,cc(0));rho=0.25)
        ok || return result(:uncertified_start)
        endpoint=(x,rr,x .+ unit*(cc(k)*cc(rr)))
    else
        all(iszero,evaluate_H(sys,start,sys.CC(0))) || error("requires an exact start")
        endpoint=(start,0.0,start)
    end
    while tick<goal && accepted<max_steps
        t=sys.RR(tick/scale)
        # Chart transfer uses the certified endpoint, before the next refinement.
        changed=isnothing(chart_hook) ? nothing : chart_hook(sys,x,t,r,endpoint,unit)
        if isnothing(changed)
            node=refiner(sys,x,t,r,endpoint,unit)
        else
            sys,node=changed
            prev=nothing
        end
        if isnothing(node)
            precision(sys.CC)>=max_bits && return result(:node_failed)
            bits=min(max_bits,precision(sys.CC)+8)
            sys=AD.system_with_precision(sys,bits)
            cc=sys.CC; unit=cc(sys.RR("0 +/- 1"),sys.RR("0 +/- 1"))
            x=cc.(x)
            if endpoint!==nothing
                face,rad,box=endpoint
                endpoint=(cc.(face),rad,cc.(box))
            end
            prev=nothing
            push!(raises,(tick/scale,bits))
            continue
        end
        x,A,r=node.x,node.A,node.r
        v=get_mid.(AD.compute_velocity(sys,x,t,A))
        stride=min(goal-tick,max(1,5stride÷4))
        proposed=stride/scale
        while true
            counts=unique(max.(1,(stride .* (8,7,6,5)) .÷ 8))
            builds+=1
            ans=arb_extend(sys,t,x,v,prev,hprev,counts ./ scale,A,r,unit;evaluator)
            if !isnothing(ans)
                if observe!==nothing
                    observe(sys,t,x,v,prev,hprev,A,r,unit,proposed,first(counts)/scale,ans)
                end
                hprev=ans.step; stride=round(Int,hprev*scale); tick+=stride
                prev=(x,v); endpoint=(ans.face,r,ans.rootbox)
                x=get_mid.(ans.face); r=1.1r
                accepted+=1
                break
            end
            stride==1 && return result(:grid_exhausted)
            stride=max(1,3stride÷10)
        end
    end
    result(tick==goal ? :success : :step_limit)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    for arg in ARGS
        levels=parse.(Int,split(arg,':')); bits=first(levels)
        sys=arb_surface(bits); start=sys.CC.([1,0,1,0.25])
        arb_direct(sys,start;stop=1/256)
        GC.gc()
        elapsed=@elapsed res=arb_direct(sys,start;max_bits=last(levels))
        println((;initial_bits=bits,elapsed,res...));flush(stdout)
        if res.status===:success
            # Independent consistency check against algpath's printed endpoint;
            # the chain of validated inclusions, not this check, proves the path.
            z=sys.CC.([5.744220465575895+1.184943861610745im,-1.2617260881374845+5.727844969168048im,
                0.11928336058521428-0.8942217167415272im,-0.0754999993984295-0.2915415907393788im])
            println("max endpoint midpoint discrepancy: ",norm_inf(get_mid.(res.rootbox)-parent(first(res.rootbox)).(z)))
            @assert res.t==1
        end
    end
end
