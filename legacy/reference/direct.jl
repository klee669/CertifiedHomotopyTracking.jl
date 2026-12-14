# Frozen Julia-only comparison kernel; no package entry points.
module Reuse
using CertifiedHomotopyTracking
const AD = CertifiedHomotopyTracking
using Nemo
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
struct Tail4
    c::NTuple{5,AcbFieldElem}
    d::AcbFieldElem
end
Base.broadcastable(a::Tail4)=Ref(a)
scalar(a,s)=Tail4(ntuple(i->i==1 ? parent(a.d)(s) : zero(a.d),5),a.d)
Base.zero(a::Tail4)=scalar(a,0)
Base.one(a::Tail4)=scalar(a,1)
Base.:+(a::Tail4,b::Tail4)=Tail4(map(+,a.c,b.c),a.d)
Base.:-(a::Tail4)=Tail4(map(-,a.c),a.d)
Base.:-(a::Tail4,b::Tail4)=a+(-b)
for op in (:+,:-)
    @eval Base.$op(a::Tail4,s::Union{Number,AcbFieldElem})=Base.$op(a,scalar(a,s))
    @eval Base.$op(s::Union{Number,AcbFieldElem},a::Tail4)=Base.$op(scalar(a,s),a)
end
Base.:*(a::Tail4,s::Union{Number,AcbFieldElem})=Tail4(map(z->z*s,a.c),a.d)
Base.:*(s::Union{Number,AcbFieldElem},a::Tail4)=a*s
function Base.:*(a::Tail4,b::Tail4)
    out=ntuple(_->zero(a.d),5)
    prod=zero(a.d)
    coeff=zero(a.d)
    function coef!(dst,k)
        lo=max(0,k-4)
        Nemo.mul!(dst,a.c[lo+1],b.c[k-lo+1])
        for i=lo+1:min(k,4)
            Nemo.mul!(prod,a.c[i+1],b.c[k-i+1])
            Nemo.add!(dst,dst,prod)
        end
    end
    tail=out[5]
    coef!(tail,8)
    for k=7:-1:4
        coef!(coeff,k)
        Nemo.mul!(prod,a.d,tail)
        Nemo.add!(tail,coeff,prod)
    end
    for k=0:3
        coef!(out[k+1],k)
    end
    Tail4(out,a.d)
end
function binary_power(a::Tail4,n::Integer)
    n < 0 && throw(DomainError(n,"negative exponent"))
    n == 0 && return one(a)
    n == 1 && return a
    # Preserve the interval tail at every product. A shorter multiplication
    # chain limits the repeated wrapping of complex rectangular coefficients.
    half = binary_power(a,n >> 1)
    square = half*half
    isodd(n) ? square*a : square
end
Base.:^(a::Tail4,n::Integer)=binary_power(a,n)
value(a::Tail4,u)=foldr((c,s)->c+u*s,a.c)
value(a::AD.TaylorModel3,u)=arb_range(a,u)
# Tail4 stores c0 + ... + c3*u^3 + c4(u)*u^4, u in d.
struct UnresolvedDivision <: Exception end

function Base.inv(b::Tail4)
    den = value(b,b.d)
    isfinite(den) && !Nemo.contains(den,0) || throw(UnresolvedDivision())
    b0,b1,b2,b3,_ = b.c
    isfinite(b0) && !Nemo.contains(b0,0) || throw(UnresolvedDivision())
    s0 = inv(b0)
    s1 = -s0*b1*s0
    s2 = -s0*(b1*s1+b2*s0)
    s3 = -s0*(b1*s2+b2*s1+b3*s0)
    p = Tail4((s0,s1,s2,s3,zero(b0)),b.d)
    # The exact first four coefficients of b*p are 1,0,0,0.
    # Its interval tail encloses (b*p-1)/u^4, including at zero by continuity.
    return Tail4((s0,s1,s2,s3,-(b*p).c[5]/den),b.d)
end
Base.:/(a::Tail4,b::Tail4) = a*inv(b)
Base.:/(a::Union{Number,AcbFieldElem},b::Tail4) = a*inv(b)
Base.:/(a::Tail4,b::Union{Number,AcbFieldElem}) = a*inv(scalar(a,b))
Base.:^(a::Tail4,n::Signed) = n < 0 ? binary_power(inv(a),-big(n)) : binary_power(a,n)
Base.literal_pow(::typeof(^),a::Tail4,::Val{p}) where p =
    p < 0 ? binary_power(inv(a),-big(p)) : binary_power(a,p)

function reject_unresolved(kernel)
    return function (args...)
        try
            kernel(args...)
        catch err
            err isa UnresolvedDivision || rethrow()
            nothing
        end
    end
end

end
function dense_defect(j,A,B,cc,d)
    n=size(A,1)
    D=[reduce(+,(j[b,k]*A[i,b] for b=1:n))-cc(i==k) for i=1:n,k=1:n]
    [reduce(+,(D[i,k]*B for k=1:n)) for i=1:n]
end

function evaluator(M, ::Val{mode}, counts, jac=M.evaluate_Jac, defect=dense_defect) where mode
    function step(sys,X,T,A,r,B,h,steps)
        cc,rr=sys.CC,sys.RR; d=M.AD._tm_real_interval(cc,h)
        tf(q)=M.Tail4((q.c0,q.c1,q.c2,q.c3,cc(0)),d)
        x=tf.(X); t=tf(T); n=length(x)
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
# Chart index 1 denotes the original affine chart. All vectors omit the
# coordinate fixed to one, in the order emitted by algpath.
function rechart(x,old,new,cc)
    old==new && return copy(x)
    v=copy(x);insert!(v,old,cc(1))
    den=v[new];Nemo.contains_zero(den) && return nothing
    [v[i]/den for i in eachindex(v) if i!=new]
end

function transfer_slice(target,t,mid,image,rad,unit)
    cc=target.CC
    # Bound the distance to the mathematical box, not an outward-rounded
    # representation of that box, which can be slightly larger.
    (isfinite(rad) && rad>0 && CH.norm_inf(image-mid)<rad) || return nothing
    A=CH.get_mid.(CH.compute_preconditioner(target,mid,t))
    f=CH.evaluate_H(target,mid,t)
    target.RR(CH.norm_inf(A*f))*7 < target.RR(rad)*0.875 || return nothing
    ok,k=CH.krawczyk_test(target,mid,t,rad,A,f;rho=0.875)
    ok || return nothing
    # This slice contains the transferred root and is isolating. Refine
    # with the usual 0.25 test and the same endpoint link as a normal step.
    linked=(mid,rad,mid .+ unit*(cc(k)*cc(rad)))
    Reuse.arb_refine(target,mid,t,1.1rad,linked,unit)
end

function chart_transition(sys,x,t,r,endpoint,unit,old,new,target)
    cc=sys.CC
    # The preceding tube already encloses its unique endpoint in endpoint[3].
    # Start with its image. If too wide, certify a smaller old-chart root bound.
    box=endpoint[3]
    for attempt=0:10
        image=rechart(box,old,new,cc)
        center=rechart(x,old,new,cc)
        if !isnothing(image) && !isnothing(center)
            mid=CH.get_mid.(center)
            full=rechart(x .+ unit*cc(r),old,new,cc)
            width=CH.norm_inf(image-mid)
            rad=isnothing(full) ? 1.1width : max(CH.norm_inf(full-mid),1.01width)
            q=transfer_slice(target,t,mid,image,rad,unit)
            !isnothing(q) && return q
        end
        # Every shrink has its own inclusion proof against the incoming
        # endpoint. No test comparing two equal-radius recentered boxes.
        small=Reuse.arb_refine(sys,x,t,r,endpoint,unit)
        isnothing(small) && break
        x=small.x
        ok,k=CH.krawczyk_test(sys,x,t,small.r,small.A;rho=0.25)
        ok || break
        box=x .+ unit*(cc(k)*cc(small.r))
        endpoint=(x,small.r,box)
        r=small.r/2
    end
    nothing
end

function direct_path(atlas,x,hom;on_event=nothing,stop=1.0,record=nothing)
    sys=atlas[1];active=Ref(1); switches=Ref(0)
    function change(s,center,t,r,endpoint,unit)
        cc=s.CC; a=active[]
        CH.norm_inf(center)>2 || return nothing
        j=argmax(CH._box_norm.(center));b=j<a ? j : j+1
        target=CH.system_with_precision(atlas[b],precision(cc))
        q=chart_transition(s,center,t,r,endpoint,unit,a,b,target)
        if !isnothing(on_event)
            on_event((;t=Float64(t),old=a-1,new=b-1,mag=CH.norm_inf(center),
                      r,accepted=!isnothing(q),new_r=isnothing(q) ? NaN : q.r))
        end
        isnothing(q) && return nothing  # old certified chart still valid
        active[]=b;switches[]+=1
        target,q
    end
    exact=all(iszero,CH.evaluate_H(sys,x,sys.CC(0)))
    ev=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect)
    observe=isnothing(record) ? nothing : (args...)->record(active[],args...)
    v=Reuse.arb_direct(sys,x;stop,max_bits=512,evaluator=ev,chart_hook=hom ? change : nothing,certified_start=!exact,observe)
    ok=v.status===:success && v.t==stop
    box=ok ? rechart(v.rootbox,active[],1,parent(first(v.rootbox))) : nothing
    (;ok=ok && !isnothing(box),steps=v.accepted,box,switches=switches[],status=v.status,
      chart=active[],endpoint=v.endpoint,t=v.t,bits=v.bits_used,builds=v.builds)
end

function _circuit_jacobian(sys, x, t)
    # A symbolic derivative can cancel a pole. Demand an enclosure of every
    # original division gate on the same enlarged tube as the Jacobian.
    CH.evaluate_H(sys, x, t)
    return CH.evaluate_Jac(sys, x, t)
end

direct_path(input::CH.PolynomialInput, x; stop=1.0) =
    direct_path([input.system], x, false; stop)

function direct_path(input::CH._GeneralCircuitInput, x; stop=1.0)
    sys = input.system
    exact = all(iszero, CH.evaluate_H(sys, x, sys.CC(0)))
    kernel = evaluator(Reuse, Val(:plain), nothing, _circuit_jacobian, row_defect)
    v = Reuse.arb_direct(sys, x; stop, max_bits=512,
        evaluator=Reuse.reject_unresolved(kernel), certified_start=!exact)
    ok = v.status === :success && v.t == stop
    return (; ok, steps=v.accepted, box=ok ? copy(v.rootbox) : nothing,
        switches=0, status=v.status, chart=1, endpoint=v.endpoint, t=v.t,
        bits=v.bits_used, builds=v.builds)
end
