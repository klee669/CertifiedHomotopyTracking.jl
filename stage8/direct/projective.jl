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

function direct_path(atlas,x,hom;on_event=nothing,stop=1.0,record=nothing,rational=false)
    rational && hom && throw(ArgumentError("no projective chart change for rational circuits"))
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
    kernel=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect,Val(rational))
    ev = rational ? Reuse.reject_unresolved(kernel) : kernel
    observe=isnothing(record) ? nothing : (args...)->record(active[],args...)
    v=Reuse.arb_direct(sys,x;stop,max_bits=512,evaluator=ev,chart_hook=hom ? change : nothing,certified_start=!exact,observe)
    ok=v.status===:success && v.t==stop
    box=ok ? rechart(v.rootbox,active[],1,parent(first(v.rootbox))) : nothing
    (;ok=ok && !isnothing(box),steps=v.accepted,box,switches=switches[],status=v.status,
      chart=active[],endpoint=v.endpoint,t=v.t,bits=v.bits_used,builds=v.builds)
end
