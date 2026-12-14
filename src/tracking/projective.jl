# Chart index 1 denotes the original affine chart. All vectors omit the
# coordinate fixed to one, in the order emitted by algpath.
function rechart(x,old,new,cc)
    old==new && return copy(x)
    v=copy(x);insert!(v,old,cc(1))
    den=v[new];Nemo.contains(den,0) && return nothing
    [v[i]/den for i in eachindex(v) if i!=new]
end

function transfer_slice(target,t,mid,image,rad,unit)
    cc=target.CC
    # Bound the distance to the mathematical box, not an outward-rounded
    # representation of that box, which can be slightly larger.
    (isfinite(rad) && rad>0 && norm_inf(image-mid)<rad) || return nothing
    A = _point_inverse(target,mid,t)
    isnothing(A) && return nothing
    f=evaluate_H(target,mid,t)
    target.RR(norm_inf(A*f))*7 < target.RR(rad)*0.875 || return nothing
    ok,k=krawczyk_test(target,mid,t,rad,A,f;rho=0.875)
    ok || return nothing
    # This slice contains the transferred root and is isolating. Refine
    # with the usual 0.25 test and the same endpoint link as a normal step.
    linked=(mid,rad,mid .+ unit*(cc(k)*cc(rad)))
    _direct_refine(target,mid,t,1.1rad,linked,unit)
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
            mid=get_mid.(center)
            full=rechart(x .+ unit*cc(r),old,new,cc)
            width=norm_inf(image-mid)
            rad=isnothing(full) ? 1.1width : max(norm_inf(full-mid),1.01width)
            q=transfer_slice(target,t,mid,image,rad,unit)
            !isnothing(q) && return q
        end
        # Every shrink has its own inclusion proof against the incoming
        # endpoint. No test comparing two equal-radius recentered boxes.
        small=_direct_refine(sys,x,t,r,endpoint,unit)
        isnothing(small) && break
        x=small.x
        ok,k=krawczyk_test(sys,x,t,small.r,small.A;rho=0.25)
        ok || break
        box=x .+ unit*(cc(k)*cc(small.r))
        endpoint=(x,small.r,box)
        r=small.r/2
    end
    nothing
end

# Build chart systems on demand. Do not mutate either the input's patch
# index or its cached evaluator when tracking multiple starts concurrently.
function _direct_rechart(input, sys, x, t, r, endpoint, unit, old)
    norm_inf(x) > 2 || return nothing
    j = argmax(_box_norm.(x))
    new = j < old ? j : j+1
    target = new == 1 ? system_with_precision(input.system, precision(sys.CC)) :
                       _chart_system(sys.CC, _chart_terms(input, new))
    node = chart_transition(sys, x, t, r, endpoint, unit, old, new, target)
    return isnothing(node) ? nothing : (target, node, new)
end
