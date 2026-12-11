# Chart index 1 denotes the original affine chart. All vectors omit the
# coordinate fixed to one, in the order emitted by algpath.
function rechart(x,old,new,cc)
    old==new && return copy(x)
    v=copy(x);insert!(v,old,cc(1))
    den=v[new];Nemo.contains_zero(den) && return nothing
    [v[i]/den for i in eachindex(v) if i!=new]
end

function chart_transition(sys,node,t,unit,old,new,newsys)
    cc=sys.CC
    # Re-certify nested old slices when the image of the whole old box is
    # too wide. Never identify roots using proximity of the two midpoints.
    cover=node.x .+ unit*cc(node.r)
    r=node.r
    for _=1:50
        small=Reuse.arb_refine(sys,node.x,t,r,nothing,unit)
        isnothing(small) && break
        oldbox=small.x .+ unit*cc(small.r)
        all(contains.(cover,oldbox)) || break
        image=rechart(oldbox,old,new,cc)
        if !isnothing(image)
            mid=CH.get_mid.(rechart(small.x,old,new,cc))
            rad=max(2.0^-45,1.1*CH.norm_inf(image-mid))
            # The entire transformed old isolator must be contained in the
            # new uniqueness box, including all outward rounding errors.
            for _=1:3
                q=Reuse.arb_refine(newsys,mid,t,rad,nothing,unit)
                if !isnothing(q) && all(contains.(q.x .+unit*cc(q.r),image))
                    return q
                end
                rad*=2
            end
        end
        r=small.r/2
    end
    nothing
end

function direct_path(atlas,x,hom)
    sys=atlas[1];active=Ref(1); switches=Ref(0)
    function change(s,node,t,unit)
        cc=s.CC; a=active[]
        coords=copy(node.x);insert!(coords,a,cc(1))
        mag=[CH.norm_inf([v]) for v in coords]; b=argmax(mag)
        (mag[b]<=2 || a==b) && return nothing
        target=CH.system_with_precision(atlas[b],precision(cc))
        q=chart_transition(s,node,t,unit,a,b,target)
        isnothing(q) && return nothing  # old certified chart still valid
        active[]=b;switches[]+=1
        target,q
    end
    exact=all(iszero,CH.evaluate_H(sys,x,sys.CC(0)))
    ev=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect)
    v=Reuse.arb_direct(sys,x;max_bits=512,evaluator=ev,chart_hook=hom ? change : nothing,certified_start=!exact)
    ok=v.status===:success && v.t==1
    box=ok ? rechart(v.rootbox,active[],1,parent(first(v.rootbox))) : nothing
    (;ok=ok && !isnothing(box),steps=v.accepted,box,switches=switches[],status=v.status)
end
