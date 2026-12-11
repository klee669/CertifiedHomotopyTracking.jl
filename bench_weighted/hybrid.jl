# A time-chart fast path. Proposals are floating point, but every acceptance
# uses a full transverse interval Jacobian with a shared Taylor parameter.
function fastweighted(S,a,b,inside,st)
    cc,rr=S.CC,S.RR; h=rr(1);B=cc(rr("0 +/- 1"),rr("0 +/- 1")); n=length(a.x)
    dt=b.t-a.t; delta=cc(dt);dom=CH._tm_real_interval(cc,h)
    cubic=CH._has_tangent(a)&&CH._has_tangent(b)
    p=[cubic ? CH._endpoint_cubic(a.x[i],b.x[i],delta*a.v[i],delta*b.v[i],h) :
        CH.TaylorModel3(a.x[i],b.x[i]-a.x[i],cc(0),cc(0),cc(0),h) for i=1:n]
    mid=CH.get_mid
    lift(q)=Reuse.Tail4(ntuple(i->i==5 ? cc(0) : mid(getfield(q,i)),5),dom)
    X=lift.(p);T=Reuse.Tail4((cc(a.t),delta,cc(0),cc(0),cc(0)),dom)
    asmodel(z)=z isa Reuse.Tail4 ? z : Reuse.scalar(T,z)
    at(z,u)=Reuse.value(z,cc(u))
    A=mid.(CH.compute_preconditioner(S,[at(q,1//2) for q in X],cc((a.t+b.t)/2)))
    F=asmodel.(CH.evaluate_H(S,X,T))
    residual=[reduce(+,(F[j]*A[i,j] for j=1:n)) for i=1:n]
    Y=[Reuse.value(q,dom) for q in residual]
    floor=[max(1e-12,maximum(CH._box_norm(at(X[i],(v.t-a.t)/dt)-v.x[i])+v.radius for v in (a,inside...,b))) for i=1:n]
    # Recheck containment in ball arithmetic; a rounded Float64 floor is a proposal only.
    function linked(r)
        all(all(rr(CH._box_norm(at(X[i],(v.t-a.t)/dt)-v.x[i]))+rr(v.radius)<rr(r[i]) for i=1:n) for v in (a,inside...,b))
    end
    y=CH._box_norm.(Y); r=max.(floor.*1.005,2 .*y)
    for _=1:4
        maximum(r)<=.1 && all(isfinite,r) || break
        st.tail+=1
        j=asmodel.(CH.evaluate_Jac(S,X .+ B.*cc.(r),T))
        # Row i: Krawczyk numerator = A_i H + sum_j (AJ-I)_ij B r_j.
        # Same signed sum and square norm as the direct tester; divide by r_i.
        Z=[reduce(+,(j[l,k]*A[i,l] for l=1:n))-cc(i==k) for i=1:n,k=1:n]
        rhs=[CH._box_norm(Reuse.value(residual[i]+reduce(+,(Z[i,k]*(B*cc(r[k])) for k=1:n)),dom)) for i=1:n]
        if all(rr(rhs[i])<rr(7//8)*rr(r[i]) for i=1:n) && linked(r)
            return r
        end
        r=max.(r,1.005.*rhs./.875)
    end
    nothing
end

function merged_link(S,a,b,inside,hit)
    isempty(inside) && return true
    cc,rr=S.CC,S.RR;k=hit.local_parameter.index;n=length(a.x);time=k==2n+1
    coords(v,t)=[CH._local_parameter_unknown_endpoint(S,v,t,2n+1);t]
    z0=coords(a.x,cc(a.t));z1=coords(b.x,cc(b.t));ds=z1[k]-z0[k]
    contains_zero(abs(ds)) && return false
    cubic=hit.method in (:cubic,:local_parameter_cubic)
    if cubic
        vl=coords(a.v,cc(1));vr=coords(b.v,cc(1))
        m0=(ds/vl[k]).*vl;m1=(ds/vr[k]).*vr
        p=[CH._endpoint_cubic(z0[i],z1[i],m0[i],m1[i],rr(1)) for i in eachindex(z0)]
    end
    ids=[i for i in eachindex(z0) if i!=k]
    for v in inside
        z=coords(CH._endpoint_enclosure_x(S,v),cc(v.t))
        CH._local_parameter_interval_contains(hit.local_parameter_interval,z[k]) || return false
        u=(z[k]-z0[k])/ds
        for (j,i) in enumerate(ids)
            pc=cubic ? Reuse.arb_range(p[i],u) : z0[i]+(z1[i]-z0[i])*u
            rad=hit.coordinate_radii[time ? (i+1)÷2 : j]
            abs(real(pc-z[i])) < rr(rad) || return false
        end
    end
    true
end

mutable struct WStats
    tail::Int;fast::Int;wtime::Int;sprobe::Int;switch::Int;reject::Int;split::Int
    boxes::Int; links::Int; nonuniform::Int; maxdepth::Int
end
WStats()=WStats(ntuple(_->0,11)...)
function replay(S,x,pts,pol;hybrid,merge=hybrid,shear=nothing,depth=8)
    st=WStats()
    nodes(s,p)=CH._prepare_certified_trace_nodes(s,p;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    orig=nodes(S,pts)
    first(orig).t==0 && last(orig).t==1 && all(abs.(orig[1].x-x).<S.RR(orig[1].radius)) || return (;ok=false,st,endpoint=nothing)
    search(R,Y,Z,L,base,hi,rho;kw...)=CH._positive_radius_search(R,Y,Z,L,base,hi,rho;growth=1.005)
    function chain(s,ns;merge)
        lastnode=Ref(first(ns))
        function accepted(a,b,r,kind,d)
            @assert lastnode[]===a
            lastnode[]=b; st.links+=1;st.boxes+=1;st.maxdepth=max(st.maxdepth,d)
            st.nonuniform+=length(unique(r))>1
            if kind==:tail;st.fast+=1;elseif kind==:t;st.wtime+=1;else;st.switch+=1;end
            true
        end
        function attempt(a,b,inside,d)
            if hybrid
                r=fastweighted(s,a,b,inside,st)
                !isnothing(r) && return accepted(a,b,r,:tail,d)
            end
            hit=CH._secant_certificate(s,a,b,7//8,1e-12,.1,nothing;cubic=true,radius_policy=c->begin
                q=CH._irred40_witness(c,pol.hessian;radius_search=search)
                isnothing(q) ? nothing : (q.r,q.bound)
            end)
            !isnothing(hit) && merged_link(s,a,b,inside,hit) && return accepted(a,b,hit.coordinate_radii,:t,d)
            for lp in CH._local_parameter_candidates(s,a,b)
                lp.name===:t && continue
                st.sprobe+=1
                q=CH._irred40_switch(s,a,b,lp,pol;rho=7//8,tube_radius_floor=1e-12,max_radius=.1,
                    residual_pieces=8,holomorphic_spatial=true,radius_search=search)
                if !isnothing(q)
                    @assert q.projection_regular && q.endpoint_enclosure.both
                    merged_link(s,a,b,inside,q) && return accepted(a,b,q.coordinate_radii,:s,d)
                end
            end
            st.reject+=1;false
        end
        function split(a,b,d)
            d>=depth && return false
            m=CH._local_parameter_midpoint_point(s,a,b;midpoint_policy=:secant_first,node_refinement_radius=1e-8,tau=.125)
            isnothing(m) && return false
            st.split+=1
            for (l,r) in ((a,m),(m,b));attempt(l,r,(),d+1)||split(l,r,d+1)||return false;end
            true
        end
        i=1;h=Rational{BigInt}(.1);times=[u.t for u in ns]
        while i<length(ns)
            target=min(1,times[i]+h);k=clamp(searchsortedfirst(times,target),i+1,length(ns))
            j=!merge ? i+1 : k>i+1 && target-times[k-1]<=times[k]-target ? k-1 : k
            step=times[j]-times[i]
            if attempt(ns[i],ns[j],@view(ns[i+1:j-1]),0)
                i=j; h=2step
            elseif j>i+1
                h=min(step/2,times[j-1]-times[i])
            else
                split(ns[i],ns[j],0) || return false
                i=j;h=step
            end
        end
        lastnode[]===last(ns)
    end
    ok=if isnothing(shear)
        chain(S,orig;merge)
    else
        all(1:length(orig)-1) do i
            s,M=shear_edge(S,orig[i:i+1],shear;verbose=false)
            ns=nodes(s,[(t=p.t,x=M(p.x)) for p in pts[i:i+1]])
            all(node_link(S,s,o,v,M) for (o,v) in zip(orig[i:i+1],ns)) && chain(s,ns;merge=false)
        end
    end
    (;ok,st,endpoint=ok ? last(orig) : nothing)
end
