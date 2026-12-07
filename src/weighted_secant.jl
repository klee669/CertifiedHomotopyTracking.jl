struct _WeightedSecantPolicy{F,G} <: _SecantRadiusPolicy
    hessian::F
    full_hessian::G
    cubic::Bool
end
_WeightedSecantPolicy(f,g) = _WeightedSecantPolicy(f,g,false)

# Exact affine substitution into a predictor (not into a truncated equation).
function _restrict_predictor(q, a, b)
    return TaylorModel3(((q.c3*a+q.c2)*a+q.c1)*a+q.c0,
        ((3*q.c3*a+2*q.c2)*a+q.c1)*b, (3*q.c3*a+q.c2)*b^2,
        q.c3*b^3, q.rem, q.h)
end

# Write z_i = z_i^0 + (s-s0)*v_i in real coordinates, including time.
# Run Taylor arithmetic on [0,1] mapped onto the *whole* endpoint s-hull.
function _switched_secant(sys,a,b,lp,policy;rho,tube_radius_floor,max_radius,diagnostics=nothing,
    reject=nothing,residual_pieces=1,projection_pieces=1,projection_determinant=nothing,
    holomorphic_spatial=false,radius_search=_positive_radius_search,on_linear_reject=nothing)
    skip(reason)=(isnothing(reject) || reject(reason); nothing)
    CC,RR=sys.CC,sys.RR
    n=length(a.x); d=2n; k=lp.index
    k<=d || return nothing
    ts=(CC(a.t),CC(b.t))
    allcoords(x,t)=[_local_parameter_unknown_endpoint(sys,x,t,d+1);t]
    v0=allcoords(a.x,ts[1]); v1=allcoords(b.x,ts[2])
    e0=allcoords(_endpoint_enclosure_x(sys,a),ts[1])
    e1=allcoords(_endpoint_enclosure_x(sys,b),ts[2])
    ds=v1[k]-v0[k]
    contains(real(e1[k]-e0[k]),0) && return skip(:endpoint_overlap)
    S=_local_parameter_interval_hull(sys,e0[k],e1[k])
    lo=Float64(real(S),RoundDown); hi=Float64(real(S),RoundUp)
    isfinite(lo) && isfinite(hi) && hi>lo || return skip(:parameter_range)
    start=CC(lo); span=CC(hi)-start
    slope=(v1-v0)./ds
    cubic=policy.cubic && _has_tangent(a) && _has_tangent(b)
    if cubic
        vl=allcoords(a.v,CC(1)); vr=allcoords(b.v,CC(1))
        cubic=!contains(real(vl[k]),0) && !contains(real(vr[k]),0)
    end
    if cubic
        m0=(ds/vl[k]).*vl; m1=(ds/vr[k]).*vr
        cs=[_endpoint_cubic(v0[j],v1[j],m0[j],m1[j],RR(1)) for j in eachindex(v0)]
        tm=[_restrict_predictor(q,(start-v0[k])/ds,span/ds) for q in cs]
    else
        intercept=v0+slope.*(start-v0[k])
        tm=[TaylorModel3(intercept[j],slope[j]*span,CC(0),CC(0),CC(0),RR(1)) for j in eachindex(v0)]
    end
    tm[k]=TaylorModel3(start,span,CC(0),CC(0),CC(0),RR(1))
    ids=[j for j in 1:d+1 if j!=k]
    x=[tm[2j-1]+CC(0,1)*tm[2j] for j in 1:n]; t=last(tm)
    mid=cubic ? get_mid_vec([((q.c3/2+q.c2)/2+q.c1)/2+q.c0 for q in tm]) : get_mid_vec((v0+v1)./2)
    Jmid=_local_parameter_jacobian(sys,mid[ids],k,mid[k],n)
    invertible,invJ=Nemo.is_invertible_with_inverse(matrix(CC,Jmid))
    invertible || return skip(:midpoint_inverse)
    A=real.(Matrix(invJ))
    # Column i of C multiplies a complex equation; Re(C*H) = A*realify(H).
    C=[CC(A[i,2j-1],-A[i,2j]) for i in 1:d,j in 1:n]
    htm=_secant_jacobian_model.(evaluate_H(sys,x,t),Ref(t))
    jac=hcat(evaluate_Jac(sys,x,t),evaluate_dt(sys,x,t))
    block(j)=j==d+1 ? n+1 : (j+1)÷2
    imagcol(j)=j<=d && iseven(j)
    up(v)=Float64(abs(v),RoundUp)
    R=[evaluate_taylor(reduce(+, (htm[j]*C[i,j] for j in 1:n))) for i in 1:d]
    Y=up.(real.(R))
    original_Ymax=maximum(Y)
    # Restrict the same affine predictor to a subinterval of its normalized
    # parameter. Never introduce a new root, center, radius or path step.
    function piece(j,m)
        off=CC(j)/m
        cubic && return [_restrict_predictor(v,off,CC(1)/m) for v in tm]
        [TaylorModel3(v.c0+off*v.c1,v.c1/m,CC(0),CC(0),CC(0),RR(1)) for v in tm]
    end
    if residual_pieces>1
        sub=zeros(d)
        for j in 0:residual_pieces-1
            V=piece(j,residual_pieces)
            xx=[V[2i-1]+CC(0,1)*V[2i] for i in 1:n]
            f=_secant_jacobian_model.(evaluate_H(sys,xx,last(V)),Ref(last(V)))
            for i in 1:d
                sub[i]=max(sub[i],up(real(evaluate_taylor(reduce(+, (f[l]*C[i,l] for l in 1:n))))))
            end
        end
        Y=min.(Y,sub)
    end
    Z=zeros(d,d)
    for i in 1:d, (j,q) in enumerate(ids)
        D=reduce(+, (_secant_jacobian_model(jac[l,block(q)],t)*C[i,l] for l in 1:n))
        part=imagcol(q) ? :imag : :real
        val=evaluate_taylor(_local_parameter_tm_part(sys,D,part))
        Z[i,j]=up(real(CC(i==j)-(imagcol(q) ? -val : val)))
    end
    # Every certified endpoint must fit its fiber at its unknown actual s.
    function err(z,e,j,right)
        delta=e[k]-z[k]
        if cubic
            u=delta/ds; q=cs[j]
            disp=right ? u*(m1[j]+u*(q.c2+3*q.c3+u*q.c3)) : u*(m0[j]+u*(q.c2+u*q.c3))
        else
            disp=slope[j]*delta
        end
        return up(real(e[j]-z[j]-disp))
    end
    base=[max(tube_radius_floor,err(v0,e0,j,false),err(v1,e1,j,true)) for j in ids]
    maximum(base)<=max_radius || return skip(:endpoint_width)
    # A linear defect alone may already rule out a candidate; skip its Hessian.
    cap=clamp(max(4maximum(base),16original_Ymax/Float64(rho)),maximum(base),max_radius)
    w=copy(base)
    for _ in 1:6
        w=max.(w,(Y+Z*w)./Float64(rho))
        if maximum(w)>cap
            isnothing(on_linear_reject) || on_linear_reject(RR,Y,Z,base,cap,rho)
            return skip(:linear_width_proposal)
        end
    end
    B=CC(RR("0 +/- 1"))
    P=evaluate_taylor.(tm)
    Q=copy(P); Q[ids].+=B*CC(cap)
    space(z)=[z[2i-1]+CC(0,1)*z[2i] for i in 1:n]
    hh=policy.full_hessian([space(Q);last(Q)],collect(sys.p_start),collect(sys.p_end),sys.p_const...)
    U=reshape(C*reshape(CC.(hh),n,:),d,n+1,n+1)
    L=[begin
        h=U[i,block(j),block(l)]
        up(xor(imagcol(j),imagcol(l)) ? imag(h) : real(h))
    end for i in 1:d,j in ids,l in ids]
    _diag_basic(diagnostics) && (diagnostics.krawczyk_validation_calls+=1)
    hit=radius_search(RR,Y,Z,L,base,cap,rho)
    isnothing(hit) && return skip(:radius_search)
    Q[ids]=P[ids]+B.*CC.(hit.r)
    # For a known holomorphic square system, singular J_x has real nullity
    # >= 2. Fixing one real coordinate leaves a nonzero null vector with
    # dt=0, contradicting the switched contraction. Hence J_x is invertible,
    # and the tangent with ds=1 cannot have dt=0. Do not infer analyticity
    # for an arbitrary input system from numerical derivatives.
    regular=holomorphic_spatial || first(Nemo.is_invertible_with_inverse(
        matrix(CC,CC.(evaluate_Jac(sys,space(Q),last(Q))))))
    if !regular
        # Tangent = secant slope + e in the unknown coordinates. The fixed
        # point equation for e has defect E=I-A*J_u and forcing
        # -A*J_full*slope. Enclose the latter on the center line first.
        # Use the full Hessian (including the active column) for tube drift.
        dir=[CC(slope[2j-1]+CC(0,1)*slope[2j]) for j in 1:n]
        push!(dir,last(slope))
        forcing=Vector{ArbFieldElem}(undef,d)
        v=RR.(hit.r)
        for i in 1:d
            center=reduce(+, (_secant_jacobian_model(jac[l,j],t)*(C[i,l]*dir[j])
                for l in 1:n,j in 1:n+1))
            drift=RR(0)
            for (k,q) in enumerate(ids)
                h=sum(U[i,block(q),j]*dir[j] for j in 1:n+1)
                drift+=abs(imagcol(q) ? imag(h) : real(h))*v[k]
            end
            forcing[i]=RR(up(abs(real(evaluate_taylor(center)))+drift))
        end
        # The accepted combined bound also bounds the weighted operator norm.
        scale=maximum(up(forcing[i]/v[i]) for i in 1:d)
        e=[RR(up(v[i]*RR(scale)/(1-RR(hit.bound)))) for i in 1:d]
        E=[RR(Z[i,j])+sum(RR(L[i,j,k])*v[k] for k in 1:d) for i in 1:d,j in 1:d]
        for _ in 1:10
            abs(real(last(slope)))>last(e) && break
            e=[RR(up(forcing[i]+sum(E[i,j]*e[j] for j in 1:d))) for i in 1:d]
        end
        if !(abs(real(last(slope)))>last(e))
            projection_pieces>1 || return skip(:projection)
            for j in 0:projection_pieces-1
                q=evaluate_taylor.(piece(j,projection_pieces))
                q[ids]=q[ids]+B.*CC.(hit.r)
                xx=space(q)
                ok=if isnothing(projection_determinant)
                    first(Nemo.is_invertible_with_inverse(matrix(CC,CC.(evaluate_Jac(sys,xx,last(q))))))
                else
                    !contains(projection_determinant(xx,last(q)),0)
                end
                ok || return skip(:projection)
            end
        end
    end
    _record_local_parameter_choice!(diagnostics,lp)
    return (;success=true,status=:success,method=cubic ? :local_parameter_cubic : :local_parameter_secant,local_parameter=lp,
        krawczyk_norm=hit.bound,coordinate_radii=hit.r,radius=maximum(hit.r),
        unknown_box=Q[ids],local_parameter_interval=S,t_start=a.t,t_end=b.t,x_start=a.x,x_end=b.x,
        endpoint_enclosure=(start=true,finish=true,both=true),projection_regular=true)
end

function _weighted_secant_policy(sys;cubic=false)
    s=sys.source
    !isnothing(s) && s.kind===:edge && !sys.projective_coordinates ||
        throw(ArgumentError(":weighted_switch requires a symbolic affine parameter edge"))
    dJ=Symbolics.jacobian(vec(Symbolics.jacobian(s.equations,s.variables)),s.variables)
    f=Symbolics.build_function(dJ,s.variables,s.parameters,s.const_vars...;expression=Val{false})[1]
    # Include x-t and t-t derivatives: time is an unknown in a switched tube.
    # These internal symbols must not alias a user variable of the same name.
    edge_time=Symbolics.variable(gensym(:edge_time))
    edge_from=[Symbolics.variable(gensym(:edge_from)) for _ in s.parameters]
    edge_to=[Symbolics.variable(gensym(:edge_to)) for _ in s.parameters]
    subs=Dict(p=>(1-edge_time)*edge_from[i]+edge_time*edge_to[i] for (i,p) in enumerate(s.parameters))
    H=[Symbolics.substitute(eq,subs) for eq in s.equations]
    vars=[s.variables;edge_time]
    dd=Symbolics.jacobian(vec(Symbolics.jacobian(H,vars)),vars)
    full=Symbolics.build_function(dd,vars,collect(edge_from),collect(edge_to),s.const_vars...;
        expression=Val{false})[1]
    _WeightedSecantPolicy(f,full,cubic)
end

function (p::_WeightedSecantPolicy)(c)
    _diag_basic(c.diagnostics) && (c.diagnostics.krawczyk_validation_calls+=1)
    hit=_weighted_secant_witness(c,p.hessian)
    isnothing(hit) ? nothing : (hit.r,hit.bound)
end

function _weighted_secant_witness(c,hess;growth=1.05,iterations=80,radius_search=_positive_radius_search)
    CC,RR=c.sys.CC,c.sys.RR
    n=length(c.x)
    mag(a)=abs(real(a))+abs(imag(a))
    up(a)=Float64(a,RoundUp)
    Y=_box_norm.(c.R)
    Z=up.(mag.(_secant_shared_defect(c.sys,c.x,c.t,c.B .* CC(0),c.A,c.I_n)))
    pars=[(1-c.T)*a+c.T*b for (a,b) in zip(c.sys.p_start,c.sys.p_end)]
    0 < 4c.base <= c.cap || return nothing
    hi=clamp(16maximum(Y)/Float64(c.rho),4c.base,c.cap)
    H=reshape(CC.(hess(c.P+c.B .* CC(hi),pars,c.sys.p_const...)),n,n,n)
    L=up.(2 .* mag.(reshape(c.A*reshape(H,n,n*n),n,n,n)))
    # Use floats only to propose radii. Positive-coefficient bounds are
    # evaluated independently in ball arithmetic before any acceptance.
    hit=radius_search(RR,Y,Z,L,fill(c.base,n),hi,c.rho;growth,iterations)
    isnothing(hit) && return nothing
    rb=c.B .* CC.(hit.r)
    all(p->all(contains.(p.x+rb,_endpoint_enclosure_x(c.sys,p))), (c.p0,c.p1)) ? hit : nothing
end

function _positive_radius_search(RR,Y,Z,L,base,hi,rho;growth=1.05,iterations=80)
    n=length(Y)
    r=copy(base)
    for _ in 1:iterations
        rhs=[Y[i]+sum(Z[i,j]*r[j] for j in 1:n)+
            sum(L[i,j,k]*r[j]*r[k] for j in 1:n,k in 1:n) for i in 1:n]
        if all(rhs .< Float64(rho).*r)
            w=RR.(r)
            bounds=[Float64((RR(Y[i])+sum(RR(Z[i,j])*w[j] for j in 1:n)+
                sum(RR(L[i,j,k])*w[j]*w[k] for j in 1:n,k in 1:n))/w[i],RoundUp) for i in 1:n]
            maximum(bounds)<rho && return (;r,bound=maximum(bounds))
        end
        r=max.(r,growth .* rhs ./ Float64(rho))
        maximum(r)<=hi || return nothing
    end
    nothing
end

# Decide the sublevel q_* < rho, not the value of q_*. All coefficients
# are nonnegative. lo is a necessary componentwise lower bound for ANY
# feasible vector, initially the endpoint floor. Along r = s*lo each row
# reduces to a quadratic inequality in the common scale s.
function _qstar_radius_decision(RR,Y,Z,L,base,hi,rho;iterations=80)
    lo=copy(base); n=length(lo); next=similar(lo)
    threshold=Float64(rho)
    # For nonnegative binary64 operands, round one ulp toward zero after
    # each operation. Clamp underflow to 0; overflow to prevfloat(Inf).
    down(x)=max(0.0,prevfloat(x))
    for it in 1:iterations
        low=maximum(base./lo); high=minimum(hi./lo)
        for i in 1:n
            b=0.; c=0.; bd=0.; cd=0.
            @inbounds for j in 1:n
                b+=Z[i,j]*lo[j]
                bd=down(bd+down(Z[i,j]*lo[j]))
                v=0.; vd=0.
                for k in 1:n
                    v+=L[i,k,j]*lo[k]
                    vd=down(vd+down(L[i,k,j]*lo[k]))
                end
                c+=v*lo[j]
                cd=down(cd+down(vd*lo[j]))
            end
            next[i]=max(lo[i],down(down(down(Y[i]+bd)+cd)/threshold))
            next[i]>hi && return (;status=:infeasible,hit=nothing)
            # c*s^2 - gap*s + Y[i] < 0. Stable formula for the small root.
            gap=threshold*lo[i]-b
            disc=gap*gap-4c*Y[i]
            if gap>0 && disc>0
                den=(gap+sqrt(disc))/2
                low=max(low,Y[i]/den)
                c>0 && (high=min(high,den/c))
            else
                high=-Inf
            end
        end
        if low<=high
            r=clamp.(lo.*(sqrt(low)*sqrt(high)),base,hi)
            w=RR.(r)
            bound=maximum(Float64((RR(Y[i])+sum(RR(Z[i,j])*w[j] for j in 1:n)+
                sum(RR(L[i,j,k])*w[j]*w[k] for j in 1:n,k in 1:n))/w[i],RoundUp) for i in 1:n)
            bound<rho && return (;status=:feasible,hit=(;r,bound))
        end
        next==lo && break
        lo,next=next,lo
    end
    (;status=:undecided,hit=nothing)
end
