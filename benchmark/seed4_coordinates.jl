include("regular_weighted_tubes.jl")
using Random

function tight(c,h)
    for growth in (1.05,1.005,1.0001)
        v=vector_witness(c,h;growth,iterations=growth==1.05 ? 80 : 400)
        !isnothing(v) && return v
    end
    nothing
end

function seed4(m;build_mapped=true,hc_seconds=nothing,seed=4,hc_result=nothing)
    @variables x y z l a b d
    CC=AcbField(256)
    s=x^2+y^2
    orig=[2*(x-a)-2m*l*s^(m-1)*x,2*(y-b)-2m*l*s^(m-1)*y,
        2*(z-d)+4l*z^3,z^4-s^m]
    # New variables (x,y) represent (X+iY,X-iY); combine the first
    # two equations by the same invertible linear map, over C.
    alt=[2*(x-a)-2m*l*(x*y)^(m-1)*x,2*(y-b)-2m*l*(x*y)^(m-1)*y,
        2*(z-d)+4l*z^3,z^4-(x*y)^m]
    transform(v)=[v[1]+im*v[2],v[1]-im*v[2],v[3:end]...]
    rng=MersenneTwister(seed)
    target=[CC(cis(2pi*rand(rng))) for _ in 1:3]
    bp=m==3 ? [CC(.09868,.675389),CC(.423238,.713082),CC(.592351,.144969)] :
        CC.([1-m/4,0,1.5])
    build(F,p,q)=make_edge_system(compile_edge_homotopy(F,[x,y,z,l],[a,b,d]),p,q)
    sys=build(orig,bp,target)
    start=m==3 ? CHT._refine_start_for_hc_trace(sys,[CC(1.23836,-.422501),CC(1.19574,-1.0474),
        CC(2.08916,1.85256),CC(-.0126777,.0505892)],0.;radius=1e-8,tau=.125) : CC.([1,0,1,.25])
    elapsed=@elapsed out=collect_hc_trace(posteriori_hc_homotopy(prepare_posteriori_tracker(sys)),ComplexF64.(start))
    isnothing(hc_seconds) || (hc_seconds[]=elapsed)
    isnothing(hc_result) || (hc_result[]=out)
    if !out.success
        isnothing(hc_result) && error("HC did not finish: $(out.status)")
        return sys,nothing,out.trace,transform
    end
    mapped=build_mapped ? build(alt,transform(bp),transform(target)) : nothing
    sys,mapped,out.trace,transform
end

function radii_probe(c,hess)
    CC,RR=c.sys.CC,c.sys.RR
    n=length(c.x); mag(z)=abs(real(z))+abs(imag(z))
    Y=CHT._box_norm.(c.R)
    Z=map(v->Float64(mag(v),RoundUp),defect(c,0))
    hi=clamp(16maximum(Y)/Float64(c.rho),4c.base,c.cap)
    p=[(1-c.T)*a+c.T*b for (a,b) in zip(c.sys.p_start,c.sys.p_end)]
    H=reshape(CC.(hess(c.P+c.B .* CC(hi),p,c.sys.p_const...)),n,n,n)
    L=map(v->Float64(2mag(v),RoundUp),reshape(c.A*reshape(H,n,n*n),n,n,n))
    # If a feasible r >= base exists in the same domain, this monotone
    # lower sequence stays <= r. Exceeding hi rules out every such r for
    # these UPPER coefficients, not every possible certificate.
    w=fill(c.base,n);rho=RR(c.rho)
    for k in 1:200
        v=RR.(w)
        f=[(RR(Y[i])+sum(RR(Z[i,j])*v[j] for j in 1:n)+
            sum(RR(L[i,j,k])*v[j]*v[k] for j in 1:n,k in 1:n))/rho for i in 1:n]
        w=max.(w,Float64.(f,RoundDown))
        if maximum(w)>hi
            println((infeasible_majorant=true,iteration=k,hi,lower=w))
            break
        end
    end
    h=Float64(c.p1.t-c.p0.t)
    k=norm_inf(-c.R ./ CC(h)+defect(c,h)*c.B)
    debug=tight(c,hess)
    println((first_fail=(Float64(c.p0.t),Float64(c.p1.t)),h,k_at_h=k,linked=linked(c,h),
        tight=debug===nothing ? nothing : debug.bound))
end

function node_link(sys,S,p,q,transform)
    t=S.CC(q.t)
    A=CHT.compute_preconditioner(S,q.x,t)
    B=CHT._acb_unit_box_vector(S.CC,S.RR,4)
    # Tighten both known roots by validated fixed-time Krawczyk images.
    function image(s,v)
        a=CHT.compute_preconditioner(s,v.x,s.CC(v.t))
        kval=CHT.krawczyk_operator(s,v.x,s.CC(v.t),v.radius,a,evaluate_H(s,v.x,s.CC(v.t)))
        @assert norm_inf(kval)<1
        v.x+s.CC(v.radius).*kval
    end
    pi=transform(image(sys,p))
    qi=image(S,q)
    for r in (8e-8,4e-8,2e-8,1e-8,5e-9,2e-9,1e-9)
        outer=q.x+B.*S.CC(r)
        all(contains.(outer,pi)) && all(contains.(outer,qi)) || continue
        first(krawczyk_test(S,q.x,t,r,A;rho=7//8)) && return true
    end
    false
end

function run4(m)
    sys,mapped,trace,transform=seed4(m)
    original=nothing
    for (tag,S,tr) in ((:original,sys,trace),(:tight,sys,trace),(:uv,mapped,[(t=p.t,x=transform(p.x)) for p in trace]))
        pts=CHT._prepare_trace_points(S,tr;time_map=CHT._posteriori_default_time_map(S.source))
        ns=CHT._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,
            diagnostics=nothing,compact=true)
        if tag!==:uv
            original=ns
        else
            # Link original certified HC vertices as well: box images need
            # not fit the equally sized uv node, so certify a larger common
            # uniqueness neighborhood around the transformed node.
            @assert all(node_link(sys,S,p,q,transform) for (p,q) in zip(original,ns))
        end
        boxes=NamedTuple[]; budget=Ref(4096); hess=hessian_evaluator(S)
        ok=all(weighted_job!(boxes,S,ns[i],ns[i+1],hess,0,8;budget,onfailure=radii_probe,
            witness=tag===:tight ? tight : vector_witness)
            for i in 1:length(ns)-1)
        if ok
            @assert first(boxes).a==0 && last(boxes).b==1 &&
                all(boxes[j].b==boxes[j+1].a for j in 1:length(boxes)-1)
        end
        println((m,tag,ok,hc=length(ns)-1,boxes=length(boxes),visits=4096-budget[],
            depth=maximum(b.depth for b in boxes;init=0),last_t=isempty(boxes) ? 0. : Float64(last(boxes).b)))
        flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && foreach(run4,(3,5,7))
