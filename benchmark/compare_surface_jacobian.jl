using CertifiedHomotopyTracking
const CHT = CertifiedHomotopyTracking

function surface_fixture()
    @variables x y z l u v w
    CC = AcbField(256)
    F = [2*(x-u)-6*l*(x^2+y^2)^2*x, 2*(y-v)-6*l*(x^2+y^2)^2*y,
         2*(z-w)+4*l*z^3, z^4-(x^2+y^2)^3]
    bp = [CC(.09868,.675389), CC(.423238,.713082), CC(.592351,.144969)]
    target = [CC(.8121823833984838,.5834036133734161),
              CC(-.29716328753655374,-.9548266756539993),
              CC(-.9997899970349938,-.02049297022803302)]
    sys = make_edge_system(compile_edge_homotopy(F,[x,y,z,l],[u,v,w]),bp,target)
    rows = [parse.(Float64,split(line,',')) for line in
        readlines(joinpath(@__DIR__,"fixtures","surface_seed1.csv"))[2:end]]
    trace = [(t=r[1],x=complex.(r[2:2:end],r[3:2:end])) for r in rows]
    return sys, trace
end

function isolate_failure(sys, trace; method=:secant)
    result = CHT.certify_hc_trace_adaptive_local_parameter(sys,trace;
        time_map=t->1-t, local_parameter_method=method, max_depth=6,
        diagnostics=:basic,store_boxes=:summary)
    @assert !result.success
    bad = first(result.failed_segments)
    @assert bad.status === :krawczyk_failed
    println((baseline_boxes=result.total_boxes,parent=bad.parent_index,depth=bad.depth,
        t_start=bad.t_start,t_end=bad.t_end))
    println("Best rejected endpoint-box candidate: ",bad)
    points = CHT._prepare_trace_points(sys,trace;time_map=t->1-t)
    i = bad.parent_index
    a,b = CHT._prepare_certified_trace_nodes(sys,points[i:i+1];
        node_refinement_radius=1e-8,tau=0.125,diagnostics=nothing,compact=true)
    parent = (a,b)
    for _ in 1:bad.depth
        m = CHT._local_parameter_midpoint_point(sys,a,b;
            midpoint_policy=:secant_first,node_refinement_radius=1e-8,tau=0.125)
        if bad.t_end <= m.t
            b = m
        else
            @assert bad.t_start >= m.t
            a = m
        end
    end
    @assert (a.t,b.t) == (bad.t_start,bad.t_end)
    return (a,b), parent
end

# Infinity operator norm after realification: each complex block contributes
# |Re|+|Im| to both row sums. Round the sum outward, not only its summands.
function defect_bound(D)
    return maximum(Float64(sum(abs(real(D[i,j])) + abs(imag(D[i,j]))
        for j in axes(D,2)), RoundUp) for i in axes(D,1))
end

function compare(sys,p0,p1; sweep=false)
    CC,RR = sys.CC,sys.RR
    n = length(p0.x)
    tm(a,b) = CHT.TaylorModel3(a,b-a,CC(0),CC(0),CC(0),RR(1))
    x = tm.(p0.x,p1.x)
    t = tm(CC(p0.t),CC(p1.t))
    center = get_mid_vec((p0.x+p1.x)/2)
    Jmid = evaluate_Jac(sys,center,(CC(p0.t)+CC(p1.t))/2)
    A = Matrix(inv(matrix(CC,CC.(Jmid))))
    F = evaluate_H(sys,x,t)
    R = [CHT.evaluate_taylor(reduce(+, F[j]*A[i,j] for j in 1:n)) for i in 1:n]
    B = CHT._acb_unit_box_vector(CC,RR,n)
    I_n = CHT._acb_identity_matrix(CC,n)
    P,T = CHT.evaluate_taylor.(x),CHT.evaluate_taylor(t)
    Y = norm_inf(R)
    rho = 7//8
    base = max(1e-12,p0.radius,p1.radius)
    proposed = unique([base,max(base,2Y/Float64(rho)),max(base,4Y/Float64(rho))])
    radii = copy(proposed)
    if sweep
        append!(radii, base .* (2.0 .^ (0:23)))
    end
    println((t_start=p0.t,t_end=p1.t,Y=Y,node_radii=(p0.radius,p1.radius)))
    best = nothing
    for r in unique(radii)
        0 < r <= 0.1 || continue
        rb = B .* CC(r)
        D_box = I_n - A*evaluate_Jac(sys,P+rb,T)
        D_shared = CHT._secant_shared_defect(sys,x,t,rb,A,I_n)
        scaled_R = -R ./ CC(r)
        k_box = norm_inf(scaled_R + D_box*B)
        k_shared = norm_inf(scaled_R + D_shared*B)
        q_box,q_shared = defect_bound(D_box),defect_bound(D_shared)
        residual = norm_inf(scaled_R)
        contraction = Float64(RR(residual)+RR(q_shared),RoundUp)
        endpoint_ok = all(contains.(p0.x+rb,CHT._endpoint_enclosure_x(sys,p0))) &&
                      all(contains.(p1.x+rb,CHT._endpoint_enclosure_x(sys,p1)))
        row = (r,residual,q_box,q_shared,k_box,k_shared,contraction,endpoint_ok,
                 flip=k_box>=rho && k_shared<rho,
                 proof=k_box>=rho && contraction<1 && endpoint_ok)
        (best === nothing || row.k_shared < best.k_shared) && (best = row)
        r in proposed && println(row)
    end
    sweep && println("Best tested radius including geometric sweep: ",best)
end

function probe_subdivision(sys, leaf)
    for extra_depth in 0:3
        r = CHT._certify_endpoint_box_segment_job(sys,leaf...;
            parent_index=1,max_depth=extra_depth,rho=7//8,tau=0.125,
            node_refinement_radius=1e-8,tube_radius_floor=1e-12,
            radius_growth=(1.0,10.0),max_radius=0.1,local_parameter_variables=(),
            midpoint_policy=:secant_shared_jacobian,store_boxes=:summary,
            store_failures=:summary,diagnostics_mode=:basic,fail_fast=true)
        println((extra_depth,success=r.ok,boxes=length(r.boxes),
            secant=count(b->b.method === :secant,r.boxes),
            calls=r.diagnostics.krawczyk_validation_calls,
            last_t=isempty(r.boxes) ? first(leaf).t : last(r.boxes).t_end))
        r.ok && break
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    sys,trace = surface_fixture()
    method = "--shared" in ARGS ? :secant_shared_jacobian : :secant
    leaf,parent = isolate_failure(sys,trace;method)
    compare(sys,leaf...;sweep=true)
    if method === :secant_shared_jacobian
        probe_subdivision(sys,leaf)
    else
        println("Original HC parent interval (before bisection):")
        compare(sys,parent...)
    end
end
