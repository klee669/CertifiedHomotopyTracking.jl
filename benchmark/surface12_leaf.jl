include("adaptive_surface_radii.jl")
using Statistics: median

function first_fast_leaf(sys,trace,hess,i)
    pts = CHT._prepare_trace_points(sys,trace;time_map=t->1-t)
    a,b = CHT._prepare_certified_trace_nodes(sys,pts[i:i+1];
        node_refinement_radius=1e-8,tau=0.125,diagnostics=nothing,compact=true)
    p = RadiusPolicy(:fast,hess,0,0,0)
    parent = job(sys,a,b,i,p)
    bad = first(sort(parent.failures;by=l->l.t_start))
    for _ in 1:bad.depth
        m = CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=p,
            node_refinement_radius=1e-8,tau=0.125)
        if bad.t_end <= m.t
            b=m
        else
            @assert bad.t_start >= m.t
            a=m
        end
    end
    @assert (a.t,b.t) == (bad.t_start,bad.t_end)
    @assert !job(sys,a,b,i,p;depth=0).ok
    println((i,depth=bad.depth,t=(a.t,b.t),boxes=length(parent.boxes),
        unresolved=length(parent.failures)))
    a,b
end

function inspect_rows(c,hess)
    RR,CC = c.sys.RR,c.sys.CC
    hi = min(c.cap,max(c.base,8c.Y/Float64(c.rho)))
    pars = [(1-c.T)*a+c.T*b for (a,b) in zip(c.sys.p_start,c.sys.p_end)]
    n = length(c.x)
    H = reshape(CC.(hess(c.P+c.B .* CC(hi),pars,c.sys.p_const...)),n,n,n)
    HH = reshape(c.A*reshape(H,n,n*n),n,n,n)
    D = defect(c,0)
    mag(x) = abs(real(x))+abs(imag(x))
    y = CHT._box_norm.(c.R)
    z = [Float64(sum(mag.(D[i,:])),RoundUp) for i in 1:n]
    l = [Float64(2sum(mag.(HH[i,:,:])),RoundUp) for i in 1:n]
    r = clamp(sqrt(maximum(y)/maximum(l)),c.base,hi)
    up(x) = Float64(x,RoundUp)
    terms = [(up(RR(y[i])/RR(r)),z[i],up(RR(l[i])*RR(r))) for i in 1:n]
    sums = [up(RR(y[i])/RR(r)+RR(z[i])+RR(l[i])*RR(r)) for i in 1:n]
    old = up(RR(maximum(y))/RR(r)+RR(maximum(z))+RR(maximum(l))*RR(r))
    println((r,hi,terms,sums,old,linked=linked(c,r)))
    (;r,hi,y,z,l,old,sums)
end

# Restrict the original secant exactly to each dyadic parameter interval.
# This partitions only the bound on J(p(t)); there is still one path tube.
function partition_z(c,m)
    CC,RR=c.sys.CC,c.sys.RR
    at(a,b,s) = a+(b-a)*s
    tm(a,b,s,d) = CHT.TaylorModel3(at(a,b,s),(b-a)*d,CC(0),CC(0),CC(0),RR(1))
    z = zeros(length(c.x))
    d = CC(1)/m
    for j in 0:m-1
        s = CC(j)/m
        x = [tm(a,b,s,d) for (a,b) in zip(c.p0.x,c.p1.x)]
        t = tm(CC(c.p0.t),CC(c.p1.t),s,d)
        D = CHT._secant_shared_defect(c.sys,x,t,c.B .* CC(0),c.A,c.I_n)
        for i in eachindex(z)
            z[i] = max(z[i],Float64(sum(abs(real(e))+abs(imag(e)) for e in D[i,:]),RoundUp))
        end
    end
    z
end

function try_bottleneck(c,v)
    RR = c.sys.RR
    @assert v.old >= c.rho && maximum(v.sums) >= c.rho && linked(c,v.r)
    for m in (2,4,8,16)
        z = partition_z(c,m)
        k = Float64(RR(maximum(v.y))/RR(v.r)+RR(maximum(z))+RR(maximum(v.l))*RR(v.r),RoundUp)
        println((pieces_for_Z=m,z,k,pass=k<c.rho))
        k < c.rho && return (v.r,k)
    end
    nothing
end

function run_leaf()
    sys,trace = surface_fixture()
    hess = hessian_evaluator(sys)
    leaf = first_fast_leaf(sys,trace,hess,12)
    hit = CHT._secant_certificate(sys,leaf...,7//8,1e-12,0.1,nothing;
        radius_policy = c -> begin
            v = inspect_rows(c,hess)
            accepted = try_bottleneck(c,v)
            @assert !isnothing(accepted)
            # Incremental rescue cost given the already computed scalar bound.
            # Child jobs skip the known failed parent; include midpoint refinement.
            times_z,times_split = Float64[],Float64[]
            z_only() = partition_z(c,2)
            p = RadiusPolicy(:fast,hess,0,0,0)
            function split_once()
                a,b = leaf
                m = CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=p,
                    node_refinement_radius=1e-8,tau=0.125)
                @assert !isnothing(m)
                left,right = job(sys,a,m,12,p;depth=0),job(sys,m,b,12,p;depth=0)
                @assert left.ok && right.ok && only(left.boxes).t_end == only(right.boxes).t_start
                left.diagnostics.krawczyk_validation_calls+right.diagnostics.krawczyk_validation_calls
            end
            calls = split_once()
            z_only()
            for i in 1:11
                if isodd(i)
                    push!(times_z,@elapsed z_only())
                    push!(times_split,@elapsed split_once())
                else
                    push!(times_split,@elapsed split_once())
                    push!(times_z,@elapsed z_only())
                end
            end
            println((z_only_median_ms=1000median(times_z),split_median_ms=1000median(times_split),
                child_checks=calls,child_boxes=2))
            accepted
        end)
    @assert hit !== nothing && hit.krawczyk_norm < 7//8
    hit
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    hit=run_leaf()
    println("Z-only at unchanged radius: ",isnothing(hit) ? "unresolved" : hit.krawczyk_norm)
end
