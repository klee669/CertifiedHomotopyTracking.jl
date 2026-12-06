include("compare_surface_jacobian.jl")
using Symbolics: jacobian, build_function

# Build once per affine edge system. Contract with A before taking block norms.
function hessian_evaluator(sys)
    s = sys.source
    @assert s.kind === :edge && !sys.projective_coordinates
    dJ = jacobian(vec(jacobian(s.equations,s.variables)),s.variables)
    build_function(dJ,s.variables,s.parameters,s.const_vars...;expression=Val{false})[1]
end

mutable struct RadiusPolicy{F} <: CHT._SecantRadiusPolicy
    mode::Symbol
    hess::F
    fast::Int
    direct::Int
    rescued::Int
end

function counted!(c)
    isnothing(c.diagnostics) || (c.diagnostics.krawczyk_validation_calls += 1)
end

function linked(c,r)
    rb = c.B .* c.sys.CC(r)
    all(p->all(contains.(p.x+rb,CHT._endpoint_enclosure_x(c.sys,p))), (c.p0,c.p1))
end

function defect(c,r)
    CHT._secant_shared_defect(c.sys,c.x,c.t,c.B .* c.sys.CC(r),c.A,c.I_n)
end

function fast_radius(p,c;retry_z=nothing)
    RR,CC = c.sys.RR,c.sys.CC
    # The Hessian bound is local: a global cap can make it needlessly coarse.
    hi = min(c.cap,max(c.base,8c.Y/Float64(c.rho)))
    hi >= c.base > 0 || return nothing
    p.fast += 1
    counted!(c)
    Z = defect_bound(defect(c,0))
    if !(Z < c.rho)
        isnothing(retry_z) && return nothing
        Z = retry_z(c)
        Z < c.rho || return nothing
        retry_z = nothing
    end
    pars = [(1-c.T)*a+c.T*b for (a,b) in zip(c.sys.p_start,c.sys.p_end)]
    n = length(c.x)
    H = reshape(CC.(p.hess(c.P+c.B .* CC(hi),pars,c.sys.p_const...)),n,n,n)
    HH = reshape(c.A*reshape(H,n,n*n),n,n,n)
    # A complex increment in the rectangular unit ball has l1 norm <= 2.
    L = maximum(Float64(2sum(abs(real(HH[i,j,k]))+abs(imag(HH[i,j,k]))
        for j in 1:n,k in 1:n),RoundUp) for i in 1:n)
    r = clamp(iszero(L) ? hi : sqrt(c.Y/L),c.base,hi)
    bound = Float64(RR(c.Y)/RR(r)+RR(Z)+RR(L)*RR(r),RoundUp)
    if bound >= c.rho && !isnothing(retry_z)
        Z = min(Z,retry_z(c))
        bound = Float64(RR(c.Y)/RR(r)+RR(Z)+RR(L)*RR(r),RoundUp)
    end
    return bound < c.rho && linked(c,r) ? (r,bound) : nothing
end

# Whole radius cells are tested with D(hi) and an outward hull of 1/r.
# A failed upper bound never eliminates a cell. After the preferred cell,
# breadth-first subdivision covers the full log interval, subject to budget.
function direct_radius(p,c;budget=12)
    lo,hi = c.base,c.cap
    0 < lo <= hi || return nothing
    pivot = clamp(2c.Y/Float64(c.rho),lo,hi)
    a,b = pivot,min(hi,2pivot)
    cells = [(a,b)]
    lo < a && push!(cells,(lo,a))
    b < hi && push!(cells,(b,hi))
    for idx in 1:budget
        idx <= length(cells) || break
        a,b = cells[idx]
        m = sqrt(a*b)
        # Split this cell and test its left half, including a cheap point
        # witness at m with the same already-computed Jacobian enclosure.
        RR,CC = c.sys.RR,c.sys.CC
        D = defect(c,m)*c.B
        rad = CHT.Nemo.setunion(RR(a),RR(m))
        p.direct += 1
        counted!(c)
        k = contains(rad,0) ? Inf : norm_inf(-c.R ./ CC(rad)+D)
        if !(k < c.rho)
            k = norm_inf(-c.R ./ CC(m)+D)
        end
        k < c.rho && linked(c,m) && return (m,k)
        a < m < b && append!(cells,((a,m),(m,b)))
    end
    nothing
end

function (p::RadiusPolicy)(c)
    for r in unique([c.base,max(c.base,2c.Y/Float64(c.rho)),max(c.base,4c.Y/Float64(c.rho))])
        0 < r <= c.cap || continue
        counted!(c)
        k = norm_inf(-c.R ./ c.sys.CC(r)+defect(c,r)*c.B)
        k < c.rho && linked(c,r) && return (r,k)
    end
    hit = p.mode in (:fast,:both) ? fast_radius(p,c) : nothing
    if isnothing(hit) && p.mode in (:direct,:both)
        hit = direct_radius(p,c)
    end
    isnothing(hit) || (p.rescued += 1)
    hit
end

function job(sys,a,b,i,p;depth=6)
    CHT._certify_endpoint_box_segment_job(sys,a,b;parent_index=i,max_depth=depth,
        rho=7//8,tau=0.125,node_refinement_radius=1e-8,tube_radius_floor=1e-12,
        radius_growth=(1.0,10.0),max_radius=0.1,local_parameter_variables=(),
        midpoint_policy=p,store_boxes=:summary,store_failures=:summary,
        diagnostics_mode=:basic,fail_fast=false)
end

function leaf_witness(sys,leaf,hess)
    CHT._secant_certificate(sys,leaf...,7//8,1e-12,0.1,nothing;
        radius_policy = c -> begin
            p = RadiusPolicy(:fast,hess,0,0,0)
            hit = fast_radius(p,c)
            @assert !isnothing(hit)
            r,k = hit
            raw = norm_inf(-c.R ./ sys.CC(r) + defect(c,r)*c.B)
            println("WITNESS r=",r," fast=",k," direct_at_same_r=",raw,
                " linked=",linked(c,r))
            hit
        end)
end

function replay(sys,nodes,hess,mode)
    rows = NamedTuple[]
    for i in 1:length(nodes)-1
        p = RadiusPolicy(mode,hess,0,0,0)
        policy = mode === :baseline ? :secant_shared_jacobian : p
        s = @timed job(sys,nodes[i],nodes[i+1],i,policy)
        j = s.value
        leaves = [j.boxes;j.failures]
        splits = length(leaves)-1
        @assert j.diagnostics.segment_attempts == 2splits+1
        @assert j.ok == isempty(j.failures)
        if j.ok
            ts = [nodes[i].t;getproperty.(j.boxes,:t_end)]
            @assert ts[1:end-1] == getproperty.(j.boxes,:t_start) && ts[end] == nodes[i+1].t
        end
        push!(rows,(;mode,i,ok=j.ok,boxes=length(j.boxes),miss=length(j.failures),splits,
            depth=maximum(l.depth for l in leaves),calls=j.diagnostics.krawczyk_validation_calls,
            fast=p.fast,direct=p.direct,rescued=p.rescued,seconds=s.time))
    end
    rows
end

function main()
    sys,trace = surface_fixture()
    hess = hessian_evaluator(sys)
    leaf,_ = isolate_failure(sys,trace;method=:secant_shared_jacobian)
    leaf_witness(sys,leaf,hess)
    for mode in (:baseline,:fast,:direct,:both)
        p = RadiusPolicy(mode,hess,0,0,0)
        j = job(sys,leaf...,10,mode === :baseline ? :secant_shared_jacobian : p;depth=0)
        @assert j.ok == (mode !== :baseline)
        if j.ok
            box = only(j.boxes)
            @assert box.depth == 0 && box.krawczyk_norm < 7//8
            @assert (box.t_start,box.t_end) == (leaf[1].t,leaf[2].t)
        end
        println("LEAF ",mode," ",j.ok," ",[(b.radius,b.krawczyk_norm) for b in j.boxes],
            " fast=",p.fast," direct=",p.direct)
    end
    flush(stdout)
    "--leaf" in ARGS && return
    pts = CHT._prepare_trace_points(sys,trace;time_map=t->1-t)
    nodes = CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=0.125,
        diagnostics=nothing,compact=true)
    modes = (:baseline,:fast,:direct,:both)
    # Exercise recursive specializations before measurements.
    for mode in modes
        p = RadiusPolicy(mode,hess,0,0,0)
        job(sys,nodes[1],nodes[2],1,mode === :baseline ? :secant_shared_jacobian : p;depth=1)
    end
    for rep in 1:parse(Int,get(ENV,"CHT_REPEATS","3")), mode in (isodd(rep) ? modes : reverse(modes))
        GC.gc()
        rows = replay(sys,nodes,hess,mode)
        for r in rows
            println("ROW,",rep,",",join(values(r),","))
        end
        println("TOTAL ",rep," ",mode," ok=",count(r->r.ok,rows),
            " boxes=",sum(r->r.boxes,rows)," calls=",sum(r->r.calls,rows),
            " seconds=",sum(r->r.seconds,rows))
        flush(stdout)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
