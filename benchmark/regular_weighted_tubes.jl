include("surface12_leaf.jl")

# No scalar-radius row is returned to the package: a vector-radius certificate
# must retain the actual four widths for its endpoint and contraction tests.
vector_witness(c,hess;kwargs...) = CHT._weighted_secant_witness(c,hess;kwargs...)

function weighted_job!(boxes,sys,a,b,hess,depth,limit; budget=nothing,witness=vector_witness,onfailure=nothing,
    switch_parameter=nothing)
    if !isnothing(budget)
        budget[] > 0 || return false
        budget[] -= 1
    end
    hit=Ref{Any}(nothing)
    CHT._secant_certificate(sys,a,b,7//8,1e-12,0.1,nothing;radius_policy=c->begin
        hit[]=witness(c,hess)
        if isnothing(hit[]) && depth==limit && !isnothing(onfailure) && isnothing(switch_parameter)
            onfailure(c,hess)
        end
        nothing
    end)
    if !isnothing(hit[])
        push!(boxes,(;a=a.t,b=b.t,depth,hit[].r,hit[].bound,parameter=:t))
        return true
    end
    if !isnothing(switch_parameter)
        row=switch_parameter(sys,a,b)
        if !isnothing(row)
            push!(boxes,(;a=a.t,b=b.t,depth,bound=row.krawczyk_norm,parameter=row.local_parameter.name,
                certificate=row))
            return true
        end
    end
    depth>=limit && return false
    mid=CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=:secant_first,
        node_refinement_radius=1e-8,tau=0.125)
    !isnothing(mid) && weighted_job!(boxes,sys,a,mid,hess,depth+1,limit;budget,witness,onfailure,switch_parameter) &&
        weighted_job!(boxes,sys,mid,b,hess,depth+1,limit;budget,witness,onfailure,switch_parameter)
end

function weighted_replay()
    sys,trace=surface_fixture()
    hess=hessian_evaluator(sys)
    pts=CHT._prepare_trace_points(sys,trace;time_map=t->1-t)
    nodes=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,
        tau=0.125,diagnostics=nothing,compact=true)
    boxes=NamedTuple[]
    limit=parse(Int,get(ENV,"CHT_REPLAY_DEPTH","4"))
    for i in 1:length(nodes)-1
        start=length(boxes)
        ok=weighted_job!(boxes,sys,nodes[i],nodes[i+1],hess,0,limit)
        println((i,ok,boxes=length(boxes)-start,end_t=isempty(boxes) ? 0 : last(boxes).b))
        flush(stdout)
        ok || return false
    end
    @assert first(boxes).a==0 && last(boxes).b==1
    @assert all(boxes[i].b==boxes[i+1].a for i in 1:length(boxes)-1)
    println((total=length(boxes),depth=maximum(b.depth for b in boxes),worst=maximum(b.bound for b in boxes)))
    true
end

abspath(PROGRAM_FILE)==(@__FILE__) && @assert weighted_replay()
