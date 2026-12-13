# A partial chain is useful for diagnostics, but has no certified endpoint.
function _tube_path_result(plan, trace, nodes, history, status, node_policy;
                           projective=false)
    attempts = history.attempts
    tubes = filter(e -> e.ok, attempts)
    links = [projective ? _projective_link(tubes[i], tubes[i+1]) :
             tubes[i].b === tubes[i+1].a for i in 1:length(tubes)-1]
    if status === :success
        connected = !isempty(tubes) && first(tubes).a === first(nodes) &&
                    last(tubes).b === last(nodes) && first(nodes).t == 0 &&
                    last(nodes).t == 1 && all(links)
        connected || (status = :disconnected)
    end
    ok = status === :success
    endpoint = ok ? last(nodes) : nothing
    endpoint_region = ok ? _endpoint_enclosure_x(plan.input.system, endpoint) : AcbFieldElem[]
    counts = (; accepted=length(tubes), rejected=length(attempts)-length(tubes),
              interior=sum(e -> length(e.inside), tubes; init=0),
              splits=history.splits, trials=length(attempts))
    failed_segments = ok ? NamedTuple[] : [(; status)]
    certified_hc_nodes = isnothing(nodes) ? 0 : count(!isnothing, nodes)
    data = (; ok, success=ok, status, method=:rouche, endpoint,
        node_policy, certified_hc_nodes,
        endpoint_region, tubes, links, attempts, counts, failed_segments,
        original_segments=max(0,length(trace.trace)-1), total_boxes=length(tubes),
        max_depth=history.depth, hc_trace=trace)
    return PosterioriPathResult(projective ? _projective_result(data) : data)
end

function _check_node_policy(policy)
    policy in (:eager, :lazy) || throw(ArgumentError("node_policy must be :eager or :lazy"))
end

function certify_from_trace(plan::TubePlan, start, trace; max_depth=8, node_policy::Symbol=:eager)
    _check_node_policy(node_policy)
    history = _TubeHistory()
    nodes = nothing
    if !trace.success
        status = :hc_failed
    elseif length(trace.trace) < 2
        status = :incomplete_trace
    else
        mesh = _tube_mesh(plan, trace)
        nodes = mesh.nodes
        eager = node_policy === :eager
        status = eager && !_certify_all_nodes!(plan, mesh) ? :node_refinement_failed :
                 coarsen_nodes(plan, start, mesh, history; max_depth, include_interior=eager)
    end
    return _tube_path_result(plan, trace, nodes, history, status, node_policy)
end

function _tube_hc_trace(plan, start)
    sys = plan.input.system
    point = _refine_tube_point(sys, start, sys.CC(0); compact=false)
    seed = isnothing(point) ? start : point.y
    return collect_hc_trace(posteriori_hc_homotopy(plan.input), ComplexF64.(seed);
        t_start=_posteriori_default_t_start(sys.source),
        t_target=_posteriori_default_t_target(sys.source))
end

"""
    certify_posteriori(input::PolynomialInput, start; trace=nothing, max_depth=8,
                       node_policy=:eager, certification_chart=:affine)
    certify_posteriori(plan::TubePlan, start; kwargs...)

Certify the path on [0,1] by coarsening certified nodes into polynomial
tubes. Use the output of `collect_hc_trace` in its original HC time
convention, or omit `trace` to generate it. The start approximation must
lie in the first node box. By default all HC nodes are certified and
included. With `node_policy=:lazy`, certify only candidate boundaries,
including those of rejected candidates. The connected path is certified,
not the membership of skipped HC points. `result.certified_hc_nodes`
counts distinct refined HC nodes, excluding inserted midpoints.
Only a failed adjacent pair triggers bisection; `max_depth=0`
disables bisection. This method does not retrack on failure.

Use `certification_chart=:projective` to certify in automatically selected
charts while still requiring a finite affine path. This returns a projective
result, which cannot be saved in the affine v1 format. For a fixed chart or
to permit paths through infinity, use [`certify_projective_posteriori`](@ref).

Check `result.success` before using the endpoint. `result.tubes` and
`result.links` describe the accepted chain, while `result.attempts` also
includes rejections. `result.counts` records accepted and rejected
candidates, interior nodes covered, midpoint splits and total trials.
The existing methods on ordinary homotopies keep their original policy.
"""
certify_posteriori(input::PolynomialInput, start; kwargs...) =
    certify_posteriori(TubePlan(input), start; kwargs...)

function certify_posteriori(plan::TubePlan{N}, start; trace=nothing, max_depth::Integer=8,
                            node_policy::Symbol=:eager, certification_chart::Symbol=:affine) where N
    if certification_chart === :projective
        return certify_projective_posteriori(plan, start; trace, max_depth, node_policy,
                                             require_affine=true)
    end
    certification_chart === :affine ||
        throw(ArgumentError("polynomial certification_chart must be :affine or :projective"))
    _check_node_policy(node_policy)
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    x = [_coefficient_value(plan.input.system.CC, z) for z in start]
    tr = isnothing(trace) ? _tube_hc_trace(plan, x) : trace
    return certify_from_trace(plan, x, tr; max_depth, node_policy)
end
