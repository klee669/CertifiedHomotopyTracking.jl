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
    data = (; ok, success=ok, status, method=:rouche, certification_chart=:affine, endpoint,
        node_policy, certified_hc_nodes, precision=precision(plan.input.system.CC),
        endpoint_region, tubes, links, attempts, counts, failed_segments,
        blocks=history.blocks, discarded_trials=history.discarded_trials,
        original_segments=max(0,length(trace.trace)-1), total_boxes=length(tubes),
        max_depth=history.depth, hc_trace=trace, hc_source_kind=plan.input.system.source.kind)
    return PosterioriPathResult(projective ? _projective_result(data) : data)
end

function _check_node_policy(policy)
    policy in (:eager, :lazy) || throw(ArgumentError("node_policy must be :eager or :lazy"))
end

function certify_from_trace(plan::_AbstractTubePlan, start, trace; max_depth=8, node_policy::Symbol=:lazy,
                            retry_projective=false, coarsen=true, workers=1, screen=nothing)
    _check_node_policy(node_policy)
    history = _TubeHistory(screen)
    nodes = nothing
    if !trace.success
        status = :hc_failed
    elseif length(trace.trace) < 2
        status = :incomplete_trace
    else
        mesh = _tube_mesh(plan, trace)
        _trace_display!(screen,mesh.times)
        nodes = mesh.nodes
        eager = node_policy === :eager
        blocks = _tube_blocks(mesh, workers)
        status = eager && !_certify_all_nodes!(plan, mesh, blocks) ? :node_refinement_failed :
                 coarsen_nodes(plan, start, mesh, history; max_depth, include_interior=eager, coarsen, blocks)
    end
    affine = _tube_path_result(plan, trace, nodes, history, status, node_policy)
    if retry_projective && status in (:max_depth, :midpoint_failed, :node_refinement_failed)
        return _retry_projective(plan, start, trace, mesh, affine, max_depth, node_policy, coarsen, workers, screen)
    end
    return affine
end

function _tube_hc_trace(plan, start; max_step_size=Inf, screen=nothing)
    sys = plan.input.system
    point = _refine_tube_point(sys, start, sys.CC(0); compact=false)
    seed = isnothing(point) ? start : point.y
    return collect_hc_trace(posteriori_hc_homotopy(plan.input), ComplexF64.(seed);
        t_start=_posteriori_default_t_start(sys.source),
        t_target=_posteriori_default_t_target(sys.source), max_step_size, _display=screen)
end

"""
    certify_posteriori(input::PolynomialInput, start; trace=nothing, max_depth=8,
                       node_policy=:lazy, certification_chart=:auto,
                       threading=false, ntasks=Threads.nthreads(), show_display=isinteractive())
    certify_posteriori(plan::TubePlan, start; kwargs...)

Certify the path on [0,1] by coarsening certified nodes into polynomial
tubes. Use the output of `collect_hc_trace` in its original HC time
convention, or omit `trace` to generate it. The start approximation must
lie in the first node box. By default (`node_policy=:lazy`), certify only candidate boundaries,
including those of rejected candidates. The connected path is certified,
not the membership of skipped HC points. Use `node_policy=:eager` to
also certify and include all refined HC nodes. `result.certified_hc_nodes`
counts distinct refined HC nodes, excluding inserted midpoints.
Only a failed adjacent pair triggers bisection; `max_depth=0`
disables bisection. This method does not retrack on failure.

The default `certification_chart=:auto` tries affine tubes first. If node
refinement or subdivision fails and a different chart is available, retry
once on the same trace, still requiring a finite affine path. The returned
`certification_chart` identifies the final attempt. After a retry, its
`counts` exclude the first attempt; see `affine_cert.counts` for that work.
Use `:affine` for exportable certificates or `:projective` to start directly
in automatically selected charts. For a fixed chart or to permit paths
through infinity, use [`certify_projective_posteriori`](@ref).

Check `result.success` before using the endpoint. `result.tubes` and
`result.links` describe the accepted chain, while `result.attempts` also
includes rejections. `result.counts` records accepted and rejected
candidates, interior nodes covered, midpoint splits and total trials.
Set coarsen=false to use each HC interval separately.

With threading=true, certify long spans in up to ntasks independent blocks
of HC intervals sharing their boundary nodes. Merges stop at block boundaries,
so the final partition can change. Failed blocks trigger a serial span retry.
result.blocks counts blocks in the returned attempt; result.discarded_trials
counts additional candidate checks from discarded parallel work.
"""
certify_posteriori(input::PolynomialInput, start; kwargs...) =
    certify_posteriori(TubePlan(input), start; kwargs...)

function certify_posteriori(plan::TubePlan{N}, start; trace=nothing, max_depth::Integer=8,
                            node_policy::Symbol=:lazy, chart::Symbol=:auto, certification_chart::Symbol=chart,
                            coarsen::Bool=true, threading::Bool=false, ntasks::Integer=Threads.nthreads(),
                            show_progress::Bool=isinteractive(), show_display::Bool=show_progress,
                            visualize=false, visualize_options=(;), store_boxes=false) where N
    if certification_chart === :projective
        result = certify_projective_posteriori(plan, start; trace, max_depth, node_policy,
                                                coarsen, threading, ntasks, show_display, require_affine=true)
        return _post_output(plan, result, visualize, visualize_options, store_boxes)
    end
    certification_chart in (:auto, :affine) ||
        throw(ArgumentError("polynomial certification_chart must be :auto, :affine or :projective"))
    _check_node_policy(node_policy)
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    workers = _thread_count(threading, ntasks)
    x = [_coefficient_value(plan.input.system.CC, z) for z in start]
    result = _with_display(show_display, _TraceDisplay) do screen
        tr = isnothing(trace) ? _tube_hc_trace(plan, x; screen) : trace
        certify_from_trace(plan, x, tr; max_depth, node_policy, coarsen, workers, screen,
                           retry_projective=certification_chart === :auto)
    end
    return _post_output(plan, result, visualize, visualize_options, store_boxes)
end
