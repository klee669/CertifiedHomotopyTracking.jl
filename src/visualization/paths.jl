function _store_direct_box!(boxes, sys, t, ans, r, unit, chart)
    u = _tm_real_interval(sys.CC, sys.RR(ans.step))
    box = [arb_range(q,u) + unit*sys.CC(r) for q in ans.X]
    affine = _change_tube_chart(box, chart, 1)
    isnothing(affine) && throw(ArgumentError("cannot bound this chart in affine coordinates"))
    push!(boxes, PathBox(sys.CC(t)+u, affine, :track_path, (;stage=:tube, chart)))
end

function _post_box(edge)
    C = parent(first(edge.a.x))
    R = parent(real(edge.a.x[1]))
    onebox = R("0 +/- 1")
    u = C((1+onebox)/2)
    unit = C(onebox,onebox)
    box = [Nemo.evaluate(p,u)+unit*C(r) for (p,r) in zip(edge.p,edge.r)]
    chart = get(edge,:chart,1)
    affine = _change_tube_chart(box,chart,1)
    isnothing(affine) && throw(ArgumentError("cannot bound this chart in affine coordinates"))
    t = _tube_time(C,edge.a.t) + u*_tube_time(C,edge.b.t-edge.a.t)
    return PathBox(t, affine, :posteriori, (;stage=:tube,chart))
end

_as_path_boxes(result::PosterioriPathResult) = haskey(result,:visualization) ?
    result.visualization.boxes : PathBox[_post_box(e) for e in result.tubes]

function _post_output(plan, result, visualize, options, store)
    visualize === false && !(store in (true,:full)) && return result
    boxes = path_boxes(result)
    sys = plan.input.system
    map_time = _posteriori_default_time_map(sys.source)
    trace_points = [PathBox(sys.CC(map_time(p.t)),sys.CC.(p.x),:hc,(;)) for p in result.hc_trace.trace]
    viz = PathVisualization(boxes, (:t,1), :posteriori, (; trace_points))
    isempty(boxes) || _maybe_export_path_visualization(viz, visualize, nothing; visualize_options=options)
    return PosterioriPathResult(merge(result.data, (; visualization=viz, path_boxes=boxes)))
end
