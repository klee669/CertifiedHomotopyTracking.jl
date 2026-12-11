  """Certify a path from its approximate start root using the prepared GL problem."""
function certify_root(problem, start_root)
    trace = trace_from_root(problem, start_root)
    return certify_from_trace(problem, start_root, trace)
end

function trace_from_root(problem, start_root)
    start = CH._refine_start_for_hc_trace(problem.system, start_root, 0; radius=1e-8, tau=.125)
    return CH.collect_hc_trace(problem.homotopy, ComplexF64.(start))
end

function certify_from_trace(problem, start_root, trace)
    attempts = NamedTuple[]
    counts = TrialCounts(zeros(Int, 6))
    endpoint = if trace.success
        nodes = certified_nodes(problem, trace)
        coarsen_nodes(problem, start_root, nodes, counts, attempts)
    end
    return path_result(endpoint, attempts, counts)
end

function path_result(endpoint, attempts, counts)
    tubes = filter(e -> e.ok, attempts)
    links = [tubes[i].b === tubes[i+1].a for i in 1:length(tubes)-1]
    ok = endpoint !== nothing && endpoint.t == 1 && !isempty(tubes) &&
         first(tubes).a.t == 0 && last(tubes).b === endpoint && all(links)
    return (; ok, endpoint, tubes, links, attempts, counts)
end
