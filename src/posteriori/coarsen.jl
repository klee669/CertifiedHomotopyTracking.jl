# Algorithm 3. Only the path being built owns the attempts and split count.
# Both accepted and rejected attempts are retained in chronological order.
mutable struct _TubeHistory
    attempts::Vector{NamedTuple}
    splits::Int
    depth::Int
end

_TubeHistory() = _TubeHistory(NamedTuple[], 0, 0)

function _attempt_tube!(history, plan, a, b, inside=(), check=identity)
    attempt = check(tube_candidate(plan, a, b, inside))
    push!(history.attempts, attempt)
    return attempt
end

# Only enter after the adjacent pair failed. Use the failed centerline as
# a seed, and share the one certified midpoint between the two children.
function _bridge!(history, plan, parent, depth, max_depth, check=identity)
    depth >= max_depth && return :max_depth
    a, b = parent.a, parent.b
    half = plan.input.system.CC(1//2)
    x = [Nemo.evaluate(q, half) for q in parent.p]
    mid = _tube_node(plan, (a.t+b.t)/2, x)
    isnothing(mid) && return :midpoint_failed
    history.splits += 1
    history.depth = max(history.depth, depth+1)
    for (left, right) in ((a,mid), (mid,b))
        child = _attempt_tube!(history, plan, left, right, (), check)
        child.ok && continue
        status = _bridge!(history, plan, child, depth+1, max_depth, check)
        status === :success || return status
    end
    return :success
end

function _nearest_future_node(times, i, h)
    target = min(last(times), times[i]+h)
    k = searchsortedfirst(times, target)
    # A tie goes left, but the current node is not a candidate.
    return k > i+1 && target-times[k-1] <= times[k]-target ? k-1 : k
end

function coarsen_nodes(plan::_AbstractTubePlan, start, mesh, history; max_depth, include_interior, coarsen=true)
    times = mesh.times
    first(times) == 0 && last(times) == 1 || return :incomplete_trace
    a = _boundary_node!(plan, mesh, 1)
    isnothing(a) && return :node_refinement_failed
    all(abs.(a.x-start) .< plan.input.system.RR(a.radius)) || return :start_mismatch
    return _coarsen_span!(plan, mesh, history, a; max_depth, include_interior, coarsen)
end

# A chart can cover only a subinterval. Keep the original path times.
function _coarsen_span!(plan, mesh, history, a; max_depth, include_interior, coarsen=true, check=identity)
    times = mesh.times
    i, h = 1, Rational{BigInt}(0.1)
    while i < length(times)
        j = coarsen ? _nearest_future_node(times, i, h) : i+1
        step = times[j]-times[i]
        b = _boundary_node!(plan, mesh, j)
        isnothing(b) && return :node_refinement_failed
        inside = include_interior ? view(mesh.nodes,i+1:j-1) : ()
        attempt = _attempt_tube!(history, plan, a, b, inside, check)
        if attempt.ok
            h = 2step
        elseif j > i+1
            # Shorten at an existing HC node before creating any new node.
            h = min(step/2, times[j-1]-times[i])
            continue
        else
            status = _bridge!(history, plan, attempt, 0, max_depth, check)
            status === :success || return status
            h = step
        end
        i, a = j, b
    end
    return :success
end
