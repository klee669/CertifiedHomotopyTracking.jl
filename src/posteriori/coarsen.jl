# Algorithm 3. Only the path being built owns the attempts and split count.
# Both accepted and rejected attempts are retained in chronological order.
mutable struct _TubeHistory{D}
    attempts::Vector{NamedTuple}
    splits::Int
    depth::Int
    blocks::Int
    discarded_trials::Int
    screen::D
end

_TubeHistory(screen=nothing) = _TubeHistory(NamedTuple[], 0, 0, 0, 0, screen)

# Leave enough HC intervals in each block for the greedy merge to be useful.
_tube_blocks(mesh, workers) = clamp((length(mesh.times)-1) ÷ 8, 1, workers)

function _attempt_tube!(history, plan, a, b, inside=(), check=identity)
    _tube_display!(history.screen, a, b)
    attempt = check(tube_candidate(plan, a, b, inside))
    push!(history.attempts, attempt)
    _tube_display!(history.screen, a, b, attempt.ok)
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

function coarsen_nodes(plan::_AbstractTubePlan, start, mesh, history; max_depth, include_interior, coarsen=true, blocks=1)
    times = mesh.times
    first(times) == 0 && last(times) == 1 || return :incomplete_trace
    a = _boundary_node!(plan, mesh, 1)
    isnothing(a) && return :node_refinement_failed
    all(abs.(a.x-start) .< plan.input.system.RR(a.radius)) || return :start_mismatch
    return _coarsen_span!(plan, mesh, history, a; max_depth, include_interior, coarsen, blocks)
end

# A chart can cover only a subinterval. Keep the original path times.
function _coarsen_span!(plan, mesh, history, a; max_depth, include_interior, coarsen=true, check=identity, blocks=1)
    stop = length(mesh.times)
    if blocks > 1
        ranges = _thread_chunks(1:stop-1, blocks)
        # The only shared indices are block boundaries. Freeze them before
        # spawning, even for lazy paths, so both tubes use the same root.
        if all(r -> !isnothing(_boundary_node!(plan, mesh, first(r))), ranges)
            parts = [_TubeHistory(history.screen) for _ in ranges]
            isnothing(history.screen) || (history.screen.state.blocks = blocks)
            status = Vector{Symbol}(undef, blocks)
            @sync for (k,r) in pairs(ranges)
                Threads.@spawn begin
                    left = first(r)
                    status[k] = _coarsen_block!(plan, mesh, parts[k], mesh.nodes[left],
                        left, last(r)+1; max_depth, include_interior, coarsen, check)
                end
            end
            if all(==(:success), status)
                for part in parts
                    append!(history.attempts, part.attempts)
                    history.splits += part.splits
                    history.depth = max(history.depth, part.depth)
                end
                history.blocks += blocks
                return :success
            end
            # A forced boundary can defeat an otherwise valid long tube.
            # Retry the original span, without splicing partial chains.
            history.discarded_trials += sum(p -> length(p.attempts), parts)
            _retry_display!(history.screen, mesh.times, parts)
        end
    end
    history.blocks += 1
    isnothing(history.screen) || (history.screen.state.blocks = 1)
    return _coarsen_block!(plan, mesh, history, a, 1, stop; max_depth, include_interior, coarsen, check)
end

function _coarsen_block!(plan, mesh, history, a, i, stop; max_depth, include_interior, coarsen, check)
    times = mesh.times
    h = Rational{BigInt}(0.1)
    while i < stop
        j = coarsen ? min(stop, _nearest_future_node(times, i, h)) : i+1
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
