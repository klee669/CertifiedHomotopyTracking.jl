export certify_projective_posteriori

# Chart j fixes X[j] = 1 in (X0, X1, ..., Xn), omitting that slot locally.
# Homogenize in space only. Different equations need not have the same degree.
function _chart_terms(input::PolynomialInput{N}, j) where N
    degrees = zeros(Int, N)
    for (i, _, beta, _) in input.terms
        degrees[i] = max(degrees[i], sum(beta))
    end
    terms = _TubeTerm{N}[]
    for (i, k, beta, c) in input.terms
        full = (degrees[i]-sum(beta), beta...)
        local_powers = ntuple(l -> full[l < j ? l : l+1], Val(N))
        push!(terms, (i, k, local_powers, c))
    end
    return terms
end

# Index only repeated powers. The chart owns the indices; values belong
# to one call, since both the time and the Taylor domain can change.
function _chart_time_slots(table)
    any(term -> term[2] > 1, table) || return nothing
    counts = Dict{Int,Int}()
    for (_, k, _, _) in table
        k > 1 && (counts[k] = get(counts,k,0) + 1)
    end
    powers = sort!([k for (k,n) in counts if n > 1])
    isempty(powers) && return nothing
    index = Dict(k => j for (j,k) in pairs(powers))
    return (; powers, slots=[get(index,k,0) for (_,k,_,_) in table])
end

# Bind the specialized Acb coefficients directly. The node evaluators and
# the polynomial shift see exactly the same terms, even on an edge.
function _chart_system(C, terms::Vector{_TubeTerm{N}}) where N
    jac, dt = _TubeTerm{N}[], _TubeTerm{N}[]
    for (i, k, beta, c) in terms
        k > 0 && push!(dt, (i, k-1, beta, k == 1 ? c : c*k))
        for j in 1:N
            beta[j] == 0 && continue
            e = Base.setindex(beta, beta[j]-1, j)
            push!(jac, (i+(j-1)*N, k, e, c*beta[j]))
        end
    end
    function values(table, cache, x, t, dims...)
        # The direct tracker evaluates chart polynomials on time jets.
        jet = t isa Tail4
        y = jet ? [zero(t) for _ in CartesianIndices(dims)] : [C() for _ in CartesianIndices(dims)]
        powers = isnothing(cache) ? nothing : [t^k for k in cache.powers]
        for (a, (i, k, beta, c)) in pairs(table)
            coeff = jet ? _tail_scalar(t,c) : C(c)
            z = if k <= 1
                k == 0 ? coeff : coeff*t
            else
                slot = isnothing(cache) ? 0 : cache.slots[a]
                coeff * (slot == 0 ? t^k : powers[slot])
            end
            for j in 1:N
                beta[j] == 0 && continue
                z *= beta[j] == 1 ? x[j] : x[j]^beta[j]
            end
            y[i] += z
        end
        return y
    end
    hslots, jslots, dslots = map(_chart_time_slots, (terms, jac, dt))
    cp = CompiledHomotopy((x,t) -> values(terms,hslots,x,t,N),
                          (x,t) -> values(jac,jslots,x,t,N,N),
                          (x,t) -> values(dt,dslots,x,t,N), false, N)
    return SpecializedHomotopy(cp, C)
end

function _chart_plan(input::PolynomialInput{N}, j) where N
    terms = _chart_terms(input, j)
    system = _chart_system(input.system.CC, terms)
    local_input = (; system, terms, degree=input.degree, time_degree=input.time_degree)
    return _tube_plan(local_input, system, Val(N))
end

function _change_tube_chart(x, from, to)
    from == to && return x
    scale = _projective_coordinate_from_chart(x, from, to)
    isfinite(scale) && !Nemo.contains(scale, 0) || return nothing
    y = [_projective_coordinate_from_chart(x, from, i) / scale
         for i in 1:length(x)+1 if i != to]
    return all(isfinite, y) ? y : nothing
end

# A Moore test with threshold rho encloses the root in the inner rho*r
# square. Map that enclosure into the other node's uniqueness box. Mere
# overlap, or a close pair of numerical approximations, is not a link.
function _transfers_root(a, from, b, to)
    C = parent(first(a.x))
    R = parent(real(first(a.x)))
    u = R("0 +/- 1") * R(a.radius) * R(DEFAULT_POSTERIORI_REFINEMENT_TAU)
    y = _change_tube_chart(a.x .+ C(u,u), from, to)
    isnothing(y) && return false
    return all(z -> abs(real(z)) < R(b.radius) && abs(imag(z)) < R(b.radius), y-b.x)
end

function _projective_link(left, right)
    a, b = left.b, right.a
    i, j = left.chart, right.chart
    i == j && return a === b
    return a.t == b.t && (_transfers_root(a,i,b,j) || _transfers_root(b,j,a,i))
end

# Chart choice is a proposal. Prefer a coordinate large at BOTH ends,
# retaining the current chart unless another improves its score by 1.5x.
function _interval_charts(points, chart)
    chart !== :auto && return fill(Int(chart), length(points)-1)
    function scores(p)
        v = [1.0; mag_complex.(p.x)]
        return v ./ maximum(v)
    end
    active = 1
    left = scores(first(points))
    indices = Int[]
    for p in @view points[2:end]
        right = scores(p)
        score = min.(left, right)
        best = argmax(score)
        score[best] > 1.5*score[active] && (active = best)
        push!(indices, active)
        left = right
    end
    return indices
end

# In a non-affine chart the first free coordinate is X0. Cover [0,1]
# by closed evaluation cells; these do not create additional path tubes.
function _tube_avoids_infinity(edge)
    edge.chart == 1 && return true
    C = parent(first(edge.a.x))
    R = parent(real(first(edge.a.x)))
    unit = R("0 +/- 1")
    r = R(edge.r[1])
    function excludes_zero(mid, halfwidth, depth)
        v = C(mid + halfwidth*unit)
        abs(Nemo.evaluate(edge.p[1], v)) > r && return true
        depth == 0 && return false
        h = halfwidth/2
        return excludes_zero(mid-h, h, depth-1) && excludes_zero(mid+h, h, depth-1)
    end
    return excludes_zero(R(0.5), R(0.5), 8)
end

function _check_chart_attempt(attempt, j, require_affine)
    edge = merge(attempt, (; chart=j))
    finite = edge.ok && _tube_avoids_infinity(edge)
    return merge(edge, (; affine_certified=finite, ok=edge.ok && (!require_affine || finite)))
end

function _projective_result(data)
    charts = [e.chart for e in data.tubes]
    switches = count(i -> charts[i] != charts[i+1], 1:length(charts)-1)
    box = data.endpoint_region
    affine = data.success ? _change_tube_chart(box, last(charts), 1) : nothing
    affine_certified = !isnothing(affine) && all(e -> e.affine_certified, data.tubes)
    return merge(data, (; method=:rouche_projective, certification_chart=:projective,
        charts, switches, affine_certified, endpoint_chart=data.success ? last(charts) : nothing,
        chart_endpoint_region=box, endpoint_region=something(affine, AcbFieldElem[])))
end

function _projective_chain!(base, start, mesh, history, chart, eager, max_depth, require_affine;
                            charts=nothing, coarsen=true, workers=1)
    first(mesh.times) == 0 && last(mesh.times) == 1 || return :incomplete_trace
    all(p -> all(isfinite, p.x), mesh.points) || return :nonfinite_trace
    isnothing(charts) && (charts = _interval_charts(mesh.points, chart))
    plans = Dict{Int,TubePlan}(1 => base)
    i = 1
    while i <= length(charts)
        j = charts[i]
        stop = i+1
        while stop <= length(charts) && charts[stop] == j
            stop += 1
        end
        plan = get!(plans, j) do
            _chart_plan(base.input, j)
        end
        # Share the HC time at a switch but certify a node in each chart.
        points = map(@view mesh.points[i:stop]) do point
            x = _change_tube_chart(point.x, 1, j)
            isnothing(x) ? nothing : (; x=j == 1 ? x : get_mid_vec(x))
        end
        any(isnothing, points) && return :chart_denominator
        nodes = view(mesh.nodes, i:stop)
        nodes[1] = nothing
        span = (; points, nodes, times=view(mesh.times, i:stop))
        a = _boundary_node!(plan, span, 1)
        isnothing(a) && return :node_refinement_failed
        if i == 1
            seed = _change_tube_chart(start, 1, j)
            isnothing(seed) && return :chart_denominator
            all(abs.(a.x-seed) .< plan.node_system.RR(a.radius)) || return :start_mismatch
        else
            _projective_link(last(history.attempts), (; a, chart=j)) || return :chart_link_failed
        end
        blocks = _tube_blocks(span, workers)
        eager && !_certify_all_nodes!(plan, span, blocks) && return :node_refinement_failed
        check = candidate -> _check_chart_attempt(candidate, j, require_affine)
        status = _coarsen_span!(plan, span, history, a; max_depth, include_interior=eager, coarsen, check, blocks)
        status === :success || return status
        i = stop
    end
    if require_affine
        box = _endpoint_enclosure_x(base.input.system, last(mesh.nodes))
        isnothing(_change_tube_chart(box, last(charts), 1)) && return :chart_denominator
    end
    return :success
end

function _retry_projective(plan, start, trace, mesh, affine, max_depth, node_policy, coarsen, workers, screen)
    first(mesh.times) == 0 && last(mesh.times) == 1 || return affine
    all(p -> all(isfinite, p.x), mesh.points) || return affine
    charts = _interval_charts(mesh.points, :auto)
    all(==(1), charts) && return affine

    # The affine attempts retain views into their own node cache. Never mix
    # them with nodes in new charts or append a second chain to a failed one.
    nodes = fill!(similar(mesh.nodes), nothing)
    retry = merge(mesh, (; nodes))
    _trace_display!(screen,mesh.times)
    history = _TubeHistory(screen)
    status = _projective_chain!(plan, start, retry, history, :auto,
                                node_policy === :eager, max_depth, true; charts, coarsen, workers)
    result = _tube_path_result(plan, trace, nodes, history, status, node_policy; projective=true)
    return PosterioriPathResult(merge(result.data, (; affine_cert=affine)))
end

"""
    certify_projective_posteriori(input::PolynomialInput, start;
        trace=nothing, projective_chart=:auto, require_affine=false,
        max_depth=8, node_policy=:eager, threading=false, ntasks=Threads.nthreads(),
        show_display=isinteractive())
    certify_projective_posteriori(plan::TubePlan, start; kwargs...)

Certify a projective path with polynomial tubes. Supply the original affine
input and finite affine HC samples, or omit the trace to run affine HC.
The projective stage is certification only. Chart 1 fixes X0=1; chart j+1
fixes Xj=1. Use a fixed index or let :auto change charts at HC nodes.
Each accepted tube uses local coordinates with the fixed slot omitted.
For several starts of one system, reuse a `TubePlan(input)` across calls.
The chart schedule, chart-specific plans and certified nodes are path-local.

Success proves a connected projective path. Check result.affine_certified
before claiming an affine path throughout. With require_affine=true, reject
and shorten any candidate that does not also exclude X0=0 throughout.
certified_region(result) returns
an affine endpoint enclosure when available, otherwise an empty vector.
The local endpoint is in result.chart_endpoint_region in result.endpoint_chart.
The affine v1 certificate format does not support projective paths.
"""
function certify_projective_posteriori(input::PolynomialInput{N}, start; trace=nothing,
        projective_chart=:auto, require_affine::Bool=false,
        max_depth::Integer=8, node_policy::Symbol=:eager, coarsen::Bool=true,
        threading::Bool=false, ntasks::Integer=Threads.nthreads(),
        show_progress::Bool=isinteractive(), show_display::Bool=show_progress) where N
    return certify_projective_posteriori(TubePlan(input), start; trace, projective_chart,
                                          require_affine, max_depth, node_policy, coarsen, threading, ntasks, show_display)
end

function certify_projective_posteriori(base::TubePlan{N,<:PolynomialInput}, start; trace=nothing,
        projective_chart=:auto, require_affine::Bool=false,
        max_depth::Integer=8, node_policy::Symbol=:eager, coarsen::Bool=true,
        threading::Bool=false, ntasks::Integer=Threads.nthreads(),
        show_progress::Bool=isinteractive(), show_display::Bool=show_progress) where N
    input = base.input
    workers = _thread_count(threading, ntasks)
    _check_node_policy(node_policy)
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    projective_chart === :auto ||
        (projective_chart isa Integer && !(projective_chart isa Bool) && 1 <= projective_chart <= N+1) ||
        throw(ArgumentError("projective_chart must be :auto or a chart index in 1:$(N+1)"))
    x = [_coefficient_value(input.system.CC, z) for z in start]
    return _with_display(show_display, _TraceDisplay) do screen
        tr = isnothing(trace) ? _tube_hc_trace(base, x; screen) : trace
        _projective_from_trace(base, x, tr, projective_chart, node_policy, max_depth,
                               require_affine, coarsen, workers, screen)
    end
end

function _projective_from_trace(base, x, tr, projective_chart, node_policy, max_depth,
                                require_affine, coarsen, workers, screen)
    history = _TubeHistory(screen)
    nodes = nothing
    if !tr.success
        status = :hc_failed
    elseif length(tr.trace) < 2
        status = :incomplete_trace
    else
        mesh = _tube_mesh(base, tr)
        _trace_display!(screen,mesh.times)
        nodes = mesh.nodes
        status = _projective_chain!(base, x, mesh, history, projective_chart,
                                      node_policy === :eager, max_depth, require_affine; coarsen, workers)
    end
    return _tube_path_result(base, tr, nodes, history, status, node_policy; projective=true)
end
