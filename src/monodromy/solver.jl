# Store isolated root enclosures at vertices, not HC approximations. Only an
# initial user seed may be polished without an incoming root enclosure.
function _node_contains(node, chart, box)
    local_box = _change_tube_chart(box,1,chart)
    return !isnothing(local_box) && norm_inf(local_box-node.x) < node.radius
end

function _vertex_root(sys, point, time; seed=false, terminal=nothing)
    C = sys.CC
    x = get_mid_vec(C.(point))
    t = C(time)
    for _ in 1:10
        A = _tube_inverse(evaluate_Jac(sys,x,t), C)
        isnothing(A) && return nothing
        correction = A*evaluate_H(sys,x,t)
        x = get_mid_vec(x-correction)
        norm_inf(correction) < 1e-20 && break
    end
    A = _tube_inverse(evaluate_Jac(sys,x,t), C)
    isnothing(A) && return nothing
    unit = C(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    for k in (-60,-45,-32,-27,-80,-96,-128)
        r = 2.0^k
        ok, bound = krawczyk_test(sys,x,t,r,A;rho=0.25)
        ok || continue
        box = x .+ unit*(C(r)*C(bound))
        # Either inclusion is sufficient: a newly isolated root inside
        # the last node's uniqueness box is necessarily its certified root.
        if seed || (!isnothing(terminal) &&
                    _node_contains(terminal.b,get(terminal,:chart,1),box)) ||
           norm_inf(C.(point)-x) < r ||
           first(same_root_krawczyk(sys,box,C.(point); t)) === :same
            return box
        end
    end
    return nothing
end

# The path must remain the same oriented edge. Only the HC proposal
# changes. Never splice correspondences produced on different detours.
function _edge_certificate(plan, center, options)
    result = certify_posteriori(plan, center; options...)
    haskey(options,:trace) && return result
    for step in (1/32, 1/128)
        result.status in (:node_refinement_failed, :midpoint_failed, :max_depth, :hc_failed) || break
        trace = _tube_hc_trace(plan,center; max_step_size=step)
        result = certify_posteriori(plan,center; trace, options...)
    end
    return result
end

function _transport(plan, start, options)
    sys = plan.input.system
    result = plan isa DirectTracker ?
        track_path(plan,get_mid_vec(start); options...) :
        _edge_certificate(plan,get_mid_vec(start),options)
    success(result) || return (; status=result.status, box=nothing)
    if result isa PosterioriPathResult
        first_edge = first(result.tubes)
        chart = get(first_edge,:chart,1)
        if !_node_contains(first_edge.a,chart,start)
            return (; status=:start_link_failed, box=nothing)
        end
    elseif first(same_root_krawczyk(sys, start, sys.CC.(result.start_region); t=0.0)) !== :same
        return (; status=:start_link_failed, box=nothing)
    end
    region = certified_region(result)
    isempty(region) && return (; status=:non_affine, box=nothing)
    terminal = result isa PosterioriPathResult ? last(result.tubes) : nothing
    box = _vertex_root(sys, region, 1; terminal)
    return (; status=isnothing(box) ? :endpoint_link_failed : :success, box, terminal)
end

function _match_vertex!(sys, pool, box, limit, terminal)
    for (j, y) in pairs(pool)
        # Disjoint enclosures cannot be the same root. For overlapping
        # enclosures a failed uniqueness proof is not proof of distinctness.
        all(Nemo.overlaps.(box,y)) || continue
        # The incoming box has already been linked to this terminal node.
        # A stored root strictly inside the same uniqueness box is identical,
        # even when an affine hull test is ill-conditioned in this chart.
        if !isnothing(terminal) && _node_contains(terminal.b,get(terminal,:chart,1),y)
            return j
        end
        return first(same_root_krawczyk(sys,box,y; min_radius=2.0^-60)) === :same ? j : nothing
    end
    length(pool) < limit || return nothing
    push!(pool,box)
    return length(pool)
end

function _transport_batch(accept, plan, starts, options, workers)
    if workers == 1
        for (i,x) in pairs(starts)
            accept(i,_transport(plan,x,options))
        end
        return
    end
    if plan isa _AbstractTubePlan
        # Use the budget once: independent paths first, blocks for a lone path.
        if length(starts) == 1
            opts = merge(options, (; threading=true, ntasks=workers))
            return accept(1,_transport(plan, only(starts), opts))
        end
        options = Base.structdiff(options, (; threading=nothing, ntasks=nothing))
    end
    # Interleave starts so the next source IDs are in flight together.
    # Only the consumer assigns root labels, always in source order.
    n = min(workers,length(starts))
    streams = [Channel{NamedTuple}(cld(length(starts),n)) for _ in 1:n]
    @sync begin
        for k in 1:n
            task = Threads.@spawn begin
                for i in k:n:length(starts)
                    put!(streams[k],_transport(plan,starts[i],options))
                end
            end
            Base.bind(streams[k],task)
        end
        # Fully buffered streams let all producers finish even if matching throws.
        for i in eachindex(starts)
            accept(i,take!(streams[mod1(i,n)]))
        end
    end
end

"""
    solve_monodromy(compiled, vertices[, edges]; max_roots, method=:posteriori,
                    show_display=isinteractive())

Transport certified roots along a graph using Rouché certification or the
direct tracker. Posteriori transport uses lazy boundary certification by default.
Pass `posteriori_options=(; node_policy=:eager)` to include all refined HC nodes.
Initial vectors are numerical seeds, not proofs. Success
means that each edge gives a bijection on the requested number of roots;
it does not prove that the degree bound supplied by the user is exact.
Supply fresh edges between the given vertices. Existing correspondences
are not certificates for this system or for the current ordering of roots.
"""
function solve_monodromy(cp::CompiledHomotopy, vertices::Vector{Vertex}, edges::Vector{Edge};
        max_roots::Integer=20, method::Symbol=:posteriori, posteriori=nothing,
        max_attempts::Integer=10, show_progress::Bool=isinteractive(), show_display::Bool=show_progress,
        root_match=:certified,
        track_options=(;), posteriori_options=(;), threading=false,
        ntasks=Threads.nthreads(), return_result=true)
    isnothing(posteriori) || (method = posteriori ? :posteriori : :direct)
    method in (:direct,:posteriori) || throw(ArgumentError("unknown monodromy method"))
    root_match === :certified || throw(ArgumentError("monodromy requires certified root matching"))
    max_attempts >= 1 || throw(ArgumentError("max_attempts must be positive"))
    max_roots > 0 && !isempty(edges) || throw(ArgumentError("need edges and a positive fiber size"))
    members = Base.IdSet{Vertex}(vertices)
    tables = Base.IdSet{Vector{Tuple{Int,Int}}}()
    for e in edges
        e.node1 in members && e.node2 in members ||
            throw(ArgumentError("both edge endpoints must belong to vertices"))
        for table in (e.correspondence12, e.correspondence21)
            isempty(table) ||
                throw(ArgumentError("solve_monodromy requires fresh edges with empty correspondences"))
            table in tables &&
                throw(ArgumentError("each edge direction needs its own correspondence table"))
            push!(tables, table)
        end
    end
    workers = _thread_count(threading,ntasks)
    options = method === :posteriori ? posteriori_options : track_options
    options = merge(options, (; show_display=false))
    get(options,:t_end,1) == 1 || throw(ArgumentError("monodromy requires full paths"))
    result = _with_display(show_display, _GraphDisplay, vertices, edges, max_roots) do screen
        _solve_graph(cp, vertices, edges, method, options, workers, max_roots, max_attempts, screen)
    end
    return return_result ? result : edges
end

function _solve_graph(cp, vertices, edges, method, options, workers, max_roots, max_attempts, screen)
    path_options = method === :direct ? Base.structdiff(options,(; chart=nothing)) : options
    for v in vertices
        isempty(v.solutions) && continue
        sys = make_edge_system(cp,v.base_point,v.base_point)
        roots = PointType[]
        for seed in v.solutions
            box = _vertex_root(sys,seed,0;seed=true)
            isnothing(box) && throw(ArgumentError("could not isolate a supplied seed"))
            any(y -> all(Nemo.overlaps.(box,y)), roots) && throw(ArgumentError("duplicate seed"))
            push!(roots,box)
        end
        v.solutions = roots
    end
    plans = Dict{Tuple{Int,Bool},Any}()
    failed = Dict{Tuple{Int,Bool,Int},Symbol}()
    attempts = successes = iterations = stagnant = 0
    while stagnant < max_attempts
        iterations += 1
        before = successes
        for (k,e) in pairs(edges), forward in (true,false)
            src, dst = forward ? (e.node1,e.node2) : (e.node2,e.node1)
            f, b = forward ? (e.correspondence12,e.correspondence21) : (e.correspondence21,e.correspondence12)
            done = Set(first.(f))
            ids = [i for i in eachindex(src.solutions) if i ∉ done && !haskey(failed,(k,forward,i))]
            isempty(ids) && continue
            plan = get!(plans,(k,forward)) do
                sys = make_edge_system(cp,src.base_point,dst.base_point)
                method === :posteriori ? prepare_certifier(sys) : prepare_tracker(sys; chart=get(options,:chart,:auto))
            end
            _edge_display!(screen,k,e)
            _transport_batch(plan,src.solutions[ids],path_options,workers) do index,answer
                i = ids[index]
                attempts += 1
                if isnothing(answer.box)
                    failed[(k,forward,i)] = answer.status
                    return
                end
                j = _match_vertex!(plan.input.system,dst.solutions,answer.box,max_roots,answer.terminal)
                if isnothing(j) || any(pair -> last(pair)==j,f)
                    failed[(k,forward,i)] = :ambiguous_root
                    return
                end
                push!(f,(i,j))
                push!(b,(j,i))
                successes += 1
                _edge_display!(screen,k,e)
            end
            sort!(f)
            sort!(b)
        end
        all(e -> _complete_edge(e,max_roots),edges) && break
        # No new roots or correspondences means a deterministic retry
        # would see exactly the same candidate list.
        if successes == before
            stagnant += 1
            break
        end
    end
    ok = all(e -> _complete_edge(e,max_roots),edges)
    diagnostics = (; method, total_attempted_paths=attempts, total_successful_paths=successes,
                    total_failed_paths=length(failed), failures=failed)
    return MonodromyResult(vertices,edges,ok,ok ? :success : :stagnant,
                            iterations,stagnant,max_roots,diagnostics)
end

function solve_monodromy(cp::CompiledHomotopy, vertices::Vector{Vertex}; kwargs...)
    edges = build_edges(vertices, [(i,j) for i in eachindex(vertices) for j in i+1:length(vertices)])
    return solve_monodromy(cp,vertices,edges;kwargs...)
end
