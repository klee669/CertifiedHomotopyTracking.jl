# Both tube samples and node Newton steps may have a singular Jacobian.
# Failure to find a numerical inverse is a rejection, not a programming error.
function _tube_inverse(J, C)
    n = _assert_square_matrix(J, "polynomial tube")
    ok, M = Nemo.is_invertible_with_inverse(Nemo.matrix(C, _as_acb_matrix(C, J, n)))
    ok || return nothing
    return [M[i,j] for i in 1:n, j in 1:n]
end

# Algorithm 2. Start from the same midpoint preconditioner as
# compute_preconditioner. Pass it directly to the shared Moore loop so that
# it is not recomputed before the first test.
function _refine_tube_point(sys, x, t; compact=true)
    radius = DEFAULT_POSTERIORI_NODE_REFINEMENT_RADIUS
    A = _tube_inverse(evaluate_Jac(sys, get_mid_vec(x), get_mid(t)), sys.CC)
    isnothing(A) && return nothing
    state = (; y=x, A, t, Hy=evaluate_H(sys, x, t))
    y, r, inverse, ok = _refine_moore_box(sys, state, sys.RR(radius);
        rho=DEFAULT_POSTERIORI_REFINEMENT_TAU, max_radius=compact ? radius : 1.0,
        inverse=_tube_inverse, max_iter=48)
    return ok ? (; y, r, inverse) : nothing
end

function _tube_node(plan::_AbstractTubePlan{N}, time::Rational{BigInt}, x) where N
    sys = plan.node_system
    t = _tube_time(sys.CC, time)
    point = _refine_tube_point(sys, x, t)
    isnothing(point) && return nothing
    # The tangent proposes a centerline; it is never a proof of isolation.
    v = try
        compute_velocity(sys, point.y, t, point.inverse)
    catch err
        err isa Union{DomainError, DivideError, LinearAlgebra.SingularException} || rethrow()
        return nothing
    end
    length(v) == N && all(isfinite, v) || return nothing
    return CertifiedTraceNode{typeof(time)}(time, point.y, Float64(point.r), point.inverse, v)
end

function _tube_mesh(plan::_AbstractTubePlan{N}, trace) where N
    sys = plan.input.system
    time_map = _posteriori_default_time_map(sys.source)
    points = _prepare_trace_points(sys, trace.trace; time_map)
    all(p -> length(p.x) == N, points) || throw(DimensionMismatch("wrong trace point dimension"))
    times = _tube_tick.(points)
    nodes = Vector{Union{Nothing,CertifiedTraceNode{Rational{BigInt}}}}(nothing, length(points))
    return (; points, times, nodes)
end

# Cache by trace index, including endpoints of rejected long candidates.
# A failed refinement stops this path; no failed point is used as a boundary.
function _boundary_node!(plan, mesh, i)
    node = mesh.nodes[i]
    if isnothing(node)
        node = _tube_node(plan, mesh.times[i], mesh.points[i].x)
        mesh.nodes[i] = node
    end
    return node
end

function _certify_all_nodes!(plan, mesh)
    return all(i -> !isnothing(_boundary_node!(plan, mesh, i)), eachindex(mesh.times))
end
