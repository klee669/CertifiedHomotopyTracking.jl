export CircuitInput

"""
    CircuitInput(sys::SpecializedHomotopy)
    CircuitInput(compiled::CompiledHomotopy, CC::AcbField)

Opt in to affine rational circuit certification. The domain is that of
the compiled circuit: a pole removed before compilation cannot be detected.
Use PolynomialInput for polynomial tubes and v1 certificate export.
"""
struct CircuitInput{N}
    system::SpecializedHomotopy
    function CircuitInput(sys::SpecializedHomotopy)
        src = sys.source
        !isnothing(src) && src.kind in (:direct, :edge) ||
            throw(ArgumentError("expected direct or edge homotopy metadata"))
        (sys.projective_coordinates || src.projective) &&
            throw(ArgumentError("rational circuits require affine coordinates"))
        n = sys.compiled.n_vars
        n > 0 && length(src.variables) == n == length(src.equations) ||
            throw(DimensionMismatch("a nonempty square system is required"))
        _check_polynomial_specialization(sys, src)
        constants = _expression_constants(src, sys.CC, Val(:circuit))
        new{n}(_polynomial_specialization(sys, constants))
    end
end

function CircuitInput(cp::CompiledHomotopy, C::AcbField)
    !isnothing(cp.source) && cp.source.kind === :direct ||
        throw(ArgumentError("specialize parameter homotopies with make_edge_system first"))
    return CircuitInput(SpecializedHomotopy(cp, C))
end

posteriori_hc_homotopy(input::CircuitInput) =
    posteriori_hc_homotopy(prepare_posteriori_tracker(input.system))

struct _CircuitPlan{N} <: _AbstractTubePlan{N}
    input::CircuitInput{N}
    node_system::SpecializedHomotopy
    ring::Nemo.AcbPolyRing
    v::_CircuitPoly
end

# The original p, T and A use v in [0,1]. Change basis to z in [-1,1]
# before taking absolute coefficient sums, not before building the curve.
function _circuit_basis(f, half)
    value = zero(parent(f))
    for i in Nemo.degree(f):-1:0
        value = value*half + Nemo.coeff(f, i)
    end
    return value
end

function _circuit_image(sys, p, T, A, r)
    n = length(p)
    P, C, R = parent(T), sys.CC, sys.RR
    u = [_CircuitJet(P(), [P(i == j ? C(r[i]) : C(0)) for j in 1:n], R(0))
         for i in 1:n]
    lift(q) = _CircuitJet(q, [P() for _ in 1:n], R(0))
    x = [lift(p[i])+u[i] for i in 1:n]
    try
        H = evaluate_H(sys, x, lift(T))
        length(H) == n || throw(DimensionMismatch("wrong equation count"))
        return [_circuit_norm(u[i] - sum(lift(A[i,j])*H[j] for j in 1:n)) for i in 1:n]
    catch err
        err isa _UnresolvedInverse || rethrow()
        return nothing
    end
end

# Only strict Arb comparisons can accept. Rounded Float64 updates merely
# propose the next polydisk; every change rechecks every division gate.
function _circuit_radius(sys, p, T, A, floors)
    r = 1.0001 .* floors
    for _ in 1:32
        all(i -> 0 <= floors[i] < r[i] < Inf, eachindex(r)) || return nothing
        bounds = _circuit_image(sys, p, T, A, r)
        isnothing(bounds) && return nothing
        all(isfinite, bounds) || return nothing
        if all(i -> bounds[i] < sys.RR(r[i]), eachindex(r))
            return (; r, bounds)
        end
        r = max.(r, _tube_up.(bounds) ./ 0.999)
    end
    return nothing
end

function tube_candidate(plan::_CircuitPlan, a, b, inside=())
    _check_tube_nodes(plan, a, b, inside)
    p, T = _tube_curve(plan, a, b)
    fl = _tube_floors(plan, p, a, b, inside)
    half = (1 + plan.v)*plan.input.system.CC(1//2)
    centered(q) = _circuit_basis(q, half)
    curve, time = centered.(p), centered(T)
    Q = _quadratic_inverse(plan, p, T, a, b)
    g = 2
    if !isnothing(Q)
        for degree in 2:3
            g = degree
            A = g == 2 ? Q : _cubic_inverse(plan, p, T, Q)
            isnothing(A) && break
            proof = _circuit_radius(plan.input.system, curve, time, centered.(A), fl)
            if !isnothing(proof)
                return (; ok=true, a, b, inside, p, fl, g, proof.r, proof.bounds)
            end
        end
    end
    return (; ok=false, a, b, inside, p, fl, g, r=Float64[])
end

# At the origin HC's fallback trust radius can vanish even for x(t)=t.
# Only the numerical proposal uses y=x+1; the original system certifies x.
function _circuit_hc_trace(plan, start)
    tr = _tube_hc_trace(plan, start)
    if tr.success || !all(iszero, start) ||
       tr.status != HomotopyContinuation.TrackerCode.terminated_step_size_too_small
        return tr
    end
    tracker = prepare_posteriori_tracker(plan.input.system)
    variable_map = _make_hc_variable_map(tracker.source)
    mapping, vars = variable_map
    for (src, dst) in zip(tracker.source.variables, vars)
        mapping[src] = mapping[Symbolics.unwrap(src)] = dst - 1
    end
    _build_posteriori_hc_system!(tracker, variable_map)
    shifted = collect_hc_trace(posteriori_hc_homotopy(tracker), ones(ComplexF64, length(start));
        t_start=_posteriori_default_t_start(tracker.source),
        t_target=_posteriori_default_t_target(tracker.source))
    shifted.success || return tr
    trace = [(; p.t, x=p.x .- 1) for p in shifted.trace]
    return merge(shifted, (; trace, origin_retry=tr))
end

"""
    certify_posteriori(input::CircuitInput, start; trace=nothing,
                       max_depth=8, node_policy=:eager)

Use the original affine circuit on each Hermite tube, with signed constant
and linear transverse terms and an absolute series-tail bound. Retain the
same starting-box, link and subdivision tests as polynomial certification.
When HC stalls at an all-zero start, retry once in translated coordinates;
an explicitly supplied trace is never changed.
"""
function certify_posteriori(input::CircuitInput{N}, start; trace=nothing, max_depth::Integer=8,
                            node_policy::Symbol=:eager) where N
    _check_node_policy(node_policy)
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    C = input.system.CC
    P, v = Nemo.polynomial_ring(C, "v"; cached=false)
    plan = _CircuitPlan(input, input.system, P, v)
    x = [_coefficient_value(C, z) for z in start]
    tr = isnothing(trace) ? _circuit_hc_trace(plan, x) : trace
    result = certify_from_trace(plan, x, tr; max_depth, node_policy)
    return PosterioriPathResult(merge(result.data, (; method=:rouche_circuit)))
end
