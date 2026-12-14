import HomotopyContinuation

const HCTracePoint = NamedTuple{(:t, :x), Tuple{Float64, Vector{ComplexF64}}}

_hc_trace_time(t) = Float64(real(t))
_hc_trace_x(x) = ComplexF64.(copy(x))

function _hc_tracker_steps(tracker, field::Symbol)
    tracker_state = HomotopyContinuation.state(tracker)
    hasproperty(tracker_state, field) || return missing
    return getproperty(tracker_state, field)
end

"""
    collect_hc_trace(plan, x_start)
    collect_hc_trace(H_hc, x_start; kwargs...)

Collect a numerical trace along one HomotopyContinuation.jl homotopy path using the
low-level `Tracker` iterator API.

The returned points are numerical approximations at the start and at accepted
HC steps. A successful trace does **not** certify the path.

With a CHT plan or system, CHT first attempts interval refinement of the
start using H and its Jacobian, then passes the refined center (or the
supplied start if refinement is inconclusive) to HC. With a raw HC homotopy
the tracker uses the supplied start directly. Neither form checks the
intermediate nodes or constructs tubes. Use [`certify_posteriori`](@ref)
to certify the trace.

Pass a CHT homotopy, input or prepared certifier for automatic time direction.
For explicit tracker options pass an HC homotopy as in the example below.

Keyword arguments are passed into `HomotopyContinuation.TrackerOptions` where
applicable:

* `t_start = 1.0`, `t_target = 0.0`: tracking direction.
* `parameters = :default`: use HomotopyContinuation.jl's default parameter
  handling for the reconstructed homotopy. For parameterized HC.jl systems this
  may be replaced with an explicit parameter value object accepted by HC.jl.
* `max_steps = 10_000`
* `max_step_size = Inf`: do not impose an extra cap on HC.jl's adaptive step
  size. Give a positive finite value to force a denser trace.
* `throw_on_failure = false`: throw an `ErrorException` if HC.jl does not report
  success.

Returns a named tuple
`(trace, status, success, accepted_steps, rejected_steps)`, where `trace` is a
vector of named tuples `(t = ..., x = ...)`.

# Example

```julia
@variables x y;
F = [x^2 + 3*y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=0.5+0.5im);
tracker = prepare_posteriori_tracker(H);
H_hc = posteriori_hc_homotopy(tracker);
trace = collect_hc_trace(H_hc, ComplexF64[1, -1]; t_start=0.0, t_target=1.0);

trace.success
length(trace.trace)
```
"""
function collect_hc_trace(
    H,
    x_start;
    t_start = 1.0,
    t_target = 0.0,
    parameters = :default,
    max_steps = 10_000,
    max_step_size = Inf,
    throw_on_failure = false,
    _display = nothing,
)
    options = HomotopyContinuation.TrackerOptions(;
        automatic_differentiation = 1,
        max_steps = max_steps,
        max_step_size = Float64(max_step_size),
        max_initial_step_size = Inf,
        extended_precision = true,
        parameters = parameters,
    )
    tracker = HomotopyContinuation.Tracker(H; options = options)

    trace = HCTracePoint[]

    for (i, (x, t)) in enumerate(
        HomotopyContinuation.iterator(tracker, x_start, t_start, t_target)
    )
        push!(trace, (t = _hc_trace_time(t), x = _hc_trace_x(x)))
        _hc_display!(_display, t, t_start, t_target)
    end

    code = HomotopyContinuation.status(tracker)
    success = HomotopyContinuation.is_success(code)
    if throw_on_failure && !success
        error("HomotopyContinuation tracker failed with status $(code)")
    end

    return (
        trace = trace,
        status = code,
        success = success,
        accepted_steps = _hc_tracker_steps(tracker, :accepted_steps),
        rejected_steps = _hc_tracker_steps(tracker, :rejected_steps),
    )
end
