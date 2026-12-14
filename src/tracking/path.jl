export track_path, prepare_tracker

struct DirectTracker{I<:CircuitInput}
    input::I
    projective::Bool
end

"""Prepare an algpath-style Arb tracker. The default chart is affine."""
function prepare_tracker(input::CircuitInput; chart::Symbol=:auto)
    chart in (:auto, :affine, :projective) || throw(ArgumentError("unknown chart: $chart"))
    chart === :projective && !(input isa PolynomialInput) &&
        throw(ArgumentError("projective tracking requires a polynomial input"))
    return DirectTracker(input, chart === :projective)
end

prepare_tracker(cp::CompiledHomotopy; precision=256, kwargs...) =
    prepare_tracker(CircuitInput(cp; precision); kwargs...)
prepare_tracker(sys::SpecializedHomotopy; kwargs...) = prepare_tracker(CircuitInput(sys); kwargs...)

function track_path(H::Union{SpecializedHomotopy,CompiledHomotopy,CircuitInput}, start;
                    chart=:auto, precision=nothing, kwargs...)
    plan = H isa CompiledHomotopy ? prepare_tracker(H; chart, precision=something(precision,256)) :
                                    prepare_tracker(H; chart)
    return track_path(plan, start; precision, kwargs...)
end

function _start_face(sys, x, unit)
    cc = sys.CC
    F = evaluate_H(sys, x, cc(0))
    all(iszero, F) && return (x, 0.0, x)
    all(isfinite, F) || return nothing
    A = _tube_inverse(evaluate_Jac(sys, get_mid_vec(x), cc(0)), cc)
    isnothing(A) && return nothing
    r = 2.0^-28
    ok, k = krawczyk_test(sys, x, cc(0), r, get_mid.(A), F; rho=0.25)
    return ok ? (x, r, x .+ unit*(cc(k)*cc(r))) : nothing
end

"""
    track_path(H, start; chart=:auto, precision=nothing, max_steps=500_000,
               show_display=isinteractive())

Track from 0 to 1 by validated Taylor steps, without generating an HC trace.
Use precision=bits for fixed arithmetic, or let adaptive precision start at
min_precision and increase on refinement failure. A successful projective
path need not remain in the affine chart. Only certified targets are returned.
"""
function track_path(plan::DirectTracker, start; precision=nothing, adaptive_precision=isnothing(precision),
                    min_precision=53, max_precision=1024, max_steps::Integer=500_000,
                    t_end=1, store_boxes=false, visualize=false, visualize_options=(;),
                    show_progress::Bool=isinteractive(), show_display::Bool=show_progress)
    input = plan.input
    bits = something(precision, adaptive_precision ? min_precision : Base.precision(input.system.CC))
    cap = adaptive_precision ? max_precision : bits
    53 <= bits <= cap || throw(ArgumentError("require 53 <= initial precision <= maximum precision"))
    max_steps >= 0 || throw(ArgumentError("negative step budget"))
    length(start) == input.system.compiled.n_vars || throw(DimensionMismatch("wrong start dimension"))
    # Integer ticks give exact dyadic time labels, even at 53 bits.
    scale = 2^46
    0 < t_end <= 1 && isinteger(t_end*scale) ||
        throw(ArgumentError("t_end must be in (0,1] on the 2^-46 time grid"))
    goal = Int(t_end*scale)
    sys = system_with_precision(input.system, bits)
    x0 = _convert_fixed_const_values(sys.CC, start)
    boxes = PathBox[]
    capture = store_boxes in (true, :full) || visualize !== false
    path = _with_display(show_display, _DirectDisplay, 0.0, 0, bits) do screen
        _advance_direct(plan, sys, x0, goal, scale, max_steps, cap, capture ? boxes : nothing, screen)
    end
    if visualize !== false && !isempty(boxes)
        viz = PathVisualization(boxes, (:t,1), :track_path, (;))
        _maybe_export_path_visualization(viz, visualize, nothing; visualize_options)
    end
    return _direct_result(path, x0, bits, boxes)
end

function _advance_direct(plan, sys, start, goal, scale, max_steps, cap, boxes, screen=nothing)
    tick, stride, active = 0, scale, 1
    x, r, prev, hprev = start, 1.0, nothing, 1.0
    accepted = rejected = builds = switches = 0
    raises = Tuple{Float64,Int}[]
    unit = sys.CC(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    endpoint = _start_face(sys, x, unit)
    start_face = endpoint
    first_center = AcbFieldElem[]
    last_k = NaN
    status = :step_limit
    while tick < goal && accepted < max_steps
        t = sys.RR(tick/scale)
        changed = plan.projective && !isnothing(endpoint) ?
            _direct_rechart(plan.input, sys, x, t, r, endpoint, unit, active) : nothing
        if isnothing(changed)
            node = isnothing(endpoint) ? nothing : _direct_refine(sys,x,t,r,endpoint,unit)
        else
            sys, node, active = changed
            prev = nothing
            switches += 1
        end
        if isnothing(node)
            if precision(sys.CC) >= cap
                status = isnothing(endpoint) ? :uncertified_start : :node_failed
                break
            end
            bits = min(cap, precision(sys.CC)+8)
            cc = AcbField(bits)
            sys = active == 1 ? system_with_precision(plan.input.system,bits) :
                                _chart_system(cc,_chart_terms(plan.input,active))
            unit = cc(sys.RR("0 +/- 1"),sys.RR("0 +/- 1"))
            x = cc.(x)
            if isnothing(endpoint)
                endpoint = _start_face(sys,x,unit)
                start_face = endpoint
            else
                face, rad, box = endpoint
                endpoint = (cc.(face),rad,cc.(box))
            end
            prev = nothing
            push!(raises,(tick/scale,bits))
            _advance_display!(screen, tick, goal, accepted, bits)
            continue
        end
        x, A, r = node.x, node.A, node.r
        if tick == 0
            first_center = active == 1 ? x : something(_change_tube_chart(x,active,1), AcbFieldElem[])
        end
        v = get_mid.(compute_velocity(sys,x,t,A))
        stride = min(goal-tick, max(1,5stride÷4))
        while true
            counts = unique(max.(1,(stride .* (8,7,6,5)) .÷ 8))
            builds += 1
            ans = _direct_step(sys,t,x,v,prev,hprev,counts ./ scale,A,r,unit,
                               plan.input isa _GeneralCircuitInput)
            if !isnothing(ans)
                rejected += ans.trial-1
                isnothing(boxes) || _store_direct_box!(boxes,sys,t,ans,r,unit,active)
                hprev, last_k = ans.step, ans.k
                stride = round(Int,hprev*scale)
                tick += stride
                prev, endpoint = (x,v), (ans.face,r,ans.rootbox)
                x, r = get_mid.(ans.face), 1.1r
                accepted += 1
                _advance_display!(screen, tick, goal, accepted, precision(sys.CC))
                break
            end
            rejected += length(counts)
            if stride == 1
                status = :grid_exhausted
                break
            end
            stride = max(1,3stride÷10)
        end
        status === :grid_exhausted && break
    end
    tick == goal && (status = :success)
    return (; status, start_face, accepted, rejected, builds, switches, raises, active, endpoint,
             first_center, t=tick/scale, hprev, last_k, bits=precision(sys.CC))
end

function _direct_result(p, start, bits, boxes)
    ok = p.status === :success
    affine, proj = AcbFieldElem[], AcbFieldElem[]
    if ok
        box = p.endpoint[3]
        affine = something(_change_tube_chart(box,p.active,1), AcbFieldElem[])
        proj = insert!(copy(box), p.active, one(first(box)))
    end
    initial_region = isnothing(p.start_face) ? AcbFieldElem[] : p.start_face[3]
    stats = (; p.accepted, p.rejected, trials=p.accepted+p.rejected, p.builds, p.switches, p.raises)
    return TrackResult(affine, proj, start, initial_region, p.first_center, ok, p.status, p.accepted,
        p.rejected, p.t, p.accepted == 0 ? 0.0 : p.hprev, isnothing(p.endpoint) ? NaN : p.endpoint[2],
        p.last_k, p.active, bits, p.bits, stats, boxes)
end
