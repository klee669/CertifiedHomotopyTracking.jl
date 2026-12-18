export refine_moore_box

"""
    refine_moore_box(sys::SpecializedHomotopy, x, t, r_init, A_init; tau=0.125)
    refine_moore_box(variety::AlgebraicVarietySystem, x, normal_radius; kwargs...)

Refine a Moore box until the corresponding Krawczyk test succeeds, or report
failure.

The `SpecializedHomotopy` method refines a fixed-time point. The
`AlgebraicVarietySystem` method returns a [`VarietyBox`](@ref) for
certifying local boxes on varieties.

Common variety options:

- `rank_tol=1e-10`: local Jacobian rank threshold.
- `rho=1/8`: Krawczyk threshold.
- `tau=0.125`: initial shrink threshold.
- `min_radius=0`, `max_radius=1.0`: radius bounds.
- `growth_factor=2.0`, `radius_shrink_factor=0.5`: radius adjustment factors.
- `max_iter=20`: maximum radius/refinement attempts.
"""
function refine_moore_box(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r_init, A_init; tau=0.125, max_radius=1.0)
    _check_krawczyk_threshold(tau)
    _check_krawczyk_radius(r_init)
    _check_krawczyk_radius(max_radius)
    y = copy(x)
    state = (y=y, A=A_init, t=t, Hy=evaluate_H(sys, y, t))
    return _refine_moore_box(sys, state, sys.RR(r_init); rho=tau, max_radius)
end

function _refine_moore_box(
    problem,
    state,
    r;
    rho,
    min_radius=0,
    max_radius=1.0,
    growth_factor=2.0,
    radius_shrink_factor=0.5,
    max_iter=20,
    node_budget=nothing,
    kwargs...,
)
    growth_factor > 1 || throw(ArgumentError("growth_factor must be greater than 1."))
    0 < radius_shrink_factor < 1 || throw(ArgumentError("radius_shrink_factor must lie between 0 and 1."))
    last_k_norm = Inf

    corrections = shrinks = 0
    tests = isnothing(node_budget) ? max_iter : 1 + node_budget.newton + node_budget.shrinks
    for _ in 1:tests
        state = _moore_prepare(problem, state; kwargs...)
        passed, k_norm = _moore_test(problem, state, r, rho)
        last_k_norm = k_norm
        if passed
            while growth_factor * r <= max_radius
                r_next = growth_factor * r
                grown, grown_norm = _moore_test(problem, state, r_next, rho)
                grown || break
                r = r_next
                last_k_norm = grown_norm
            end
            return _moore_success(problem, state, r, last_k_norm)
        end

        correction = _moore_correction(problem, state)
        if _moore_should_shrink(problem, state, correction, r, rho)
            if isnothing(node_budget)
                r *= radius_shrink_factor
            else
                shrinks >= node_budget.shrinks && break
                shrinks += 1
                # Near a regular root the Jacobian defect often scales with r.
                # Jump along the dyadic grid, then retest the full operator.
                ratio = k_norm / rho
                steps = isfinite(ratio) && ratio > 1 ? clamp(exponent(ratio), 1, 16) : 1
                r *= 2.0^(-steps)
            end
            r < min_radius && break
        else
            if !isnothing(node_budget)
                corrections >= node_budget.newton && break
                corrections += 1
            end
            corrected = _moore_apply_correction(problem, state, correction; kwargs...)
            isnothing(corrected) && return _moore_failure(problem, state, r, last_k_norm)
            state = corrected
        end
    end

    return _moore_failure(problem, state, r, last_k_norm)
end

_moore_prepare(::SpecializedHomotopy, state; kwargs...) = state

_moore_test(sys::SpecializedHomotopy, state, r, rho) =
    krawczyk_test(sys, state.y, state.t, r, state.A, state.Hy; rho=rho)

_moore_correction(sys::SpecializedHomotopy, state) = state.A * state.Hy

_moore_should_shrink(::SpecializedHomotopy, state, delta, r, rho) =
    norm_inf(delta) <= (1/64) * rho * Float64(r)

function _moore_apply_correction(sys::SpecializedHomotopy, state, delta; inverse=inv_acb, kwargs...)
    y = get_mid_vec(state.y - delta)
    A = inverse(evaluate_Jac(sys, y, state.t), sys.CC)
    isnothing(A) && return nothing
    return (y=y, A=A, t=state.t, Hy=evaluate_H(sys, y, state.t))
end

_moore_success(::SpecializedHomotopy, state, r, k_norm) = (state.y, r, state.A, true)

_moore_failure(::SpecializedHomotopy, state, r, k_norm) = (state.y, r, state.A, false)


function refine_moore_box(
    variety::AlgebraicVarietySystem,
    x,
    r_init;
    rho=1/8,
    rank_tol=1e-10,
    min_radius=1e-12,
    max_radius=1.0,
    growth_factor=2.0,
    radius_shrink_factor=0.5,
    max_iter=20,
    newton_tol=1e-24,
    max_newton_steps=10,
)
    anchor = get_mid_vec(_as_acb_vector(variety.system.CC, x))
    frame = local_tangent_normal_frame(variety, anchor; rank_tol=rank_tol)
    state = (
        anchor=anchor,
        frame=frame,
    )
    return _refine_moore_box(
        variety,
        state,
        Float64(r_init);
        rho=rho,
        min_radius=min_radius,
        max_radius=max_radius,
        growth_factor=growth_factor,
        radius_shrink_factor=radius_shrink_factor,
        max_iter=max_iter,
        rank_tol=rank_tol,
        newton_tol=newton_tol,
        max_newton_steps=max_newton_steps,
    )
end

function _moore_prepare(
    variety::AlgebraicVarietySystem,
    state;
    rank_tol,
    newton_tol,
    max_newton_steps,
    kwargs...,
)
    anchor, frame, _ = _polish_variety_center(
        variety,
        state.anchor;
        rank_tol=rank_tol,
        newton_tol=newton_tol,
        max_newton_steps=max_newton_steps,
    )
    return (
        anchor=anchor,
        frame=frame,
    )
end

_moore_test(variety::AlgebraicVarietySystem, state, r, rho) =
    krawczyk_test(variety, state.anchor, state.frame, 0.0, r; rho=rho)

_moore_correction(::AlgebraicVarietySystem, state) = nothing

_moore_should_shrink(::AlgebraicVarietySystem, state, correction, r, rho) = true

_moore_apply_correction(::AlgebraicVarietySystem, state, correction; kwargs...) = state

function _moore_success(::AlgebraicVarietySystem, state, r, k_norm)
    return VarietyBox(state.anchor, state.frame, 0.0, r, k_norm, true)
end

function _moore_failure(::AlgebraicVarietySystem, state, r, k_norm)
    return VarietyBox(state.anchor, state.frame, 0.0, r, k_norm, false)
end
