export track_path

function _print_track_progress(iter, t, h, precision_bits)
    msg = "Iter $iter: t=$(round(Float64(t); sigdigits=12)), h=$(round(Float64(h); sigdigits=12)), precision=$(precision_bits)"
    print("\r", msg, "\033[K")
    flush(stdout)
end

function _clear_track_progress()
    print("\r\033[K")
    flush(stdout)
end

# tracking without predictor
function tracking_without_predictor(H, x; r = .1, iterations_count = false)
    try
        ring = parent(H[1]);
        coeff_ring = base_ring(H[1]);
        CCi = coefficient_ring(coeff_ring)
        t = 0;
        h = 1;
        n = length(x);
        G = evaluate_matrix(Matrix(transpose(hcat(H))), 0)
        A = jacobian_inverse(G, x)

        iter = 0;
        while t < 1
            yield()
            
            rt = round(t, digits = 10)
            print("\r(h, progress t): ($h,$rt)")

            Ft = evaluate_matrix(Matrix(transpose(hcat(H))), t);
            x,r,A = refine_moore_box(Ft, x, r, A, 1/8);
            h = 2*h;
            radii = h/2;


            midt = t+h/2;
            T = CCi("$midt +/- $radii");
            FT = evaluate_matrix(Matrix(transpose(hcat(H))), t+h);
            while krawczyk_test(FT, x, r, A, 7/8) == false
                h = 1/2 * h;
                midt = t+h/2;
                radii = h/2;
        
                T = CCi("$midt +/- $radii");
                FT = evaluate_matrix(Matrix(transpose(hcat(H))), t+h);
            end
            t = max_int_norm(T);
            iter = iter+1;
        end

        Ft = evaluate_matrix(Matrix(transpose(hcat(H))), 1);
        x,r,A = refine_moore_box(Ft, x, r, A, 1/8);
        
        if iterations_count
            return x, iter
        else
            return x
        end

    catch e
        if isa(e, InterruptException)
            println("\n[Warning] Tracking interrupted manually.")
            return nothing
        else
            rethrow(e)
        end
    end
end


"""
    track(H, x, r; options...)

Track a solution path. Returns `nothing` if interrupted.
"""
function track(
    H::Union{Matrix, Vector},
    x::Vector{AcbFieldElem};
    r = 0.1, # initial radius
    show_display = true,
    refinement_threshold = 1/8,
    predictor = "hermitian",
    iterations_count = false,
    tracking = "non-truncate",
    projective = false,
)
    try
        if predictor == "without_predictor"
            return tracking_without_predictor(H, x)
        end

        ## --- Initialization --------------------------------------------------
        coeff_ring  = base_ring(H[1])
        CCi         = coefficient_ring(coeff_ring)
        t           = 0
        h           = 1 / 10
        iter        = 0
        tprev       = 0
        n           = length(x)
        max_deg_H   = max_degree(hcat(H))

        G = evaluate_matrix(Matrix(transpose(hcat(H))), 0)
        A = jacobian_inverse(G, x)

        ## --- First Step (Linear predictor) ----------------------------------
        x, v, h, X, r, A = linear_tracking(H, t, x, r, A, h, n, refinement_threshold)

        xprev  = x
        vprev  = v
        hprev  = h
        t     += h

        ## --- Main Loop -------------------------------------------------------
        while t < 1
            yield()
            rt = round(t, digits = 10)

            H, x, v, h, X, r, A = hermite_tracking(
                H, max_deg_H, t, x, r, A, h, n, xprev, vprev, hprev, refinement_threshold;
                tracking, projective
            )

            xprev  = x
            vprev  = v
            hprev  = h
            t     += h

            input        = zeros(CCi, n + 1)
            input[n + 1] = CCi(h)

            x = midpoint_complex_box(Matrix(evaluate_matrix(matrix(X), input))[1:n])
            iter += 1

            show_display && print("\rprogress t: $rt")
        end

        show_display && print("\r ")

        ## --- Final Refinement ------------------------------------------------
        Ft, x, r, A, v, h, radii = refine_step(H, 1, x, r, A, h; threshold = 1 / 100)
        
        if iterations_count
            return x, iter
        else
            return x
        end

    catch e
        if isa(e, InterruptException)
            println("\n[Warning] Tracking interrupted manually.")
            return nothing 
        else
            rethrow(e)
        end
    end
end

function _projective_coordinate_from_chart(x, chart_idx::Int, coord_idx::Int)
    if coord_idx == chart_idx
        return one(x[1])
    elseif coord_idx < chart_idx
        return x[coord_idx]
    else
        return x[coord_idx - 1]
    end
end

function _chart_to_projective_coordinates(sys::SpecializedHomotopy, x, chart_idx::Int=sys.patch_idx)
    X = Vector{eltype(x)}(undef, sys.compiled.n_vars)
    for i in eachindex(X)
        X[i] = _projective_coordinate_from_chart(x, chart_idx, i)
    end
    return X
end

function _projective_to_chart_coordinates(sys::SpecializedHomotopy, X, chart_idx::Int)
    scale = X[chart_idx]
    if mag_complex(scale) <= 1e-30
        throw(ArgumentError("Cannot move to projective chart $chart_idx because its coordinate is numerically zero."))
    end
    x = Vector{eltype(X)}(undef, length(X) - 1)
    out_idx = 1
    for i in eachindex(X)
        if i != chart_idx
            x[out_idx] = X[i] / scale
            out_idx += 1
        end
    end
    return x
end

function _projective_to_chart_coordinates(sys::SpecializedHomotopy, X)
    mags = [mag_complex(xi) for xi in X]
    _, chart_idx = findmax(mags)
    return _projective_to_chart_coordinates(sys, X, chart_idx), chart_idx
end

function _canonical_projective_chart(sys::SpecializedHomotopy, x)
    X = _chart_to_projective_coordinates(sys, x)
    mags = [mag_complex(xi) for xi in X]
    max_val, chart_idx = findmax(mags)
    return max_val > 1.5 ? chart_idx : sys.patch_idx
end

function _projective_chart_box(sys::SpecializedHomotopy, x, chart_idx::Int, r)
    CC = sys.CC
    unit = sys.RR("0 +/- 1")
    unit_box = CC(unit, unit)
    x_box = x .+ unit_box .* CC(r)
    return _chart_to_projective_coordinates(sys, x_box, chart_idx)
end

function _chart_box_center_radius(y_box; inflate=1.1, min_radius=1e-30)
    center = get_mid_vec(y_box)
    radius = min_radius
    for i in eachindex(y_box)
        radius = max(radius, inflate * mag_complex(y_box[i] - center[i]))
    end
    return center, radius
end

_predictor_endpoint(tm::TaylorModel3) =
    tm.c0 + tm.h * (tm.c1 + tm.h * (tm.c2 + tm.h * tm.c3)) + tm.rem

# Two certified boxes identify the same root if one contains the other,
# or if a certified uniqueness box contains both. Overlap alone is insufficient.
function _refine_linked(sys, x, t, radius, A; initial_radius=radius)
    y, s, C, ok = refine_moore_box(sys, x, t, initial_radius, A)
    ok || return y, s, C, false
    unit = sys.CC(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    old = x .+ unit * radius
    new = y .+ unit * s
    (all(contains.(old, new)) || all(contains.(new, old))) && return y, s, C, true
    hull = [sys.CC(Nemo.setunion(real(a), real(b)), Nemo.setunion(imag(a), imag(b))) for (a,b) in zip(old,new)]
    center, width = _chart_box_center_radius(hull)
    linked, _ = krawczyk_test(sys, center, t, width; rho=0.875)
    return y, s, C, linked
end

function _certified_projective_chart_transfer(
    sys::SpecializedHomotopy,
    x,
    t,
    r,
    target_chart_idx::Int;
    rho=0.7,
)
    old_chart_idx = sys.patch_idx
    target_chart_idx == old_chart_idx && return x, r, nothing, true, 0.0

    X_box = _projective_chart_box(sys, x, old_chart_idx, r)
    denominator = X_box[target_chart_idx]
    contains(denominator, 0) && return x, r, nothing, false, Inf

    y_box = Vector{AcbFieldElem}(undef, length(X_box) - 1)
    out_idx = 1
    for i in eachindex(X_box)
        if i != target_chart_idx
            y_box[out_idx] = X_box[i] / denominator
            out_idx += 1
        end
    end

    y, r_y = _chart_box_center_radius(y_box)
    sys.patch_idx = target_chart_idx
    A_y = compute_preconditioner(sys, y, t)
    passed, k_norm = krawczyk_test(sys, y, t, r_y, A_y; rho=rho)
    if passed
        return y, r_y, A_y, true, k_norm
    end
    sys.patch_idx = old_chart_idx
    return x, r, nothing, false, k_norm
end


function _track_path_at_precision(
    sys::SpecializedHomotopy,
    x_start_input::Vector{AcbFieldElem};
    t_start=0.0,
    t_end=1.0,
    h_init=0.1,
    rho=0.7,
    show_progress=false,
    projective=false,
    patch_vector=nothing,
    affine_chart_atol=1e-10,
    request_precision_retry=false,
    precision_rejection_threshold=8,
    initial_precision=precision(sys.CC),
    predictor=:hermite,
    store_boxes=:summary,
    visualize=false,
    visualization_filename=nothing,
    visualization_axes=nothing,
    visualize_options=(;),
)
    CC = sys.CC; RR = sys.RR
    t = RR(t_start)
    t_target = RR(t_end)
    h = RR(h_init)
    r = 1e-6
    iter = 0
    accepted_steps = 0
    rejected_steps = 0
    last_k_norm = Inf
    user_input_start = copy(x_start_input)
    keep_boxes = visualize !== false || store_boxes === :full
    tracking_boxes = PathBox[]

    predictor in (:constant, :linear, :hermite) ||
        throw(ArgumentError("predictor must be :constant, :linear, or :hermite."))

    patch_vector === nothing || throw(ArgumentError("patch_vector is no longer supported; projective tracking uses coordinate charts."))
    if projective && !uses_projective_charts(sys)
        throw(ArgumentError("projective=true requires a system compiled with projective=true."))
    end

    if uses_projective_charts(sys)
        dim = sys.compiled.n_vars - 1
        if length(x_start_input) == dim
            x = copy(x_start_input)
            sys.patch_idx = 1
        elseif length(x_start_input) == sys.compiled.n_vars
            x, chart_idx = _projective_to_chart_coordinates(sys, x_start_input)
            sys.patch_idx = chart_idx
        else
            throw(DimensionMismatch("x_start_input must have affine chart length n or projective-coordinate length n + 1."))
        end
    elseif sys.projective_coordinates
        if sys.compiled.n_vars != 0 && length(x_start_input) == sys.compiled.n_vars - 1
            x = [CC(1); x_start_input]
        elseif sys.compiled.n_vars == 0 || length(x_start_input) == sys.compiled.n_vars
            x = copy(x_start_input)
        else
            throw(DimensionMismatch("x_start_input must have affine length n or projective-coordinate length n + 1."))
        end

        mags = [mag_complex(xi) for xi in x]
        max_val, max_idx = findmax(mags)
        scale = x[max_idx]
        x = x ./ scale
        sys.patch_idx = max_idx
    else
        x = copy(x_start_input)
    end
    tracking_start_patch_idx = sys.patch_idx
    tracking_input_start = copy(x)
    validation_cache = KrawczykValidationCache(CC, RR, length(x))

    A = compute_preconditioner(sys, x, t)
    x, r, A, success = refine_moore_box(sys, x, t, r, A)
    tracking_refined_start = copy(x)
    keep_boxes && push!(tracking_boxes, _tracking_path_box(sys, x, t, r, :initial_refinement; iteration=iter))
    if !success
        return _track_result(
            sys,
            x,
            false,
            :initial_refinement_failed,
            iter,
            accepted_steps,
            rejected_steps,
            t,
            h,
            r,
            last_k_norm,
            rho,
            "Initial Moore box refinement failed.";
            affine_chart_atol=affine_chart_atol,
            input_start=user_input_start,
            tracking_input_start=tracking_input_start,
            tracking_refined_start=tracking_refined_start,
            tracking_start_patch_idx=tracking_start_patch_idx,
            initial_precision=initial_precision,
            boxes=Any[tracking_boxes...],
        )
    end

    x_prev = copy(x)
    v_prev = compute_velocity(sys, x, t, A)
    h_prev = h

    while t < t_target
        iter += 1
        dt_remaining = t_target - t
        if h > dt_remaining h = dt_remaining end

        if uses_projective_charts(sys)
            chart_idx = _canonical_projective_chart(sys, x)
            if chart_idx != sys.patch_idx
                x_chart, r_chart, A_chart, transfer_success, transfer_k_norm =
                    _certified_projective_chart_transfer(sys, x, t, r, chart_idx; rho=rho)
                last_k_norm = transfer_k_norm
                if transfer_success
                    x = x_chart
                    r = r_chart
                    A = A_chart
                    x_prev = copy(x)
                    v_prev = compute_velocity(sys, x, t, A)
                    h_prev = h
                end
            end
        elseif sys.projective_coordinates && !has_projective_patch(sys)
            mags = [mag_complex(xi) for xi in x]
            max_val, max_idx = findmax(mags)
            if max_idx != sys.patch_idx && max_val > 1.5
                scale = x[max_idx]
                x = x ./ scale
                x_prev = x_prev ./ scale
                v_prev = v_prev ./ scale
                sys.patch_idx = max_idx
                A = compute_preconditioner(sys, x, t)
            end
        end

        x, r, A, success = _refine_linked(sys, x, t, r, A)
        keep_boxes && push!(tracking_boxes, _tracking_path_box(sys, x, t, r, :refinement; iteration=iter))
        if !success
            return _track_result(
                sys,
                x,
                false,
                :refinement_failed,
                iter,
                accepted_steps,
                rejected_steps,
                t,
                h,
                r,
                last_k_norm,
                rho,
                "Moore box refinement failed during tracking.";
                affine_chart_atol=affine_chart_atol,
                input_start=user_input_start,
                tracking_input_start=tracking_input_start,
                tracking_refined_start=tracking_refined_start,
                tracking_start_patch_idx=tracking_start_patch_idx,
                initial_precision=initial_precision,
                boxes=Any[tracking_boxes...],
            )
        end

        v = compute_velocity(sys, x, t, A)
        step_accepted = false
        min_h = RR(1e-20)
        previous_rejected_k_norm = Inf
        stagnant_rejections = 0

        while h > min_h
            local X_tm
            if predictor === :constant
                X_tm = [TaylorModel3(x[i], CC(0), CC(0), CC(0), CC(0), RR(h)) for i in eachindex(x)]
            elseif predictor === :linear || iter == 1
                X_tm = [TaylorModel3(x[i], v[i], CC(0), CC(0), CC(0), RR(h)) for i in 1:length(x)]
            else
                X_tm = construct_hermite_predictor_tm(sys, x, x_prev, v, v_prev, h_prev, h)
            end

            passed, k_norm = validate_step_taylor3(sys, X_tm, t, h, Float64(r), A; rho=rho, cache=validation_cache)
            last_k_norm = k_norm

            if passed
                step_accepted = true
                accepted_steps += 1
                x_step_bound = keep_boxes ? validation_cache.X_bound : nothing
                face = _predictor_endpoint.(X_tm)
                x_new = get_mid_vec(face)
                # Recenter without dropping endpoint evaluation uncertainty.
                # The old root lies within rho*r of the mathematical predictor.
                face_error = maximum(mag_complex(face[i]-x_new[i]) for i in eachindex(face))
                propagated_r = max(r, RR(Float64(RR(r)*RR(rho) + RR(face_error),RoundUp)))
                t_old = t
                x_prev = x; v_prev = v; h_prev = h
                x = x_new; t += h
                keep_boxes && push!(tracking_boxes, _tracking_tube_path_box(sys, x_step_bound, t_old, t, r, :accepted_step; iteration=iter, step_size=Float64(h)))
                r = propagated_r

                if uses_projective_charts(sys)
                    chart_idx = _canonical_projective_chart(sys, x)
                    if chart_idx != sys.patch_idx
                        x_chart, r_chart, A_chart, transfer_success, transfer_k_norm =
                            _certified_projective_chart_transfer(sys, x, t, r, chart_idx; rho=rho)
                        last_k_norm = transfer_k_norm
                        if transfer_success
                            x = x_chart
                            r = r_chart
                            A = A_chart
                            x_prev = copy(x)
                            v_prev = compute_velocity(sys, x, t, A)
                            h_prev = h
                        end
                    end
                end

                show_progress && _print_track_progress(iter, t, h, precision(sys.CC))
                h = min(h * 2, RR(0.5))
                break
            else
                rejected_steps += 1
                if !isfinite(k_norm) || k_norm >= 0.9 * previous_rejected_k_norm
                    stagnant_rejections += 1
                else
                    stagnant_rejections = 0
                end
                previous_rejected_k_norm = k_norm
                h /= 2
                if request_precision_retry && stagnant_rejections >= precision_rejection_threshold
                    show_progress && _clear_track_progress()
                    return _track_result(
                        sys,
                        x,
                        false,
                        :precision_increase_required,
                        iter,
                        accepted_steps,
                        rejected_steps,
                        t,
                        h,
                        r,
                        last_k_norm,
                        rho,
                        "Repeated certified step validation failures suggest insufficient arithmetic precision.";
                        affine_chart_atol=affine_chart_atol,
                        input_start=user_input_start,
                        tracking_input_start=tracking_input_start,
                        tracking_refined_start=tracking_refined_start,
                        tracking_start_patch_idx=tracking_start_patch_idx,
                        initial_precision=initial_precision,
                        boxes=Any[tracking_boxes...],
                    )
                end
            end
        end

        if !step_accepted
            show_progress && _clear_track_progress()
            return _track_result(
                sys,
                x,
                false,
                :step_too_small,
                iter,
                accepted_steps,
                rejected_steps,
                t,
                h,
                r,
                last_k_norm,
                rho,
                "Step size became too small before validation succeeded.";
                affine_chart_atol=affine_chart_atol,
                input_start=user_input_start,
                tracking_input_start=tracking_input_start,
                tracking_refined_start=tracking_refined_start,
                tracking_start_patch_idx=tracking_start_patch_idx,
                initial_precision=initial_precision,
                boxes=Any[tracking_boxes...],
            )
        end
    end

    show_progress && _clear_track_progress()

    if uses_projective_charts(sys)
        chart_idx = _canonical_projective_chart(sys, x)
        if chart_idx != sys.patch_idx
            x_chart, r_chart, A_chart, transfer_success, transfer_k_norm =
                _certified_projective_chart_transfer(sys, x, t_target, r, chart_idx; rho=rho)
            last_k_norm = transfer_k_norm
            if transfer_success
                x = x_chart
                r = r_chart
                A = A_chart
            end
        end
    end

    final_status = :success
    final_message = "Path tracked successfully."
    final_success = true

    if sys.projective_coordinates
        try
            A_final = compute_preconditioner(sys, x, t_target)
            x_polished, r_polished, _, success_polish = _refine_linked(sys, x, t_target, r, A_final; initial_radius=1e-8)
            if success_polish
                x = x_polished
                r = r_polished
                keep_boxes && push!(tracking_boxes, _tracking_path_box(sys, x, t_target, r, :final_refinement; iteration=iter))
            else
                final_status = :final_refinement_failed
                final_message = "Path reached target, but final polishing failed."
                final_success = false
            end
        catch err
            final_status = :final_refinement_error
            final_message = "Path reached target, but final polishing raised an error: $(sprint(showerror, err))"
            final_success = false
        end
    else
        A_final = compute_preconditioner(sys, x, t_target)
        x_polished, r_polished, _, success_polish = _refine_linked(sys, x, t_target, r, A_final; initial_radius=1e-8)
        if success_polish
            x = x_polished
            r = r_polished
            keep_boxes && push!(tracking_boxes, _tracking_path_box(sys, x, t_target, r, :final_refinement; iteration=iter))
        else
            final_status = :final_refinement_failed
            final_message = "Path reached target, but final polishing failed."
            final_success = false
        end
    end

    if final_success && uses_projective_charts(sys)
        chart_idx = _canonical_projective_chart(sys, x)
        if chart_idx != sys.patch_idx
            x_chart, r_chart, A_chart, transfer_success, transfer_k_norm =
                _certified_projective_chart_transfer(sys, x, t_target, r, chart_idx; rho=rho)
            last_k_norm = transfer_k_norm
            if transfer_success
                x = x_chart
                r = r_chart
                x_polished, r_polished, _, success_polish = _refine_linked(sys, x, t_target, r, A_chart)
                if success_polish
                    x = x_polished
                    r = r_polished
                    keep_boxes && push!(tracking_boxes, _tracking_path_box(sys, x, t_target, r, :final_refinement; iteration=iter))
                end
            end
        end
    end

    result = _track_result(
        sys,
        x,
        final_success,
        final_status,
        iter,
        accepted_steps,
        rejected_steps,
        t,
        h,
        r,
        last_k_norm,
        rho,
        final_message;
        affine_chart_atol=affine_chart_atol,
        input_start=user_input_start,
        tracking_input_start=tracking_input_start,
        tracking_refined_start=tracking_refined_start,
        tracking_start_patch_idx=tracking_start_patch_idx,
        initial_precision=initial_precision,
        boxes=Any[tracking_boxes...],
    )
    if visualize !== false
        viz_axes = _visualization_axes(visualize, visualization_axes, visualize_options)
        viz = PathVisualization(tracking_boxes, _normalize_path_axes(viz_axes), :track_path, (; result_status = result.status))
        _maybe_export_path_visualization(
            viz,
            visualize,
            visualization_filename;
            axes=visualization_axes,
            visualize_options=visualize_options,
        )
    end
    return result
end

function _tracking_path_box(sys::SpecializedHomotopy, x, t, r, stage::Symbol; t_start=nothing, t_end=nothing, metadata...)
    unit = sys.CC(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    x_box = [xi + unit * sys.CC(r) for xi in x]
    t_box = if t_start === nothing || t_end === nothing
        sys.CC(t, sys.RR(0))
    else
        lo = Float64(t_start)
        hi = Float64(t_end)
        mid = (lo + hi) / 2
        rad = abs(hi - lo) / 2
        sys.CC(sys.RR("$mid +/- $rad"), sys.RR(0))
    end
    return PathBox(t_box, x_box, :track_path, (; stage = stage, metadata...))
end

function _tracking_tube_path_box(sys::SpecializedHomotopy, x_bound, t_start, t_end, r, stage::Symbol; metadata...)
    unit = sys.CC(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    x_box = [xi + unit * sys.CC(r) for xi in x_bound]
    lo = Float64(t_start)
    hi = Float64(t_end)
    mid = (lo + hi) / 2
    rad = abs(hi - lo) / 2
    t_box = sys.CC(sys.RR("$mid +/- $rad"), sys.RR(0))
    return PathBox(t_box, x_box, :track_path, (; stage = stage, metadata...))
end

"""
    track_path(sys::SpecializedHomotopy, x_start; kwargs...) -> TrackResult
    track_path(compiled::CompiledHomotopy, x_start; kwargs...) -> TrackResult

Track one certified path for a specialized homotopy.

The input `sys` is usually produced by [`straight_line_homotopy`](@ref) for a
direct homotopy, or by [`make_edge_system`](@ref) from a
[`CompiledHomotopy`](@ref) created with [`compile_edge_homotopy`](@ref).
For a direct homotopy created with [`compile_homotopy`](@ref), the compiled
homotopy can be passed directly; the ACB precision is inferred from `x_start`.

# Example

```julia
@variables x y;
CC = AcbField(256);
F = [x^2 + 3y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; CCRing=CC, gamma=CC(0.5, 0.5));

res = track_path(H, [CC(1), CC(-1)]; show_progress=false)
success(res)
solution(res)
evaluate_H(H, certified_region(res), CC(1))
```

# Main options

- `adaptive_precision=true`: retry failed certified tracking at higher Arb/ACB precision.
- `min_precision=53`: first precision used when adaptive precision is enabled.
- `max_precision=max(100_000, precision(sys.CC))`: largest retry precision.
- `precision_rejection_threshold=8`: with adaptive precision enabled, retry the path at higher precision after
    this many consecutive rejected steps whose Krawczyk norms do not improve significantly.
- `t_start=0.0`, `t_end=1.0`: homotopy parameter interval.
- `h_init=0.1`: initial step size.
- `rho=0.7`: Krawczyk contraction threshold.
- `predictor=:hermite`: predictor used for certified step validation. Supported
  values are `:constant`, `:linear`, and cubic `:hermite`. The first Hermite
  step uses the linear predictor because no previous node is available.
- `show_progress=false`: print accepted-step progress.
- `projective=false`: require projective chart tracking. This requires `sys` to
  have been compiled with `projective=true`.
- `affine_chart_atol=1e-10`: threshold used when deciding whether a projective
  endpoint is near infinity in the original affine chart.
- `store_boxes=:summary`: use `:full` to keep path boxes for later visualization.
- `visualize=false`: when not `false`, keep path boxes and optionally export a
  path visualization. Pass `true`, a filename, or a named tuple such as
  `(filename="path.tex", axes=(:t, 1))`.
- `visualize_options=(;)`: visualization/export options. See
  [Visualization](@ref visualization) for related export helpers.
  - `filename`: output filename for automatic export.
  - `axes`: two or three axes. Axis entries may be `:t`, an integer coordinate,
    or `(i, :real)`, `(i, :imag)`, `(i, :abs)`.
  - `show_trace`: draw stored trace points when available.
  - `projection`: for 3D TikZ output, use `:t_depth` to draw the first axis
    receding into the page.
  - `show_frame`, `show_bounds`: control the 3D frame and numeric boundary labels.
  - `axis_limits`: optional `(lows, highs)` pair fixing a common plotting range.
  - `show_parameter_guides`: project trace endpoints to a first-axis `:t` axis.

# Projective example

```julia
H_projective = straight_line_homotopy(F, G, [x, y]; CCRing=CC, projective=true);
res = track_path(H_projective, [CC(1), CC(-1)]; projective=true);
projective_solution(res)
```

# Visualization example

```julia
res = track_path(H, [CC(1), CC(-1)]; visualize=true);
path_boxes(res)
export_path_tikz(res, "path.tex"; axes=(:t, 1))
```
"""
function track_path(
    compiled::CompiledHomotopy,
    x_start_input::Vector{AcbFieldElem};
    kwargs...,
)
    if compiled.source !== nothing && compiled.source.kind != :direct
        throw(ArgumentError("track_path(compiled, x_start) is only for direct homotopies from compile_homotopy. Use make_edge_system or SpecializedHomotopy for parameterized systems."))
    end
    isempty(x_start_input) && throw(ArgumentError("x_start must contain at least one coordinate."))
    return track_path(SpecializedHomotopy(compiled, parent(x_start_input[1])), x_start_input; kwargs...)
end

function track_path(
    sys::SpecializedHomotopy,
    x_start_input::Vector{AcbFieldElem};
    adaptive_precision=true,
    min_precision=53,
    max_precision=max(100_000, precision(sys.CC)),
    precision_rejection_threshold=8,
    kwargs...,
)
    min_precision >= 53 || throw(ArgumentError("min_precision must be at least 53 bits."))
    max_precision >= min_precision || throw(ArgumentError("max_precision must be at least min_precision."))
    precision_rejection_threshold > 0 || throw(ArgumentError("precision_rejection_threshold must be positive."))

    if !adaptive_precision
        return _track_path_at_precision(sys, x_start_input; kwargs...)
    end

    current_precision = min_precision
    retryable_statuses = (
        :initial_refinement_failed,
        :refinement_failed,
        :precision_increase_required,
        :step_too_small,
        :final_refinement_failed,
        :final_refinement_error,
    )

    while true
        current_sys = system_with_precision(sys, current_precision)
        current_start = current_sys.CC.(x_start_input)
        result = _track_path_at_precision(
            current_sys,
            current_start;
            request_precision_retry=current_precision < max_precision,
            precision_rejection_threshold=precision_rejection_threshold,
            initial_precision=min_precision,
            kwargs...,
        )
        if success(result) || !(result.status in retryable_statuses) || current_precision >= max_precision
            return _result_with_field(result, sys.CC)
        end

        next_precision = min(max_precision, 2 * current_precision)
        @info "Retrying certified path tracking with higher precision" status=result.status precision=current_precision next_precision
        current_precision = next_precision
    end
end
