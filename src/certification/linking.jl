function _tracking_coordinates(sys::SpecializedHomotopy, x::Vector{AcbFieldElem})
    if uses_projective_charts(sys)
        if length(x) == sys.compiled.n_vars - 1
            return copy(x)
        elseif length(x) == sys.compiled.n_vars
            return _projective_to_chart_coordinates(sys, x, sys.patch_idx)
        end
    elseif has_projective_patch(sys) && length(x) == length(sys.patch_vector) - 1
        return lift_to_patch(x, collect(sys.patch_vector))
    elseif sys.projective_coordinates && !has_projective_patch(sys) && sys.compiled.n_vars != 0 && length(x) == sys.compiled.n_vars - 1
        return [sys.CC(1); x]
    end
    return copy(x)
end

function _enclosing_center_radius(x::Vector{AcbFieldElem}, y::Vector{AcbFieldElem}; inflate=1.1, min_radius=1e-12)
    length(x) == length(y) || throw(DimensionMismatch("Cannot compare roots with different dimensions."))
    c = get_mid_vec((get_mid_vec(x) .+ get_mid_vec(y)) ./ 2)
    return c, _enclosing_radius_about(c, x, y; inflate=inflate, min_radius=min_radius)
end

function _enclosing_radius_about(center::Vector{AcbFieldElem}, xs::Vector{AcbFieldElem}...; inflate=1.1, min_radius=1e-12)
    r = min_radius
    for x in xs
        length(center) == length(x) || throw(DimensionMismatch("Cannot compare roots with different dimensions."))
        for i in eachindex(center)
            distance = _box_norm(x[i] - center[i])
            r = max(r, distance, inflate * distance)
        end
    end
    return r
end

function _krawczyk_same_on_hull(sys::SpecializedHomotopy, x::Vector{AcbFieldElem}, y::Vector{AcbFieldElem}, t; rho, inflate, min_radius)
    center, radius = _enclosing_center_radius(x, y; inflate=inflate, min_radius=min_radius)
    A = compute_preconditioner(sys, center, t)
    passed, k_norm = krawczyk_test(sys, center, t, radius, A; rho=rho)
    return passed, k_norm, radius
end

function _krawczyk_same_at_center(sys::SpecializedHomotopy, center::Vector{AcbFieldElem}, x::Vector{AcbFieldElem}, y::Vector{AcbFieldElem}, t; rho, inflate, min_radius)
    radius = _enclosing_radius_about(center, x, y; inflate=inflate, min_radius=min_radius)
    A = compute_preconditioner(sys, center, t)
    passed, k_norm = krawczyk_test(sys, center, t, radius, A; rho=rho)
    return passed, k_norm, radius
end

function _polish_for_root_comparison(sys::SpecializedHomotopy, x::Vector{AcbFieldElem}, t; radius=1e-8)
    center = get_mid_vec(x)
    A = compute_preconditioner(sys, center, t)
    polished, _, _, success = refine_moore_box(sys, center, t, radius, A)
    return success ? get_mid_vec(polished) : center, success
end

"""
    same_root_krawczyk(sys, x, y; t=1.0, rho=0.7, inflate=1.1, min_radius=1e-12)

Try to certify that `x` and `y` represent the same root of `sys` at parameter
value `t`.

Returns `(status, k_norm, radius)` where `status` is `:same` or `:unknown`.
The comparison box must enclose both inputs: `inflate >= 1`, `min_radius > 0`.
"""
function same_root_krawczyk(
    sys::SpecializedHomotopy,
    x::Vector{AcbFieldElem},
    y::Vector{AcbFieldElem};
    t=1.0,
    rho=0.7,
    inflate=1.1,
    min_radius=1e-12,
)
    _check_krawczyk_threshold(rho)
    _check_krawczyk_radius(min_radius)
    isfinite(inflate) && inflate >= 1 ||
        throw(ArgumentError("inflate must be finite and at least 1."))
    x_tracking = _tracking_coordinates(sys, x)
    y_tracking = _tracking_coordinates(sys, y)

    try
        k_norm = Inf
        radius = Inf
        radius_floors = (min_radius, max(min_radius, 1e-10), max(min_radius, 1e-8))
        for radius_floor in radius_floors
            passed, k_norm, radius = _krawczyk_same_on_hull(sys, x_tracking, y_tracking, t; rho=rho, inflate=inflate, min_radius=radius_floor)
            passed && return :same, k_norm, radius
        end

        x_polished, x_success = _polish_for_root_comparison(sys, x_tracking, t)
        y_polished, y_success = _polish_for_root_comparison(sys, y_tracking, t)
        if x_success || y_success
            centers = (
                get_mid_vec((x_polished .+ y_polished) ./ 2),
                x_polished,
                y_polished,
            )
            for radius_floor in radius_floors
                for center in centers
                    passed, k_norm, radius = _krawczyk_same_at_center(sys, center, x_tracking, y_tracking, t; rho=rho, inflate=inflate, min_radius=radius_floor)
                    passed && return :same, k_norm, radius
                end
            end
        end

        return :unknown, k_norm, radius
    catch
        return :unknown, Inf, Inf
    end
end

"""
    search_point_certified(sys, res, pool; t=1.0, rho=0.7, inflate=1.1, min_radius=1e-12)

Search for `res` in `pool` using [`same_root_krawczyk`](@ref). Returns the
matching index or `nothing`.

This is the pool-search wrapper around [`same_root_krawczyk`](@ref): it tests
`res` against each candidate and returns the first certified match.
"""
function search_point_certified(
    sys::SpecializedHomotopy,
    res::Vector{AcbFieldElem},
    pool::Vector{Vector{AcbFieldElem}};
    t=1.0,
    rho=0.7,
    inflate=1.1,
    min_radius=1e-12,
)
    for (idx, sol) in enumerate(pool)
        status, _, _ = same_root_krawczyk(sys, res, sol; t=t, rho=rho, inflate=inflate, min_radius=min_radius)
        status == :same && return idx
    end
    return nothing
end
