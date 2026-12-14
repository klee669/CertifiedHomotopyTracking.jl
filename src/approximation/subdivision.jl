function _local_box(variety::AlgebraicVarietySystem, center, frame::VarietyFrame, tangent_radius, normal_radius)
    sys = variety.system
    u_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.dim)
    w_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.rank)
    center_vec = _as_acb_vector(sys.CC, center)
    tangent_part = frame.dim == 0 ? fill(sys.CC(0), length(center_vec)) : frame.tangent * (sys.CC(tangent_radius) .* u_box)
    normal_part = frame.rank == 0 ? fill(sys.CC(0), length(center_vec)) : frame.normal * (sys.CC(normal_radius) .* w_box)
    return center_vec + tangent_part + normal_part
end

function _local_box(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_offsets::AbstractVector,
    tangent_radii::AbstractVector,
    normal_radius,
)
    sys = variety.system
    length(tangent_offsets) == frame.dim || throw(DimensionMismatch("tangent_offsets length must match the variety dimension."))
    length(tangent_radii) == frame.dim || throw(DimensionMismatch("tangent_radii length must match the variety dimension."))
    u_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.dim)
    w_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.rank)
    center_vec = _as_acb_vector(sys.CC, center)
    tangent_coords = AcbFieldElem[sys.CC(tangent_offsets[i]) + sys.CC(tangent_radii[i]) * u_box[i] for i in 1:frame.dim]
    tangent_part = frame.dim == 0 ? fill(sys.CC(0), length(center_vec)) : frame.tangent * tangent_coords
    normal_part = frame.rank == 0 ? fill(sys.CC(0), length(center_vec)) : frame.normal * (sys.CC(normal_radius) .* w_box)
    return center_vec + tangent_part + normal_part
end

function _tangent_box(variety::AlgebraicVarietySystem, center, frame::VarietyFrame, tangent_radius)
    sys = variety.system
    u_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.dim)
    center_vec = _as_acb_vector(sys.CC, center)
    tangent_part = frame.dim == 0 ? fill(sys.CC(0), length(center_vec)) : frame.tangent * (sys.CC(tangent_radius) .* u_box)
    return center_vec + tangent_part
end

function _tangent_box(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_offsets::AbstractVector,
    tangent_radii::AbstractVector,
)
    sys = variety.system
    length(tangent_offsets) == frame.dim || throw(DimensionMismatch("tangent_offsets length must match the variety dimension."))
    length(tangent_radii) == frame.dim || throw(DimensionMismatch("tangent_radii length must match the variety dimension."))
    u_box = _acb_unit_box_vector(sys.CC, sys.RR, frame.dim)
    center_vec = _as_acb_vector(sys.CC, center)
    tangent_coords = AcbFieldElem[sys.CC(tangent_offsets[i]) + sys.CC(tangent_radii[i]) * u_box[i] for i in 1:frame.dim]
    tangent_part = frame.dim == 0 ? fill(sys.CC(0), length(center_vec)) : frame.tangent * tangent_coords
    return center_vec + tangent_part
end

function _zero_tangent_data(frame::VarietyFrame)
    return zeros(Float64, frame.dim), zeros(Float64, frame.dim)
end

function _symmetric_tangent_data(frame::VarietyFrame, tangent_radius)
    return zeros(Float64, frame.dim), fill(Float64(tangent_radius), frame.dim)
end

function _step_tangent_data(frame::VarietyFrame, h, direction_index, direction_sign)
    h_float = Float64(h)
    if frame.dim == 0
        return Float64[], Float64[]
    elseif direction_index === nothing
        return _symmetric_tangent_data(frame, h_float)
    else
        idx = Int(direction_index)
        1 <= idx <= frame.dim || throw(ArgumentError("direction_index must be between 1 and the variety dimension."))
        offsets = zeros(Float64, frame.dim)
        radii = fill(h_float / 2, frame.dim)
        offsets[idx] = direction_sign * h_float / 2
        return offsets, radii
    end
end

function _tangent_midpoint(anchor, frame::VarietyFrame, tangent_offsets::AbstractVector)
    if frame.dim == 0
        return get_mid_vec(anchor)
    end
    return get_mid_vec(anchor + frame.tangent * AcbFieldElem[parent(anchor[1])(offset) for offset in tangent_offsets])
end

function krawczyk_test(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_radius,
    normal_radius;
    rho=7/8,
)
    sys = variety.system
    frame.rank == 0 && return true, 0.0
    normal_radius > 0 || throw(ArgumentError("normal_radius must be positive."))

    tangent_offsets, tangent_radii = _symmetric_tangent_data(frame, tangent_radius)
    return krawczyk_test(variety, center, frame, tangent_offsets, tangent_radii, normal_radius; rho=rho)
end

"""
    krawczyk_operator(variety, center, frame, tangent_radius, normal_radius)
    krawczyk_operator(variety, center, frame, tangent_offsets, tangent_radii, normal_radius)

Return the compressed normal Krawczyk operator used by the variety
[`krawczyk_test`](@ref). Its infinity norm is the reported Krawczyk norm.
"""
function krawczyk_operator(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_radius,
    normal_radius,
)
    tangent_offsets, tangent_radii = _symmetric_tangent_data(frame, tangent_radius)
    return krawczyk_operator(variety, center, frame, tangent_offsets, tangent_radii, normal_radius)
end

function krawczyk_operator(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_offsets::AbstractVector,
    tangent_radii::AbstractVector,
    normal_radius,
)
    sys = variety.system
    frame.rank == 0 && return AcbFieldElem[]
    normal_radius > 0 || throw(ArgumentError("normal_radius must be positive."))

    tangent_box = _tangent_box(variety, center, frame, tangent_offsets, tangent_radii)
    full_box = _local_box(variety, center, frame, tangent_offsets, tangent_radii, normal_radius)
    F_tangent = transpose(frame.equation_basis) * evaluate_system(variety, tangent_box)
    J_full = transpose(frame.equation_basis) * jacobian_system(variety, full_box)
    B = _acb_unit_box_vector(sys.CC, sys.RR, frame.rank)
    I = _acb_identity_matrix(sys.CC, frame.rank)

    term1 = -(frame.preconditioner * F_tangent) ./ sys.CC(normal_radius)
    term2 = (I - frame.preconditioner * J_full * frame.normal) * B
    return term1 + term2
end

function krawczyk_test(
    variety::AlgebraicVarietySystem,
    center,
    frame::VarietyFrame,
    tangent_offsets::AbstractVector,
    tangent_radii::AbstractVector,
    normal_radius;
    rho=7/8,
)
    frame.rank == 0 && return true, 0.0
    normal_radius > 0 || throw(ArgumentError("normal_radius must be positive."))

    K = krawczyk_operator(variety, center, frame, tangent_offsets, tangent_radii, normal_radius)
    k_norm = norm_inf(K)
    return k_norm < Float64(rho), k_norm
end

function _normal_newton_step(variety::AlgebraicVarietySystem, x, frame::VarietyFrame)
    frame.rank == 0 && return _as_acb_vector(variety.system.CC, x)
    F_compressed = transpose(frame.equation_basis) * evaluate_system(variety, x)
    delta_w = -(frame.preconditioner * F_compressed)
    return _as_acb_vector(variety.system.CC, x) + frame.normal * delta_w
end

function _compressed_residual_norm(variety::AlgebraicVarietySystem, x, frame::VarietyFrame)
    frame.rank == 0 && return 0.0
    F_compressed = transpose(frame.equation_basis) * evaluate_system(variety, x)
    return norm_inf(F_compressed)
end

function _polish_variety_center(variety::AlgebraicVarietySystem, x; rank_tol, newton_tol, max_newton_steps)
    y = get_mid_vec(_as_acb_vector(variety.system.CC, x))
    frame = local_tangent_normal_frame(variety, y; rank_tol=rank_tol)
    for _ in 1:max_newton_steps
        _compressed_residual_norm(variety, y, frame) <= newton_tol && return y, frame, true
        y_next = get_mid_vec(_normal_newton_step(variety, y, frame))
        frame_next = local_tangent_normal_frame(variety, y_next; rank_tol=rank_tol)
        if norm_inf(y_next - y) <= newton_tol
            return y_next, frame_next, true
        end
        y, frame = y_next, frame_next
    end
    return y, frame, _compressed_residual_norm(variety, y, frame) <= newton_tol
end

function _variety_distance(x::AbstractVector{AcbFieldElem}, y::AbstractVector{AcbFieldElem})
    length(x) == length(y) || throw(DimensionMismatch("Cannot compare points with different dimensions."))
    isempty(x) && return 0.0
    return maximum(abs(convert_to_double_int(x[i]) - convert_to_double_int(y[i])) for i in eachindex(x))
end

function _is_near_existing_box(x, boxes::AbstractVector{VarietyBox}; overlap_factor)
    for box in boxes
        base_radius = box.frame.dim == 0 ? box.normal_radius : box.tangent_radius
        threshold = overlap_factor * base_radius
        _variety_distance(x, box.center) <= threshold && return true
    end
    return false
end

function _neighbor_candidates(box::VarietyBox; facet_anchor_scale)
    candidates = NamedTuple{(:anchor, :direction_index, :direction_sign), Tuple{Vector{AcbFieldElem}, Union{Nothing, Int}, Int}}[]
    box.frame.dim == 0 && return candidates
    step = box.tangent_radius * facet_anchor_scale
    for i in 1:box.frame.dim
        tangent_direction = box.frame.tangent[:, i]
        push!(candidates, (anchor=get_mid_vec(box.center + step .* tangent_direction), direction_index=i, direction_sign=1))
        push!(candidates, (anchor=get_mid_vec(box.center - step .* tangent_direction), direction_index=i, direction_sign=-1))
    end
    return candidates
end
