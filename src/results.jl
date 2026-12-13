export TrackResult, PosterioriPathResult, solution, certified_region, approximate_solution,
       projective_solution, near_infinity, input_start, refined_start

abstract type AbstractPathResult end

"""Certified direct path. A failed path has no certified target, even after a successful prefix."""
struct TrackResult <: AbstractPathResult
    root::Vector{AcbFieldElem}
    projective_root::Vector{AcbFieldElem}
    input_start::Vector{AcbFieldElem}
    start_region::Vector{AcbFieldElem}
    refined_start::Vector{AcbFieldElem}
    success::Bool
    status::Symbol
    accepted_steps::Int
    rejected_steps::Int
    final_t::Float64
    final_h::Float64
    final_radius::Float64
    final_krawczyk_norm::Float64
    patch_idx::Int
    initial_precision::Int
    final_precision::Int
    statistics::NamedTuple
    boxes::Vector{PathBox}
end

Base.success(r::TrackResult) = r.success
solution(r::TrackResult) = convert_to_double_int.(r.root)
certified_region(r::TrackResult) = copy(r.root)
projective_solution(r::TrackResult) = copy(r.projective_root)
input_start(r::TrackResult) = copy(r.input_start)
refined_start(r::TrackResult) = copy(r.refined_start)
near_infinity(r::TrackResult) = !isempty(r.projective_root) && isempty(r.root)
approximate_solution(r::AbstractPathResult; digits=8) = round.(solution(r); digits)
Base.iterate(r::TrackResult, i=1) = i == 1 ? (r.root,2) : i == 2 ? (r.success,3) : nothing
Base.show(io::IO, r::TrackResult) = print(io, "TrackResult(status=", r.status,
    ", steps=", r.accepted_steps, ", precision=", r.final_precision, ", t=", r.final_t, ")")

"""
    PosterioriPathResult

Property-forwarding result wrapper returned by [`certify_posteriori`](@ref).

Access fields with dot syntax, for example `cert.success`, `cert.total_boxes`,
`cert.max_depth`, `cert.failed_segments`, and `cert.hc_trace`.
"""
struct PosterioriPathResult <: AbstractPathResult
    data::NamedTuple
end

function Base.getproperty(result::PosterioriPathResult, name::Symbol)
    name === :statistics && return getfield(result, :data).counts
    name === :data && return getfield(result, :data)
    return getproperty(getfield(result, :data), name)
end

Base.propertynames(result::PosterioriPathResult; private::Bool = false) =
    private ? (:data, :statistics, propertynames(getfield(result, :data))...) : (:statistics, propertynames(getfield(result, :data))...)
Base.haskey(result::PosterioriPathResult, key::Symbol) = haskey(getfield(result, :data), key)
Base.keys(result::PosterioriPathResult) = keys(getfield(result, :data))
Base.getindex(result::PosterioriPathResult, key::Symbol) = getproperty(result, key)
Base.success(result::PosterioriPathResult) = result.success


"""
    certified_region(cert::PosterioriPathResult)

Return the certified endpoint region obtained by a posteriori certification.

This is the Moore-refined endpoint box for the final trace node, stored as an
ACB vector. For projective a posteriori certification, the endpoint box is
converted back to the original affine coordinates when possible.
"""
certified_region(cert::PosterioriPathResult) = copy(cert.endpoint_region)

"""
    solution(cert::PosterioriPathResult)

Return a `Vector{ComplexF64}` obtained from the midpoint of the certified
endpoint region [`certified_region`](@ref).
"""
solution(cert::PosterioriPathResult) = convert_to_double_int.(certified_region(cert))

function Base.show(io::IO, result::PosterioriPathResult)
    data = getfield(result, :data)
    success = get(data, :success, missing)
    method = get(data, :method, missing)
    total_boxes = get(data, :total_boxes, missing)
    original_segments = get(data, :original_segments, missing)
    max_depth = get(data, :max_depth, missing)
    failed_count = haskey(data, :failed_segments) ? length(data.failed_segments) : missing
    trace_points = haskey(data, :hc_trace) && haskey(data.hc_trace, :trace) ? length(data.hc_trace.trace) : missing
    hc_status = haskey(data, :hc_trace) && haskey(data.hc_trace, :status) ? data.hc_trace.status : missing

    print(io, "PosterioriPathResult(")
    print(io, "success=", success)
    print(io, ", method=", method)
    print(io, ", trace_points=", trace_points)
    print(io, ", original_segments=", original_segments)
    print(io, ", boxes=", total_boxes)
    print(io, ", failed=", failed_count)
    print(io, ", max_depth=", max_depth)
    print(io, ", hc_status=", hc_status)
    print(io, ")")
end

Base.show(io::IO, ::MIME"text/plain", result::PosterioriPathResult) = show(io, result)
