struct CertifiedTraceNode{T}
    t::T
    x::Vector{AcbFieldElem}
    radius::Float64
    A::Matrix{AcbFieldElem}
    v::Vector{AcbFieldElem}
end
# converting HC.jl trace points to the format needed for CHT.jl certification
# converting number types
# reverting t values from [1,0] back to [0,1]
function _trace_point_for_cht(sys::SpecializedHomotopy, point; time_map)
    return (t = time_map(point.t), x = sys.CC.(point.x))
end

function _prepare_trace_points(sys::SpecializedHomotopy, trace; time_map)
    points = [_trace_point_for_cht(sys, point; time_map = time_map) for point in trace]
    length(points) >= 2 || throw(ArgumentError("trace must contain at least two points."))

    if points[end].t < points[1].t
        reverse!(points)
    end

    for i in 1:length(points)-1
        points[i].t < points[i+1].t ||
            throw(ArgumentError("trace times must be strictly monotone after applying time_map."))
    end
    return points
end

_trace_point_radius(point) = 0.0
_trace_point_radius(point::CertifiedTraceNode) = point.radius
_trace_point_radius(point::NamedTuple) = haskey(point, :radius) ? Float64(point.radius) : 0.0

function _endpoint_enclosure_x(sys::SpecializedHomotopy, point)
    radius = _trace_point_radius(point)
    radius <= 0 && return point.x
    unit = sys.CC(sys.RR("0 +/- 1"), sys.RR("0 +/- 1"))
    return [xi + unit * sys.CC(radius) for xi in point.x]
end
