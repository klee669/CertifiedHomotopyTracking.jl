export PathBox, PathVisualization, path_boxes, export_path_tikz, export_path_obj

"""
    PathBox

One certified path box used for path visualization.

Fields:

- `t`: certified time interval.
- `x`: certified coordinate boxes.
- `source`: producer such as `:track_path` or `:posteriori`.
- `metadata`: additional stage/certification metadata.
"""
struct PathBox
    t::AcbFieldElem
    x::Vector{AcbFieldElem}
    source::Symbol
    metadata::NamedTuple
end

"""
    PathVisualization

Collection of [`PathBox`](@ref)s together with axis choices and metadata.

Objects of this type can be exported with [`export_path_tikz`](@ref) or
[`export_path_obj`](@ref).
"""
struct PathVisualization
    boxes::Vector{PathBox}
    axes::Tuple
    source::Symbol
    metadata::NamedTuple
end

path_boxes(viz::PathVisualization) = viz.boxes

function _path_box_with_field(box::PathBox, CC::AcbField)
    isempty(box.x) && return box
    parent(box.x[1]) === CC && return box
    return PathBox(CC(box.t), _convert_acb_vector(CC, box.x), box.source, box.metadata)
end
_path_box_with_field(box, ::AcbField) = box

function _normalize_path_axes(axes)
    axes === nothing && return (:t, 1)
    axes isa Tuple && return axes
    axes isa AbstractVector && return Tuple(axes)
    return (axes,)
end

function _path_axis_label(axis)
    axis === :t && return "\$t\$"
    axis isa Integer && return "\$\\mathrm{Re}(x_{$(Int(axis))})\$"
    axis isa Symbol && return String(axis)
    if axis isa Tuple && length(axis) == 2
        a, b = axis
        if a isa Integer
            part = b === :imag || b === :im ? "Im" : b === :abs ? "abs" : "Re"
            part == "abs" && return "\$|x_{$(Int(a))}|\$"
            return "\$\\mathrm{$part}(x_{$(Int(a))})\$"
        elseif b isa Integer
            part = a === :imag || a === :im ? "Im" : a === :abs ? "abs" : "Re"
            part == "abs" && return "\$|x_{$(Int(b))}|\$"
            return "\$\\mathrm{$part}(x_{$(Int(b))})\$"
        end
    end
    return string(axis)
end

function _path_axis_value(box::PathBox, axis)
    axis === :t && return box.t
    if axis isa Integer
        return real(box.x[Int(axis)])
    elseif axis isa Tuple && length(axis) == 2
        a, b = axis
        if a isa Integer
            1 <= Int(a) <= length(box.x) || throw(BoundsError(box.x, Int(a)))
            b === :imag || b === :im ? (return imag(box.x[Int(a)])) : nothing
            b === :abs && return abs(convert_to_double_int(box.x[Int(a)]))
            return real(box.x[Int(a)])
        elseif b isa Integer
            1 <= Int(b) <= length(box.x) || throw(BoundsError(box.x, Int(b)))
            a === :imag || a === :im ? (return imag(box.x[Int(b)])) : nothing
            a === :abs && return abs(convert_to_double_int(box.x[Int(b)]))
            return real(box.x[Int(b)])
        end
    end
    throw(ArgumentError("unsupported path visualization axis $axis. Use :t, an integer coordinate, or (i, :real/:imag)."))
end

_path_box_stage(box::PathBox) = haskey(box.metadata, :stage) ? box.metadata.stage : missing
_is_track_node_box(box::PathBox) =
    box.source === :track_path && _path_box_stage(box) in (:initial_refinement, :refinement, :final_refinement)

function _path_export_boxes(boxes)
    return PathBox[box for box in boxes if !_is_track_node_box(box)]
end

function _real_interval_bounds(value)
    value isa Real && return Float64(value), Float64(value)
    value isa Complex && return Float64(real(value)), Float64(real(value))
    a = value isa AcbFieldElem ? real(value) : value
    mid = Float64(Nemo.midpoint(a))
    rad = Float64(Nemo.radius(a))
    return mid - rad, mid + rad
end

function _path_axis_bounds(box::PathBox, axis)
    value = _path_axis_value(box, axis)
    value isa Real && return Float64(value), Float64(value)
    return _real_interval_bounds(value)
end

function _path_axis_bbox(boxes, axes)
    lows = fill(Inf, length(axes))
    highs = fill(-Inf, length(axes))
    for box in boxes
        for (i, axis) in enumerate(axes)
            lo, hi = _path_axis_bounds(box, axis)
            lows[i] = min(lows[i], lo)
            highs[i] = max(highs[i], hi)
        end
    end
    for i in eachindex(lows)
        if !isfinite(lows[i]) || !isfinite(highs[i])
            lows[i], highs[i] = 0.0, 1.0
        elseif lows[i] == highs[i]
            delta = max(1e-6, abs(lows[i]) * 1e-6)
            lows[i] -= delta
            highs[i] += delta
        end
    end
    return lows, highs
end

_path_scale(v, lo, hi, size) = size * (Float64(v) - lo) / (hi - lo)

function _path_rect(box::PathBox, axes, lows, highs, width, height)
    xlo, xhi = _path_axis_bounds(box, axes[1])
    ylo, yhi = _path_axis_bounds(box, axes[2])
    return (
        _path_scale(xlo, lows[1], highs[1], width),
        _path_scale(ylo, lows[2], highs[2], height),
        _path_scale(xhi, lows[1], highs[1], width),
        _path_scale(yhi, lows[2], highs[2], height),
    )
end

function _path_box_scaled_bounds(box::PathBox, axes, lows, highs, sizes)
    bounds = Tuple{Float64,Float64}[]
    for (i, axis) in enumerate(axes)
        lo, hi = _path_axis_bounds(box, axis)
        push!(
            bounds,
            (
                _path_scale(lo, lows[i], highs[i], sizes[i]),
                _path_scale(hi, lows[i], highs[i], sizes[i]),
            ),
        )
    end
    return bounds
end

function _as_path_boxes(input)
    input isa PathVisualization && return input.boxes
    input isa AbstractVector{PathBox} && return collect(input)
    hasproperty(input, :path_boxes) && return _as_path_boxes(getproperty(input, :path_boxes))
    if input isa AbstractVector
        return PathBox[box for box in input if box isa PathBox]
    end
    hasproperty(input, :boxes) && return _as_path_boxes(getproperty(input, :boxes))
    throw(ArgumentError("expected PathVisualization, TrackResult, PosterioriPathResult, or a vector of PathBox objects."))
end

"""
    path_boxes(input)

Extract path visualization boxes from a [`PathVisualization`](@ref),
[`TrackResult`](@ref), `PosterioriPathResult`, or a compatible object.

For `track_path`, boxes are stored when `store_boxes=true` (or `:full`) or
`visualize !== false`.
"""
path_boxes(input) = _as_path_boxes(input)
_visualization_option(options, key::Symbol, default=nothing) =
    options isa NamedTuple && haskey(options, key) ? getproperty(options, key) : default

function _visualization_output_path(visualize, filename, options)
    filename !== nothing && return String(filename)
    opt_filename = _visualization_option(options, :filename)
    opt_filename !== nothing && return String(opt_filename)
    visualize isa AbstractString && return String(visualize)
    visualize isa NamedTuple && haskey(visualize, :filename) && return String(visualize.filename)
    return nothing
end

function _visualization_axes(visualize, axes, options)
    axes !== nothing && return axes
    opt_axes = _visualization_option(options, :axes)
    opt_axes !== nothing && return opt_axes
    visualize isa NamedTuple && haskey(visualize, :axes) && return visualize.axes
    return nothing
end

function _visualization_format(path)
    path === nothing && return :none
    lower = lowercase(path)
    endswith(lower, ".obj") && return :obj
    return :tikz
end

function _visualization_show_trace(visualize, show_trace, options)
    show_trace !== nothing && return show_trace
    opt_show_trace = _visualization_option(options, :show_trace)
    opt_show_trace !== nothing && return Bool(opt_show_trace)
    visualize isa NamedTuple && haskey(visualize, :show_trace) && return Bool(visualize.show_trace)
    return false
end

function _maybe_export_path_visualization(
    viz::PathVisualization,
    visualize,
    filename;
    axes=nothing,
    show_trace=nothing,
    visualize_options=(;),
)
    path = _visualization_output_path(visualize, filename, visualize_options)
    path === nothing && return viz
    export_axes = _visualization_axes(visualize, axes, visualize_options)
    if _visualization_format(path) === :obj
        export_path_obj(viz, path; axes = export_axes === nothing ? (:t, 1, (1, :imag)) : export_axes)
    else
        export_path_tikz(
            viz,
            path;
            axes = export_axes,
            width = _visualization_option(visualize_options, :width, 12.0),
            height = _visualization_option(visualize_options, :height, 7.0),
            depth = _visualization_option(visualize_options, :depth, 6.0),
            color = _visualization_option(visualize_options, :color, "blue"),
            tspan = _visualization_option(visualize_options, :tspan),
            geometry = _visualization_option(visualize_options, :geometry, :auto),
            standalone = _visualization_option(visualize_options, :standalone, true),
            border = _visualization_option(visualize_options, :border, "4pt"),
            show_trace = _visualization_show_trace(visualize, show_trace, visualize_options),
            connect_trace = _visualization_option(visualize_options, :connect_trace,
                _visualization_option(visualize, :connect_trace, false)),
            trace_color = _visualization_option(visualize_options, :trace_color, "black"),
            projection = _visualization_option(visualize_options, :projection, :default),
            show_frame = _visualization_option(visualize_options, :show_frame, true),
            show_bounds = _visualization_option(visualize_options, :show_bounds, true),
            axis_limits = _visualization_option(visualize_options, :axis_limits),
            show_parameter_guides = _visualization_option(visualize_options, :show_parameter_guides, false),
        )
    end
    return viz
end
