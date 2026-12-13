function _path_point_scaled(point::PathBox, axes, lows, highs, sizes)
    return Tuple(_path_scale(first(_path_axis_bounds(point, axes[i])), lows[i], highs[i], sizes[i]) for i in eachindex(axes))
end

function _path_trace_points(input, trace)
    trace !== nothing && return trace
    hasproperty(input, :visualization) && return _path_trace_points(getproperty(input, :visualization), nothing)
    input isa PathVisualization || return PathBox[]
    haskey(input.metadata, :trace_points) || return PathBox[]
    return input.metadata.trace_points
end

function _write_tikz_preamble!(io, standalone, border)
    if standalone
        println(io, "\\documentclass[tikz,border=$border]{standalone}")
        println(io, "\\usepackage{tikz}")
        println(io, "\\begin{document}")
    end
    return nothing
end

function _write_tikz_trace_2d!(io, trace_points, axes_tuple, lows, highs; width, height, trace_color)
    length(trace_points) >= 2 || return nothing
    sizes = (Float64(width), Float64(height))
    coords = String[]
    for point in trace_points
        x, y = _path_point_scaled(point, axes_tuple, lows, highs, sizes)
        push!(coords, "($x,$y)")
    end
    println(io, "\\draw[$trace_color, line width=0.55pt] ", join(coords, " -- "), ";")
    return nothing
end

function _write_tikz_2d!(io, boxes, axes_tuple, lows, highs; width, height, color, trace_points=PathBox[], show_trace=false, trace_color="black")
    println(io, "\\begin{tikzpicture}[x=1cm,y=1cm]")
    println(io, "\\draw[->] (0,0) -- ($(width + 0.35),0) node[right] {", _path_axis_label(axes_tuple[1]), "};")
    println(io, "\\draw[->] (0,0) -- (0,$(height + 0.35)) node[above] {", _path_axis_label(axes_tuple[2]), "};")
    println(io, "\\node[below left] at (0,0) {$(round(lows[1]; sigdigits=4)), $(round(lows[2]; sigdigits=4))};")
    println(io, "\\node[below] at ($width,0) {$(round(highs[1]; sigdigits=4))};")
    println(io, "\\node[left] at (0,$height) {$(round(highs[2]; sigdigits=4))};")
    println(io, "\\draw[gray!25] (0,0) grid[xstep=$(width / 8),ystep=$(height / 6)] ($width,$height);")
    for box in boxes
        x1, y1, x2, y2 = _path_rect(box, axes_tuple, lows, highs, width, height)
        println(io, "\\draw[draw=$(color)!70!black, fill=$(color)!18, line width=0.25pt, fill opacity=0.28] ($x1,$y1) rectangle ($x2,$y2);")
    end
    show_trace && _write_tikz_trace_2d!(io, trace_points, axes_tuple, lows, highs; width=width, height=height, trace_color=trace_color)
    println(io, "\\end{tikzpicture}")
    return nothing
end

function _write_tikz_cuboid!(io, bounds, color)
    (x1, x2), (y1, y2), (z1, z2) = bounds
    faces = (
        ((x1, y1, z1), (x2, y1, z1), (x2, y2, z1), (x1, y2, z1)),
        ((x1, y1, z2), (x2, y1, z2), (x2, y2, z2), (x1, y2, z2)),
        ((x1, y1, z1), (x2, y1, z1), (x2, y1, z2), (x1, y1, z2)),
        ((x2, y1, z1), (x2, y2, z1), (x2, y2, z2), (x2, y1, z2)),
        ((x1, y2, z1), (x2, y2, z1), (x2, y2, z2), (x1, y2, z2)),
        ((x1, y1, z1), (x1, y2, z1), (x1, y2, z2), (x1, y1, z2)),
    )
    for face in faces
        coords = join(("($(p[1]),$(p[2]),$(p[3]))" for p in face), " -- ")
        println(io, "\\filldraw[fill=$(color)!16, draw=$(color)!65!black, fill opacity=0.16, line width=0.2pt] $coords -- cycle;")
    end
    return nothing
end

function _write_tikz_trace_3d!(io, trace_points, axes_tuple, lows, highs; width, height, depth, trace_color)
    length(trace_points) >= 2 || return nothing
    sizes = (Float64(width), Float64(depth), Float64(height))
    coords = String[]
    for point in trace_points
        x, y, z = _path_point_scaled(point, axes_tuple, lows, highs, sizes)
        push!(coords, "($x,$y,$z)")
    end
    println(io, "\\draw[$trace_color, line width=0.55pt] ", join(coords, " -- "), ";")
    return nothing
end

function _path_tikz_3d_basis(projection)
    projection === :default && return "x={(1cm,0cm)}, y={(0.45cm,0.28cm)}, z={(0cm,1cm)}"
    projection === :t_depth && return "x={(0.45cm,0.28cm)}, y={(-1cm,0cm)}, z={(0cm,1cm)}"
    projection === :t_horizontal && return "x={(1cm,0cm)}, y={(0.45cm,-0.28cm)}, z={(0cm,1cm)}"
    throw(ArgumentError("unsupported 3D TikZ projection $projection. Use :default, :t_depth, or :t_horizontal."))
end

function _write_tikz_3d!(io, boxes, axes_tuple, lows, highs; width, height, depth, color, trace_points=PathBox[], show_trace=false, trace_color="black", projection=:default, show_frame=true, show_bounds=true, show_parameter_guides=false)
    sizes = (Float64(width), Float64(depth), Float64(height))
    println(io, "\\begin{tikzpicture}[", _path_tikz_3d_basis(projection), "]")
    println(io, "\\draw[->] (0,0,0) -- ($(sizes[1] + 0.45),0,0) node[right] {", _path_axis_label(axes_tuple[1]), "};")
    println(io, "\\draw[->] (0,0,0) -- (0,$(sizes[2] + 0.45),0) node[above right] {", _path_axis_label(axes_tuple[2]), "};")
    println(io, "\\draw[->] (0,0,0) -- (0,0,$(sizes[3] + 0.45)) node[above] {", _path_axis_label(axes_tuple[3]), "};")
    if show_bounds
        println(io, "\\node[below left] at (0,0,0) {$(round(lows[1]; sigdigits=4)), $(round(lows[2]; sigdigits=4)), $(round(lows[3]; sigdigits=4))};")
        println(io, "\\node[below] at ($(sizes[1]),0,0) {$(round(highs[1]; sigdigits=4))};")
        println(io, "\\node[right] at (0,$(sizes[2]),0) {$(round(highs[2]; sigdigits=4))};")
        println(io, "\\node[left] at (0,0,$(sizes[3])) {$(round(highs[3]; sigdigits=4))};")
    end
    if show_frame
        println(io, "\\draw[gray!25] (0,0,0) -- ($(sizes[1]),0,0) -- ($(sizes[1]),$(sizes[2]),0) -- (0,$(sizes[2]),0) -- cycle;")
        println(io, "\\draw[gray!20] (0,0,0) -- (0,0,$(sizes[3]));")
        println(io, "\\draw[gray!20] ($(sizes[1]),0,0) -- ($(sizes[1]),0,$(sizes[3]));")
        println(io, "\\draw[gray!20] (0,$(sizes[2]),0) -- (0,$(sizes[2]),$(sizes[3]));")
        println(io, "\\draw[gray!20] ($(sizes[1]),$(sizes[2]),0) -- ($(sizes[1]),$(sizes[2]),$(sizes[3]));")
    end
    for box in boxes
        bounds = _path_box_scaled_bounds(box, axes_tuple, lows, highs, sizes)
        _write_tikz_cuboid!(io, bounds, color)
    end
    show_trace && _write_tikz_trace_3d!(io, trace_points, axes_tuple, lows, highs; width=width, height=height, depth=depth, trace_color=trace_color)
    if show_parameter_guides
        axes_tuple[1] === :t || throw(ArgumentError("show_parameter_guides requires :t as the first axis."))
        length(trace_points) >= 2 || throw(ArgumentError("show_parameter_guides requires at least two trace points."))
        start_point = _path_point_scaled(first(trace_points), axes_tuple, lows, highs, sizes)
        end_point = _path_point_scaled(last(trace_points), axes_tuple, lows, highs, sizes)
        println(io, "\\draw[gray!70, densely dashed, line width=0.4pt] ($(start_point[1]),$(start_point[2]),$(start_point[3])) -- ($(start_point[1]),$(start_point[2]),0) -- ($(start_point[1]),0,0);")
        println(io, "\\draw[gray!70, densely dashed, line width=0.4pt] ($(end_point[1]),$(end_point[2]),$(end_point[3])) -- ($(end_point[1]),$(end_point[2]),0) -- ($(end_point[1]),0,0);")
        start_t = first(_path_axis_bounds(first(trace_points), :t))
        end_t = first(_path_axis_bounds(last(trace_points), :t))
        println(io, "\\node[below right] at ($(start_point[1]),0,0) {\$t_0=$(round(start_t; sigdigits=4))\$};")
        println(io, "\\node[below left] at ($(end_point[1]),0,0) {\$t_1=$(round(end_t; sigdigits=4))\$};")
    end
    println(io, "\\end{tikzpicture}")
    return nothing
end


"""
    export_path_tikz(input, filename; kwargs...) -> filename

Export path boxes to a TikZ file.

`input` may be a [`PathVisualization`](@ref), [`TrackResult`](@ref),
`PosterioriPathResult`, or a vector of [`PathBox`](@ref)s.

# Options

- `axes=nothing`: two or three axes. Axis entries may be `:t`, an integer
  coordinate index, or `(i, :real)`, `(i, :imag)`, `(i, :abs)`.
- `show_trace=false`: draw numerical trace points when available.
- `axis_limits=nothing`: optionally supply `(lows, highs)` to use fixed limits
  across multiple exported panels.
- `show_parameter_guides=false`: in 3D with `:t` as the first axis, project the
  trace endpoints to the parameter axis and label them as `t_0` and `t_1`.

# Example

```julia
@variables x y;
CC = AcbField(128);
F = [x^2 + y - 2, y^2 + x - 2];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; CCRing=CC, gamma=CC(1, 1));
res = track_path(H, [CC(1), CC(1)]; visualize=true);
filename = tempname() * ".tex";
export_path_tikz(res, filename; axes=(:t, 1)) == filename
```
"""
function export_path_tikz(
    input,
    filename::AbstractString;
    axes=nothing,
    width=12.0,
    height=7.0,
    depth=6.0,
    color="blue",
    standalone=true,
    border="4pt",
    show_trace=false,
    trace=nothing,
    trace_color="black",
    projection=:default,
    show_frame=true,
    show_bounds=true,
    axis_limits=nothing,
    show_parameter_guides=false,
)
    boxes = _path_export_boxes(_as_path_boxes(input))
    isempty(boxes) && throw(ArgumentError("no path boxes available to visualize. Run with store_boxes=:full or visualize=true."))
    trace_points = PathBox[_path_trace_points(input, trace)...]
    all_boxes = show_trace ? PathBox[boxes; trace_points] : boxes
    axes_tuple = _normalize_path_axes(axes)
    length(axes_tuple) in (2, 3) || throw(ArgumentError("TikZ path export expects two or three axes."))
    lows, highs = if axis_limits === nothing
        _path_axis_bbox(all_boxes, axes_tuple)
    else
        length(axis_limits) == 2 || throw(ArgumentError("axis_limits must be a (lows, highs) pair."))
        axis_lows, axis_highs = Float64.(axis_limits[1]), Float64.(axis_limits[2])
        length(axis_lows) == length(axes_tuple) == length(axis_highs) ||
            throw(DimensionMismatch("axis_limits must provide one lower and upper bound per axis."))
        all(axis_lows .< axis_highs) || throw(ArgumentError("each axis lower bound must be smaller than its upper bound."))
        axis_lows, axis_highs
    end
    open(filename, "w") do io
        _write_tikz_preamble!(io, standalone, border)
        if length(axes_tuple) == 2
            _write_tikz_2d!(
                io,
                boxes,
                axes_tuple,
                lows,
                highs;
                width=width,
                height=height,
                color=color,
                trace_points=trace_points,
                show_trace=show_trace,
                trace_color=trace_color,
            )
        else
            _write_tikz_3d!(
                io,
                boxes,
                axes_tuple,
                lows,
                highs;
                width=width,
                height=height,
                depth=depth,
                color=color,
                trace_points=trace_points,
                show_trace=show_trace,
                trace_color=trace_color,
                projection=projection,
                show_frame=show_frame,
                show_bounds=show_bounds,
                show_parameter_guides=show_parameter_guides,
            )
        end
        standalone && println(io, "\\end{document}")
    end
    return filename
end
