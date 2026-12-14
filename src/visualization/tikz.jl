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

# Window intersections belong to the dashed interpolant, never to the HC samples.
_trace_time(p) = Float64(real(p.t))

function _trace_window(points, span, connect)
    time = _trace_time
    result = PathBox[]
    for (i, p) in pairs(points)
        if connect && i > 1
            q = points[i-1]
            for t in span
                time(q) < t < time(p) || continue
                u = (t-time(q))/(time(p)-time(q))
                x = [(1-u)*a + u*b for (a,b) in zip(q.x,p.x)]
                push!(result, PathBox(parent(p.t)(t), x, :interpolated, (;)))
            end
        end
        span[1] <= time(p) <= span[2] && push!(result, p)
    end
    return result
end

function _write_tikz_preamble!(io, standalone, border)
    if standalone
        println(io, "\\documentclass[tikz,border=$border]{standalone}")
        println(io, "\\usepackage{tikz}")
        println(io, "\\begin{document}")
    end
    return nothing
end

function _write_tikz_trace!(io, points, axes, lows, highs, sizes, color, connect)
    coords = map(points) do p
        xy = _path_point_scaled(p, axes, lows, highs, sizes)
        "(" * join(round.(xy; digits=9), ",") * ")"
    end
    if connect && length(coords) >= 2
        println(io, "\\draw[$color, densely dotted, line width=0.55pt] ", join(coords, " -- "), ";")
    end
    for (p, coord) in zip(points, coords)
        p.source === :interpolated && continue
        println(io, "\\fill[$color] $coord circle[radius=1.45pt];")
    end
end

# An affine section is a product of complex disks. A chart change need
# not preserve this shape, so never use local radii as affine radii.
function _tube_axis(axis)
    axis === :t && return (0, :t)
    axis isa Integer && return (axis, :real)
    axis isa Tuple && length(axis) == 2 || return nothing
    i, part = first(axis) isa Integer ? axis : reverse(axis)
    i isa Integer || return nothing
    part in (:real, :re) && return (i, :real)
    part in (:imag, :im) && return (i, :imag)
    return nothing
end

# Restrict the cubic to [u,v]. Its new endpoint derivatives scale by v-u.
function _tube_subcurve(c, u, v)
    a, b, d, e = c
    value(t) = (1-t)^3*a + 3t*(1-t)^2*b + 3t^2*(1-t)*d + t^3*e
    tangent(t) = (v-u)*((1-t)^2*(b-a) + 2t*(1-t)*(d-b) + t^2*(e-d))
    left, right = value(u), value(v)
    return (left, left + tangent(u), right - tangent(v), right)
end

function _tube_window(tubes, axes, span)
    k = findfirst(==(:t), axes)
    visible = empty(tubes)
    for tube in tubes
        a, b = first(tube.controls[k]), last(tube.controls[k])
        lo, hi = max(a,span[1]), min(b,span[2])
        lo < hi || continue
        u, v = (lo-a)/(b-a), (hi-a)/(b-a)
        controls = map(c -> _tube_subcurve(c,u,v), tube.controls)
        push!(visible, (; controls, tube.radii, tube.circular))
    end
    isempty(visible) && throw(ArgumentError("tspan does not overlap the path"))
    return visible
end

function _tikz_tubes(input, axes, geometry)
    geometry === :boxes && return nothing
    geometry in (:auto, :tubes) || throw(ArgumentError("geometry must be :auto, :tubes or :boxes"))
    tubes = input isa PathVisualization ? get(input.metadata, :tubes, nothing) :
            hasproperty(input, :tubes) ? input.tubes : nothing
    spec = map(_tube_axis, axes)
    if isnothing(tubes) || !all(e -> get(e, :chart, 1) == 1, tubes) ||
       nothing in spec || !allunique(spec) || !(:t in axes)
        geometry === :auto && return nothing
        throw(ArgumentError("tube geometry requires affine posteriori tubes, time and distinct real or imaginary axes"))
    end
    spatial = filter(s -> s[2] !== :t, spec)
    circular = length(spatial) == 2 && spatial[1][1] == spatial[2][1]
    return map(tubes) do edge
        controls = map(spec) do (i, part)
            if part === :t
                a, b = Float64(edge.a.t), Float64(edge.b.t)
                return (a, (2a+b)/3, (a+2b)/3, b)
            end
            # Power basis in local v -> four cubic Bezier controls.
            component = part === :real ? real : imag
            c0, c1, c2, c3 = ntuple(j -> component(Nemo.coeff(edge.p[i], j-1)), 4)
            Float64.((c0, c0+c1/3, c0+(2c1+c2)/3, c0+c1+c2+c3))
        end
        radii = map(s -> s[2] === :t ? 0.0 : edge.r[s[1]], spec)
        (; controls, radii, circular)
    end
end

function _tube_plot_bounds(tubes, axes)
    lows = [minimum(e -> minimum(e.controls[k])-e.radii[k], tubes) for k in eachindex(axes)]
    highs = [maximum(e -> maximum(e.controls[k])+e.radii[k], tubes) for k in eachindex(axes)]
    return lows, highs
end

function _draw_tube!(io, tube, axes, lows, highs, sizes, color)
    dims = findall(!=(:t), axes)
    function point(j, offset)
        coords = map(eachindex(axes)) do k
            delta = axes[k] === :t ? 0.0 : offset[k == first(dims) ? 1 : 2] * tube.radii[k]
            # j = 0 denotes the section at v = 1/2.
            c = tube.controls[k]
            x = j == 0 ? (c[1]+3c[2]+3c[3]+c[4])/8 : c[j]
            round(_path_scale(x+delta, lows[k], highs[k], sizes[k]); digits=9)
        end
        return "(" * join(coords, ",") * ")"
    end
    function boundary(offset, order=1:4)
        a, b, c, d = map(j -> point(j, offset), order)
        return "$a .. controls $b and $c .. $d"
    end
    if length(axes) == 2
        println(io, "\\path[draw=$(color)!75!black,fill=$(color)!25,line width=.35pt] ",
                boundary((1,)), " -- ", boundary((-1,), 4:-1:1), " -- cycle;")
    else
        rim = tube.circular ? [(cospi(k/16), sinpi(k/16)) for k in 0:31] :
                              [(-1.,-1.), (1.,-1.), (1.,1.), (-1.,1.)]
        for d in (tube.circular ? rim[1:8:end] : rim)
            println(io, "\\draw[$(color)!70!black,line width=.3pt] ", boundary(d), ";")
        end
        for j in (1, 0, 4)
            println(io, "\\path[draw=$(color)!75!black,fill=$(color)!20,fill opacity=.35,line width=.35pt] ",
                    join((point(j, d) for d in rim), " -- "), " -- cycle;")
        end
    end
    println(io, "\\draw[black, line width=0.6pt] ", boundary((0,0)), ";")
end

function _write_tikz_2d!(io, boxes, axes_tuple, lows, highs; tubes=nothing, width, height, color, trace_points=PathBox[], show_trace=false, connect_trace=false, trace_color="black")
    println(io, "\\begin{tikzpicture}[x=1cm,y=1cm]")
    println(io, "\\draw[->] (0,0) -- ($(width + 0.35),0) node[right] {", _path_axis_label(axes_tuple[1]), "};")
    println(io, "\\draw[->] (0,0) -- (0,$(height + 0.35)) node[above] {", _path_axis_label(axes_tuple[2]), "};")
    println(io, "\\node[below left] at (0,0) {$(round(lows[1]; sigdigits=4)), $(round(lows[2]; sigdigits=4))};")
    println(io, "\\node[below] at ($width,0) {$(round(highs[1]; sigdigits=4))};")
    println(io, "\\node[left] at (0,$height) {$(round(highs[2]; sigdigits=4))};")
    println(io, "\\draw[gray!25] (0,0) grid[xstep=$(width / 8),ystep=$(height / 6)] ($width,$height);")
    for box in (isnothing(tubes) ? boxes : tubes)
        if !isnothing(tubes)
            _draw_tube!(io, box, axes_tuple, lows, highs, (width,height), color)
            continue
        end
        x1, y1, x2, y2 = _path_rect(box, axes_tuple, lows, highs, width, height)
        println(io, "\\draw[draw=$(color)!70!black, fill=$(color)!18, line width=0.25pt, fill opacity=0.28] ($x1,$y1) rectangle ($x2,$y2);")
    end
    show_trace && _write_tikz_trace!(io, trace_points, axes_tuple, lows, highs, (width,height), trace_color, connect_trace)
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

function _path_tikz_3d_basis(projection)
    projection === :default && return "x={(1cm,0cm)}, y={(0.45cm,0.28cm)}, z={(0cm,1cm)}"
    projection === :t_depth && return "x={(0.45cm,0.28cm)}, y={(-1cm,0cm)}, z={(0cm,1cm)}"
    projection === :t_horizontal && return "x={(1cm,0cm)}, y={(0.45cm,-0.28cm)}, z={(0cm,1cm)}"
    throw(ArgumentError("unsupported 3D TikZ projection $projection. Use :default, :t_depth, or :t_horizontal."))
end

function _write_tikz_3d!(io, boxes, axes_tuple, lows, highs; tubes=nothing, width, height, depth, color, trace_points=PathBox[], show_trace=false, connect_trace=false, trace_color="black", projection=:default, show_frame=true, show_bounds=true, show_parameter_guides=false)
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
    for box in (isnothing(tubes) ? boxes : tubes)
        if !isnothing(tubes)
            _draw_tube!(io, box, axes_tuple, lows, highs, sizes, color)
            continue
        end
        bounds = _path_box_scaled_bounds(box, axes_tuple, lows, highs, sizes)
        _write_tikz_cuboid!(io, bounds, color)
    end
    show_trace && _write_tikz_trace!(io, trace_points, axes_tuple, lows, highs, sizes, trace_color, connect_trace)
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

Export posteriori tubes or path boxes to a TikZ file.

`input` may be a [`PathVisualization`](@ref), [`TrackResult`](@ref),
`PosterioriPathResult`, or a vector of [`PathBox`](@ref)s.

# Options

- `geometry=:auto`: use the certified cubic center and radii for affine
  posteriori tubes with time and distinct real or imaginary axes. Use
  boxes otherwise. Set `:tubes` to require this geometry or `:boxes`
  for rectangular outer enclosures. The drawing is not a certificate.
- `axes=nothing`: two or three axes. Axis entries may be `:t`, an integer
  coordinate index, or `(i, :real)`, `(i, :imag)`, `(i, :abs)`.
- `tspan=nothing`: use `(start, stop)` to plot part of a posteriori tube path
  without changing its radii or running certification again.
- Tube plots include the cubic Hermite centerline as a solid black curve.
- `show_trace=false`: mark the numerical HC samples as dots when enabled.
- `connect_trace=false`: also join the samples with a dotted polyline.
  This implies `show_trace=true`. The interpolant can leave the tube.
- `axis_limits=nothing`: optionally supply `(lows, highs)` to use fixed limits
  across multiple exported panels.
- `show_parameter_guides=false`: in 3D with `:t` as the first axis, project the
  trace endpoints to the parameter axis and label them as `t_0` and `t_1`.

# Example

```julia
@variables x y;
F = [x^2 + y - 2, y^2 + x - 2];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=1+im);
res = track_path(H, [1, 1]; visualize=true);
filename = tempname() * ".tex";
export_path_tikz(res, filename; axes=(:t, 1)) == filename
```
"""
function export_path_tikz(
    input,
    filename::AbstractString;
    axes=nothing,
    geometry=:auto,
    width=12.0,
    height=7.0,
    depth=6.0,
    color="blue",
    standalone=true,
    border="4pt",
    show_trace=false,
    connect_trace=false,
    trace=nothing,
    trace_color="black",
    tspan=nothing,
    projection=:default,
    show_frame=true,
    show_bounds=true,
    axis_limits=nothing,
    show_parameter_guides=false,
)
    boxes = _path_export_boxes(_as_path_boxes(input))
    isempty(boxes) && throw(ArgumentError("no path boxes available to visualize. Run with store_boxes=:full or visualize=true."))
    show_trace = show_trace || connect_trace
    trace_points = show_trace || show_parameter_guides ?
                   _path_trace_points(input, trace) : PathBox[]
    axes_tuple = _normalize_path_axes(axes)
    length(axes_tuple) in (2, 3) || throw(ArgumentError("TikZ path export expects two or three axes."))
    tubes = _tikz_tubes(input, axes_tuple, geometry)
    if !isnothing(tspan)
        isnothing(tubes) && throw(ArgumentError("tspan requires tube geometry"))
        length(tspan) == 2 && all(isfinite,tspan) && tspan[1] < tspan[2] ||
            throw(ArgumentError("expected tspan=(start, stop) with start < stop"))
        span = Float64.(tspan)
        tubes = _tube_window(tubes, axes_tuple, span)
        trace_points = _trace_window(trace_points, span, connect_trace)
    end
    lows, highs = if axis_limits === nothing
        if isnothing(tubes)
            _path_axis_bbox(show_trace ? PathBox[boxes; trace_points] : boxes, axes_tuple)
        else
            lo, hi = _tube_plot_bounds(tubes, axes_tuple)
            if show_trace && !isempty(trace_points)
                tlo, thi = _path_axis_bbox(trace_points, axes_tuple)
                lo, hi = min.(lo,tlo), max.(hi,thi)
            end
            lo, hi
        end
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
                tubes=tubes,
                width=width,
                height=height,
                color=color,
                trace_points=trace_points,
                show_trace=show_trace,
                connect_trace=connect_trace,
                trace_color=trace_color,
            )
        else
            _write_tikz_3d!(
                io,
                boxes,
                axes_tuple,
                lows,
                highs;
                tubes=tubes,
                width=width,
                height=height,
                depth=depth,
                color=color,
                trace_points=trace_points,
                show_trace=show_trace,
                connect_trace=connect_trace,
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
