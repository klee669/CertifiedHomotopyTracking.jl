function _path_obj_point(box::PathBox, axes, lows, highs)
    coords = Float64[]
    for i in 1:3
        lo, hi = _path_axis_bounds(box, axes[i])
        push!(coords, _path_scale((lo + hi) / 2, lows[i], highs[i], 1.0))
    end
    return coords
end

function _path_obj_corners(box::PathBox, axes, lows, highs)
    bounds = [_path_axis_bounds(box, axis) for axis in axes]
    corners = Vector{Vector{Float64}}()
    for mask in 0:7
        point = Float64[]
        for j in 1:3
            lo, hi = bounds[j]
            v = ((mask >> (j - 1)) & 1) == 1 ? hi : lo
            push!(point, _path_scale(v, lows[j], highs[j], 1.0))
        end
        push!(corners, point)
    end
    return corners
end

"""
    export_path_obj(input, filename; axes=(:t, 1, (1, :imag))) -> filename

Export path boxes to a Wavefront OBJ file. OBJ export expects exactly three
axes.
"""
function export_path_obj(input, filename::AbstractString; axes=(:t, 1, (1, :imag)))
    boxes = _path_export_boxes(_as_path_boxes(input))
    isempty(boxes) && throw(ArgumentError("no path boxes available to visualize. Run with store_boxes=:full or visualize=true."))
    axes_tuple = _normalize_path_axes(axes)
    length(axes_tuple) == 3 || throw(ArgumentError("OBJ path export expects exactly three axes."))
    lows, highs = _path_axis_bbox(boxes, axes_tuple)
    open(filename, "w") do io
        println(io, "# CertifiedHomotopyTracking.jl path boxes")
        vertex_offset = 0
        faces = ((1, 2, 4, 3), (5, 7, 8, 6), (1, 5, 6, 2), (3, 4, 8, 7), (1, 3, 7, 5), (2, 6, 8, 4))
        for (i, box) in enumerate(boxes)
            println(io, "o path_box_$i")
            for corner in _path_obj_corners(box, axes_tuple, lows, highs)
                println(io, "v ", join(corner, " "))
            end
            for face in faces
                println(io, "f ", join((vertex_offset + j for j in face), " "))
            end
            vertex_offset += 8
        end
    end
    return filename
end

function _mid_real_float(z::AcbFieldElem)
    return Float64(Nemo.midpoint(real(z)))
end

function _obj_point(x::AbstractVector{AcbFieldElem})
    n = length(x)
    n <= 3 || throw(ArgumentError("OBJ export currently supports ambient dimension at most 3."))
    coords = [_mid_real_float(x[i]) for i in 1:n]
    while length(coords) < 3
        push!(coords, 0.0)
    end
    return coords
end

function _box_basis_and_radii(box::VarietyBox)
    basis = hcat(box.frame.tangent, box.frame.normal)
    radii = [fill(box.tangent_radius, box.frame.dim); fill(box.normal_radius, box.frame.rank)]
    return basis, radii
end

function _box_corners(box::VarietyBox)
    basis, radii = _box_basis_and_radii(box)
    n = length(box.center)
    n <= 3 || throw(ArgumentError("OBJ export currently supports ambient dimension at most 3."))
    size(basis, 2) == n || throw(DimensionMismatch("Variety box frame must span the ambient space."))
    corners = Vector{Vector{AcbFieldElem}}()
    for mask in 0:(2^n - 1)
        point = copy(box.center)
        for j in 1:n
            sign = ((mask >> (j - 1)) & 1) == 1 ? 1.0 : -1.0
            point += sign * radii[j] .* basis[:, j]
        end
        push!(corners, get_mid_vec(point))
    end
    return corners
end

function _write_obj_box!(io, box::VarietyBox, vertex_offset::Int)
    corners = _box_corners(box)
    n = length(box.center)
    for corner in corners
        x, y, z = _obj_point(corner)
        println(io, "v $x $y $z")
    end

    if n == 1
        println(io, "l $(vertex_offset + 1) $(vertex_offset + 2)")
    elseif n == 2
        println(io, "f $(vertex_offset + 1) $(vertex_offset + 2) $(vertex_offset + 4) $(vertex_offset + 3)")
    elseif n == 3
        faces = (
            (1, 2, 4, 3),
            (5, 7, 8, 6),
            (1, 5, 6, 2),
            (3, 4, 8, 7),
            (1, 3, 7, 5),
            (2, 6, 8, 4),
        )
        for face in faces
            println(io, "f ", join((vertex_offset + i for i in face), " "))
        end
    end
    return vertex_offset + length(corners)
end

"""
    export_variety_obj(boxes, filename)
    export_variety_obj(approx::VarietyApproximation, filename)
    export_variety_obj(box::VarietyBox, filename)

Export certified variety boxes to a simple Wavefront OBJ file.

Currently supports ambient dimension at most 3.
"""
function export_variety_obj(boxes::AbstractVector{VarietyBox}, filename::AbstractString)
    open(filename, "w") do io
        println(io, "# CertifiedHomotopyTracking.jl certified variety boxes")
        vertex_offset = 0
        for (i, box) in enumerate(boxes)
            println(io, "o variety_box_$i")
            vertex_offset = _write_obj_box!(io, box, vertex_offset)
        end
    end
    return filename
end

export_variety_obj(approx::VarietyApproximation, filename::AbstractString) =
    export_variety_obj(approx.boxes, filename)

export_variety_obj(box::VarietyBox, filename::AbstractString) =
    export_variety_obj([box], filename)
