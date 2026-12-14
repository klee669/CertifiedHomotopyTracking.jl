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
