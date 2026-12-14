# Algorithms 6 and 7. A partial majorant omits unselected columns and
# can only propose a radius or exclude this particular bound model.
struct _RadiusModel{N,M<:AbstractMatrix{ArbFieldElem}}
    Y::Vector{ArbFieldElem}
    D::Matrix{ArbFieldElem}
    betas::Vector{NTuple{N,Int}}
    K::M
end

function _majorant_values(Y, D, betas, K, r)
    linear = [sum(D[i,j]*r[j] for j in eachindex(r)) for i in eachindex(r)]
    isempty(betas) && return Y + linear
    powers = [x^k for x in r, k in 0:maximum(maximum, betas)]
    weights = [prod(powers[j,b[j]+1] for j in eachindex(r)) for b in betas]
    higher = [sum(K[i,s]*weights[s] for s in eachindex(betas)) for i in eachindex(r)]
    return Y + linear + higher
end

_majorant_values(m::_RadiusModel, r) = _majorant_values(m.Y, m.D, m.betas, m.K, r)

function _radius_iteration(data, floors, target)
    r = 1.0001 .* floors
    for _ in 1:600
        z = _majorant_values(data..., r)
        maximum(z ./ r) <= target*(1 + 1e-10) && return r
        r = max.(r, z ./ target)
        (!all(isfinite, r) || maximum(r) > 1000) && break
    end
    return nothing
end

function propose_radius(model::_RadiusModel, floors)
    R = parent(first(model.Y))
    data = (_tube_up.(model.Y), _tube_up.(model.D), model.betas, _tube_up.(model.K))
    for target in (0.999, prevfloat(1.0))
        r = _radius_iteration(data, floors, target)
        isnothing(r) && continue
        all(isfinite, r) && all(r .> floors) || continue
        rr = R.(r)
        q = maximum(_tube_up.(_majorant_values(model, rr) ./ rr))
        q < 1 && return r
    end
    return nothing
end

# A strict witness must dominate every downward iterate and satisfy
# r_i < 1/K[i,2e_i]. Crossing a cap excludes this model, not the path.
function _radius_impossible(model::_RadiusModel{N}) where N
    R = parent(first(model.Y))
    caps = fill(Inf, N)
    for i in 1:N
        square = ntuple(j -> 2*Int(i == j), Val(N))
        s = findfirst(==(square), model.betas)
        if !isnothing(s) && model.K[i,s] > 0
            caps[i] = _tube_up(R(1)/model.K[i,s])
        end
    end
    lower = zeros(N)
    for _ in 1:500
        z = _majorant_values(model, R.(lower))
        lower = max.(lower, _tube_down.(z ./ R(1)))
        any(lower .> caps) && return true
        all(isfinite, lower) || break
    end
    return false
end
