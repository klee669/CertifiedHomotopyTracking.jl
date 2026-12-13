# Build a complete, ordered majorant. Every tail index is filled before the
# validator can see it. The unselected columns are bounded, never dropped.
struct _FullTubeBound{N}
    model::_RadiusModel{N}
    function _FullTubeBound(plan::TubePlan{N}, work, p, A, Y, D, K) where N
        if !isempty(plan.tail)
            U = _tail_upper!(plan, work, p)
            W = map(f -> _bernstein_upper(plan, f, work.bern), A)
            for (col,s) in enumerate(plan.tail), i in 1:N
                K[i,s] = sum(W[i,j]*U[j,col] for j in 1:N)
            end
        end
        ids = plan.nonlinear
        return new{N}(_RadiusModel(Y, D, plan.betas[ids], view(K,:,ids)))
    end
end

# Algorithm 4: final approval. There is no method for a partial _RadiusModel.
# Inputs are the upper bounds for the full transverse polynomial and the
# inclusion floors from the SAME centerline. No search tolerances apply here.
function validate_radius(bound::_FullTubeBound{N}, floors, r) where N
    length(r) == length(floors) == N || return false
    all(i -> isfinite(r[i]) && 0 <= floors[i] < r[i], 1:N) || return false
    model = bound.model
    R = parent(first(model.Y))
    rr = R.(r)
    z = _majorant_values(model, rr)
    return all(i -> isfinite(z[i]) && _tube_up(z[i]/rr[i]) < 1, 1:N)
end

function _tube_floors(plan::_AbstractTubePlan{N}, p, a, b, inside) where N
    C, R = plan.input.system.CC, plan.input.system.RR
    floors = zeros(N)
    for node in Iterators.flatten(((a,), inside, (b,)))
        v = _tube_time(C, (_tube_tick(node)-_tube_tick(a))/(_tube_tick(b)-_tube_tick(a)))
        for i in 1:N
            dist = abs(Nemo.evaluate(p[i],v) - node.x[i])
            floors[i] = max(floors[i], _tube_up(dist + 2R(node.radius)))
        end
    end
    return floors
end
