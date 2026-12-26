# Times on the HC mesh are dyadic, but normalized interior times need not
# be. Convert through QQ instead of a possibly rounded BigFloat point.
_tube_tick(node) = Rational{BigInt}(node.t)
_tube_time(C, t::Rational) = C(Nemo.QQ(t))

function _tube_curve(plan, a, b)
    C, P = plan.input.system.CC, plan.ring
    h = _tube_time(C, _tube_tick(b)-_tube_tick(a))
    T = P([_tube_time(C, _tube_tick(a)), h])
    p = map(eachindex(a.x)) do i
        d = b.x[i] - a.x[i]
        s, u = h*a.v[i], h*b.v[i]
        P([a.x[i], s, 3*d-2*s-u, s+u-2*d])
    end
    return p, T
end

function _tube_inverse_sample(plan, p, T, v)
    # Same midpoint Jacobian as compute_preconditioner. A singular sample
    # on the predictor is a failed proposal, not an error in the input.
    sys = plan.input.system
    x = [get_mid(Nemo.evaluate(q, v)) for q in p]
    J = evaluate_Jac(sys, x, get_mid(Nemo.evaluate(T, v)))
    return _tube_inverse(J, sys.CC)
end

function _quadratic_inverse(plan::_AbstractTubePlan{N}, p, T, a, b) where N
    v, P = plan.v, plan.ring
    mid = plan.input.system.CC(1//2)
    M = _tube_inverse_sample(plan, p, T, mid)
    isnothing(M) && return nothing
    return [let L = P([a.A[i,j], b.A[i,j]-a.A[i,j]])
                L + 4v*(1-v)*(M[i,j]-Nemo.evaluate(L,mid))
            end for i in 1:N, j in 1:N]
end

function _cubic_inverse(plan, p, T, Q)
    v, C = plan.v, plan.input.system.CC
    s = C(1//4)
    M = _tube_inverse_sample(plan, p, T, s)
    isnothing(M) && return nothing
    g = v*(1-v)*(v-C(1//2))
    L = g*inv(Nemo.evaluate(g,s))
    return [Q[i,j] + L*(M[i,j]-Nemo.evaluate(Q[i,j],s)) for i in axes(Q,1), j in axes(Q,2)]
end

function _refine_columns!(plan, work, A, K, chosen, remaining, r)
    rr = plan.input.system.RR.(r)
    function priority(s)
        beta = plan.betas[s]
        weight = prod(rr[j]^beta[j] for j in eachindex(rr))
        return -maximum(_tube_up.(K[:,s] .* weight ./ rr))
    end
    # Evaluate each weight once; ties keep the previous order.
    scores = Dict(s => priority(s) for s in remaining)
    sort!(remaining; by=s -> scores[s])
    take = min(length(remaining), max(1,length(chosen)))
    for s in @view remaining[1:take]
        K[:,s] = _signed_column(plan, work, A, s)
        push!(chosen,s)
    end
    deleteat!(remaining, 1:take)
end

# Algorithm 4, for one inverse degree. Start with signed quadratic columns.
# The full bound views K, so later refinements also tighten its stored columns.
function _try_inverse(plan::TubePlan{N}, work, p, A, floors) where N
    Y = _signed_column(plan, work, A, 1)
    D = hcat((_signed_column(plan, work, A, s) for s in plan.linear)...)
    K = Matrix{ArbFieldElem}(undef, N, length(plan.betas))
    chosen, remaining = copy(plan.quadratic), copy(plan.tail)
    for s in chosen
        K[:,s] = _signed_column(plan, work, A, s)
    end

    full = nothing
    while true
        partial = _RadiusModel(Y, D, plan.betas[chosen], view(K,:,chosen))
        r = propose_radius(partial, floors)
        if isnothing(r) && (isempty(remaining) || _radius_impossible(partial))
            return nothing
        end

        if isnothing(full)
            full = _FullTubeBound(plan, work, p, A, Y, D, K)
        end
        if !isnothing(r)
            validate_radius(full, floors, r) && return (;r, chosen)
            retry = propose_radius(full.model, floors)
            if !isnothing(retry) && validate_radius(full, floors, retry)
                return (;r=retry, chosen)
            end
            isempty(remaining) && return nothing
        end

        # A failed proposal supplies no radius. This substitute is for ranking
        # only; it never goes to the validator.
        ranking = isnothing(r) ? 1.001 .* floors : r
        _refine_columns!(plan, work, A, K, chosen, remaining, ranking)
    end
end

"""
    tube_candidate(plan::TubePlan, a, b, inside=())

Try one polynomial tube between certified nodes of the plan's system,
including all supplied interior nodes. The caller owns node certification
and inter-tube linkage. Failure is not evidence that the path is singular.
"""
function tube_candidate(plan::TubePlan{N}, a, b, inside=()) where N
    _check_tube_nodes(plan, a, b, inside)
    p, T = _tube_curve(plan, a, b)
    fl = _tube_floors(plan, p, a, b, inside)
    last_degree = plan.inverse_policy
    first_degree = min(last_degree, 2)
    P = plan.ring
    Q = if first_degree == 0
        M = _tube_inverse_sample(plan, p, T, plan.input.system.CC(1//2))
        isnothing(M) ? nothing : [P(M[i,j]) for i in 1:N, j in 1:N]
    elseif first_degree == 1
        [P([a.A[i,j], b.A[i,j]-a.A[i,j]]) for i in 1:N, j in 1:N]
    else
        _quadratic_inverse(plan, p, T, a, b)
    end
    isnothing(Q) && return (;ok=false, g=first_degree, k=0, a, b, inside, p, fl, r=Float64[])
    work = _TubeWork(plan, p, T)
    for g in first_degree:last_degree
        A = g == 3 ? _cubic_inverse(plan, p, T, Q) : Q
        isnothing(A) && break
        witness = _try_inverse(plan, work, p, A, fl)
        if !isnothing(witness)
            r, chosen = witness.r, witness.chosen
            # Save exponents, not indices tied to this plan's enumeration.
            # Quadratics are always the initial prefix of chosen.
            extra_columns = plan.betas[view(chosen, length(plan.quadratic)+1:length(chosen))]
            return (;ok=true, g, k=1+N+length(chosen), a, b, inside, p, fl, r, chosen, extra_columns)
        end
    end
    return (;ok=false, g=last_degree, k=length(work.columns), a, b, inside, p, fl, r=Float64[])
end

function _check_tube_nodes(plan::_AbstractTubePlan{N}, a, b, inside) where N
    a.t < b.t || throw(ArgumentError("expected increasing endpoint times"))
    for node in (a,b)
        length(node.v) == N || throw(ArgumentError("missing endpoint tangent"))
        size(node.A) == (N,N) || throw(DimensionMismatch("incorrect preconditioner size"))
    end
    previous = a.t
    for node in inside
        previous < node.t < b.t || throw(ArgumentError("expected ordered interior nodes"))
        previous = node.t
    end
    for node in Iterators.flatten(((a,),inside,(b,)))
        length(node.x) == N || throw(DimensionMismatch("incorrect node dimension"))
        0 < node.radius < Inf || throw(ArgumentError("invalid node radius"))
        all(x -> parent(x) === plan.input.system.CC, node.x) ||
            throw(ArgumentError("node and plan must share an Acb field"))
    end
end
