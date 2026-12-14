# Algorithm 5. Each key records the equation and a multi-index. Shifted
# axes index powers of w; unshifted axes still index powers of x.
function _shift_prefix(plan::TubePlan{N}, p, T) where N
    P = plan.ring
    d = plan.input.degree
    prefix = Dict{Tuple{Int,NTuple{N,Int}},Nemo.AcbPolyRingElem}()
    powers = [[q^k for k in 0:d] for q in p]
    scalar, tmp, scaled = P(), P(), P()

    function accumulate!(dest, key, left, right)
        if haskey(dest, key)
            Nemo.mul!(tmp, left, right)
            Nemo.add!(dest[key], dest[key], tmp)
        else
            dest[key] = Nemo.mul!(P(), left, right)
        end
    end

    if plan.input.time_degree > 1
        # Share T(v)^k across equations. Only cache exponents present in H;
        # the common affine-time case below needs no dictionary.
        if N == 1
            times = Dict(0 => powers[1][1], 1 => T)
            for (row,t,e,c) in plan.input.terms
                factor = get!(times, t) do
                    T^t
                end
                Nemo.setcoeff!(scalar, 0, c)
                accumulate!(prefix, (row,e), factor, scalar)
            end
            return prefix, powers[1]
        end
        products = Dict(0 => powers[1])
        for (row,e,t,j,c) in plan.first_shift
            factors = get!(products, t) do
                factor = T^t
                [factor*q for q in powers[1]]
            end
            Nemo.setcoeff!(scalar, 0, c)
            accumulate!(prefix, (row,e), factors[j+1], scalar)
        end
    elseif N == 1
        for (row,t,e,c) in plan.input.terms
            Nemo.setcoeff!(scalar, 0, c)
            accumulate!(prefix, (row,e), t == 0 ? powers[1][1] : T, scalar)
        end
        return prefix, powers[1]
    else
        timed = [T*q for q in powers[1]]
        for (row,e,t,j,c) in plan.first_shift
            Nemo.setcoeff!(scalar, 0, c)
            accumulate!(prefix, (row,e), (t == 0 ? powers[1] : timed)[j+1], scalar)
        end
    end
    for axis in 2:N-1
        next = empty(prefix)
        for ((row,e), value) in sort!(collect(prefix); by=first)
            for k in 0:e[axis]
                Nemo.mul!(scaled, value, _tube_binomial(e[axis], k))
                key = (row, Base.setindex(e,k,axis))
                accumulate!(next, key, scaled, powers[axis][e[axis]-k+1])
            end
        end
        prefix = next
    end
    return prefix, powers[end]
end

# The last axis is shifted on demand. Cache H's signed columns, not A*H:
# the quadratic and cubic preconditioners share these columns.
mutable struct _TubeWork{N}
    prefix::Dict{Tuple{Int,NTuple{N,Int}},Nemo.AcbPolyRingElem}
    powers::Vector{Nemo.AcbPolyRingElem}
    columns::Dict{Int,Vector{Nemo.AcbPolyRingElem}}
    tail::Union{Nothing,Matrix{ArbFieldElem}}
    bern::_BernsteinWork
    tmp::Nemo.AcbPolyRingElem
    scaled::Nemo.AcbPolyRingElem
end

function _TubeWork(plan, p, T)
    prefix, powers = _shift_prefix(plan, p, T)
    return _TubeWork(prefix, powers, Dict{Int,Vector{Nemo.AcbPolyRingElem}}(),
                     nothing, _BernsteinWork(plan), plan.ring(), plan.ring())
end

function _raw_column!(plan::TubePlan{N}, work, s) where N
    return get!(work.columns, s) do
        beta = plan.betas[s]
        j = beta[end]
        column = [plan.ring() for _ in 1:N]
        for i in 1:N, k in j:plan.input.degree-sum(beta)+j
            key = (i, Base.setindex(beta,k,N))
            haskey(work.prefix, key) || continue
            Nemo.mul!(work.scaled, work.prefix[key], _tube_binomial(k,j))
            Nemo.mul!(work.tmp, work.scaled, work.powers[k-j+1])
            Nemo.add!(column[i], column[i], work.tmp)
        end
        column
    end
end

function _signed_column(plan::TubePlan{N}, work, A, s) where N
    column = _raw_column!(plan, work, s)
    return map(1:N) do i
        correction = plan.ring(Int(s == plan.linear[i])) - sum(A[i,j]*column[j] for j in 1:N)
        _bernstein_upper(plan, correction, work.bern)
    end
end

function _tail_upper!(plan::TubePlan{N}, work, p) where N
    work.tail === nothing || return work.tail
    R = plan.input.system.RR
    bound(f) = _bernstein_upper(plan, f, work.bern)
    M = bound(p[end])
    powers = [M^k for k in 0:plan.input.degree]
    prefix = Dict(key => bound(value) for (key,value) in work.prefix)
    function upper(i, beta)
        j = beta[end]
        total = R(0)
        for k in j:plan.input.degree-sum(beta)+j
            key = (i, Base.setindex(beta,k,N))
            haskey(prefix,key) || continue
            total += prefix[key]*_tube_binomial(k,j)*powers[k-j+1]
        end
        return total
    end
    work.tail = [upper(i,plan.betas[s]) for i in 1:N, s in plan.tail]
    return work.tail
end
