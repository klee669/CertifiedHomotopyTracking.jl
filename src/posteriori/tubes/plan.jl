export TubePlan

abstract type _AbstractTubePlan{N} end

"""
    TubePlan(input::PolynomialInput; optimize_nodes=true)

Prepare the polynomial coefficients, shift indices and node evaluators once
for multiple starts of the same system. Pass the plan instead of the input
to `certify_posteriori` or `certify_projective_posteriori`. Treat the plan
as read-only. Construct a new one if the input or precision changes.
"""
struct TubePlan{N,I} <: _AbstractTubePlan{N}
    input::I
    node_system::SpecializedHomotopy
    ring::Nemo.AcbPolyRing
    v::Nemo.AcbPolyRingElem
    betas::Vector{NTuple{N,Int}}
    linear::Vector{Int}
    quadratic::Vector{Int}
    tail::Vector{Int}
    nonlinear::Vector{Int}
    first_shift::Vector{Tuple{Int,NTuple{N,Int},Int,Int,AcbFieldElem}}
    factorials::Vector{AcbFieldElem}
    inverse_factorials::Vector{AcbFieldElem}
    exponential::Nemo.AcbPolyRingElem
    # Ablation only: 0 midpoint, 1 endpoint secant, 2 quadratic, 3 original 2 -> 3.
    inverse_policy::Int
end

function _tube_indices(::Val{N}, degree) where N
    indices = NTuple{N,Int}[]
    exponents = zeros(Int, N)
    function visit(j, left)
        if j > N
            push!(indices, Tuple(exponents))
            return
        end
        for k in 0:left
            exponents[j] = k
            visit(j+1, left-k)
        end
    end
    visit(1, degree)
    return indices
end

_tube_binomial(n, k) = n <= 66 ? binomial(n, k) : binomial(big(n), k)

function TubePlan(input::PolynomialInput{N}; optimize_nodes=true) where N
    nodes = optimize_nodes ? _tube_node_system(input.system) : input.system
    return _tube_plan(input, nodes, Val(N))
end

function _tube_plan(input, node_system, ::Val{N}) where N
    C = input.system.CC
    P, v = Nemo.polynomial_ring(C, "v"; cached=false)
    d = input.degree
    # Include the identity in w - A*H even for a constant equation.
    betas = _tube_indices(Val(N), max(1, d))
    linear = [only(findall(b -> b[j] == 1 && sum(b) == 1, betas)) for j in 1:N]
    orders = sum.(betas)
    first_shift = Tuple{Int,NTuple{N,Int},Int,Int,AcbFieldElem}[]
    if N > 1
        for (row, t, e, c) in input.terms, k in 0:e[1]
            push!(first_shift, (row, Base.setindex(e,k,1), t, e[1]-k, c*_tube_binomial(e[1],k)))
        end
    end
    # Each x contributes at most three powers of v, T contributes one
    # per time exponent, and the moving inverse has degree at most three.
    bound = 3d + input.time_degree + 3
    fact = C.([factorial(big(i)) for i in 0:bound])
    invfact = inv.(fact)
    return TubePlan{N,typeof(input)}(input, node_system, P, v, betas, linear, findall(==(2),orders),
                    findall(>(2),orders), findall(>=(2),orders),
                    first_shift, fact, invfact, P(invfact), 3)
end

function _inverse_variant(plan::TubePlan, policy::Int)
    @assert policy in 0:3
    T = typeof(plan)
    return T(ntuple(i -> getfield(plan, i), fieldcount(T)-1)..., policy)
end
