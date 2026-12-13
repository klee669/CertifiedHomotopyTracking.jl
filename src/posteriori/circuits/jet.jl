# z = 2v-1 in [-1,1], w_j = r_j*u_j, |u_j| <= 1. Retain signed
# f0(z) + sum f_j(z) * u_j, and bound all discarded coefficients in
# the absolute coefficient-sum norm. No variable division is exact.
const _CIRCUIT_ORDER = 10
const _CircuitPoly = Nemo.AcbPolyRingElem
struct _CircuitJet
    center::_CircuitPoly
    linear::Vector{_CircuitPoly}
    error::ArbFieldElem
end

# Only a failed proof of nonvanishing is caught by the tube search.
struct _UnresolvedInverse <: Exception end

function _circuit_norm(f::_CircuitPoly, first=0)
    s = zero(real(Nemo.coeff(f, 0)))
    for i in first:Nemo.degree(f)
        s += abs(Nemo.coeff(f, i))
    end
    return s
end

_circuit_linear(a) = sum(_circuit_norm, a.linear)
_circuit_norm(a::_CircuitJet) = _circuit_norm(a.center) + _circuit_linear(a) + a.error
_circuit_trunc(f) = Nemo.truncate(f, _CIRCUIT_ORDER+1)

function _circuit_constant(a, c)
    P = parent(a.center)
    C = Nemo.base_ring(P)
    k = c isa AcbFieldElem ? c : _coefficient_value(C, c)
    return _CircuitJet(P(k), [P() for _ in a.linear], zero(a.error))
end

Base.one(a::_CircuitJet) = _circuit_constant(a, 1)
Base.zero(a::_CircuitJet) = _circuit_constant(a, 0)
Base.:-(a::_CircuitJet) = _CircuitJet(-a.center, -a.linear, a.error)
Base.:+(a::_CircuitJet, b::_CircuitJet) =
    _CircuitJet(a.center+b.center, a.linear+b.linear, a.error+b.error)
Base.:-(a::_CircuitJet, b::_CircuitJet) = a + (-b)

function Base.:*(a::_CircuitJet, b::_CircuitJet)
    c = a.center*b.center
    l = [a.center*b.linear[i] + b.center*a.linear[i] for i in eachindex(a.linear)]
    la, lb = _circuit_linear(a), _circuit_linear(b)
    # Quadratic products, both input errors (cross term once), then
    # every discarded time coefficient, including the linear columns.
    e = la*lb + a.error*(_circuit_norm(b.center)+lb+b.error) +
        b.error*(_circuit_norm(a.center)+la)
    e += _circuit_norm(c, _CIRCUIT_ORDER+1)
    for f in l
        e += _circuit_norm(f, _CIRCUIT_ORDER+1)
    end
    return _CircuitJet(_circuit_trunc(c), _circuit_trunc.(l), e)
end

function Base.inv(b::_CircuitJet)
    c = Nemo.coeff(b.center, 0)
    isfinite(c) && !Nemo.contains(c, 0) || throw(_UnresolvedInverse())
    # Newton's formal reciprocal is just a proposal. Its full residual
    # below pays for truncations, including any input remainder.
    s = parent(b.center)(inv(c))
    for _ in 1:ceil(Int, log2(_CIRCUIT_ORDER+1))
        s = _circuit_trunc(s*(2-b.center*s))
    end
    ss = -(s*s)
    q = _CircuitJet(s, [_circuit_trunc(ss*f) for f in b.linear], zero(b.error))
    delta = _circuit_norm(one(b) - b*q)
    isfinite(delta) && delta < 1 || throw(_UnresolvedInverse())
    # b^(-1) = q * sum_{k>=0} (1-b*q)^k in the same norm.
    return _CircuitJet(q.center, q.linear, _circuit_norm(q)*delta/(1-delta))
end

Base.:/(a::_CircuitJet, b::_CircuitJet) = a * inv(b)
for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::_CircuitJet, b::Union{Number,AcbFieldElem}) =
            Base.$op(a, _circuit_constant(a,b))
        Base.$op(a::Union{Number,AcbFieldElem}, b::_CircuitJet) =
            Base.$op(_circuit_constant(b,a), b)
    end
end

function Base.:^(a::_CircuitJet, n::Integer)
    n < 0 && return inv(a)^(-big(n))
    iszero(n) && return one(a)
    n == 1 && return a
    half = a^(n >> 1)
    return isodd(n) ? half*half*a : half*half
end
Base.literal_pow(::typeof(^), a::_CircuitJet, ::Val{n}) where n = a^n
