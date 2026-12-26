# Replay the original compiled node functions, without using the generator's
# optimized evaluator. Slots are private to one verification. A slot is
# assigned exactly once per evaluation and the output is copied before reset.
mutable struct _JacStorage
    field::AcbField
    slots::Vector{AcbFieldElem}
    used::Int
    constants::Dict{Rational{Int},AcbFieldElem}
    powers::Dict{Tuple{Int,Int},AcbFieldElem}
end
_JacStorage(C) = _JacStorage(C, AcbFieldElem[], 0, Dict{Rational{Int},AcbFieldElem}(),
                            Dict{Tuple{Int,Int},AcbFieldElem}())

struct _JacScalar
    pool::_JacStorage
    value::AcbFieldElem
    variable::Int
end
_JacScalar(s,x) = _JacScalar(s,x,0)

function _jac_slot(s)
    s.used += 1
    s.used > length(s.slots) && push!(s.slots,s.field())
    return s.slots[s.used]
end

_jac_constant(s,c) = s.field(c)
_jac_constant(s,c::Rational{Int}) = get!(() -> s.field(c),s.constants,c)

for (op,mut) in ((:+,:add!),(:-,:sub!),(:*,:mul!))
    @eval begin
        function Base.$op(a::_JacScalar,b::_JacScalar)
            s = a.pool
            return _JacScalar(s,Nemo.$mut(_jac_slot(s),a.value,b.value))
        end
        Base.$op(a::_JacScalar,c::Rational) = Base.$op(a,_JacScalar(a.pool,_jac_constant(a.pool,c)))
        Base.$op(c::Rational,a::_JacScalar) = Base.$op(_JacScalar(a.pool,_jac_constant(a.pool,c)),a)
        Base.$op(a::_JacScalar,c::Number) = _JacScalar(a.pool,Base.$op(a.value,c))
        Base.$op(c::Number,a::_JacScalar) = _JacScalar(a.pool,Base.$op(c,a.value))
    end
end
Base.:-(a::_JacScalar) = _JacScalar(a.pool,Nemo.neg!(_jac_slot(a.pool),a.value))
Base.:/(a::_JacScalar,c::Number) = _JacScalar(a.pool,a.value/c)
Base.zero(a::_JacScalar) = _JacScalar(a.pool,zero(a.value))
Base.one(a::_JacScalar) = _JacScalar(a.pool,one(a.value))
Base.literal_pow(::typeof(^),a::_JacScalar,::Val{k}) where k = a^k
function Base.:^(a::_JacScalar,k::Int)
    s = a.pool
    # Only direct x[i] leaves have stable indices. Composite expressions,
    # time and parameters never enter the cache.
    a.variable == 0 && return _JacScalar(s,a.value^k)
    power = get!(() -> a.value^k,s.powers,(a.variable,k))
    return _JacScalar(s,power)
end

_jac_copy(C,a::_JacScalar) = deepcopy(a.value)
_jac_copy(C,a) = C(a)
function _replay_values(f,sys,x,t,s::_JacStorage)
    s.used = 0
    empty!(s.powers)
    args = [_JacScalar(s,x[i],i) for i in eachindex(x)]
    wrap(z) = _JacScalar(s,z)
    raw = f(args,wrap(t),map(wrap,sys.p_start)...,
        map(wrap,sys.p_end)...,map(wrap,sys.p_const)...)
    return map(a -> _jac_copy(s.field,a),raw)
end

_replay_jacobian(sys,x,t,::Nothing) = evaluate_Jac(sys,x,t)
_replay_jacobian(sys,x,t,s::_JacStorage) = _replay_values(sys.compiled.func_Jx,sys,x,t,s)

# Only Acb node evaluations use scratch. In particular _replay_equations
# must still evaluate H over the polynomial ring, without this adapter.
_replay_H(sys,x,t,::Nothing) = evaluate_H(sys,x,t)
_replay_dt(sys,x,t,::Nothing) = evaluate_dt(sys,x,t)
function _replay_H(sys,x,t,s::_JacStorage)
    f = sys.compiled.func_H
    f isa Symbolics.RuntimeGeneratedFunctions.RuntimeGeneratedFunction || return evaluate_H(sys,x,t)
    return _replay_values(f,sys,x,t,s)
end
function _replay_dt(sys,x,t,s::_JacStorage)
    f = sys.compiled.func_dt
    f isa Symbolics.RuntimeGeneratedFunctions.RuntimeGeneratedFunction || return evaluate_dt(sys,x,t)
    return _replay_values(f,sys,x,t,s)
end

function _jac_storage(input)
    sys = input.system
    length(input.terms) >= 128 && !sys.projective_coordinates &&
        sys.compiled.func_Jx isa Symbolics.RuntimeGeneratedFunctions.RuntimeGeneratedFunction ||
        return nothing
    return _JacStorage(sys.CC)
end
