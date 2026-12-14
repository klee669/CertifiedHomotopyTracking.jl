# Optimize only the scalar arguments of a Symbolics output array, never
# control flow. Each evaluation owns its common subexpressions. In particular,
# a variable, a parameter, a power or a shared temporary is never a destination.
function _node_op(e)
    Meta.isexpr(e, :call) && !isempty(e.args) || return nothing
    f = e.args[1]
    for op in (+, *, -, ^)
        (f === op || f === GlobalRef(Base, nameof(op))) && return nameof(op)
    end
    (f === Base.literal_pow || f === GlobalRef(Base, :literal_pow)) && return :literal_pow
    return nothing
end

# Only pure scalar trees may be shared. In particular a call with the
# same name as a Base operation need not have the same aliasing behavior.
function _node_scalar(e)
    e isa Union{Symbol,Real} && return true
    Meta.isexpr(e, :ref, 2) && return e.args[1] isa Symbol && e.args[2] isa Int
    op = _node_op(e)
    isnothing(op) && return false
    # Newer SymbolicUtils emits Base.literal_pow(^, base, Val(n)).
    # Preserve the original call and never use its result as a destination.
    if op === :literal_pow
        length(e.args) == 4 && e.args[2] === (^) || return false
        exponent = e.args[4]
        return Meta.isexpr(exponent, :call, 2) && exponent.args[1] === Val &&
            exponent.args[2] isa Int && _node_scalar(e.args[3])
    end
    length(e.args) == 3 || (op === :- && length(e.args) == 2) || return false
    op === :^ && !(e.args[3] isa Integer) && return false
    return all(_node_scalar, @view e.args[2:end])
end

function _node_val(e)
    Meta.isexpr(e, :call, 1) && Meta.isexpr(e.args[1], :curly, 2) || return nothing
    name, value = e.args[1].args
    return (name === :Val || name === Val) ? value : nothing
end

function _node_layout(e)
    length(e.args) >= 6 || return false
    # SymbolicUtils.Code.MakeArray: typeof(input), eltype, Val{ndims}(),
    # Val{size}(), entries... . Fall back on a changed calling convention.
    like, el = e.args[2], e.args[3]
    (Meta.isexpr(like, :call, 2) && like.args[1] === :typeof &&
        like.args[2] isa Symbol && isnothing(el)) || return false
    dims = _node_val(e.args[5])
    dims isa Union{Tuple{Int},Tuple{Int,Int}} || return false
    _node_val(e.args[4]) === length(dims) || return false
    n = length(e.args)-5
    all(k -> 0 < k <= n, dims) && prod(dims) == n || return false
    return all(_node_scalar, @view e.args[6:end])
end

_node_mul!(a::AcbFieldElem, b::AcbFieldElem) = Nemo.mul!(a, a, b)
_node_add!(a::AcbFieldElem, b::AcbFieldElem) = Nemo.add!(a, a, b)
_node_mul!(a, b) = a*b
_node_add!(a, b) = a+b

function _node_array(expr)
    counts = Dict{Expr,Int}()
    common = Dict{Expr,Symbol}()
    function count_terms(e)
        isnothing(_node_op(e)) && return
        counts[e] = get(counts, e, 0) + 1
        foreach(count_terms, @view(e.args[2:end]))
    end
    function rewrite(e)
        haskey(counts, e) || return e, false
        haskey(common, e) && return common[e], false
        args = map(rewrite, @view(e.args[2:end]))
        op = _node_op(e)
        own = length(args) == 2 && op in (:+, :*)
        f = if own && args[1][2]
            GlobalRef(@__MODULE__, op === :* ? :_node_mul! : :_node_add!)
        else
            e.args[1]
        end
        value = Expr(:call, f, first.(args)...)
        if counts[e] > 1
            id = gensym(:shared)
            common[e] = id
            return Expr(:(=), id, value), false
        end
        return value, own
    end
    entries = @view expr.args[6:end]
    foreach(count_terms, entries)
    return Expr(:call, expr.args[1:5]..., (first(rewrite(e)) for e in entries)...)
end

function _node_expression(e)
    e isa Expr || return e
    if e.head === :call
        isempty(e.args) && return e
        su = Symbolics.SymbolicUtils
        isdefined(su, :Code) && isdefined(su.Code, :create_array) || return e
        f = e.args[1]
        (f === su.Code.create_array || f === GlobalRef(su.Code, :create_array)) || return e
        return _node_layout(e) ? _node_array(e) : e
    end
    e.head in (:quote, :inert) && return e
    return Expr(e.head, map(_node_expression, e.args)...)
end

function _node_evaluator(f)
    # Only rewrite the generated evaluators used by our Symbolics constructors.
    # Leave custom callable objects and unrecognized output layouts alone.
    rgf = Symbolics.RuntimeGeneratedFunctions
    f isa rgf.RuntimeGeneratedFunction || return f
    original = rgf.get_expression(f)
    rewritten = _node_expression(original)
    isequal(rewritten, original) && return f
    return rgf.RuntimeGeneratedFunction(Symbolics, Symbolics, rewritten)
end

function _tube_node_system(sys)
    cp = sys.compiled
    h, j, dt = map(_node_evaluator, (cp.func_H, cp.func_Jx, cp.func_dt))
    h === cp.func_H && j === cp.func_Jx && dt === cp.func_dt && return sys
    compiled = CompiledHomotopy(h, j, dt, cp.chart_func_H, cp.chart_func_Jx,
        cp.chart_func_dt, cp.projective_coordinates, cp.n_vars,
        cp.projective_patch, cp.patch_template, cp.source, cp.fixed_const_values)
    if isempty(sys.p_start) && isempty(sys.p_const)
        return SpecializedHomotopy(compiled, sys.CC; source=sys.source)
    end
    return SpecializedHomotopy(compiled, AcbFieldElem[sys.p_start...],
        AcbFieldElem[sys.p_end...], AcbFieldElem[sys.p_const...]; source=sys.source)
end
