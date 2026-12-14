# Optimize only the scalar arguments of a Symbolics output array, never
# control flow. Each evaluation owns its common subexpressions. In particular,
# a variable, a parameter, a power or a shared temporary is never a destination.
function _node_op(e)
    e isa Expr && e.head === :call || return nothing
    f = e.args[1]
    return f isa GlobalRef ? f.name : f isa Function ? nameof(f) : f
end

_node_mul!(a::AcbFieldElem, b::AcbFieldElem) = Nemo.mul!(a, a, b)
_node_add!(a::AcbFieldElem, b::AcbFieldElem) = Nemo.add!(a, a, b)
_node_mul!(a, b) = a*b
_node_add!(a, b) = a+b

function _node_array(expr)
    counts = Dict{Expr,Int}()
    common = Dict{Expr,Symbol}()
    function count_terms(e)
        _node_op(e) in (:+, :*, :-, :^) || return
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
    _node_op(e) === :create_array && length(e.args) >= 6 && return _node_array(e)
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
