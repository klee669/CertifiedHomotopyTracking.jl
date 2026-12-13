export CircuitInput, PolynomialInput

"""
    CircuitInput(sys::SpecializedHomotopy)
    CircuitInput(compiled::CompiledHomotopy, CC::AcbField)

Prepare a square affine arithmetic circuit. Select the polynomial verifier
for polynomials of time degree at most one, otherwise use the circuit
verifier. No denominators are cleared. Only poles still present in the
compiled expression can be detected. Use `PolynomialInput` to require the
polynomial backend explicitly.
"""
abstract type CircuitInput{N} end

# Same layout as the original tube kernel: equation, time exponent,
# spatial multi-index, coefficient enclosure in the node system's field.
const _TubeTerm{N} = Tuple{Int,Int,NTuple{N,Int},AcbFieldElem}

"""
    PolynomialInput(sys::SpecializedHomotopy)
    PolynomialInput(compiled::CompiledHomotopy, CC::AcbField)

Prepare a square affine-coordinate polynomial homotopy for the polynomial
tube verifier. Time is CHT time and must have degree at most one after
parameter specialization. Use the normal CHT constructors; specialize
edges with `make_edge_system` first.

The node system is the source of truth. Its compiled H is evaluated once
on polynomial generators to make `terms`, leaving the factored evaluator
intact for nodes. The numerical HC adapter uses the same specialization.
For an external rational parameter use `CC(Nemo.QQ(q))`. Values already
supplied as Acb balls are taken as given, not rationally reconstructed.
Treat the prepared data as read-only; prepare again to change parameters
or precision. This does not select a different tracking algorithm.
"""
struct PolynomialInput{N} <: CircuitInput{N}
    system::SpecializedHomotopy
    terms::Vector{_TubeTerm{N}}
    degree::Int

    function PolynomialInput(system::SpecializedHomotopy, ::Val{N}, mode::Val{kind}) where {N,kind}
        terms = _tube_terms(system, Val(N); allow_fallback=kind === :circuit)
        isnothing(terms) && return _GeneralCircuitInput{N}(system)
        degree = maximum(term -> sum(term[3]), terms; init=0)
        new{N}(system, terms, degree)
    end
end

struct _GeneralCircuitInput{N} <: CircuitInput{N}
    system::SpecializedHomotopy
end

function _prepare_input(sys, mode::Val{kind}) where kind
    source = sys.source
    source !== nothing && source.kind in (:direct, :edge) ||
        throw(ArgumentError("expected a direct or edge homotopy with source metadata"))
    (sys.projective_coordinates || source.projective) &&
        throw(ArgumentError("expected affine coordinates"))
    _check_polynomial_specialization(sys, source)
    n = length(source.variables)
    n > 0 && length(source.equations) == n == sys.compiled.n_vars ||
        throw(DimensionMismatch("a nonempty square system is required"))
    substitutions, division = _expression_constants(source, sys.CC, mode)
    system = _polynomial_specialization(sys, substitutions)
    division && return _GeneralCircuitInput{n}(system)
    return PolynomialInput(system, Val(n), mode)
end

PolynomialInput(sys::SpecializedHomotopy) = _prepare_input(sys, Val(:polynomial))
CircuitInput(sys::SpecializedHomotopy) = _prepare_input(sys, Val(:circuit))

function _check_polynomial_specialization(sys, source)
    if source.kind === :direct
        # The straight-line constructor specializes an edge with a fixed
        # gamma, and supplies direct-time metadata instead of the edge's.
        if !isempty(sys.p_start)
            length(sys.p_start) == length(sys.p_end) == 1 &&
                isequal(only(sys.p_start), only(sys.p_end)) ||
                throw(ArgumentError("a direct homotopy cannot have varying edge parameters"))
        end
        length(source.parameters) + length(source.const_vars) == length(sys.p_start) + length(sys.p_const) ||
            throw(DimensionMismatch("wrong number of fixed parameters"))
    else
        length(sys.p_start) == length(sys.p_end) == length(source.parameters) ||
            throw(DimensionMismatch("wrong number of edge parameters"))
        length(sys.p_const) == length(source.const_vars) ||
            throw(DimensionMismatch("wrong number of fixed parameters"))
    end
    if isempty(sys.p_start) || source.kind === :edge
        source === sys.compiled.source ||
            throw(ArgumentError("source metadata does not belong to the compiled system"))
    end
end

# Deep-copying a whole system can detach the field from the parents of its
# Acb elements. Retain the field and compiled circuit, and own only the values.
function _polynomial_specialization(sys, substitutions)
    src = sys.source
    values(xs) = AcbFieldElem[deepcopy(x) for x in xs]
    starts, ends, fixed = values(sys.p_start), values(sys.p_end), values(sys.p_const)
    if isempty(substitutions) && src === sys.compiled.source
        isempty(starts) && isempty(fixed) && return SpecializedHomotopy(sys.compiled, sys.CC; source=src)
        return SpecializedHomotopy(sys.compiled, starts, ends, fixed; source=src)
    end

    # A Rational literal inside the generated H or its derivatives would be
    # rounded via BigFloat. Bind it as a single outward-rounded Acb parameter.
    equations = [Symbolics.substitute(eq, substitutions) for eq in src.equations]
    constants = collect(src.const_vars)
    for (q, variable) in substitutions
        push!(constants, variable)
        push!(fixed, sys.CC(Nemo.QQ(_symbolic_const_value(q))))
    end
    if src.kind === :direct
        # straight_line_homotopy stores the constant gamma in both edge slots.
        # Bind it once, so interval dependency cannot introduce a t^2 term.
        constants = Num[src.parameters; constants]
        compiled = _compile_direct_homotopy(equations, src.variables, src.t_var,
                                            constants, Any[], false)
        return SpecializedHomotopy(compiled, AcbFieldElem[], AcbFieldElem[], [starts; fixed])
    end
    compiled = compile_edge_homotopy(equations, src.variables, src.parameters; const_vars=constants)
    return make_edge_system(compiled, starts, ends, fixed)
end

function PolynomialInput(compiled::CompiledHomotopy, CC::AcbField)
    compiled.source !== nothing && compiled.source.kind === :direct ||
        throw(ArgumentError("specialize parameter homotopies with make_edge_system first"))
    return PolynomialInput(SpecializedHomotopy(compiled, CC))
end

function CircuitInput(cp::CompiledHomotopy, CC::AcbField)
    cp.source !== nothing && cp.source.kind === :direct ||
        throw(ArgumentError("specialize parameter homotopies with make_edge_system first"))
    return CircuitInput(SpecializedHomotopy(cp, CC))
end

function _expression_constants(source, CC, ::Val{kind}) where kind
    substitutions = Dict{Num,Num}()
    division = Ref(false)
    function check(expr)
        x = Symbolics.unwrap(expr)
        if !Symbolics.istree(x)
            if Symbolics.SymbolicUtils.isconst(x)
                q = Symbolics.SymbolicUtils.unwrap_const(x)
                # Keep small, exactly representable dyadics in the existing
                # circuit. In particular, dense systems need no second JIT.
                if q isa Rational && !(ispow2(denominator(q)) && Nemo.contains(real(CC(q)), q))
                    get!(substitutions, Num(q)) do
                        Symbolics.variable(gensym(:coefficient))
                    end
                end
            end
            return
        end
        op = Symbolics.operation(x)
        args = Symbolics.arguments(x)
        if op === (^)
            exponent = _symbolic_const_value(Num(args[2]))
            exponent isa Integer && (kind === :circuit || exponent >= 0) ||
                throw(ArgumentError("invalid exponent for $kind input"))
            exponent < 0 && (division[] = true)
        elseif op === (/)
            divisor = _symbolic_const_value(Num(args[2]))
            (isnothing(divisor) ? kind === :circuit : !iszero(divisor)) ||
                throw(ArgumentError("expected division by a nonzero scalar"))
            isnothing(divisor) && (division[] = true)
        elseif kind === :circuit && op === inv
            division[] = true
        elseif !(op in (+, -, *))
            throw(ArgumentError("unsupported $kind operation: $op"))
        end
        foreach(check, args)
    end
    foreach(check, source.equations)
    return substitutions, division[]
end

function _tube_terms(sys, ::Val{N}; allow_fallback=false) where N
    ring, generators = Nemo.polynomial_ring(sys.CC, ["x$i" for i in 1:N+1]; cached=false)
    equations = evaluate_H(sys, generators[1:N], generators[end])
    length(equations) == N || throw(DimensionMismatch("wrong number of compiled equations"))
    terms = _TubeTerm{N}[]
    for (row, equation) in enumerate(equations)
        poly = ring(equation)
        for (powers, coefficient) in zip(Nemo.exponent_vectors(poly), Nemo.coefficients(poly))
            if powers[end] > 1
                allow_fallback && return nothing
                throw(ArgumentError("equation $row has time degree $(powers[end]); expected at most one"))
            end
            isfinite(coefficient) || throw(ArgumentError("nonfinite coefficient in equation $row"))
            push!(terms, (row, powers[end], ntuple(i -> powers[i], Val(N)), coefficient))
        end
    end
    return terms
end

posteriori_hc_homotopy(input::CircuitInput) =
    posteriori_hc_homotopy(prepare_posteriori_tracker(input.system))

CircuitInput(cp::CompiledHomotopy; precision::Integer=256) = CircuitInput(cp, AcbField(precision))
PolynomialInput(cp::CompiledHomotopy; precision::Integer=256) = PolynomialInput(cp, AcbField(precision))
