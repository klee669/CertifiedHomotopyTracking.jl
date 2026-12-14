import HomotopyContinuation

_complex_f64_vector(values) = ComplexF64[ComplexF64(value) for value in values]

"""
    PosterioriTracker

Cache object used to reconstruct HomotopyContinuation.jl systems/homotopies from
CHT source metadata for a posteriori certification.

Construct one with [`prepare_posteriori_tracker`](@ref). Most users should call
[`certify_posteriori`](@ref) directly; the tracker is mainly useful when
you want to inspect or reuse the reconstructed HomotopyContinuation.jl objects.
"""
mutable struct PosterioriTracker
    compiled::CompiledHomotopy
    source::HomotopySourceData
    cht_system_cache::Any
    hc_system_cache::Any
    hc_homotopy_cache::Any
    hc_variables_cache::Any
    hc_parameters_cache::Any
    hc_parameter_values_cache::Any
    hc_t_cache::Any
end

"""
    prepare_posteriori_tracker(compiled_or_sys) -> PosterioriTracker

Create a tracker cache for a [`CompiledHomotopy`](@ref) or [`SpecializedHomotopy`](@ref).

The input must contain source metadata, which is produced by the current
`compile_*` constructors and [`straight_line_homotopy`](@ref).
"""
function prepare_posteriori_tracker(compiled::CompiledHomotopy)
    compiled.source === nothing &&
        throw(ArgumentError("compiled homotopy does not contain source metadata. Recompile it with compile_edge_homotopy or compile_homotopy."))
    return PosterioriTracker(compiled, compiled.source, nothing, nothing, nothing, nothing, nothing, nothing, nothing)
end

function prepare_posteriori_tracker(sys::SpecializedHomotopy)
    source = sys.source === nothing ? sys.compiled.source : sys.source
    source === nothing &&
        throw(ArgumentError("specialized homotopy does not contain source metadata. Rebuild it with source-aware constructors."))
    tracker = PosterioriTracker(sys.compiled, source, sys, nothing, nothing, nothing, nothing, nothing, nothing)
    tracker.cht_system_cache = sys
    if source.kind === :direct && (!isempty(sys.p_start) || !isempty(sys.p_const))
        tracker.hc_parameter_values_cache = ComplexF64[
            _complex_f64_vector(sys.p_start);
            _complex_f64_vector(sys.p_const)
        ]
    end
    return tracker
end

_source_variable_name(v) = String(Symbol(v))

function _make_hc_variable_map(source::HomotopySourceData)
    vars = HomotopyContinuation.Variable[HomotopyContinuation.Variable(_source_variable_name(v)) for v in source.variables]
    params = HomotopyContinuation.Variable[HomotopyContinuation.Variable(_source_variable_name(p)) for p in source.parameters]
    consts = HomotopyContinuation.Variable[HomotopyContinuation.Variable(_source_variable_name(c)) for c in source.const_vars]
    t_var = source.t_var === nothing ? nothing : HomotopyContinuation.Variable(_source_variable_name(source.t_var))

    mapping = Dict{Any,Any}()
    for (src, dst) in zip(source.variables, vars)
        mapping[src] = dst
        mapping[Symbolics.unwrap(src)] = dst
    end
    for (src, dst) in zip(source.parameters, params)
        mapping[src] = dst
        mapping[Symbolics.unwrap(src)] = dst
    end
    for (src, dst) in zip(source.const_vars, consts)
        mapping[src] = dst
        mapping[Symbolics.unwrap(src)] = dst
    end
    if source.t_var !== nothing
        mapping[source.t_var] = t_var
        mapping[Symbolics.unwrap(source.t_var)] = t_var
    end

    return mapping, vars, params, consts, t_var
end

function _symbolics_to_hc_expr(expr, mapping::Dict{Any,Any})
    if haskey(mapping, expr)
        return mapping[expr]
    elseif expr isa Complex
        return _symbolics_to_hc_expr(real(expr), mapping) +
               im * _symbolics_to_hc_expr(imag(expr), mapping)
    elseif expr isa Number && !(expr isa Num)
        return expr
    end

    unwrapped = try
        Symbolics.unwrap(expr)
    catch
        expr
    end
    haskey(mapping, unwrapped) && return mapping[unwrapped]
    unwrapped isa Number && return unwrapped
    if !Symbolics.istree(unwrapped)
        literal = try
            Symbolics.value(unwrapped)
        catch
            nothing
        end
        literal isa Number && return literal
    end

    if Symbolics.istree(unwrapped)
        op = Symbolics.operation(unwrapped)
        args = [_symbolics_to_hc_expr(arg, mapping) for arg in Symbolics.arguments(unwrapped)]
        if op === +
            return sum(args)
        elseif op === *
            return prod(args)
        elseif op === ^
            return args[1] ^ args[2]
        elseif op === /
            return args[1] / args[2]
        else
            return op(args...)
        end
    end

    throw(ArgumentError("cannot convert symbolic expression to HomotopyContinuation.jl expression: $expr"))
end

function _build_posteriori_hc_system!(tracker::PosterioriTracker, variable_map=_make_hc_variable_map(tracker.source))
    source = tracker.source
    source.projective &&
        throw(ArgumentError("posteriori HC.jl source reconstruction for projective compiled homotopies is not implemented yet."))

    mapping, vars, params, consts, t_var = variable_map
    equations = [_symbolics_to_hc_expr(eq, mapping) for eq in source.equations]

    tracker.hc_variables_cache = vars
    tracker.hc_parameters_cache = HomotopyContinuation.Variable[params; consts]
    tracker.hc_t_cache = t_var

    if source.kind === :edge
        tracker.hc_system_cache = HomotopyContinuation.System(
            equations;
            variables = vars,
            parameters = tracker.hc_parameters_cache,
        )
    elseif source.kind === :direct
        tracker.hc_homotopy_cache = HomotopyContinuation.Homotopy(
            equations,
            vars,
            t_var;
            parameters = tracker.hc_parameters_cache,
        )
    else
        throw(ArgumentError("unknown homotopy source kind: $(source.kind)"))
    end

    return tracker
end

"""
    posteriori_hc_system(tracker::PosterioriTracker)

Return a reconstructed HomotopyContinuation.jl `System` for an edge homotopy
source.

This is an HC.jl `System`, not a CHT [`SpecializedHomotopy`](@ref). It is only
defined for parameter/edge homotopies; direct homotopies reconstruct directly as
HomotopyContinuation.jl `Homotopy` objects.
"""
function posteriori_hc_system(tracker::PosterioriTracker)
    tracker.source.kind === :edge ||
        throw(ArgumentError("posteriori_hc_system is only defined for edge homotopy sources."))
    tracker.hc_system_cache === nothing && _build_posteriori_hc_system!(tracker)
    return tracker.hc_system_cache
end

"""
    posteriori_hc_homotopy(tracker; kwargs...)

Return a HomotopyContinuation.jl homotopy reconstructed from `tracker`.

For direct homotopies this returns the reconstructed HC.jl `Homotopy`. For
parameter/edge homotopies it combines the reconstructed HC.jl `System` with the
stored start and target parameter values and returns an HC.jl parameter
homotopy.

# Options

- `start_parameters`, `target_parameters`: parameter endpoint values for edge
  sources. If `tracker` was prepared from a [`SpecializedHomotopy`](@ref), these default to
  the system's stored `p_start` and `p_end`.
- `const_parameters=ComplexF64[]`: fixed constants for edge sources.
- `parameter_values=nothing`: fixed parameter vector for direct homotopies.
"""
function posteriori_hc_homotopy(
    tracker::PosterioriTracker;
    start_parameters = nothing,
    target_parameters = nothing,
    const_parameters = ComplexF64[],
    parameter_values = nothing,
)
    source = tracker.source
    if source.kind === :direct
        tracker.hc_homotopy_cache === nothing && _build_posteriori_hc_system!(tracker)
        values = parameter_values === nothing ? tracker.hc_parameter_values_cache : parameter_values
        values === nothing && return tracker.hc_homotopy_cache
        return HomotopyContinuation.fix_parameters(tracker.hc_homotopy_cache, _complex_f64_vector(values))
    elseif source.kind === :edge
        if tracker.cht_system_cache !== nothing
            start_parameters === nothing && (start_parameters = tracker.cht_system_cache.p_start)
            target_parameters === nothing && (target_parameters = tracker.cht_system_cache.p_end)
            isempty(const_parameters) && (const_parameters = tracker.cht_system_cache.p_const)
        end
        start_parameters === nothing &&
            throw(ArgumentError("start_parameters are required for an edge homotopy source."))
        target_parameters === nothing &&
            throw(ArgumentError("target_parameters are required for an edge homotopy source."))
        tracker.hc_system_cache === nothing && _build_posteriori_hc_system!(tracker)
        start = ComplexF64[_complex_f64_vector(start_parameters); _complex_f64_vector(const_parameters)]
        target = ComplexF64[_complex_f64_vector(target_parameters); _complex_f64_vector(const_parameters)]
        length(start) == length(tracker.hc_parameters_cache) ||
            throw(DimensionMismatch("start_parameters plus const_parameters must match the stored source parameters."))
        length(target) == length(tracker.hc_parameters_cache) ||
            throw(DimensionMismatch("target_parameters plus const_parameters must match the stored source parameters."))
        return HomotopyContinuation.ParameterHomotopy(
            tracker.hc_system_cache;
            start_parameters = start,
            target_parameters = target,
        )
    else
        throw(ArgumentError("unknown homotopy source kind: $(source.kind)"))
    end
end

function _posteriori_default_t_start(source::HomotopySourceData)
    return source.kind === :direct ? 0.0 : 1.0
end

function _posteriori_default_t_target(source::HomotopySourceData)
    return source.kind === :direct ? 1.0 : 0.0
end

_posteriori_default_time_map(source::HomotopySourceData) = _posteriori_default_time_map(source.kind)
function _posteriori_default_time_map(kind::Symbol)
    # Near the HC target, distinct Float64 times can round to the same 1-t.
    return kind === :edge ? (t -> 1 - Rational{BigInt}(t)) : identity
end

const DEFAULT_POSTERIORI_NODE_REFINEMENT_RADIUS = 1e-8
const DEFAULT_POSTERIORI_REFINEMENT_TAU = 0.125
