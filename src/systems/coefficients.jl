function _symbolic_const_value(x)
    x isa Number && !(x isa Num) && return x
    isempty(Symbolics.get_variables(x)) || return nothing
    u = Symbolics.unwrap(x)
    return Symbolics.SymbolicUtils.isconst(u) ? Symbolics.SymbolicUtils.unwrap_const(u) : nothing
end

function _fixed_complex_coeff_parameter(coeff, coeff_vars, coeff_values, coeff_map)
    if haskey(coeff_map, coeff)
        return coeff_map[coeff]
    end

    var = Symbolics.variable(gensym(:complex_coeff))
    coeff_map[coeff] = var
    push!(coeff_vars, var)
    push!(coeff_values, coeff)
    return var
end

_as_num(x) = x isa Num ? x : Num(x)

# Keep coefficient arithmetic exact while extracting a factor. Do not
# distribute a product over sums before evaluating it in the ball field.
_exact_factor(x::Integer) = big(x)
_exact_factor(x::Rational) = big(x)
_exact_factor(x::AbstractFloat) = Rational{BigInt}(x)
_exact_factor(x) = x

function _split_numeric_factor(term)
    value = _symbolic_const_value(term)
    value !== nothing && return value, Num(1)

    term_num = _as_num(term)
    unwrapped = Symbolics.unwrap(term_num)
    op = try
        Symbolics.operation(unwrapped)
    catch
        return 1, term_num
    end
    args = Symbolics.arguments(unwrapped)

    if op === (*)
        coeff = 1
        factor = Num(1)
        for arg in args
            arg_coeff, arg_factor = _split_numeric_factor(_as_num(arg))
            if !isone(arg_coeff)
                coeff = isone(coeff) ? arg_coeff : _exact_factor(coeff) * _exact_factor(arg_coeff)
            end
            factor *= arg_factor
        end
        return coeff, factor
    elseif op === (/)
        num_coeff, num_factor = _split_numeric_factor(_as_num(args[1]))
        den_coeff, den_factor = _split_numeric_factor(_as_num(args[2]))
        num, den = _exact_factor(num_coeff), _exact_factor(den_coeff)
        coeff = num isa Integer && den isa Integer ? num // den : num / den
        return coeff, num_factor / den_factor
    else
        return 1, term_num
    end
end

function _term_coefficients(expr)
    terms = Dict{Num,Any}()
    for term in Symbolics.terms(expr)
        coeff, factor = _split_numeric_factor(term)
        terms[factor] = haskey(terms, factor) ?
            _exact_factor(terms[factor]) + _exact_factor(coeff) : coeff
    end
    return terms
end

function _parameterize_complex_coefficients(expr, x_vars, coeff_vars, coeff_values, coeff_map)
    expr isa Num && return expr
    expr isa Complex{Num} || error("Expected a Symbolics Num or Complex{Num} expression, got $(typeof(expr)).")

    re_terms = _term_coefficients(real(expr))
    im_terms = _term_coefficients(imag(expr))
    out = Num(0)
    for factor in sort!(collect(union(keys(re_terms), keys(im_terms))); by=string)
        re_coeff = get(re_terms, factor, 0)
        im_coeff = get(im_terms, factor, 0)

        if iszero(im_coeff)
            out += re_coeff * factor
        else
            # complex(re, im) would promote 1//3 or 2^53+1 to Float64
            # when the other part is a Float64. Convert each part only in C.
            coeff = Complex{Real}(re_coeff, im_coeff)
            coeff_param = _fixed_complex_coeff_parameter(coeff, coeff_vars, coeff_values, coeff_map)
            out += coeff_param * factor
        end
    end

    return out
end

function _parameterize_complex_coefficients(exprs::AbstractVector, x_vars)
    coeff_vars = Num[]
    coeff_values = Any[]
    coeff_map = Dict{Any, Num}()

    new_exprs = [
        _parameterize_complex_coefficients(expr, x_vars, coeff_vars, coeff_values, coeff_map)
        for expr in exprs
    ]

    return new_exprs, coeff_vars, coeff_values, coeff_map
end

function _parameterize_complex_coefficients!(exprs::AbstractVector, x_vars, coeff_vars, coeff_values, coeff_map)
    return [
        _parameterize_complex_coefficients(expr, x_vars, coeff_vars, coeff_values, coeff_map)
        for expr in exprs
    ]
end

# Avoid a rounded BigFloat intermediate for non-dyadic rational constants.
_coefficient_part(::AcbField, x::Rational) = Nemo.QQ(x)
_coefficient_part(_, x) = x

function _coefficient_value(CCRing, coeff)
    coeff isa Complex && return CCRing(_coefficient_part(CCRing, real(coeff)),
                                      _coefficient_part(CCRing, imag(coeff)))
    return CCRing(_coefficient_part(CCRing, coeff))
end
