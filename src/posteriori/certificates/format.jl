export save_certificate, load_certificate, verify_certificate

# v1: the system and requested start are external inputs. Each common
# boundary is stored exactly once. No evaluator, score or executable payload.
struct _WitnessNode
    t::Rational{BigInt}
    x::Vector{AcbFieldElem}
    radius::Float64
end

struct _WitnessTube
    degree::Int
    radii::Vector{Float64}
    inside::Vector{_WitnessNode}
    right::_WitnessNode
end

struct _PathWitness
    mode::Symbol
    first::_WitnessNode
    tubes::Vector{_WitnessTube}
end

# A center is a proposal. Store exact dyadic midpoints, not rounded
# decimal display strings. The checker must prove isolation at these points.
function _write_dyadic(io, x)
    isfinite(x) || throw(ArgumentError("nonfinite node coordinate"))
    m, other, e = Nemo.ZZ(0), Nemo.ZZ(0), Nemo.ZZ(0)
    ccall((:arb_get_interval_fmpz_2exp, Nemo.libflint), Cvoid,
          (Ref{Nemo.ZZRingElem}, Ref{Nemo.ZZRingElem}, Ref{Nemo.ZZRingElem}, Ref{ArbFieldElem}),
          m, other, e, Nemo.midpoint(x))
    print(io, string(BigInt(m); base=16), ' ', e)
end

function _write_witness_node(io, node)
    print(io, "N ", numerator(node.t), ' ', denominator(node.t), ' ', node.radius)
    for z in node.x
        print(io, ' ')
        _write_dyadic(io, real(z))
        print(io, ' ')
        _write_dyadic(io, imag(z))
    end
    println(io)
end

"""
    save_certificate(result, destination; include_interior=nothing)

Write a successful polynomial path to a file or IO stream. By default keep
interior nodes for eager paths. Lazy paths only support the boundaries
format. With `include_interior=false` only
the shared boundaries are stored. Neither mode stores the original HC trace
or a proof that every point of an external trace was included.
"""
function save_certificate(result::PosterioriPathResult, io::IO; include_interior=nothing)
    result.success && result.method === :rouche ||
        throw(ArgumentError("expected a successful polynomial path"))
    edges = result.tubes
    isempty(edges) && throw(ArgumentError("empty path"))
    a = first(edges).a
    lazy = result.node_policy === :lazy
    keep = isnothing(include_interior) ? !lazy : include_interior
    keep && lazy && throw(ArgumentError("lazy paths cannot supply interior node certificates"))
    mode = keep ? :allnodes : :boundaries
    println(io, "CHT-ROUCHE 1 ", mode, ' ', length(a.x), ' ', length(edges))
    _write_witness_node(io, a)
    for e in edges
        e.ok && e.a === a || throw(ArgumentError("disconnected path"))
        inside = keep ? e.inside : ()
        println(io, "T ", e.g, ' ', length(inside), ' ', join(e.r, ' '))
        for node in inside
            _write_witness_node(io, node)
        end
        _write_witness_node(io, e.b)
        a = e.b
    end
    return nothing
end

function save_certificate(result::PosterioriPathResult, path::AbstractString; kwargs...)
    # Validate the chain before opening (and possibly truncating) a file.
    io = IOBuffer()
    save_certificate(result, io; kwargs...)
    write(path, take!(io))
    return path
end

_bad_witness() = throw(ArgumentError("invalid CHT polynomial certificate"))

function _witness_record(io, tag, count)
    fields = split(readline(io))
    length(fields) == count && fields[1] == tag || _bad_witness()
    return fields
end

function _witness_int(s)
    n = tryparse(Int, s)
    isnothing(n) && _bad_witness()
    return n
end

function _witness_radius(s)
    r = tryparse(Float64, s)
    !isnothing(r) && 0 < r < Inf || _bad_witness()
    return r
end

function _read_dyadic(R, mantissa, exponent)
    m = tryparse(BigInt, mantissa; base=16)
    isnothing(m) && _bad_witness()
    v = Nemo.ldexp(R(m), _witness_int(exponent))
    isfinite(v) && Nemo.is_exact(v) || _bad_witness()
    return v
end

function _read_witness_node(io, input::PolynomialInput{N}) where N
    f = _witness_record(io, "N", 4+4N)
    p, q = tryparse(BigInt, f[2]), tryparse(BigInt, f[3])
    !isnothing(p) && !isnothing(q) && q > 0 && 0 <= p <= q || _bad_witness()
    C, R = input.system.CC, input.system.RR
    part(i) = _read_dyadic(R, f[i], f[i+1])
    x = [C(part(i), part(i+2)) for i in 5:4:length(f)]
    return _WitnessNode(p//q, x, _witness_radius(f[4]))
end

"""
    load_certificate(input::PolynomialInput, source)

Parse a versioned polynomial certificate from a path or IO stream. Loading
does not certify the path. Use the generating precision or higher to
represent the saved centers exactly. Malformed records throw ArgumentError.
"""
function load_certificate(input::PolynomialInput{N}, io::IO) where N
    header = _witness_record(io, "CHT-ROUCHE", 5)
    header[2] == "1" && header[3] in ("allnodes","boundaries") || _bad_witness()
    mode = Symbol(header[3])
    count = _witness_int(header[5])
    _witness_int(header[4]) == N && count > 0 || _bad_witness()
    first = _read_witness_node(io, input)
    tubes = _WitnessTube[]
    for _ in 1:count
        row = _witness_record(io, "T", 3+N)
        degree, k = _witness_int(row[2]), _witness_int(row[3])
        degree in (2,3) && k >= 0 && (mode === :allnodes || k == 0) || _bad_witness()
        radii = _witness_radius.(row[4:end])
        inside = _WitnessNode[]
        for _ in 1:k
            push!(inside, _read_witness_node(io, input))
        end
        push!(tubes, _WitnessTube(degree, radii, inside, _read_witness_node(io, input)))
    end
    eof(io) || _bad_witness()
    return _PathWitness(mode, first, tubes)
end

load_certificate(input::PolynomialInput, path::AbstractString) =
    open(io -> load_certificate(input, io), path)
