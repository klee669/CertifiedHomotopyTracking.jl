export save_certificate, load_certificate, verify_certificate

# The system and requested start are external inputs. Each common
# boundary is stored exactly once. No evaluator, score or executable payload.
struct _WitnessNode
    t::Rational{BigInt}
    x::Vector{AcbFieldElem}
    radius::Float64
end

struct _WitnessTube{N}
    degree::Int
    radii::Vector{Float64}
    inside::Vector{_WitnessNode}
    right::_WitnessNode
    # nothing = v1 (full expansion); an empty v2 set still bounds the tail.
    extra_columns::Union{Nothing,Set{NTuple{N,Int}}}
end

struct _ExplicitCurve
    p::Vector{Nemo.AcbPolyRingElem}
    A::Matrix{Nemo.AcbPolyRingElem}
end

struct _PathWitness{N}
    mode::Symbol
    first::_WitnessNode
    tubes::Vector{_WitnessTube{N}}
    curves::Union{Nothing,Vector{_ExplicitCurve}}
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
    save_certificate(result, destination; include_interior=nothing, version=2,
                     format=:compact, input=nothing)
    save_certificate(loaded, destination; format=:explicit, input=problem)

Write a successful polynomial path to a file or IO stream. By default keep
interior nodes for eager paths. Lazy paths only support the boundaries
format. With `include_interior=false` only
the shared boundaries are stored. Neither mode stores the original HC trace
or a proof that every point of an external trace was included. Version 2
records the additional columns selected for explicit expansion. Use
`version=1` for older readers, which expand every column.

With `format=:explicit, input=problem`, materialize a v2 witness's centerlines
and preconditioners once and write their exact dyadic midpoints (version 3).
The input is needed because results do not retain the interpolated matrices.
Conversion is not verification. Always verify the new file against your input
and start; rounding the proposals can change whether the bound passes.
"""
function save_certificate(result::PosterioriPathResult, io::IO; include_interior=nothing,
                          version::Int=2, format::Symbol=:compact, input=nothing)
    version in (1,2) || throw(ArgumentError("unsupported certificate version"))
    if format === :explicit
        input isa PolynomialInput && version == 2 ||
            throw(ArgumentError("explicit export requires input=problem and version 2 as source"))
        buffer = IOBuffer()
        save_certificate(result, buffer; include_interior)
        return save_certificate(load_certificate(input, seekstart(buffer)), io; format, input)
    end
    format === :compact || throw(ArgumentError("expected :compact or :explicit"))
    result.success && result.method === :rouche ||
        throw(ArgumentError("expected a successful polynomial path"))
    edges = result.tubes
    isempty(edges) && throw(ArgumentError("empty path"))
    a = first(edges).a
    lazy = result.node_policy === :lazy
    keep = isnothing(include_interior) ? !lazy : include_interior
    keep && lazy && throw(ArgumentError("lazy paths cannot supply interior node certificates"))
    mode = keep ? :allnodes : :boundaries
    println(io, "CHT-ROUCHE ", version, ' ', mode, ' ', length(a.x), ' ', length(edges))
    _write_witness_node(io, a)
    for e in edges
        e.ok && e.a === a || throw(ArgumentError("disconnected path"))
        inside = keep ? e.inside : ()
        _write_tube_header(io, e.g, length(inside), e.r, version == 2 ? e.extra_columns : nothing)
        for node in inside
            _write_witness_node(io, node)
        end
        _write_witness_node(io, e.b)
        a = e.b
    end
    return nothing
end

function _write_tube_header(io, degree, count, radii, columns)
    print(io, "T ", degree, ' ', count, ' ', join(radii, ' '))
    if !isnothing(columns)
        print(io, ' ', length(columns))
        for beta in columns
            print(io, ' ', join(beta, ' '))
        end
    end
    println(io)
end

# Ascending powers per polynomial; matrix entries in Julia column-major order.
function _write_polynomials(io, tag, polys, degree)
    print(io, tag)
    for f in polys
        Nemo.degree(f) <= degree || throw(ArgumentError("unexpected polynomial degree"))
        for k in 0:degree
            z = Nemo.coeff(f, k)
            print(io, ' ')
            _write_dyadic(io, real(z))
            print(io, ' ')
            _write_dyadic(io, imag(z))
        end
    end
    println(io)
end

function save_certificate(w::_PathWitness{N}, io::IO; format::Symbol=:explicit, input) where N
    input isa PolynomialInput{N} && format === :explicit && isnothing(w.curves) &&
        !isempty(w.tubes) && all(e -> !isnothing(e.extra_columns), w.tubes) ||
        throw(ArgumentError("expected a compact v2 witness and matching polynomial input"))
    sys = input.system
    _, v = Nemo.polynomial_ring(sys.CC, "v"; cached=false)
    a = _replay_node(sys, w.first)
    isnothing(a) && throw(ArgumentError("cannot reconstruct the first node"))
    println(io, "CHT-ROUCHE 3 ", w.mode, ' ', N, ' ', length(w.tubes))
    _write_witness_node(io, w.first)
    for e in w.tubes
        b = _replay_node(sys, e.right)
        isnothing(b) && throw(ArgumentError("cannot reconstruct a boundary node"))
        curve = _replay_curve(sys, v, a, b, e.degree)
        isnothing(curve) && throw(ArgumentError("cannot reconstruct a preconditioner"))
        _write_tube_header(io, e.degree, length(e.inside), e.radii, e.extra_columns)
        _write_polynomials(io, "P", curve.p, 3)
        _write_polynomials(io, "A", curve.A, e.degree)
        for node in e.inside
            _write_witness_node(io, node)
        end
        _write_witness_node(io, e.right)
        a = b
    end
    return nothing
end

function save_certificate(result::Union{PosterioriPathResult,_PathWitness}, path::AbstractString; kwargs...)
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

function _read_polynomials(io, tag, P, sys, count, degree)
    stride = 4*(degree+1)
    fields = _witness_record(io, tag, 1+stride*count)
    part(i) = _read_dyadic(sys.RR, fields[i], fields[i+1])
    polys = Vector{Nemo.AcbPolyRingElem}(undef, count)
    for j in 1:count
        f = P()
        for k in 0:degree
            i = 2 + stride*(j-1) + 4*k
            Nemo.setcoeff!(f, k, sys.CC(part(i), part(i+2)))
        end
        polys[j] = f
    end
    return polys
end

function _read_columns(fields, input::PolynomialInput{N}) where N
    # Check the count against the line length before iterating or allocating.
    count = _witness_int(fields[4+N])
    divrem(length(fields)-4-N, N) == (count, 0) || _bad_witness()
    selected = Set{NTuple{N,Int}}()
    for j in 0:count-1
        beta = ntuple(i -> _witness_int(fields[4+N+j*N+i]), Val(N))
        remaining = input.degree
        for k in beta
            0 <= k <= remaining || _bad_witness()
            remaining -= k
        end
        input.degree - remaining >= 3 && !(beta in selected) || _bad_witness()
        push!(selected, beta)
    end
    return selected
end

"""
    load_certificate(input::PolynomialInput, source)

Parse a compact (v1/v2) or explicit (v3) polynomial certificate. Loading
does not certify the path. Use the generating precision or higher to
represent the saved centers exactly. Malformed records throw ArgumentError.
"""
function load_certificate(input::PolynomialInput{N}, io::IO) where N
    header = _witness_record(io, "CHT-ROUCHE", 5)
    header[2] in ("1","2","3") && header[3] in ("allnodes","boundaries") || _bad_witness()
    selective = header[2] != "1"
    explicit = header[2] == "3"
    mode = Symbol(header[3])
    count = _witness_int(header[5])
    _witness_int(header[4]) == N && count > 0 || _bad_witness()
    first = _read_witness_node(io, input)
    tubes = _WitnessTube{N}[]
    curves = explicit ? _ExplicitCurve[] : nothing
    P = explicit ? Base.first(Nemo.polynomial_ring(input.system.CC, "v"; cached=false)) : nothing
    for _ in 1:count
        row = split(readline(io))
        (selective ? length(row) >= 4+N : length(row) == 3+N) && row[1] == "T" || _bad_witness()
        degree, k = _witness_int(row[2]), _witness_int(row[3])
        degree in (2,3) && k >= 0 && (mode === :allnodes || k == 0) || _bad_witness()
        radii = _witness_radius.(row[4:3+N])
        columns = selective ? _read_columns(row, input) : nothing
        if explicit
            p = _read_polynomials(io, "P", P, input.system, N, 3)
            A = _read_polynomials(io, "A", P, input.system, N*N, degree)
            push!(curves, _ExplicitCurve(p, reshape(A, N, N)))
        end
        inside = _WitnessNode[]
        for _ in 1:k
            push!(inside, _read_witness_node(io, input))
        end
        push!(tubes, _WitnessTube{N}(degree, radii, inside, _read_witness_node(io, input), columns))
    end
    eof(io) || _bad_witness()
    return _PathWitness(mode, first, tubes, curves)
end

load_certificate(input::PolynomialInput, path::AbstractString) =
    open(io -> load_certificate(input, io), path)
