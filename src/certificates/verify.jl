# Algorithm 8. Use only the supplied system and witness, not TubePlan,
# optimized node evaluators, generation caches or the radius search.
function _replay_inverse(sys, x, t)
    C = sys.CC
    J = evaluate_Jac(sys, get_mid_vec(x), get_mid(t))
    ok, M = Nemo.is_invertible_with_inverse(Nemo.matrix(C, C.(J)))
    ok || return nothing
    return [M[i,j] for i in axes(J,1), j in axes(J,2)]
end

function _replay_node(sys, node; tangent=true)
    C, R = sys.CC, sys.RR
    n, r = sys.compiled.n_vars, node.radius
    length(node.x) == n && 0 < r < Inf && 0 <= node.t <= 1 || return nothing
    all(z -> isfinite(z) && Nemo.is_exact(real(z)) && Nemo.is_exact(imag(z)), node.x) ||
        return nothing
    x, t = C.(node.x), C(Nemo.QQ(node.t))
    A = _replay_inverse(sys, x, t)
    isnothing(A) && return nothing

    # Recheck the square Moore box directly, without refinement or a
    # generator-provided preconditioner, norm or success flag.
    u = R("0 +/- 1")
    box = fill(C(u,u), n)
    H = C.(evaluate_H(sys, x, t))
    J = C.(evaluate_Jac(sys, x + r*box, t))
    K = -(A*H) ./ C(r) + (Matrix{Int}(I,n,n) - A*J)*box
    all(z -> abs(real(z)) < 1//8 && abs(imag(z)) < 1//8, K) || return nothing
    velocity = tangent ? -A*C.(evaluate_dt(sys, x, t)) : AcbFieldElem[]
    all(isfinite, velocity) || return nothing
    return (; t=node.t, x, radius=r, A, velocity)
end

# Independent Hermite basis and Lagrange interpolation for the stored degree.
function _replay_curve(sys, v, a, b, degree)
    C = sys.CC
    h = C(Nemo.QQ(b.t-a.t))
    T = C(Nemo.QQ(a.t)) + h*v
    p = [a.x[i]*(1+2v)*(1-v)^2 + b.x[i]*v^2*(3-2v) +
         h*(a.velocity[i]*v*(1-v)^2 + b.velocity[i]*v^2*(v-1)) for i in eachindex(a.x)]
    sites = degree == 2 ? C.([0,1,1//2]) : C.([0,1,1//2,1//4])
    samples = [a.A, b.A]
    for s in sites[3:end]
        M = _replay_inverse(sys, [Nemo.evaluate(q,s) for q in p], Nemo.evaluate(T,s))
        isnothing(M) && return nothing
        push!(samples, M)
    end
    basis = [prod((v-sites[j])*inv(sites[i]-sites[j]) for j in eachindex(sites) if j != i)
             for i in eachindex(sites)]
    A = [sum(samples[k][i,j]*basis[k] for k in eachindex(sites))
         for i in eachindex(a.x), j in eachindex(a.x)]
    return (; p, T, A)
end

function _replay_contains(sys, p, a, b, node, r)
    s = sys.CC(Nemo.QQ((node.t-a.t)/(b.t-a.t)))
    return all(i -> abs(Nemo.evaluate(p[i], s)-node.x[i]) + 2*sys.RR(node.radius) < r[i],
               eachindex(p))
end

# Owned by a single verification. No polynomial or scalar here escapes as a bound.
struct _ReplayScratch
    reversed::Nemo.AcbPolyRingElem
    shifted::Nemo.AcbPolyRingElem
    coefficient::AcbFieldElem
    quotient::AcbFieldElem
    magnitude::ArbFieldElem
    one::AcbFieldElem
    divisors::Dict{Int,Vector{AcbFieldElem}}
end
_ReplayScratch(P, C, R) = _ReplayScratch(P(), P(), C(), C(), R(), C(1),
                                        Dict{Int,Vector{AcbFieldElem}}())

function _replay_read!(x, f, k)
    ccall((:acb_poly_get_coeff_acb, Nemo.libflint), Cvoid,
          (Ref{AcbFieldElem}, Ref{Nemo.AcbPolyRingElem}, Int), x, f, k)
end

# With f(v) = sum a_k v^k, the coefficient of z^(n-j) in
# sum a_k (1+z)^(n-k) is binomial(n,j) times the j-th Bernstein
# coefficient. Reverse at the actual degree and translate by one.
function _replay_bound(f, C, R, work=_ReplayScratch(parent(f), C, R))
    n = Nemo.degree(f)
    n < 0 && return R(0)
    divisors = get!(work.divisors, n) do
        [C(binomial(big(n), j)) for j in 0:n]
    end
    # Degree can decrease between successive columns; clear stale powers.
    Nemo.zero!(work.reversed)
    for j in 0:n
        _replay_read!(work.coefficient, f, n-j)
        Nemo.setcoeff!(work.reversed, j, work.coefficient)
    end
    ccall((:acb_poly_taylor_shift, Nemo.libflint), Cvoid,
          (Ref{Nemo.AcbPolyRingElem}, Ref{Nemo.AcbPolyRingElem}, Ref{AcbFieldElem}, Int),
          work.shifted, work.reversed, work.one, precision(C))
    upper = 0.0
    for j in 0:n
        _replay_read!(work.coefficient, work.shifted, n-j)
        Nemo.div!(work.quotient, work.coefficient, divisors[j+1])
        ccall((:acb_abs, Nemo.libflint), Cvoid,
              (Ref{ArbFieldElem}, Ref{AcbFieldElem}, Int),
              work.magnitude, work.quotient, precision(C))
        upper = max(upper, Float64(work.magnitude, RoundUp))
    end
    return R(upper)
end

# Use only the caller's own circuit. The first variable is time; leave the
# spatial variables unshifted until we know the curve on the current tube.
function _replay_equations(sys, ::Val{N}) where N
    ring, vars = Nemo.polynomial_ring(sys.CC, ["v"; ["w$j" for j in 1:N]]; cached=false)
    H = evaluate_H(sys, vars[2:end], vars[1])
    return [ring(f) for f in H]
end

# For each fixed set of other exponents, substitute w + p by repeated
# synthetic division. Successive remainders give every coefficient in w.
function _translate_axis(coeffs::Dict{NTuple{N,Int},Nemo.AcbPolyRingElem},
                         axis, p, P) where N
    groups = Dict{NTuple{N,Int},Vector{Nemo.AcbPolyRingElem}}()
    for (beta, c) in coeffs
        key = Base.setindex(beta, 0, axis)
        line = get!(() -> Nemo.AcbPolyRingElem[], groups, key)
        while length(line) <= beta[axis]
            push!(line, P())
        end
        line[beta[axis]+1] = c
    end
    translated = empty(coeffs)
    tmp = P()
    for (key, line) in groups
        for start in 1:length(line)-1
            for k in length(line)-1:-1:start
                Nemo.mul!(tmp, p, line[k+1])
                Nemo.add!(line[k], line[k], tmp)
            end
        end
        for k in eachindex(line)
            translated[Base.setindex(key, k-1, axis)] = line[k]
        end
    end
    return translated
end

function _replay_columns(equations, curve, P, ::Val{N}, last_axis=N) where N
    columns = Dict{NTuple{N,Int},Vector{Nemo.AcbPolyRingElem}}()
    column(beta) = get!(() -> [P() for _ in 1:N], columns, beta)
    # Local to this independently reconstructed curve. Affine time needs
    # no cache, and different tubes must never share polynomial values.
    time_powers = nothing
    for i in 1:N
        # The identity term must also be included if its H column is absent.
        column(ntuple(j -> Int(i == j), Val(N)))
        # All coefficients are private to this row and tube.
        coeffs = Dict{NTuple{N,Int},Nemo.AcbPolyRingElem}()
        f = equations[i]
        for (powers, c) in zip(Nemo.exponent_vectors(f), Nemo.coefficients(f))
            beta = ntuple(j -> powers[j+1], Val(N))
            value = get!(() -> P(), coeffs, beta)
            k = powers[1]
            term = if k < 2
                k == 0 ? P(c) : P(c) * curve.T
            else
                if isnothing(time_powers)
                    time_powers = Dict{Int,Nemo.AcbPolyRingElem}()
                end
                factor = get!(time_powers, k) do
                    curve.T^k
                end
                P(c) * factor
            end
            Nemo.add!(value, value, term)
        end
        for axis in 1:last_axis
            coeffs = _translate_axis(coeffs, axis, curve.p[axis], P)
        end
        for (beta, c) in coeffs
            column(beta)[i] = c
        end
    end
    return columns
end

# For v2, first translate all but the last variable by synthetic division.
# A prefix indexed by (alpha,k) multiplies w^alpha x_N^k. Every j=0:k
# contributes to (alpha,j), even if the witness lists no extra columns.
function _replay_selective(sys, curve, r, P, equations, work, selected, ::Val{N}) where N
    C, R = sys.CC, sys.RR
    prefix = _replay_columns(equations, curve, P, Val(N), N-1)
    signed = empty(prefix)
    bound(f) = _replay_bound(f, C, R, work)
    degree = maximum(beta -> beta[N], keys(prefix))
    p = curve.p[N]
    powers = [p^k for k in 0:degree]
    mag = bound(p)
    magpowers = [mag^k for k in 0:degree]
    tail = [R(0) for _ in 1:N]
    for (alpha, coef) in prefix
        k = alpha[N]
        upper = nothing
        for j in 0:k
            beta = Base.setindex(alpha, j, N)
            choose = k <= 66 ? binomial(k,j) : binomial(big(k),j)
            if sum(beta) <= 2 || beta in selected
                raw = get!(() -> [P() for _ in 1:N], signed, beta)
                for i in 1:N
                    iszero(coef[i]) && continue
                    raw[i] += choose * coef[i] * powers[k-j+1]
                end
            else
                # Bound each factor before addition. Accumulate in equation
                # coordinates so that the matrix of bounds is applied once.
                isnothing(upper) && (upper = map(bound, coef))
                scale = choose * magpowers[k-j+1] * prod(r[i]^beta[i] for i in 1:N)
                for i in 1:N
                    tail[i] += scale * upper[i]
                end
            end
        end
    end
    return signed, map(bound, curve.A) * tail
end

function _replay_score(sys, curve, r, P, equations, work, selected=nothing)
    C, R = sys.CC, sys.RR
    n = length(r)
    if isnothing(selected)
        columns = _replay_columns(equations, curve, P, Val(n))
        total = [R(0) for _ in 1:n]
    else
        columns, total = _replay_selective(sys, curve, r, P, equations, work, selected, Val(n))
    end
    for (beta, raw) in columns
        weight = prod(r[j]^beta[j] for j in 1:n)
        for i in 1:n
            identity_term = Int(beta[i] == 1 && sum(beta) == 1)
            f = P(identity_term) - sum(curve.A[i,j]*raw[j] for j in 1:n)
            total[i] += _replay_bound(f, C, R, work)*weight
        end
    end
    return maximum(Float64(total[i]/r[i], RoundUp) for i in 1:n)
end

"""
    verify_certificate(input::PolynomialInput, start, source; streaming=false)

Check a loaded witness, IO stream or filename against the caller's system
and start. Reconstruct the centerline and preconditioner and verify every
transverse coefficient, without calling HC, refining nodes or searching for
radii. A v2 column list only selects how to bound higher terms: the checker
recomputes all bounds, including those for unlisted columns. Version 1
retains full expansion. Returns `success`, `status`, `failed_tube` (0 before the first tube),
counts of verified `tubes`, `nodes`, `links`, the worst tube score `max_q`,
and an `endpoint_region` only on success. A failed sufficient test does not
imply that the path is singular. Replay does not trust the search or its
optimized node evaluator, but shares the original compiled system and ball
arithmetic with the generator. File IO errors propagate.

For a file or IO stream, `streaming=true` reads one tube at a time, including
its listed interior nodes. It can stop at the first failed check without
reading later records. Success always requires the declared tube count, a
complete chain and EOF. Caller-owned IO streams are not closed.
"""
function verify_certificate(input::PolynomialInput, start, source::Union{IO,AbstractString};
                            streaming::Bool=false)
    if streaming
        source isa IO && return _verify_stream(input, start, source)
        return open(io -> _verify_stream(input, start, io), source)
    end
    witness = try
        load_certificate(input, source)
    catch err
        err isa ArgumentError || rethrow()
        return _replay_result(:invalid_format)
    end
    return verify_certificate(input, start, witness)
end

# Catch parse failures only. ArgumentErrors from arithmetic or the user's
# system must not be mistaken for malformed witness records.
function _parse_witness_record(reader, args...)
    try
        return reader(args...)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
end

function _verify_stream(input, start, io)
    header = _parse_witness_record(_read_witness_header, io, input)
    isnothing(header) && return _replay_result(:invalid_format)
    tubes = (_parse_witness_record(_read_witness_tube, io, input, header) for _ in 1:header.count)
    result = _verify_tubes(input, start, header.first, tubes)
    result.success && !eof(io) && return _replay_result(:invalid_format)
    return result
end

function _replay_result(status, tubes=0, nodes=0, max_q=0.0, failed_tube=0;
                        endpoint_region=AcbFieldElem[])
    return (; success=status === :success, status, failed_tube, tubes, nodes,
            links=max(0,tubes-1), max_q, endpoint_region)
end

function verify_certificate(input::PolynomialInput{N}, start, witness::_PathWitness{N}) where N
    return _verify_tubes(input, start, witness.first, witness.tubes)
end

function _verify_tubes(input::PolynomialInput{N}, start, first_node, tubes) where N
    sys = input.system
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    C, R = sys.CC, sys.RR
    a = _replay_node(sys, first_node)
    isnothing(a) && return _replay_result(:node_failed)
    a.t == 0 || return _replay_result(:incomplete_path)
    anchor = [_coefficient_value(C, z) for z in start]
    all(abs.(a.x - anchor) .< R(a.radius)) || return _replay_result(:start_mismatch)
    P, v = Nemo.polynomial_ring(C, "v"; cached=false)
    equations = _replay_equations(sys, Val(N))
    work = _ReplayScratch(P, C, R)
    nodes, worst = 1, 0.0
    for (k, edge) in enumerate(tubes)
        isnothing(edge) && return _replay_result(:invalid_format)
        fail(status) = _replay_result(status, k-1, nodes, worst, k)
        edge.degree in (2,3) && length(edge.radii) == N &&
            all(r -> 0 < r < Inf, edge.radii) || return fail(:invalid_tube)
        a.t < edge.right.t <= 1 || return fail(:time_order)
        b = _replay_node(sys, edge.right)
        isnothing(b) && return fail(:node_failed)
        nodes += 1
        curve = _replay_curve(sys, v, a, b, edge.degree)
        isnothing(curve) && return fail(:inverse_failed)
        r = R.(edge.radii)
        for boundary in (a,b)
            _replay_contains(sys, curve.p, a, b, boundary, r) || return fail(:containment_failed)
        end
        previous = a.t
        for interior in edge.inside
            previous < interior.t < b.t || return fail(:time_order)
            node = _replay_node(sys, interior; tangent=false)
            isnothing(node) && return fail(:node_failed)
            nodes += 1
            _replay_contains(sys, curve.p, a, b, node, r) || return fail(:containment_failed)
            previous = node.t
        end
        # Quadratic systems have no tail; retain the full synthetic shift.
        selected = input.degree <= 2 ? nothing : edge.extra_columns
        q = _replay_score(sys, curve, r, P, equations, work, selected)
        worst = max(worst, q)
        isfinite(q) && q < 1 || return fail(:bound_failed)
        a = b
    end
    count = length(tubes)
    a.t == 1 || return _replay_result(:incomplete_path, count, nodes, worst, count)
    return _replay_result(:success, count, nodes, worst; endpoint_region=_endpoint_enclosure_x(sys, a))
end
