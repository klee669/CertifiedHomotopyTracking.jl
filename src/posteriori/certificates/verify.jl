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

# With f(v) = sum a_k v^k, the coefficient of z^(n-j) in
# sum a_k (1+z)^(n-k) is binomial(n,j) times the j-th Bernstein
# coefficient. Reverse at the actual degree and translate by one.
function _replay_bound(f, C, R)
    n = Nemo.degree(f)
    n < 0 && return R(0)
    rev = parent(f)([Nemo.coeff(f,k) for k in n:-1:0])
    shifted = parent(f)()
    ccall((:acb_poly_taylor_shift, Nemo.libflint), Cvoid,
          (Ref{Nemo.AcbPolyRingElem}, Ref{Nemo.AcbPolyRingElem}, Ref{AcbFieldElem}, Int),
          shifted, rev, C(1), precision(C))
    upper = 0.0
    den = big(1)
    for j in 0:n
        b = Nemo.coeff(shifted,n-j) / C(den)
        upper = max(upper, Float64(abs(b), RoundUp))
        den = div(den*(n-j), j+1)
    end
    return R(upper)
end

# Form H(p(v)+w,T(v)) in a single multivariate ring. Group by the
# transverse powers w^beta, with the coefficient still a polynomial in v.
# This deliberately does not read the producer's terms or selected columns.
function _replay_score(sys, curve, r, P, ring, vars, bound)
    C, R = sys.CC, sys.RR
    n = length(r)
    v = first(vars)
    lift(q) = sum((Nemo.coeff(q,k)*v^k for k in 0:Nemo.degree(q)); init=zero(ring))
    x = [lift(curve.p[j])+vars[j+1] for j in 1:n]
    H = evaluate_H(sys, x, lift(curve.T))
    columns = Dict{NTuple{n,Int},Vector{Nemo.AcbPolyRingElem}}()
    column(beta) = get!(() -> [P() for _ in 1:n], columns, beta)
    # The identity term is present even if H has no matching monomial.
    for i in 1:n
        column(ntuple(j -> Int(i == j), n))
        f = ring(H[i])
        for (powers, c) in zip(Nemo.exponent_vectors(f), Nemo.coefficients(f))
            beta = ntuple(j -> powers[j+1], n)
            Nemo.setcoeff!(column(beta)[i], powers[1], c)
        end
    end
    total = [R(0) for _ in 1:n]
    for (beta, raw) in columns
        weight = prod(r[j]^beta[j] for j in 1:n)
        for i in 1:n
            identity_term = Int(beta[i] == 1 && sum(beta) == 1)
            f = P(identity_term) - sum(curve.A[i,j]*raw[j] for j in 1:n)
            total[i] += bound(f, C, R)*weight
        end
    end
    return maximum(Float64(total[i]/r[i], RoundUp) for i in 1:n)
end

"""
    verify_certificate(input::PolynomialInput, start, source)

Check a loaded witness, IO stream or filename against the caller's system
and start. Reconstruct the centerline and preconditioner and verify every
transverse coefficient, without calling HC, refining nodes or searching for
radii. Returns `success`, `status`, `failed_tube` (0 before the first tube),
counts of verified `tubes`, `nodes`, `links`, the worst tube score `max_q`,
and an `endpoint_region` only on success. A failed sufficient test does not
imply that the path is singular. File IO errors propagate.
"""
function verify_certificate(input::PolynomialInput, start, source::Union{IO,AbstractString})
    witness = try
        load_certificate(input, source)
    catch err
        err isa ArgumentError || rethrow()
        return _replay_result(:invalid_format)
    end
    return verify_certificate(input, start, witness)
end

function _replay_result(status, tubes=0, nodes=0, max_q=0.0, failed_tube=0;
                        endpoint_region=AcbFieldElem[])
    return (; success=status === :success, status, failed_tube, tubes, nodes,
            links=max(0,tubes-1), max_q, endpoint_region)
end

function verify_certificate(input::PolynomialInput{N}, start, witness::_PathWitness) where N
    return _verify_witness(input, start, witness, _replay_bound)
end

function _verify_witness(input::PolynomialInput{N}, start, witness::_PathWitness, bound::F) where {N,F}
    sys = input.system
    length(start) == N || throw(DimensionMismatch("wrong start dimension"))
    C, R = sys.CC, sys.RR
    a = _replay_node(sys, witness.first)
    isnothing(a) && return _replay_result(:node_failed)
    a.t == 0 || return _replay_result(:incomplete_path)
    anchor = [_coefficient_value(C, z) for z in start]
    all(abs.(a.x - anchor) .< R(a.radius)) || return _replay_result(:start_mismatch)
    P, v = Nemo.polynomial_ring(C, "v"; cached=false)
    ring, vars = Nemo.polynomial_ring(C, ["v"; ["w$j" for j in 1:N]]; cached=false)
    nodes, worst = 1, 0.0
    for (k, edge) in enumerate(witness.tubes)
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
        q = _replay_score(sys, curve, r, P, ring, vars, bound)
        worst = max(worst, q)
        isfinite(q) && q < 1 || return fail(:bound_failed)
        a = b
    end
    count = length(witness.tubes)
    a.t == 1 || return _replay_result(:incomplete_path, count, nodes, worst, count)
    return _replay_result(:success, count, nodes, worst; endpoint_region=_endpoint_enclosure_x(sys, a))
end
